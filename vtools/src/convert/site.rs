//! Fixed query columns can be formatted in order without any per-sample state.
//! The same column printers serve the full format engine within sample groups.

use std::sync::Arc;

use super::{
    Convert, Field, Header, Kind, Record, Unpack, allele0, process_alt, process_filter,
    push_double, push_int,
};

#[derive(Clone, Debug)]
pub(crate) struct SiteFormat {
    columns: Arc<[Column]>,
    // VCF may stop early even if none of the parsed alleles need unpacking.
    pub(crate) max_unpack: Unpack,
    unpack: Unpack,
}

impl Convert {
    pub(crate) fn site_format(&self) -> Option<SiteFormat> {
        if self.state.undef_info_tag.is_some() {
            return None;
        }
        let columns = self
            .fields
            .iter()
            .map(|f| {
                if f.is_gt_field {
                    return None;
                }
                Column::new(f)
            })
            .collect::<Option<Vec<_>>>()?;
        Some(SiteFormat {
            columns: columns.into(),
            max_unpack: self.max_unpack(),
            unpack: self.line_unpack(),
        })
    }
}

impl SiteFormat {
    pub(crate) fn append(&self, header: &Header, rec: &mut Record, out: &mut Vec<u8>) {
        rec.unpack(self.unpack);
        for column in self.columns.iter() {
            column.write(header, rec, out);
        }
    }
}

#[derive(Debug)]
pub(super) enum Column {
    Byte(u8),
    Text(Vec<u8>),
    Chrom,
    Pos,
    Pos0,
    End,
    End0,
    Id,
    Ref,
    Alt(i32),
    FirstAlt,
    Qual,
    Filter,
}

impl Column {
    pub(super) fn new(f: &Field) -> Option<Self> {
        Some(match f.kind {
            Kind::Sep => match f.key.as_deref().unwrap_or_default() {
                [c] => Self::Byte(*c),
                text => Self::Text(text.to_vec()),
            },
            Kind::Chrom => Self::Chrom,
            Kind::Pos => Self::Pos,
            Kind::Pos0 => Self::Pos0,
            Kind::End => Self::End,
            Kind::End0 => Self::End0,
            Kind::Id => Self::Id,
            Kind::Ref => Self::Ref,
            Kind::Alt => Self::Alt(f.subscript),
            Kind::FirstAlt => Self::FirstAlt,
            Kind::Qual => Self::Qual,
            Kind::Filter => Self::Filter,
            _ => return None,
        })
    }

    #[inline]
    pub(super) fn write(&self, header: &Header, rec: &Record, out: &mut Vec<u8>) {
        match self {
            Self::Byte(b) => out.push(*b),
            Self::Text(text) => out.extend_from_slice(text),
            Self::Chrom => out.extend_from_slice(rec.chrom_safe(header)),
            Self::Pos => push_int(out, rec.pos() + 1),
            Self::Pos0 => push_int(out, rec.pos()),
            Self::End => push_int(out, rec.pos() + rec.rlen()),
            Self::End0 => push_int(out, rec.pos() + rec.rlen() - 1),
            Self::Id => out.extend_from_slice(rec.id()),
            Self::Ref => out.extend_from_slice(allele0(rec)),
            Self::Alt(i) => process_alt(*i, rec, out),
            Self::FirstAlt => {
                if rec.allele_count() <= 1 {
                    out.push(b'.');
                } else {
                    out.extend_from_slice(rec.allele(1));
                }
            }
            Self::Qual => match rec.qual() {
                None => out.push(b'.'),
                Some(q) => push_double(out, f64::from(q)),
            },
            Self::Filter => process_filter(header, rec, out),
        }
    }
}
