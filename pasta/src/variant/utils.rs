//! Record utilities from HTSlib's `vcfutils.c`: allele counts, genotype types, and allele
//! removal.

mod count;
mod remove_alleles;

pub use self::remove_alleles::{remove_allele_set, remove_alleles, trim_alleles};
use crate::variant::{
    Header, HeaderRecordType, Record, Unpack,
    encoding::{self, INT8_VECTOR_END, INT16_VECTOR_END, INT32_VECTOR_END},
    log,
    record::FormatField,
};

/// Where [`calc_ac`] may take allele counts from.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum AcSource {
    /// INFO/AC and INFO/AN when present, else the genotypes (`BCF_UN_INFO|BCF_UN_FMT`).
    InfoThenGenotypes,
    /// Only the genotypes (`BCF_UN_FMT`).
    Genotypes,
    /// Only INFO/AC and INFO/AN (`BCF_UN_INFO`).
    Info,
}

/// The type of a genotype (HTSlib's `GT_*`).
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum GenotypeType {
    /// Homozygous reference (`GT_HOM_RR`).
    HomRef,
    /// Heterozygous reference/alternate (`GT_HET_RA`).
    HetRefAlt,
    /// Homozygous alternate (`GT_HOM_AA`).
    HomAlt,
    /// Heterozygous between two alternate alleles (`GT_HET_AA`).
    HetAltAlt,
    /// Haploid reference (`GT_HAPL_R`).
    HaploidRef,
    /// Haploid alternate (`GT_HAPL_A`).
    HaploidAlt,
    /// Missing (`GT_UNKN`).
    Unknown,
}

/// An error from [`calc_ac`] that HTSlib treats as fatal.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CalcAcError(pub String);

impl std::fmt::Display for CalcAcError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for CalcAcError {}

/// Reads value `i` of an integer field as `i32`, keeping the vector-end sentinel distinct.
#[inline]
fn gt_value(data: &[u8], ty: u8, i: usize) -> Option<i32> {
    Some(match ty {
        1 => {
            let v = data[i] as i8;
            if v == INT8_VECTOR_END {
                INT32_VECTOR_END
            } else {
                i32::from(v)
            }
        }
        2 => {
            let v = encoding::le_i16(&data[i * 2..]);
            if v == INT16_VECTOR_END {
                INT32_VECTOR_END
            } else {
                i32::from(v)
            }
        }
        3 => encoding::le_i32(&data[i * 4..]),
        _ => return None,
    })
}

/// Counts alleles (HTSlib's `bcf_calc_ac`): `ac[i]` for allele `i`, from INFO/AC and AN or
/// from the genotypes. Returns whether counts were found.
///
/// # Errors
///
/// Returns the errors HTSlib exits on: AN smaller than the sum of AC, an allele index out of
/// range, or an unexpected type.
pub fn calc_ac(
    header: &Header,
    line: &mut Record,
    ac: &mut Vec<i32>,
    which: AcSource,
) -> Result<bool, CalcAcError> {
    let n_allele = line.allele_count();
    ac.clear();
    ac.resize(n_allele.max(1), 0);
    let rid = line.rid();
    let chrom =
        || String::from_utf8_lossy(header.contig_name(rid).unwrap_or(b"(null)")).into_owned();
    if which != AcSource::Genotypes {
        line.unpack(Unpack::INFO);
        let an_id = header.id(b"AN");
        let ac_id = header.id(b"AC");
        let mut an: i64 = -1;
        let mut ac_field = None;
        if let (Some(an_id), Some(ac_id)) = (an_id, ac_id) {
            for f in line.info_fields() {
                if f.is_removed() {
                    continue;
                }
                if f.key() == an_id as i32 {
                    an = f.int_value();
                } else if f.key() == ac_id as i32 {
                    ac_field = Some(f);
                }
            }
        }
        if an >= 0
            && let Some(f) = ac_field
        {
            if f.len() != n_allele.saturating_sub(1) {
                static WARNED: std::sync::atomic::AtomicBool =
                    std::sync::atomic::AtomicBool::new(false);
                log::warn_once(
                    &WARNED,
                    "bcf_calc_ac",
                    format_args!(
                        "Incorrect number of AC fields at {}:{}. (This message is printed only once.)\n",
                        chrom(),
                        line.pos() + 1
                    ),
                );
                return Ok(false);
            }
            let data = line.info_data(f);
            let mut nac: i64 = 0;
            for i in 0..f.len() {
                let v = match f.type_code() {
                    1 => i64::from(data[i] as i8),
                    2 => i64::from(encoding::le_i16(&data[i * 2..])),
                    3 => i64::from(encoding::le_i32(&data[i * 4..])),
                    t => {
                        log::error(
                            "bcf_calc_ac",
                            format_args!("Unexpected type {t} at {}:{}", chrom(), line.pos() + 1),
                        );
                        return Err(CalcAcError(format!("unexpected type {t}")));
                    }
                };
                ac[i + 1] = v as i32;
                nac += v;
            }
            if an < nac {
                log::error(
                    "bcf_calc_ac",
                    format_args!("Incorrect AN/AC counts at {}:{}", chrom(), line.pos() + 1),
                );
                return Err(CalcAcError("incorrect AN/AC counts".into()));
            }
            ac[0] = (an - nac) as i32;
            return Ok(true);
        }
    }
    if which != AcSource::Info {
        let Some(gt_id) = header.id(b"GT") else {
            return Ok(false);
        };
        line.unpack(Unpack::FMT);
        let Some(gt) = line
            .format_fields()
            .iter()
            .find(|f| f.id() == gt_id as i32 && !f.is_removed())
        else {
            return Ok(false);
        };
        let n = gt.n();
        let incorrect_allele = |i: usize, allele: i32| {
            // A BCF record can have more samples than the header.
            let sample = header.samples().get(i).map_or(&b"(null)"[..], |s| s);
            let sample = String::from_utf8_lossy(sample).into_owned();
            log::error(
                "bcf_calc_ac",
                format_args!(
                    "Incorrect allele (\"{}\") in {sample} at {}:{}",
                    allele - 1,
                    chrom(),
                    line.pos() + 1
                ),
            );
            CalcAcError("incorrect allele".into())
        };
        if gt.type_code() == 1 && n > 0 {
            // The usual 8-bit genotypes, read straight from the field's block.
            let data = line.format_data(gt);
            let data = &data[..data.len().min(n * line.sample_count())];
            if n_allele == 2 {
                if let Some([reference, alternate]) = count::biallelic(data, n) {
                    ac[0] = reference;
                    ac[1] = alternate;
                    return Ok(true);
                }
            } else if n_allele > 0
                && count::dense(data.as_chunks::<1>().0, ac, |[b]| i32::from(b as i8))
            {
                return Ok(true);
            }
            for (i, p) in data.chunks_exact(n).take(line.sample_count()).enumerate() {
                for &b in p {
                    let v = b as i8;
                    if v == INT8_VECTOR_END {
                        break;
                    }
                    let allele = i32::from(v) >> 1;
                    if allele == 0 {
                        continue;
                    }
                    if allele as usize > n_allele {
                        return Err(incorrect_allele(i, allele));
                    }
                    ac[(allele - 1) as usize] += 1;
                }
            }
            return Ok(true);
        }
        if n_allele > 0 && n > 0 && matches!(gt.type_code(), 2 | 3) {
            let data = line.format_data(gt);
            if let Some(data) = data.get(..gt.size() * line.sample_count()) {
                let counted = match gt.type_code() {
                    2 if gt.size() == 2 * n => count::dense(data.as_chunks::<2>().0, ac, |v| {
                        i32::from(i16::from_le_bytes(v))
                    }),
                    3 if gt.size() == 4 * n => {
                        count::dense(data.as_chunks::<4>().0, ac, i32::from_le_bytes)
                    }
                    _ => false,
                };
                if counted {
                    return Ok(true);
                }
            }
        }
        for i in 0..line.sample_count() {
            let p = line.format_sample_data(gt, i);
            for ial in 0..n {
                let Some(val) = gt_value(p, gt.type_code(), ial) else {
                    log::error(
                        "bcf_calc_ac",
                        format_args!(
                            "Unexpected type {} at {}:{}",
                            gt.type_code(),
                            chrom(),
                            line.pos() + 1
                        ),
                    );
                    return Err(CalcAcError("unexpected GT type".into()));
                };
                if val == INT32_VECTOR_END {
                    break;
                }
                if val >> 1 == 0 {
                    continue;
                }
                if (val >> 1) as usize > n_allele {
                    return Err(incorrect_allele(i, val >> 1));
                }
                ac[((val >> 1) - 1) as usize] += 1;
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// Classifies one sample's genotype (HTSlib's `bcf_gt_type`), also returning the smallest and
/// largest alternate allele seen (0-based; 0 when none).
#[must_use]
pub fn gt_type(rec: &Record, gt: &FormatField, sample: usize) -> (GenotypeType, i32, i32) {
    let p = rec.format_sample_data(gt, sample);
    let mut nals = 0;
    let mut has_ref = false;
    let mut has_alt = 0;
    let mut ial = 0i32;
    let mut jal = 0i32;
    for i in 0..gt.n() {
        let Some(val) = gt_value(p, gt.type_code(), i) else {
            break;
        };
        if val == INT32_VECTOR_END {
            break;
        }
        if val >> 1 == 0 {
            return (GenotypeType::Unknown, 0, 0);
        }
        let tmp = val >> 1;
        if tmp > 1 {
            if ial == 0 {
                ial = tmp;
                has_alt = 1;
            } else if tmp != ial {
                if tmp < ial {
                    jal = ial;
                    ial = tmp;
                } else {
                    jal = tmp;
                }
                has_alt = 2;
            }
        } else {
            has_ref = true;
        }
        nals += 1;
    }
    let ial_out = if ial > 0 { ial - 1 } else { ial };
    let jal_out = if jal > 0 { jal - 1 } else { jal };
    let ty = if nals == 0 {
        GenotypeType::Unknown
    } else if nals == 1 {
        if has_ref {
            GenotypeType::HaploidRef
        } else {
            GenotypeType::HaploidAlt
        }
    } else if !has_ref {
        if has_alt == 1 {
            GenotypeType::HomAlt
        } else {
            GenotypeType::HetAltAlt
        }
    } else if has_alt == 0 {
        GenotypeType::HomRef
    } else {
        GenotypeType::HetRefAlt
    };
    (ty, ial_out, jal_out)
}

/// Returns the GT field of a record, unpacking FORMAT (HTSlib's `bcf_get_fmt(hdr, rec,
/// "GT")`).
pub fn gt_field(header: &Header, rec: &mut Record) -> Option<FormatField> {
    let id = header
        .id(b"GT")
        .filter(|&id| header.id_exists(HeaderRecordType::Format, id))?;
    rec.format_field_by_id(id as i32).cloned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::vcf;

    #[test]
    fn an_incorrect_allele_of_a_sample_that_is_not_in_the_header() {
        let header = |samples: &str| {
            let text = format!(
                "##fileformat=VCFv4.3\n##contig=<ID=1>\n\
                ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
            );
            Header::parse(text.as_bytes()).unwrap()
        };
        let mut record = Record::new();
        let mut line = b"1\t1\t.\tC\tT\t.\t.\t.\tGT\t0/0\t5/5".to_vec();
        vcf::parse(&mut header("A\tB"), &mut line, &mut record).unwrap();

        let mut counts = Vec::new();
        assert!(calc_ac(&header("A"), &mut record, &mut counts, AcSource::Genotypes).is_err());
    }

    #[test]
    fn count_updated_wide_fields_padding_and_deletions() {
        let mut header = Header::parse(
            b"##fileformat=VCFv4.3\n##contig=<ID=1>\n\
            ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">\n\
            ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n",
        )
        .unwrap();
        let mut record = Record::new();
        let mut line = b"1\t1\t.\tC\tT\t.\t.\tAC=1;AN=4\tGT\t0/0\t0/0\t1/1".to_vec();
        vcf::parse(&mut header, &mut line, &mut record).unwrap();
        let mut counts = Vec::new();
        assert!(
            calc_ac(
                &header,
                &mut record,
                &mut counts,
                AcSource::InfoThenGenotypes
            )
            .unwrap()
        );
        assert_eq!(counts, [3, 1]);
        record.remove_info(&header, b"AC").unwrap();
        assert!(!calc_ac(&header, &mut record, &mut counts, AcSource::Info).unwrap());
        assert!(
            calc_ac(
                &header,
                &mut record,
                &mut counts,
                AcSource::InfoThenGenotypes
            )
            .unwrap()
        );
        assert_eq!(counts, [4, 2]);
        for (alleles, ty) in [(2, 1), (65, 2), (16_385, 3)] {
            let mut names = vec![b"A"; alleles];
            names[0] = b"C";
            record.update_alleles(&header, &names);
            let last = (alleles as i32) * 2;
            for (values, reference, alt) in [
                ([last, last + 1, 0, 1, 2, 3], 2, 2),
                ([last, INT32_VECTOR_END, 2, 3, 1, last], 2, 2),
                ([INT32_VECTOR_END, last + 2, 0, 2, last, last + 1], 1, 2),
            ] {
                record.update_genotypes(&header, &values).unwrap();
                assert!(calc_ac(&header, &mut record, &mut counts, AcSource::Genotypes).unwrap());
                assert_eq!(record.format_fields()[0].type_code(), ty);
                assert_eq!(counts.len(), alleles);
                assert_eq!((counts[0], counts[alleles - 1]), (reference, alt));
                assert_eq!(counts.iter().sum::<i32>(), reference + alt);
            }
            record
                .update_genotypes(&header, &[last, 2, last + 2, 1, 0, 2])
                .unwrap();
            let (result, _) =
                log::capture(|| calc_ac(&header, &mut record, &mut counts, AcSource::Genotypes));
            assert!(result.is_err());
            // A late invalid allele still leaves the same valid prefix.
            assert_eq!(counts.iter().sum::<i32>(), 2);
            record.remove_format(&header, b"GT").unwrap();
            assert!(!calc_ac(&header, &mut record, &mut counts, AcSource::Genotypes).unwrap());
        }
    }

    /// `calc_ac` from the genotypes of each record of `text`, or `None` for an error.
    fn genotype_counts(text: &str) -> Vec<Option<Vec<i32>>> {
        let split = text.find("\n#CHROM").expect("a #CHROM line");
        let body_start = text[split + 1..].find('\n').expect("records") + split + 2;
        let mut header = Header::parse(&text.as_bytes()[..body_start]).expect("a header");
        let (counts, _) = log::capture(|| {
            text[body_start..]
                .lines()
                .map(|line| {
                    let mut rec = Record::new();
                    let mut buf = line.as_bytes().to_vec();
                    vcf::parse(&mut header, &mut buf, &mut rec).expect("a record");
                    let mut ac = Vec::new();
                    calc_ac(&header, &mut rec, &mut ac, AcSource::Genotypes)
                        .ok()
                        .map(|_| ac)
                })
                .collect()
        });
        counts
    }

    #[test]
    fn genotype_counts_take_missing_haploid_and_bad_alleles_into_account() {
        let text = "##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD
1\t1\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0/1\t1|1\t./.
1\t2\t.\tA\tC,G\t.\t.\t.\tGT\t0|2\t2/2\t1\t.|1
1\t3\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0\t1|.\t1/1
1\t4\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/2\t1/1\t0/1
";
        assert_eq!(
            genotype_counts(text),
            [
                Some(vec![3, 3]),
                Some(vec![1, 2, 3]),
                Some(vec![3, 3]),
                // Allele 2 of a site with two alleles.
                None,
            ]
        );
    }
}
