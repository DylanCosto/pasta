//! Site-only evaluation for view. Commands requesting per-sample results must
//! use the complete evaluator, even after the first sample has matched.

use pasta::variant::{
    Header, Record, Unpack,
    encoding::{self, INT32_MISSING, INT32_VECTOR_END},
    record::TypedValues,
};

use super::{
    Filter,
    compare::Cmp,
    token::{self, Op, Setter, Token},
};

#[derive(Clone)]
pub(crate) struct SiteFilter {
    filter: Filter,
    scalar: Option<ScalarFormat>,
    qual: Option<ScalarQual>,
}

impl SiteFilter {
    pub(crate) fn init(header: &Header, expr: &str) -> anyhow::Result<Self> {
        Ok(Self::new(Filter::init(header, expr)?))
    }

    pub(crate) fn new(filter: Filter) -> Self {
        Self {
            scalar: ScalarFormat::bind(&filter),
            qual: ScalarQual::bind(&filter),
            filter,
        }
    }

    pub(crate) fn is_record_local(&self) -> bool {
        self.filter.is_record_local()
    }

    /// The parts of a record the expression reads.
    pub(crate) fn max_unpack(&self) -> Unpack {
        self.filter.max_unpack()
    }

    /// The names of the INFO (`INFO/`) or FORMAT (`FORMAT/`) fields it reads, if it is
    /// [record-local](Self::is_record_local).
    pub(crate) fn fields<'a>(&'a self, kind: &'a str) -> impl Iterator<Item = &'a str> {
        let tags = self.filter.used_tags().iter();
        tags.filter_map(move |tag| tag.strip_prefix(kind))
    }

    /// Tests a record of which only QUAL is known, if the expression reads nothing else.
    pub(crate) fn test_qual(&self, qual: f32) -> Option<bool> {
        self.qual.map(|plan| plan.test(qual))
    }

    pub(crate) fn test(&mut self, header: &Header, rec: &mut Record) -> anyhow::Result<bool> {
        if let Some(plan) = self.scalar
            && let Some(pass) = plan.test(header, rec)
        {
            return Ok(pass);
        }
        self.filter.test(header, rec)
    }
}

/// A single FORMAT value per sample compared to a numeric literal, as in
/// `FMT/DP>40`. Bound to the input header for the lifetime of this view.
#[derive(Clone, Copy)]
struct ScalarFormat {
    id: u32,
    nsamples: usize,
    setter: Setter,
    op: Cmp,
    limit: f64,
}

/// Splits an expression that compares a field to a numeric literal into the two and the
/// comparison.
fn comparison(filter: &Filter) -> Option<(&Token, f64, Cmp)> {
    let [field, limit, op] = filter.tokens.as_slice() else {
        return None;
    };
    if !filter.is_record_local()
        || field.op != Op::Val
        || limit.op != Op::Val
        || !limit.is_constant
        || limit.setter.is_some()
        || limit.key.is_some()
        || limit.is_str
        || [field, limit, op].iter().any(|t| t.comparator.is_some())
        || token::is_absent(limit.threshold)
    {
        return None;
    }
    Some((field, limit.threshold, Cmp::from_op(op.op)?))
}

/// QUAL compared to a numeric literal, as in `QUAL>20`.
#[derive(Clone, Copy)]
struct ScalarQual {
    op: Cmp,
    limit: f64,
}

impl ScalarQual {
    fn bind(filter: &Filter) -> Option<Self> {
        let (field, limit, op) = comparison(filter)?;
        matches!(field.setter, Some(Setter::Qual)).then_some(Self { op, limit })
    }

    fn test(self, qual: f32) -> bool {
        if encoding::float_is_missing(qual) {
            self.op.missing_logic()[1]
        } else {
            self.op.numbers(f64::from(qual), self.limit)
        }
    }
}

impl ScalarFormat {
    fn bind(filter: &Filter) -> Option<Self> {
        let (field, limit, op) = comparison(filter)?;
        if field.idx != 0 || field.nsamples == 0 || !(0..field.nsamples).all(|i| field.uses(i)) {
            return None;
        }
        let setter = field.setter?;
        matches!(setter, Setter::FormatInt | Setter::FormatFloat).then_some(Self {
            id: field.hdr_id.try_into().ok()?,
            nsamples: field.nsamples,
            setter,
            op,
            limit,
        })
    }

    /// A missing column, unexpected width, changed encoding or sample mismatch
    /// goes through the usual evaluator, including its diagnostics.
    fn test(self, header: &Header, rec: &Record) -> Option<bool> {
        if rec.sample_count() != self.nsamples || header.sample_count() != self.nsamples {
            return None;
        }
        let (values, 1) = rec.format_column(header, self.id).ok()? else {
            return None;
        };
        let missing = self.op.missing_logic()[1];
        match (self.setter, values) {
            (
                Setter::FormatInt,
                TypedValues::Int8(_) | TypedValues::Int16(_) | TypedValues::Int32(_),
            ) => Some((0..self.nsamples).any(|i| match values.int(i) {
                Some(INT32_MISSING | INT32_VECTOR_END) | None => missing,
                Some(v) => self.op.numbers(f64::from(v), self.limit),
            })),
            (Setter::FormatFloat, TypedValues::Float(_)) => {
                Some((0..self.nsamples).any(|i| match values.float(i) {
                    Some(v)
                        if !encoding::float_is_missing(v) && !encoding::float_is_vector_end(v) =>
                    {
                        self.op.numbers(f64::from(v), self.limit)
                    }
                    _ => missing,
                }))
            }
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use pasta::variant::{Unpack, vcf};

    use super::*;

    const HEADER: &[u8] = b"##fileformat=VCFv4.3\n##contig=<ID=1>\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n\
        ##FORMAT=<ID=X,Number=1,Type=Float,Description=\"value\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";

    #[test]
    fn scalar_matches_interpreter_for_missing_and_mixed_widths() -> anyhow::Result<()> {
        let mut h = Header::parse(HEADER)?;
        let mut rec = Record::new();
        for field in ["DP", "X"] {
            for op in ["=", "!=", "<", "<=", ">", ">="] {
                for limit in ["0", "0.1", "40", "16777217"] {
                    let expr = format!("FMT/{field}{op}{limit}");
                    let mut fast = SiteFilter::init(&h, &expr)?;
                    let mut full = Filter::init(&h, &expr)?;
                    let plan = fast.scalar.expect("direct comparison");
                    for (columns, direct) in [
                        ("DP:X\t.:.\t.:.\t.:.", true),
                        ("DP:X\t.:0.1\t40:40\t-6:.", true),
                        ("DP:X\t0:.\t-250:-40\t-100:0", true),
                        ("DP:X\t0:0\t1:0.09\t16777217:41", true),
                        ("DP:X\t0,1:0,1\t2:2\t3:3", false),
                        ("DP\t.\t1\t2", field == "DP"),
                        ("X\t.\t1\t2", field == "X"),
                    ] {
                        let mut line =
                            format!("1\t1\t.\tC\tA\t60\tPASS\t.\t{columns}").into_bytes();
                        vcf::parse(&mut h, &mut line, &mut rec)?;
                        for unpack in [Unpack::empty(), Unpack::ALL] {
                            rec.unpack(unpack);
                            assert_eq!(plan.test(&h, &rec).is_some(), direct, "{expr} {columns}");
                            assert_eq!(
                                fast.test(&h, &mut rec)?,
                                full.test(&h, &mut rec)?,
                                "{expr} {columns}"
                            );
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn qual_matches_interpreter() -> anyhow::Result<()> {
        let mut h = Header::parse(HEADER)?;
        let mut rec = Record::new();
        for op in ["=", "!=", "<", "<=", ">", ">="] {
            for limit in ["0", "0.1", "20", "16777217", "1e3"] {
                let expr = format!("QUAL{op}{limit}");
                let fast = SiteFilter::init(&h, &expr)?;
                let mut full = Filter::init(&h, &expr)?;
                for qual in [
                    ".", "0", "0.1", "0.0999", "20", "20.01", "16777217", "16777216", "1000", "-1",
                    "nan", "inf",
                ] {
                    let mut line = format!("1\t1\t.\tC\tA\t{qual}\t.\t.\tDP\t1\t2\t3").into_bytes();
                    vcf::parse(&mut h, &mut line, &mut rec)?;
                    assert_eq!(
                        fast.test_qual(rec.qual_raw()),
                        Some(full.test(&h, &mut rec)?),
                        "{expr} {qual}"
                    );
                }
            }
        }
        for expr in [
            "QUAL>20 && DP>3",
            "QUAL=\".\"",
            "20<QUAL",
            "QUAL+1>20",
            "FMT/DP>3",
            "QUAL",
        ] {
            if let Ok(filter) = SiteFilter::init(&h, expr) {
                assert_eq!(filter.test_qual(30.0), None, "{expr}");
            }
        }
        Ok(())
    }

    #[test]
    fn sample_selection_and_composite_tests_use_the_interpreter() -> anyhow::Result<()> {
        let h = Header::parse(HEADER)?;
        for expr in ["DP[0]>10", "DP>3 && QUAL>50", "DP=\".\"", "DP>FMT/X"] {
            assert!(SiteFilter::init(&h, expr)?.scalar.is_none(), "{expr}");
        }
        Ok(())
    }
}
