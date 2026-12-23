//! Site-only evaluation for view. Commands requesting per-sample results must
//! use the complete evaluator, even after the first sample has matched.

use pasta::variant::{
    Header, Record,
    encoding::{self, INT32_MISSING, INT32_VECTOR_END},
    record::TypedValues,
};

use super::{
    Filter,
    compare::Cmp,
    token::{self, Op, Setter},
};

pub(crate) struct SiteFilter {
    filter: Filter,
    scalar: Option<ScalarFormat>,
}

impl SiteFilter {
    pub(crate) fn init(header: &Header, expr: &str) -> anyhow::Result<Self> {
        let filter = Filter::init(header, expr)?;
        let scalar = ScalarFormat::bind(&filter);
        Ok(Self { filter, scalar })
    }

    pub(crate) fn is_record_local(&self) -> bool {
        self.filter.is_record_local()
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

impl ScalarFormat {
    fn bind(filter: &Filter) -> Option<Self> {
        let [field, limit, op] = filter.tokens.as_slice() else {
            return None;
        };
        if !filter.is_record_local()
            || field.op != Op::Val
            || field.idx != 0
            || field.nsamples == 0
            || !(0..field.nsamples).all(|i| field.uses(i))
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
        let setter = field.setter?;
        matches!(setter, Setter::FormatInt | Setter::FormatFloat).then_some(Self {
            id: field.hdr_id.try_into().ok()?,
            nsamples: field.nsamples,
            setter,
            op: Cmp::from_op(op.op)?,
            limit: limit.threshold,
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
    fn sample_selection_and_composite_tests_use_the_interpreter() -> anyhow::Result<()> {
        let h = Header::parse(HEADER)?;
        for expr in ["DP[0]>10", "DP>3 && QUAL>50", "DP=\".\"", "DP>FMT/X"] {
            assert!(SiteFilter::init(&h, expr)?.scalar.is_none(), "{expr}");
        }
        Ok(())
    }
}
