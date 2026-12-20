mod length;

use std::{error, fmt};

use bstr::{BStr, BString};

use self::length::{parse_length, parse_length_lenient};
use super::field::{consume_delimiter, consume_separator, parse_tag, parse_value, value};
use crate::sam::header::{
    parser::Context,
    record::value::{
        Map,
        map::{
            self, OtherFields, ReferenceSequence,
            reference_sequence::{Tag, tag},
            tag::Other,
        },
    },
};

/// An error returned when a SAM header reference sequence record value fails to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ParseError {
    InvalidField(super::field::ParseError),
    InvalidTag(super::field::tag::ParseError),
    InvalidValue(value::ParseError),
    MissingName,
    MissingLength,
    InvalidLength(length::ParseError),
    InvalidOther(Other<tag::Standard>, value::ParseError),
    DuplicateTag(Tag),
}

impl error::Error for ParseError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::InvalidField(e) => Some(e),
            Self::InvalidTag(e) => Some(e),
            Self::InvalidLength(e) => Some(e),
            Self::InvalidOther(_, e) => Some(e),
            _ => None,
        }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidField(_) => write!(f, "invalid field"),
            Self::InvalidTag(_) => write!(f, "invalid tag"),
            Self::InvalidValue(_) => write!(f, "invalid value"),
            Self::MissingName => write!(f, "missing name ({})", tag::NAME),
            Self::MissingLength => write!(f, "missing length ({})", tag::LENGTH),
            Self::InvalidLength(_) => write!(f, "invalid length ({})", tag::LENGTH),
            Self::InvalidOther(tag, _) => write!(f, "invalid other ({tag})"),
            Self::DuplicateTag(tag) => write!(f, "duplicate tag: {tag}"),
        }
    }
}

fn field_tag(src: &mut &[u8]) -> Result<Tag, ParseError> {
    consume_delimiter(src).map_err(ParseError::InvalidField)?;
    let tag = parse_tag(src).map_err(ParseError::InvalidTag)?;
    consume_separator(src).map_err(ParseError::InvalidField)?;
    Ok(tag)
}

/// Read the common BAM dictionary prefix once. Return `None` for other
/// field orders, repeated SN/LN fields, or errors so the general parser
/// can apply its length override and duplicate handling. Leave the entry
/// unchanged in those cases.
pub(in crate::sam::header::parser) fn parse_matching_reference(
    src: &[u8],
    ctx: &Context,
    name: &[u8],
    entry: &mut Map<ReferenceSequence>,
) -> Option<()> {
    let mut fields = src.strip_prefix(b"@SQ\tSN:")?;
    if parse_name(&mut fields, ctx).ok()? != name {
        return None;
    }
    fields = fields.strip_prefix(b"\tLN:")?;
    let raw = parse_value(&mut fields, ctx).ok()?;
    if lexical_core::parse::<usize>(raw).ok()? != entry.length().get() {
        return None;
    }
    if fields.is_empty() && entry.other_fields.is_empty() {
        return Some(());
    }
    let mut extra = OtherFields::new();
    while !fields.is_empty() {
        let Tag::Other(t) = field_tag(&mut fields).ok()? else {
            return None;
        };
        let value = parse_other(&mut fields, ctx, t).ok()?;
        try_insert(&mut extra, ctx, t, value).ok()?;
    }
    entry.other_fields = extra;
    Some(())
}

pub(crate) fn parse_reference_sequence(
    src: &mut &[u8],
    ctx: &Context,
) -> Result<(BString, Map<ReferenceSequence>), ParseError> {
    let mut name = None;
    let mut length = None;

    let mut other_fields = OtherFields::new();

    while !src.is_empty() {
        match field_tag(src)? {
            // htslib uses the last `SN`.
            tag::NAME if ctx.is_lenient() => name = Some(parse_name(src, ctx)?),
            tag::LENGTH if ctx.is_lenient() => {
                let n = parse_value(src, ctx)
                    .map_err(ParseError::InvalidValue)
                    .and_then(|buf| parse_length_lenient(buf).map_err(ParseError::InvalidLength))?;

                // htslib allows a repeated `LN` only with the same value.
                if length.replace(n).is_some_and(|m| m != n) {
                    return Err(ParseError::DuplicateTag(tag::LENGTH));
                }
            }
            tag::NAME => {
                parse_name(src, ctx).and_then(|v| try_replace(&mut name, ctx, tag::NAME, v))?
            }
            tag::LENGTH => parse_length(src)
                .map_err(ParseError::InvalidLength)
                .and_then(|v| try_replace(&mut length, ctx, tag::LENGTH, v))?,
            Tag::Other(t) => parse_other(src, ctx, t)
                .and_then(|value| try_insert(&mut other_fields, ctx, t, value))?,
        }
    }

    let name = name.ok_or(ParseError::MissingName)?;
    let length = length.ok_or(ParseError::MissingLength)?;

    Ok((
        name.into(),
        Map {
            inner: ReferenceSequence { length },
            other_fields,
        },
    ))
}

fn parse_name<'a>(src: &mut &'a [u8], ctx: &Context) -> Result<&'a BStr, ParseError> {
    parse_value(src, ctx).map_err(ParseError::InvalidValue)
}

fn parse_other<'a>(
    src: &mut &'a [u8],
    ctx: &Context,
    tag: Other<tag::Standard>,
) -> Result<&'a BStr, ParseError> {
    parse_value(src, ctx).map_err(|e| ParseError::InvalidOther(tag, e))
}

fn try_replace<T>(
    option: &mut Option<T>,
    ctx: &Context,
    tag: Tag,
    value: T,
) -> Result<(), ParseError> {
    if option.replace(value).is_some() && !ctx.allow_duplicate_tags() {
        Err(ParseError::DuplicateTag(tag))
    } else {
        Ok(())
    }
}

fn try_insert<V>(
    other_fields: &mut OtherFields<tag::Standard>,
    ctx: &Context,
    tag: map::tag::Other<tag::Standard>,
    value: V,
) -> Result<(), ParseError>
where
    V: Into<BString>,
{
    if ctx.is_lenient() {
        // htslib looks up the first of duplicate tags.
        other_fields.entry(tag).or_insert_with(|| value.into());
        Ok(())
    } else if other_fields.insert(tag, value.into()).is_some() && !ctx.allow_duplicate_tags() {
        Err(ParseError::DuplicateTag(Tag::Other(tag)))
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::num::NonZero;

    use super::*;

    #[test]
    fn test_parse_header() {
        let mut src = &b"\tSN:sq0\tLN:8"[..];
        let ctx = Context::default();
        let actual = parse_reference_sequence(&mut src, &ctx);

        let expected = (
            BString::from("sq0"),
            Map::<ReferenceSequence>::new(const { NonZero::new(8).unwrap() }),
        );

        assert_eq!(actual, Ok(expected));
    }

    #[test]
    fn test_parse_header_with_missing_name() {
        let mut src = &b"\tLN:8"[..];
        let ctx = Context::default();
        assert_eq!(
            parse_reference_sequence(&mut src, &ctx),
            Err(ParseError::MissingName)
        );
    }

    #[test]
    fn test_parse_header_with_missing_length() {
        let mut src = &b"\tSN:sq0"[..];
        let ctx = Context::default();
        assert_eq!(
            parse_reference_sequence(&mut src, &ctx),
            Err(ParseError::MissingLength)
        );
    }

    #[test]
    fn test_parse_header_with_invalid_length() {
        let ctx = Context::default();

        let mut src = &b"\tSN:sq0\tLN:NA"[..];
        assert!(matches!(
            parse_reference_sequence(&mut src, &ctx),
            Err(ParseError::InvalidLength(_))
        ));

        let mut src = &b"\tSN:sq0\tLN:0"[..];
        assert!(matches!(
            parse_reference_sequence(&mut src, &ctx),
            Err(ParseError::InvalidLength(_))
        ));
    }

    #[test]
    fn test_parse_reference_sequence_with_lenient_context() {
        let ctx = Context::lenient();

        // htslib uses the last `SN`, the first of other duplicate tags, and accepts empty values.
        let mut src = &b"\tSN:sq0\tLN:8\tSN:sq1\tAS:a\tAS:b\tLN:8\tSP:"[..];
        let (name, map) = parse_reference_sequence(&mut src, &ctx).unwrap();
        assert_eq!(name, "sq1");
        assert_eq!(usize::from(map.length()), 8);
        assert_eq!(
            map.other_fields().get(&tag::ASSEMBLY_ID),
            Some(&BString::from("a"))
        );
        assert_eq!(
            map.other_fields().get(&tag::SPECIES),
            Some(&BString::default())
        );

        let mut src = &b"\tSN:sq0\tLN:8\tLN:13"[..];
        assert_eq!(
            parse_reference_sequence(&mut src, &ctx),
            Err(ParseError::DuplicateTag(tag::LENGTH))
        );

        // htslib rejects a missing or non-positive `LN`.
        for src in [
            &b"\tSN:sq0"[..],
            b"\tSN:sq0\tLN:0",
            b"\tSN:sq0\tLN:",
            b"\tSN:sq0\tLN:NA",
        ] {
            let mut src = src;
            assert!(parse_reference_sequence(&mut src, &ctx).is_err());
        }
    }
}
