//! Recognizing lines that would be written as they were read.
//!
//! Most lines of most files are already in the form [`format_record`](super::format_record)
//! writes. Copying such a line saves encoding its columns and formatting them again.

use super::{diploid, parse::parse_qual};
use crate::variant::{Header, HeaderRecordType};

/// The most INFO fields or ALT alleles of a line that is recognized, far from every limit.
const MAX_LIST: usize = 1000;

/// The most FORMAT fields of a line that is recognized.
const MAX_COLUMNS: usize = 64;

/// An INFO or FORMAT field of a line: its name, and whether [`Verbatim::reduced`] has it.
#[derive(Clone, Debug)]
struct Field {
    name: Vec<u8>,
    kind: Kind,
    kept: bool,
}

/// How the values of a field are read and written.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Kind {
    Integer,
    Float,
    Text,
    Genotype,
}

impl Kind {
    /// The kind of an INFO or FORMAT field, or `None` when it is not defined as one.
    fn of(header: &Header, which: HeaderRecordType, name: &[u8]) -> Option<Self> {
        let id = header.id(name)?;
        if !header.id_exists(which, id) {
            return None;
        }
        let ty = (header.id_info(which, id)? >> 4) & 0xf;
        let format = which == HeaderRecordType::Format;
        match ty {
            _ if format && name == b"GT" => (ty == 3).then_some(Self::Genotype),
            // A flag with a value keeps it.
            0 if !format => Some(Self::Text),
            1 => Some(Self::Integer),
            2 => Some(Self::Float),
            3 => Some(Self::Text),
            _ => None,
        }
    }
}

/// The site of a line that [`Verbatim`] recognizes.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Site {
    /// The contig's ID.
    pub rid: i32,
    /// The 0-based position.
    pub pos: i64,
    /// QUAL, as [`Record::qual_raw`](crate::variant::Record::qual_raw) gives it.
    pub qual: f32,
    /// Whether FILTER is not `.`.
    pub has_filter: bool,
}

/// Recognizes VCF lines that [`parse`](super::parse) accepts without a message and
/// [`format_record`](super::format_record) writes back byte for byte.
///
/// It remembers names it has looked up in the header, so each value serves one header, which
/// must not change meanwhile.
#[derive(Clone, Debug)]
pub struct Verbatim {
    /// Whether the header keeps every sample.
    all_samples: bool,
    samples: usize,
    /// The last line's contig, FILTER and FORMAT, the FORMAT fields, and the INFO fields by
    /// position.
    contig: Vec<u8>,
    rid: i32,
    filter: Vec<u8>,
    format: Vec<u8>,
    columns: Vec<Field>,
    info: Vec<Field>,
    /// The INFO and FORMAT fields to keep in `reduced`, unless there is no need for it.
    keep: Option<[Vec<Vec<u8>>; 2]>,
    reduced: Vec<u8>,
}

impl Verbatim {
    /// Prepares for lines of a file with this header.
    #[must_use]
    pub fn new(header: &Header) -> Self {
        Self {
            all_samples: header.keep_samples.is_none(),
            samples: header.sample_count(),
            contig: Vec::new(),
            rid: -1,
            filter: Vec::new(),
            format: Vec::new(),
            columns: Vec::new(),
            info: Vec::new(),
            keep: None,
            reduced: Vec::new(),
        }
    }

    /// Makes [`Self::recognize`] also give [`Self::reduced`], with the INFO and FORMAT fields
    /// of these names.
    pub fn reduce_to<'a>(
        &mut self,
        info: impl IntoIterator<Item = &'a str>,
        format: impl IntoIterator<Item = &'a str>,
    ) {
        self.info.clear();
        self.format.clear();
        self.keep = Some([
            info.into_iter()
                .map(|name| name.as_bytes().to_vec())
                .collect(),
            format
                .into_iter()
                .map(|name| name.as_bytes().to_vec())
                .collect(),
        ]);
    }

    /// Returns the last recognized line with no more INFO and FORMAT fields than asked for:
    /// quicker to parse, for a reader of those and the columns before them. Where the line has
    /// none of the FORMAT fields asked for, it is complete.
    #[must_use]
    pub fn reduced(&self) -> &[u8] {
        &self.reduced
    }

    /// Returns the site of `line` (without its newline) if it would be written as it is. `None`
    /// can also mean that this is not certain. `header` must be the one given to [`Self::new`].
    #[must_use]
    pub fn recognize(&mut self, header: &Header, line: &[u8]) -> Option<Site> {
        if !self.all_samples {
            return None;
        }
        let mut rest = line;

        let contig = column(&mut rest)?;
        if contig != self.contig || contig.is_empty() {
            self.rid = i32::try_from(header.contig_id(contig)?).ok()?;
            self.contig.clear();
            self.contig.extend_from_slice(contig);
        }

        let pos = column(&mut rest)?;
        let digits = matches!(pos, [b'1'..=b'9', tail @ ..]
            if tail.len() < 9 && tail.iter().all(u8::is_ascii_digit));
        if !digits {
            return None;
        }
        let position = pos.iter().fold(0, |n, &c| 10 * n + u32::from(c - b'0'));

        // ID, REF, ALT, QUAL
        if column(&mut rest)?.is_empty() || column(&mut rest)?.is_empty() {
            return None;
        }
        let alt = column(&mut rest)?;
        if alt.len() != 1 {
            let mut alleles = 0;
            for allele in alt.split(|&c| c == b',') {
                alleles += 1;
                if allele.is_empty() || alleles > MAX_LIST {
                    return None;
                }
            }
        } else if alt == b"," {
            return None;
        }
        let qual = column(&mut rest)?;
        if float(qual, 0)? != qual.len() {
            return None;
        }

        let filter = column(&mut rest)?;
        if filter != self.filter || filter.is_empty() {
            if filter != b"." {
                for name in filter.split(|&c| c == b';') {
                    header.id(name).filter(|_| !name.is_empty())?;
                }
            }
            self.filter.clear();
            self.filter.extend_from_slice(filter);
        }

        let fixed = line.len() - rest.len();
        self.reduced.clear();
        if self.keep.is_some() {
            self.reduced.extend_from_slice(&line[..fixed]);
        }
        let info = match column(&mut rest) {
            Some(info) if self.samples > 0 => info,
            None if self.samples == 0 => std::mem::take(&mut rest),
            _ => return None,
        };
        if info != b"." {
            self.check_info(header, info, position)?;
        }
        if self.keep.is_some() && self.reduced.len() == fixed {
            self.reduced.push(b'.');
        }
        let site = Site {
            rid: self.rid,
            pos: i64::from(position) - 1,
            qual: parse_qual(qual),
            has_filter: filter != b".",
        };
        if self.samples == 0 {
            return is_plain(line).then_some(site);
        }

        let format = column(&mut rest)?;
        if !is_plain(&line[..line.len() - rest.len()]) {
            return None;
        }
        if format != self.format || format.is_empty() {
            self.set_format(header, format)?;
        }
        self.check_samples(rest)?;
        if self
            .keep
            .as_ref()
            .is_some_and(|[_, format]| !format.is_empty())
            && !self.columns.iter().any(|field| field.kept)
        {
            self.reduced.clear();
            self.reduced.extend_from_slice(line);
        }
        Some(site)
    }

    fn check_info(&mut self, header: &Header, info: &[u8], position: u32) -> Option<()> {
        let mut p = 0;
        let mut any_kept = false;
        for n in 0..MAX_LIST {
            // The key is mostly that of the last line's field at this place.
            let field_start = p;
            let text = &info[p..];
            let known = self.info.get(n).is_some_and(|field| {
                text.starts_with(&field.name)
                    && matches!(text.get(field.name.len()), None | Some(b'=' | b';'))
            });
            if !known {
                let len = text
                    .iter()
                    .position(|c| matches!(c, b'=' | b';'))
                    .unwrap_or(text.len());
                let field = self.field(header, HeaderRecordType::Info, &text[..len])?;
                self.info.truncate(n);
                self.info.push(field);
            }
            let Field { name, kind, kept } = &self.info[n];
            p += name.len();
            if info.get(p) == Some(&b'=') {
                p += 1;
                let start = p;
                p = match kind {
                    Kind::Integer => list(info, p, integer)?,
                    Kind::Float => list(info, p, float)?,
                    Kind::Text | Kind::Genotype => {
                        let end = memchr::memchr(b';', &info[p..]).map_or(info.len(), |i| p + i);
                        (end > p).then_some(end)?
                    }
                };
                // An END before POS is reported.
                if name == b"END" {
                    let end = std::str::from_utf8(&info[start..p]).ok()?;
                    end.parse::<u32>().ok().filter(|&end| end >= position)?;
                }
            }
            if *kept {
                if any_kept {
                    self.reduced.push(b';');
                }
                any_kept = true;
                self.reduced.extend_from_slice(&info[field_start..p]);
            }
            match info.get(p) {
                None => return Some(()),
                Some(b';') => p += 1,
                Some(_) => return None,
            }
        }
        None
    }

    fn field(&self, header: &Header, which: HeaderRecordType, name: &[u8]) -> Option<Field> {
        let kind = Kind::of(header, which, name)?;
        let kept = self.keep.as_ref().is_some_and(|[info, format]| {
            let names = if which == HeaderRecordType::Info {
                info
            } else {
                format
            };
            names.iter().any(|kept| kept == name)
        });
        Some(Field {
            name: name.to_vec(),
            kind,
            kept,
        })
    }

    fn set_format(&mut self, header: &Header, format: &[u8]) -> Option<()> {
        self.format.clear();
        self.columns.clear();
        let keys: Vec<&[u8]> = format.split(|&c| c == b':').take(MAX_COLUMNS + 1).collect();
        if keys.len() > MAX_COLUMNS {
            return None;
        }
        for (i, key) in keys.iter().enumerate() {
            // Only one of two fields of the same name is written.
            if keys[..i].contains(key) {
                return None;
            }
            let field = self.field(header, HeaderRecordType::Format, key)?;
            self.columns.push(field);
        }
        // Set last: until then, no line's FORMAT is taken for this one.
        self.format.extend_from_slice(format);
        Some(())
    }

    fn check_samples(&mut self, text: &[u8]) -> Option<()> {
        let reduced = &mut self.reduced;
        let mut first = true;
        for field in self.columns.iter().filter(|field| field.kept) {
            reduced.push(if first { b'\t' } else { b':' });
            reduced.extend_from_slice(&field.name);
            first = false;
        }
        if let [field] = &*self.columns
            && field.kind == Kind::Genotype
            && diploid::is_row(text, self.samples)
        {
            if field.kept {
                reduced.push(b'\t');
                reduced.extend_from_slice(text);
            }
            return Some(());
        }
        if !is_plain(text) {
            return None;
        }
        let mut p = 0;
        let mut longest = 0;
        for sample in 0..self.samples {
            if sample > 0 {
                (text.get(p) == Some(&b'\t')).then_some(())?;
                p += 1;
            }
            let start = p;
            let mut first = true;
            for (i, field) in self.columns.iter().enumerate() {
                if i > 0 {
                    (text.get(p) == Some(&b':')).then_some(())?;
                    p += 1;
                }
                let value = p;
                p = match field.kind {
                    Kind::Integer => list(text, p, integer)?,
                    Kind::Float => list(text, p, float)?,
                    Kind::Genotype => genotype(text, p)?,
                    Kind::Text => {
                        let end =
                            memchr::memchr2(b':', b'\t', &text[p..]).map_or(text.len(), |i| p + i);
                        (end > p).then_some(end)?
                    }
                };
                if field.kept {
                    reduced.push(if first { b'\t' } else { b':' });
                    reduced.extend_from_slice(&text[value..p]);
                    first = false;
                }
            }
            longest = longest.max(p - start);
        }
        // Fields that take 2 GiB over all samples are dropped. One takes, for each sample, at
        // most four bytes for each byte of its longest text.
        let most = 8 * self.columns.len() * self.samples;
        let fits = longest.saturating_mul(most) <= i32::MAX as usize;
        (p == text.len() && fits).then_some(())
    }
}

/// Takes the text up to the next tab, and the tab; `None` when there is no tab.
#[inline]
fn column<'a>(rest: &mut &'a [u8]) -> Option<&'a [u8]> {
    let text = *rest;
    // Most columns are short.
    let tab = match text.iter().take(8).position(|&c| c == b'\t') {
        Some(tab) => tab,
        None => 8 + memchr::memchr(b'\t', text.get(8..)?)?,
    };
    *rest = &text[tab + 1..];
    Some(&text[..tab])
}

/// Whether text has no control characters but tabs: some end a string, or stand for a missing
/// one.
fn is_plain(text: &[u8]) -> bool {
    let special = |c: u8| u8::from((c < b' ') & (c != b'\t'));
    text.iter().fold(0, |any, &c| any | special(c)) == 0
}

/// Returns the end of the comma-separated values that start at `p`.
#[inline]
fn list(s: &[u8], mut p: usize, value: impl Fn(&[u8], usize) -> Option<usize>) -> Option<usize> {
    loop {
        p = value(s, p)?;
        if s.get(p) != Some(&b',') {
            return Some(p);
        }
        p += 1;
    }
}

/// Returns the end of the integer at `p`, of at most nine digits, or of a `.`.
#[inline]
fn integer(s: &[u8], mut p: usize) -> Option<usize> {
    match s.get(p)? {
        b'.' | b'0' => return Some(p + 1).filter(|&p| !s.get(p).is_some_and(u8::is_ascii_digit)),
        b'-' => p += 1,
        _ => {}
    }
    let start = p;
    if !matches!(s.get(p)?, b'1'..=b'9') {
        return None;
    }
    while s.get(p).is_some_and(u8::is_ascii_digit) {
        p += 1;
    }
    (p - start <= 9).then_some(p)
}

/// Returns the end of the float at `p`, or of a `.`: one of at most six significant digits,
/// which an `f32` tells apart, without an exponent, a needless zero or a sign on zero.
#[inline]
fn float(s: &[u8], mut p: usize) -> Option<usize> {
    let digit = |p: usize| s.get(p).is_some_and(u8::is_ascii_digit);
    if s.get(p) == Some(&b'.') {
        return (!digit(p + 1)).then_some(p + 1);
    }
    let negative = s.get(p) == Some(&b'-');
    p += usize::from(negative);
    let start = p;
    while digit(p) {
        p += 1;
    }
    let whole = p - start;
    let zero = whole == 1 && s[start] == b'0';
    if whole == 0 || (s[start] == b'0' && !zero) {
        return None;
    }
    let mut significant = if zero { 0 } else { whole };
    if s.get(p) == Some(&b'.') {
        p += 1;
        let start = p;
        while digit(p) {
            p += 1;
        }
        if p == start || s[p - 1] == b'0' {
            return None;
        }
        significant += p - start;
        if zero {
            // From 0.0001 on; smaller ones are written with an exponent.
            let zeros = s[start..p].iter().take_while(|&&c| c == b'0').count();
            if zeros > 3 {
                return None;
            }
            significant -= zeros;
        }
    } else if zero && negative {
        return None;
    }
    (significant <= 6).then_some(p)
}

/// Returns the end of the genotype at `p`: alleles of at most three digits or `.`, without the
/// phasing prefix of VCF 4.4.
#[inline]
fn genotype(s: &[u8], mut p: usize) -> Option<usize> {
    loop {
        let start = p;
        p = integer(s, p)?;
        if p - start > 3 || s[start] == b'-' {
            return None;
        }
        if !matches!(s.get(p), Some(b'/' | b'|')) {
            return Some(p);
        }
        p += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::{
        Record, encoding, log, number,
        vcf::{format_record, parse_shared},
    };

    fn header(version: &str, samples: usize) -> Header {
        let mut text = format!(
            "##fileformat=VCFv{version}\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n\
             ##FILTER=<ID=q10,Description=\"q\">\n##FILTER=<ID=s50,Description=\"s\">\n"
        );
        for (name, ty) in [
            ("END", "Integer"),
            ("SVLEN", "Integer"),
            ("DP", "Integer"),
            ("AF", "Float"),
            ("DB", "Flag"),
            ("CSQ", "String"),
        ] {
            let n = if ty == "Flag" { "0" } else { "." };
            let line = format!("##INFO=<ID={name},Number={n},Type={ty},Description=\"x\">\n");
            text.push_str(&line);
        }
        for (name, ty) in [
            ("GT", "String"),
            ("GQ", "Integer"),
            ("AD", "Integer"),
            ("VAF", "Float"),
            ("PS", "String"),
            ("LEN", "Integer"),
        ] {
            let line = format!("##FORMAT=<ID={name},Number=.,Type={ty},Description=\"x\">\n");
            text.push_str(&line);
        }
        text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if samples > 0 {
            text.push_str("\tFORMAT");
        }
        for i in 0..samples {
            text.push_str(&format!("\tS{i}"));
        }
        text.push('\n');
        Header::parse(text.as_bytes()).expect("the header parses")
    }

    /// Checks everything that [`Verbatim`] promises of a line; returns whether it knows it.
    fn check(verbatim: &mut Verbatim, header: &Header, line: &[u8], rec: &mut Record) -> bool {
        let shown = String::from_utf8_lossy(line);
        let Some(site) = verbatim.recognize(header, line) else {
            return false;
        };
        let (written, messages) = log::capture(|| {
            let mut out = Vec::new();
            parse_shared(header, &mut line.to_vec(), rec).expect("a recognized line parses");
            format_record(header, rec, &mut out).expect("a recognized line is written");
            out
        });
        assert_eq!(String::from_utf8_lossy(&written), format!("{shown}\n"));
        assert!(messages.is_empty(), "messages about {shown}");
        assert!(rec.errors().is_empty(), "{shown}");
        assert_eq!((site.rid, site.pos), (rec.rid(), rec.pos()), "{shown}");
        assert_eq!(site.qual.to_bits(), rec.qual_raw().to_bits(), "{shown}");
        rec.unpack(crate::variant::Unpack::ALL);
        assert_eq!(site.has_filter, !rec.filters().is_empty(), "{shown}");

        // The fields asked for are in the reduced line as in the whole one.
        let mut part = Record::new();
        parse_shared(header, &mut verbatim.reduced().to_vec(), &mut part).expect("it parses");
        part.unpack(crate::variant::Unpack::ALL);
        assert!(part.alleles().eq(rec.alleles()), "{shown}");
        let dp = |rec: &Record| {
            let id = header.id(b"DP").expect("DP") as i32;
            let field = rec.info_fields().iter().find(|f| f.key() == id)?;
            Some(rec.info_data(field).to_vec())
        };
        assert_eq!(dp(&part), dp(rec), "{shown}");
        for name in [&b"GT"[..], b"GQ"] {
            let id = header.id(name).expect("defined");
            let column = |rec: &Record| {
                let (values, n) = rec.format_column(header, id).ok()?;
                Some(format!("{values:?} {n}"))
            };
            assert_eq!(column(&part), column(rec), "{shown}");
        }
        true
    }

    fn verbatim(header: &Header) -> Verbatim {
        let mut verbatim = Verbatim::new(header);
        verbatim.reduce_to(["DP"], ["GT", "GQ"]);
        verbatim
    }

    #[test]
    fn usual_lines_are_recognized() {
        for version in ["4.2", "4.4"] {
            let header = header(version, 2);
            let mut verbatim = verbatim(&header);
            for line in [
                "chr1\t5\t.\tA\tC\t30.25\tPASS\tDP=30;AF=0.5,0.0001;DB\tGT:GQ:AD:VAF\t0/1:30:1,2:0.75\t1|1:.:.,.:.",
                "chr2\t999999999\trs1;rs2\tACGT\t<DEL>,*\t.\tq10;s50\tEND=1000000000;SVLEN=-12",
                "chr2\t10\t.\tA\t<DEL>\t0\t.\tEND=999;SVLEN=-12;CSQ=a|b=c,d\tPS:GT\ta,b:0\t.:./.",
                "chr1\t1\t.\tN\t.\t999999\tq10\t.\tGT\t0|1\t.|.",
                "chr1\t1\t.\tN\t.\t1\tq10\t.\tGT\t0/1/2\t12|100",
            ] {
                let known = check(&mut verbatim, &header, line.as_bytes(), &mut Record::new());
                assert_eq!(
                    known,
                    line.contains("\tGT") || line.contains(":GT"),
                    "{line}"
                );
            }
        }
    }

    #[test]
    fn lines_that_would_change_are_not() {
        let header = header("4.4", 1);
        let mut verbatim = verbatim(&header);
        let good = "chr1\t5\t.\tA\tC\t30\tPASS\tDP=3\tGT:GQ\t0/1:3";
        assert!(verbatim.recognize(&header, good.as_bytes()).is_some());
        for (from, to) in [
            ("chr1", "chr3"),
            ("\t5\t", "\t05\t"),
            ("\t5\t", "\t0\t"),
            ("\t30\t", "\t30.0\t"),
            ("\t30\t", "\t3e1\t"),
            ("\t30\t", "\t30.12345\t"),
            ("\t30\t", "\t0.00001\t"),
            ("\t30\t", "\t-0\t"),
            ("PASS", "PASS;"),
            ("PASS", "other"),
            ("DP=3", "DP=3;"),
            ("DP=3", "DP="),
            ("DP=3", "DP=+3"),
            ("DP=3", "DP=3000000000"),
            ("DP=3", "XX=3"),
            ("DP=3", "END=4"),
            ("DP=3", "CSQ=\u{7}"),
            ("GT:GQ\t", "GT:GT\t"),
            ("GT:GQ\t", "GT:XX\t"),
            ("0/1:3", "0/1"),
            ("0/1:3", "|0/1:3"),
            ("0/1:3", "0/01:3"),
            ("0/1:3", "0/1:3:4"),
            ("0/1:3", "0/1:3\t0/1:3"),
            ("0/1:3", "0/1:3\0"),
            ("\t0/1:3", ""),
        ] {
            let line = good.replacen(from, to, 1);
            assert!(
                verbatim.recognize(&header, line.as_bytes()).is_none(),
                "{line}"
            );
        }
    }

    #[test]
    fn changed_lines_are_recognized_only_if_written_as_they_are() {
        const PIECES: [&str; 34] = [
            "\t", ":", ";", ",", "=", ".", "0", "1", "9", "-", "|", "/", "e", "+", "\r", "\0",
            "\u{7}", "0/1", ".|.", "1/2/3", "0.5", "0.00012", "100000", "1234567", "DP=7", "END=3",
            "AF=0.1", "DB", "DB=1", "GQ", "GT", "q10", "nan", "\u{e9}",
        ];
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut below = move |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 20) as usize % n
        };
        let mut known = 0;
        for version in ["4.2", "4.3", "4.4", "4.5"] {
            for samples in [0, 1, 2, 40] {
                let header = header(version, samples);
                let mut verbatim = verbatim(&header);
                let mut rec = Record::new();
                for _ in 0..if cfg!(debug_assertions) { 1500 } else { 60_000 } {
                    let mut line = format!(
                        "chr{}\t{}\t.\tA\tC,<DEL>\t{}\t{}\t{}",
                        1 + below(2),
                        1 + below(2000),
                        ["30", "2.5", ".", "0.001", "-3"][below(5)],
                        ["PASS", ".", "q10;s50"][below(3)],
                        ["DP=30;AF=0.5", ".", "END=5000;SVLEN=-9,.", "DB;CSQ=a,b"][below(4)],
                    );
                    let format = ["GT", "GT:GQ:AD", "GQ:VAF:PS", "PS:LEN:GT"][below(4)];
                    for i in 0..samples {
                        if i == 0 {
                            line.push('\t');
                            line.push_str(format);
                        }
                        for (j, field) in format.split(':').enumerate() {
                            line.push(if j == 0 { '\t' } else { ':' });
                            line.push_str(match field {
                                "GT" => ["0/1", "1|1", "./.", ".", "1", "0|1/2", "10/0"][below(7)],
                                "AD" => ["1,2", ".", "300,.", "-1"][below(4)],
                                "VAF" => ["0.25", ".", "1,0.5", "-2.5"][below(4)],
                                "PS" => ["a", ".", "a,b"][below(3)],
                                _ => ["7", ".", "70000"][below(3)],
                            });
                        }
                    }
                    let mut line = line.into_bytes();
                    for _ in 0..below(3) {
                        let at = below(line.len());
                        let end = at + below(3).min(line.len() - at);
                        let piece = PIECES[below(PIECES.len())].bytes();
                        line.splice(at..end, piece);
                    }
                    line.retain(|&c| c != b'\n');
                    known += usize::from(check(&mut verbatim, &header, &line, &mut rec));
                }
            }
        }
        assert!(known > 8000, "{known} lines were recognized");
    }

    /// Up to six digits survive an `f32`, and are written as they were.
    #[test]
    fn floats_are_written_as_they_are() {
        let step = if cfg!(debug_assertions) { 97 } else { 1 };
        for n in (1..1_000_000u32).step_by(step) {
            let digits = n.to_string();
            for point in 0..=9 {
                let text = if point == 0 {
                    digits.clone()
                } else if point < digits.len() {
                    let (whole, part) = digits.split_at(digits.len() - point);
                    format!("{whole}.{part}")
                } else {
                    format!("0.{digits:0>point$}")
                };
                for text in [format!("-{text}"), text] {
                    if float(text.as_bytes(), 0) != Some(text.len()) {
                        continue;
                    }
                    let (value, end, failed) = number::str2dbl(text.as_bytes(), 0);
                    let mut data = Vec::new();
                    encoding::push_floats(&mut data, &[value as f32]);
                    let mut out = Vec::new();
                    assert!(super::super::format_array(&mut out, 1, 5, &data));
                    assert_eq!(
                        (String::from_utf8_lossy(&out), end, failed),
                        (text.as_str().into(), text.len(), false)
                    );
                    assert_eq!(parse_qual(text.as_bytes()), value as f32, "{text}");
                }
            }
        }
    }
}
