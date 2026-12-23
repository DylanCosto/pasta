//! Base alignment quality (BAQ) and mapping quality capping, ported from htslib 1.24
//! (`probaln.c` and `realn.c`) with the same floating-point operations in the same order, so
//! that adjusted qualities match bit for bit.

use std::sync::LazyLock;

use crate::pileup::Read;

const EI: f64 = 0.25;
const EM: f64 = 0.333_333_333_33;

/// `seq_nt16_table`: IUPAC characters to 4-bit codes.
pub const SEQ_NT16_TABLE: [u8; 256] = {
    let mut table = [15; 256];
    let codes = *b"=ACMGRSVTWYHKDBN";
    let mut i = 0;

    while i < 16 {
        table[codes[i] as usize] = i as u8;
        table[codes[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }

    table[b'U' as usize] = 8;
    table[b'u' as usize] = 8;

    // htslib also reads 0-3 as A, C, G, and T.
    table[b'0' as usize] = 1;
    table[b'1' as usize] = 2;
    table[b'2' as usize] = 4;
    table[b'3' as usize] = 8;

    table
};

/// `seq_nt16_int`: 4-bit codes to 0-3 for A, C, G, T and 4 otherwise.
const SEQ_NT16_INT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

/// `probaln_par_t`: gap open and extension probabilities (single precision) and band width.
#[derive(Clone, Copy, Debug)]
struct Params {
    d: f32,
    e: f32,
    bw: i32,
}

/// `g_qual2prob`
static QUAL_TO_PROB: LazyLock<[f32; 256]> =
    LazyLock::new(|| std::array::from_fn(|i| 10f64.powf(-(i as f64) / 10.0) as f32));

/// `set_u`
fn band_index(bw: i32, i: i32, k: i32) -> usize {
    let x = (i - bw).max(0);
    ((k - x + 1) * 3) as usize
}

/// Allocates `len` zeros, or returns `None` if the allocation fails.
fn zeroed(len: usize) -> Option<Vec<f64>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).ok()?;
    v.resize(len, 0.0);
    Some(v)
}

/// The sizes and probabilities of one alignment.
struct Model<'a> {
    reference: &'a [u8],
    query: &'a [u8],
    qual: &'a [f32],
    bw: i32,
    /// The transition probabilities.
    m: [f64; 9],
}

impl Model<'_> {
    /// The emission probabilities of query base `i` (1-based) by reference base (0-4).
    fn emissions(&self, i: i32) -> [f64; 8] {
        let quality = f64::from(self.qual[(i - 1) as usize]);
        let base = self.query[(i - 1) as usize];
        let mut table = [1.0; 8];

        if base <= 3 {
            table[..4].fill(quality * EM);
            table[usize::from(base)] = 1.0 - quality;
        }

        table
    }

    /// The first and last reference bases (1-based) in the band of row `i`.
    fn band(&self, i: i32) -> (i32, i32) {
        let l_ref = self.reference.len() as i32;
        (1.max(i - self.bw), l_ref.min(i + self.bw))
    }

    /// Fills the forward row of query base `i` (from 2), all zeros, from the one before it and
    /// that row's scaling factor. Returns the sum of its values: its own scaling factor.
    fn forward_row(&self, i: i32, prev: &[f64], cur: &mut [f64], scale: f64) -> f64 {
        let (bw, m) = (self.bw, &self.m);
        let emissions = self.emissions(i);
        let (beg, end) = self.band(i);
        let mm = 1.0 / scale;

        let xm = [
            mm * m[0],
            mm * m[3],
            mm * m[6],
            EI * mm * m[1],
            EI * mm * m[4],
        ];

        let xi = band_index(bw, i, beg);
        let yi = band_index(bw, i - 1, beg - 1);

        let mut l_x0 = m[2] * cur[xi];
        let mut l_x2 = m[8] * cur[xi + 2];
        let mut sum = 0.0;

        if beg <= end {
            // Slices of the band, so that the loop runs without bounds checks: cell k of this row
            // is `cur[j]`, and cells k - 1 and k of the previous row are `prev[j]` and `prev[j + 1]`.
            let n = (end - beg + 1) as usize;
            let refs = &self.reference[(beg - 1) as usize..end as usize];
            let prev = &prev[yi..yi + 3 * (n + 1)].as_chunks::<3>().0[..=n];
            let cur = &mut cur[xi..xi + 3 * n].as_chunks_mut::<3>().0[..n];

            for j in 0..n {
                let (y, y1, x) = (&prev[j], &prev[j + 1], &mut cur[j]);
                let z0 = xm[0] * y[0];
                let z1 = xm[1] * y[1];
                let z2 = xm[2] * y[2];
                let z3 = xm[3] * y1[0];
                let z4 = xm[4] * y1[1];
                x[0] = emissions[usize::from(refs[j] & 7)] * (z0 + z1 + z2);
                x[1] = z3 + z4;
                x[2] = l_x0 + l_x2;
                sum += x[0] + x[1] + x[2];
                l_x0 = m[2] * x[0];
                l_x2 = m[8] * x[2];
            }
        }

        sum
    }

    /// Fills the backward rows of `N` query bases, `i` and the ones before it, all zeros, from the
    /// row after them, which comes first in `rows`. `scales` has the scaling factors of all rows.
    ///
    /// Each cell of a row waits for the one to its right, so going through several rows at once
    /// keeps the processor busy. Row 1, which has no deletions, must be computed on its own.
    fn backward_rows<const N: usize>(
        &self,
        i: i32,
        rows: &mut [Vec<f64>; BACKWARD_ROWS + 1],
        scales: &[f64],
    ) {
        let (bw, m) = (self.bw, self.m);
        let l_ref = self.reference.len() as i32;
        let e1 = EI * m[1];
        let e4 = EI * m[4];
        let query: [i32; N] = std::array::from_fn(|r| i - r as i32);

        let emissions = query.map(|i| self.emissions(i + 1));
        let n = query.map(|i| 1.0 / scales[i as usize]);
        // The last value of each row before scaling, for its next cell.
        let mut last = [0.0; N];

        // The match and the insertion at reference base `k` in row `r`, from the insertion at `k`
        // and the match at `k + 1` in the row after it. Nothing reads the deletions.
        let has_deletions = N > 1 || i > 1;
        let cell =
            move |r: usize, base: Option<u8>, insertion: f64, matched: f64, last: &mut f64| {
                // At the end of the reference, the emission is 0.
                let e = base.map_or(0.0, |base| emissions[r][usize::from(base & 7)] * matched);
                let x1 = e * m[3] + e4 * insertion;
                let x0 = e * m[0] + e1 * insertion + m[2] * *last;
                *last = if has_deletions {
                    e * m[6] + m[8] * *last
                } else {
                    0.0
                };
                [x0 * n[r], x1 * n[r]]
            };

        // The cells at the ends of the band that not all rows have
        let ends = |r: usize, from: i32, to: i32, rows: &mut [Vec<f64>], last: &mut f64| {
            let (done, rest) = rows.split_at_mut(r + 1);
            let (next, cur) = (&done[r], &mut rest[0]);

            for k in (to..=from).rev() {
                let at = band_index(bw, query[r] + 1, k);
                let base = self.reference.get(k as usize).copied();
                let matched = if base.is_some() { next[at + 3] } else { 0.0 };
                let x = cell(r, base, next[at + 1], matched, last);
                let at = band_index(bw, query[r], k);
                cur[at..at + 2].copy_from_slice(&x);
            }
        };

        // The cells that all rows have, with the next reference base
        let from = self.band(query[N - 1]).1.min(l_ref - 1);
        let to = self.band(i).0;

        for r in 0..N {
            let (beg, end) = self.band(query[r]);
            ends(r, end, (from + 1).max(beg), &mut rows[..], &mut last[r]);
        }

        if to <= from {
            let cells = (from - to + 1) as usize;
            let refs = &self.reference[to as usize..=from as usize];
            let at = |i: i32| band_index(bw, i, to);
            // The matches at `k + 1` in each row but the last
            let mut matches: [f64; N] = std::array::from_fn(|r| match r {
                0 => 0.0,
                _ => rows[r][at(query[r - 1]) + 3 * cells],
            });
            let (next, cur) = rows.split_first_mut().expect("there are several rows");
            let start = at(i + 1) + 1;
            let next = &next[start..start + 3 * cells].as_chunks::<3>().0[..cells];
            let mut cur = cur.iter_mut();
            let cur: [&mut [[f64; 3]]; N] = std::array::from_fn(|r| {
                let row = cur.next().expect("there are `N` rows");
                let start = at(query[r]);
                &mut row[start..start + 3 * cells].as_chunks_mut::<3>().0[..cells]
            });

            for j in (0..cells).rev() {
                let base = refs[j];
                let [mut insertion, _, mut matched] = next[j];

                for r in 0..N {
                    let x = cell(r, Some(base), insertion, matched, &mut last[r]);
                    cur[r][j][..2].copy_from_slice(&x);
                    insertion = x[1];

                    if r + 1 < N {
                        matched = std::mem::replace(&mut matches[r + 1], x[0]);
                    }
                }
            }
        }

        for r in 0..N {
            let (beg, end) = self.band(query[r]);
            ends(
                r,
                end.min(from).min(to - 1),
                beg,
                &mut rows[..],
                &mut last[r],
            );
        }
    }

    /// The most likely state of query base `i`, and its phred-scaled probability of being wrong,
    /// from its forward and backward rows.
    fn most_likely_state(&self, i: i32, f: &[f64], b: &[f64], scale: f64) -> (i32, u8) {
        let (beg, end) = self.band(i);
        let mm = 1.0 / scale;
        let (mut sum, mut max) = (0.0, 0.0);
        let mut max_k = -1;

        if beg <= end {
            // Slices of the band, so that the loop runs without bounds checks.
            let cells = (end - beg + 1) as usize;
            let u = band_index(self.bw, i, beg);
            let f = &f[u..u + 3 * cells].as_chunks::<3>().0[..cells];
            let b = &b[u..u + 3 * cells].as_chunks::<3>().0[..cells];

            for j in 0..cells {
                let z1 = mm * f[j][0] * b[j][0];
                let z2 = mm * f[j][1] * b[j][1];
                let which = i32::from(z2 > z1);
                let zm = if z2 > z1 { z2 } else { z1 };

                if zm > max {
                    max = zm;
                    max_k = ((beg - 1 + j as i32) << 2) | which;
                }

                sum += z1 + z2;
            }
        }

        max /= sum;

        // A certain base (max 1) has an infinite phred value. htslib's `(int)` makes it INT_MIN
        // on x86-64, so its BAQ is 0 and the base loses its quality; the saturating cast gives
        // it 99, as htslib does on arm64, and the base keeps its quality.
        #[expect(clippy::cast_possible_truncation, reason = "saturates, as intended")]
        let k = (-4.343 * (1.0 - max).ln() + 0.499) as i32;
        (max_k, if k > 100 { 99 } else { k as u8 })
    }
}

/// The backward rows computed together.
const BACKWARD_ROWS: usize = 4;

/// The most values (8 bytes each) of a forward matrix kept whole.
const WHOLE_MATRIX: usize = 1 << 20;

/// The forward rows of query bases (from 1), which the backward pass needs in reverse. A long read
/// with a wide band has too many to keep, so above a limit only the first row of each block of rows
/// is kept, and the others are computed again when the backward pass reaches their block.
struct ForwardRows {
    /// The values in a row: three for each reference base in the band, and padding.
    i_dim: usize,
    /// The rows in a block: about as many as there are blocks, or all of them.
    block_len: usize,
    /// The rows of the block that starts with query base `start`.
    block: Vec<f64>,
    start: usize,
    /// The first row of each block, if there are several.
    first_rows: Vec<f64>,
}

impl ForwardRows {
    /// Zeros for `rows` rows, or `None` if they cannot be allocated.
    fn new(rows: usize, i_dim: usize, whole_matrix: usize) -> Option<Self> {
        let (block_len, blocks) = if rows * i_dim <= whole_matrix {
            (rows, 0)
        } else {
            let len = rows.isqrt() + 1;
            (len, rows.div_ceil(len))
        };

        Some(Self {
            i_dim,
            block_len,
            block: zeroed(block_len * i_dim)?,
            start: 1,
            first_rows: zeroed(blocks * i_dim)?,
        })
    }

    /// The row of query base `i`, which is in the current block.
    fn row(&self, i: usize) -> &[f64] {
        &self.block[(i - self.start) * self.i_dim..][..self.i_dim]
    }

    /// Sets the first row with `fill`.
    fn set_first<T>(&mut self, fill: impl FnOnce(&mut [f64]) -> T) -> T {
        let result = fill(&mut self.block[..self.i_dim]);

        if let Some(first) = self.first_rows.get_mut(..self.i_dim) {
            first.copy_from_slice(&self.block[..self.i_dim]);
        }

        result
    }

    /// Computes the row of query base `i` after that of `i - 1`, which has the scaling factor
    /// `scale`, and returns its own.
    fn push(&mut self, model: &Model<'_>, i: usize, scale: f64) -> f64 {
        let n = self.i_dim;

        if i - self.start < self.block_len {
            let (prev, cur) = self.block.split_at_mut((i - self.start) * n);
            return model.forward_row(i as i32, &prev[prev.len() - n..], &mut cur[..n], scale);
        }

        let first = &mut self.first_rows[(i - 1) / self.block_len * n..][..n];
        let prev = &self.block[self.block.len() - n..];
        let sum = model.forward_row(i as i32, prev, first, scale);
        self.block.fill(0.0);
        self.block[..n].copy_from_slice(first);
        self.start = i;
        sum
    }

    /// Goes back to the block before the current one, given the scaling factors of all rows.
    fn previous_block(&mut self, model: &Model<'_>, scales: &[f64]) {
        let n = self.i_dim;
        self.start -= self.block_len;
        self.block.fill(0.0);
        let first = &self.first_rows[(self.start - 1) / self.block_len * n..][..n];
        self.block[..n].copy_from_slice(first);

        for i in self.start + 1..self.start + self.block_len {
            self.push(model, i, scales[i - 1]);
        }
    }
}

/// `probaln_glocal`, with the backward pass and MAP: fills `state` and `q` (each `query.len()`
/// long). Returns `false` on invalid input.
fn probaln_glocal(
    reference: &[u8],
    query: &[u8],
    iqual: &[u8],
    c: &Params,
    state: &mut [i32],
    q: &mut [u8],
) -> bool {
    glocal(reference, query, iqual, c, state, q, WHOLE_MATRIX)
}

/// [`probaln_glocal`], keeping a forward matrix of up to `whole_matrix` values whole.
fn glocal(
    reference: &[u8],
    query: &[u8],
    iqual: &[u8],
    c: &Params,
    state: &mut [i32],
    q: &mut [u8],
    whole_matrix: usize,
) -> bool {
    let l_ref = reference.len() as i32;
    let l_query = query.len() as i32;

    if l_query >= i32::MAX - 2 {
        return false;
    }

    if l_ref == 0 || l_query == 0 {
        return true;
    }

    let mut bw = l_ref.max(l_query);

    if bw > c.bw {
        bw = c.bw;
    }

    if bw < (l_ref - l_query).abs() {
        bw = (l_ref - l_query).abs();
    }

    let bw2 = bw * 2 + 1;
    let i_dim = if bw2 < l_ref {
        bw2 as usize * 3 + 6
    } else {
        l_ref as usize * 3 + 6
    };

    let rows = query.len();

    // htslib gives up (and leaves the read unchanged) when the size of its matrices overflows.
    if (rows + 1)
        .checked_mul(i_dim)
        .is_none_or(|len| len > isize::MAX as usize / size_of::<f64>())
    {
        return false;
    }

    let Some(mut f) = ForwardRows::new(rows, i_dim, whole_matrix) else {
        return false;
    };
    let mut s = vec![0f64; rows + 2];

    let table = &*QUAL_TO_PROB;
    let qual: Vec<f32> = iqual.iter().map(|&q| table[usize::from(q)]).collect();

    let s_m = 1.0 / (2.0 * f64::from(l_query) + 2.0);
    let s_i = s_m;

    let d = c.d;
    let e = c.e;
    let mut m = [0f64; 9];
    m[0] = f64::from(1.0f32 - d - d) * (1.0 - s_m);
    m[1] = f64::from(d) * (1.0 - s_m);
    m[2] = m[1];
    m[3] = f64::from(1.0f32 - e) * (1.0 - s_i);
    m[4] = f64::from(e) * (1.0 - s_i);
    m[5] = 0.0;
    m[6] = f64::from(1.0f32 - e);
    m[7] = 0.0;
    m[8] = f64::from(e);
    let b_m = f64::from((1.0f32 - d) / l_ref as f32);
    let b_i = f64::from(d / l_ref as f32);

    let model = Model {
        reference,
        query,
        qual: &qual,
        bw,
        m,
    };

    s[0] = 1.0;

    // f[1]
    s[1] = f.set_first(|row| {
        let emissions = model.emissions(1);
        let end = if l_ref < bw + 1 { l_ref } else { bw + 1 };
        let mut sum = 0.0;

        for k in 1..=end {
            let e = emissions[usize::from(reference[(k - 1) as usize] & 7)];
            let u = band_index(bw, 1, k);
            row[u] = e * b_m;
            row[u + 1] = EI * b_i;
            sum += row[u] + row[u + 1];
        }

        sum
    });

    // f[2..l_query]
    for i in 2..=rows {
        s[i] = f.push(&model, i, s[i - 1]);
    }

    // f[l_query + 1]
    {
        let mm = 1.0 / s[rows];
        let mut sum = 0.0;
        let row = f.row(rows);

        for k in 1..=l_ref {
            let u = band_index(bw, l_query, k);

            if u < 3 || u >= i_dim {
                continue;
            }

            sum += mm * row[u] * s_m + mm * row[u + 1] * s_i;
        }

        s[rows + 1] = sum;
    }

    // The likelihood: htslib returns it, and a NaN or infinite one (all scaling factors zero,
    // as when every quality is 0) converts to INT_MIN, which its caller takes as a failure.
    {
        let (mut p, mut pr1) = (1f64, 0f64);
        for &si in &s {
            p *= si;
            if p < 1e-100 {
                pr1 += -4.343 * p.ln();
                p = 1.0;
            }
        }
        pr1 += -4.343 * (p * f64::from(l_ref) * f64::from(l_query)).ln();
        if c_int(pr1 + 0.499) == i32::MIN {
            return false;
        }
    }

    // The backward row b[i + 1], and those before it that are computed together.
    let mut b: [Vec<f64>; BACKWARD_ROWS + 1] = std::array::from_fn(|_| vec![0f64; i_dim]);

    // b[l_query]
    for k in 1..=l_ref {
        let u = band_index(bw, l_query, k);

        if u < 3 || u >= i_dim {
            continue;
        }

        b[0][u] = s_m / s[rows] / s[rows + 1];
        b[0][u + 1] = s_i / s[rows] / s[rows + 1];
    }

    let mut map = |i: usize, b: &[f64]| {
        if i < f.start {
            f.previous_block(&model, &s);
        }

        (state[i - 1], q[i - 1]) = model.most_likely_state(i as i32, f.row(i), b, s[i]);
    };

    map(rows, &b[0]);

    // b[l_query - 1..1], and the MAP of each row
    let mut i = rows - 1;

    while i > 0 {
        let n = if i > BACKWARD_ROWS { BACKWARD_ROWS } else { 1 };

        for row in &mut b[1..=n] {
            row.fill(0.0);
        }

        if n == 1 {
            model.backward_rows::<1>(i as i32, &mut b, &s);
        } else {
            model.backward_rows::<BACKWARD_ROWS>(i as i32, &mut b, &s);
        }

        for row in &b[1..=n] {
            map(i, row);
            i -= 1;
        }

        b.swap(0, n);
    }

    true
}

/// Why BAQ was not computed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum BaqSkipped {
    /// Unmapped, empty, or with no matches or with reference skips (htslib returns -1).
    NotApplicable,
    /// Already adjusted (-3), or tags were converted (0).
    Tagged,
    /// A ZQ tag is malformed (-4).
    Invalid,
}

impl std::error::Error for BaqSkipped {}

impl std::fmt::Display for BaqSkipped {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NotApplicable => "BAQ does not apply to this read",
            Self::Tagged => "the read already has BAQ tags",
            Self::Invalid => "invalid BAQ input",
        })
    }
}

/// `sam_prob_realn`'s `BAQ_APPLY`, `BAQ_EXTEND`, and `BAQ_REDO` flags.
#[derive(Clone, Copy, Debug, Default)]
pub struct BaqMode {
    /// Cap the qualities by their BAQ and record the change in a ZQ tag, instead of only storing
    /// the BAQ in a BQ tag.
    pub apply: bool,
    /// Use extended BAQ.
    pub extend: bool,
    /// Ignore existing BQ tags.
    pub redo: bool,
}

/// `sam_prob_realn`: computes the BAQ of a read's bases against `reference`, recording it in a
/// BQ tag, or with [`BaqMode::apply`] capping the qualities by it and recording the change in a
/// ZQ tag.
///
/// # Errors
///
/// Returns why the read was left unchanged: it is not aligned or has no bases or matches
/// ([`BaqSkipped::NotApplicable`]), it already carries the requested tag
/// ([`BaqSkipped::Tagged`]), or its ZQ tag is malformed ([`BaqSkipped::Invalid`]).
pub fn prob_realn(read: &mut Read, reference: &[u8], mode: BaqMode) -> Result<(), BaqSkipped> {
    let BaqMode {
        apply,
        extend,
        redo,
    } = mode;
    let l_qseq = read.sequence_len();

    let mut params = Params {
        d: 0.001,
        e: 0.1,
        bw: 10,
    };

    if l_qseq > 1000 {
        params.d = 1e-7;
        params.e = 1e-1;
    }

    if read.flags() & 0x4 != 0 || l_qseq == 0 || read.quality_scores()[0] == 0xff {
        return Err(BaqSkipped::NotApplicable);
    }

    // `realn_check_tag`: a Z field as long as the sequence.
    let is_valid = |read: &Read, tag: [u8; 2]| {
        read.tag_range(tag)
            .is_some_and(|r| read.raw[r.start + 2] == b'Z' && r.end - r.start - 4 == l_qseq)
    };

    let mut bq = read.tag_range(*b"BQ").is_some();
    let fix_bq = bq && !redo && !is_valid(read, *b"BQ");
    let mut zq = read.tag_range(*b"ZQ").is_some();

    if zq && !is_valid(read, *b"ZQ") {
        return Err(BaqSkipped::Invalid);
    }

    if bq && redo {
        read.remove_tag(*b"BQ");
        bq = false;
    }

    if bq && zq {
        read.remove_tag(*b"ZQ");
        zq = false;
    }

    if !zq && fix_bq {
        read.remove_tag(*b"BQ");
        bq = false;
    }

    if bq || zq {
        // A tag of the kind requested means there is nothing to do; one of the other kind is
        // converted.
        if (apply && zq) || (!apply && bq) {
            return Err(BaqSkipped::Tagged);
        }

        if zq {
            // ZQ to BQ
            let start = read.tag_range(*b"ZQ").expect("ZQ is present").start;
            let values: Vec<u8> = read.raw[start + 3..start + 3 + l_qseq].to_vec();

            for (q, &z) in read.quality_scores_mut().iter_mut().zip(&values) {
                *q = (i32::from(*q) + i32::from(z) - 64) as u8;
            }

            read.raw[start] = b'B';
            return Err(BaqSkipped::Tagged);
        }

        let start = read.tag_range(*b"BQ").expect("BQ is present").start;
        let values: Vec<u8> = read.raw[start + 3..start + 3 + l_qseq].to_vec();

        for (q, &b) in read.quality_scores_mut().iter_mut().zip(&values) {
            *q = if u32::from(*q) + 64 < u32::from(b) {
                0
            } else {
                (i32::from(*q) - (i32::from(b) - 64)) as u8
            };
        }

        read.raw[start] = b'Z';
        return Err(BaqSkipped::Tagged);
    }

    // The start and end of the alignment
    let (mut x, mut y) = (read.position(), 0i64);
    let (mut yb, mut ye, mut xb, mut xe) = (-1i64, -1i64, -1i64, -1i64);

    for &op in read.cigar() {
        let (kind, l) = (op & 0xf, i64::from(op >> 4));

        match kind {
            0 | 7 | 8 => {
                if yb < 0 {
                    yb = y;
                }

                if xb < 0 {
                    xb = x;
                }

                ye = y + l;
                xe = x + l;
                x += l;
                y += l;
            }
            4 | 1 => y += l,
            2 => x += l,
            3 => return Err(BaqSkipped::NotApplicable),
            _ => {}
        }
    }

    if xb == -1 {
        return Err(BaqSkipped::NotApplicable);
    }

    let l_qseq_i = l_qseq as i64;

    #[expect(
        clippy::cast_possible_truncation,
        reason = "htslib passes the difference to abs(int)"
    )]
    let diff = (((xe - xb) - (ye - yb)) as i32).abs();
    let mut bw = 7;

    if diff > bw {
        bw = diff + 3;
    }

    params.bw = bw;

    let bw = i64::from(bw);
    xb -= yb + bw / 2;

    if xb < 0 {
        xb = 0;
    }

    xe += l_qseq_i - ye + bw / 2;

    if xe - xb - l_qseq_i > bw {
        xb += (xe - xb - l_qseq_i - bw) / 2;
        xe -= (xe - xb - l_qseq_i - bw) / 2;
    }

    let tseq: Vec<u8> = (0..l_qseq)
        .map(|i| SEQ_NT16_INT[usize::from(read.base(i))])
        .collect();

    let mut tref = Vec::with_capacity(usize::try_from(xe - xb).unwrap_or(0));
    let ref_len = reference.len() as i64;

    for i in xb..xe {
        if i >= ref_len || reference[i as usize] == 0 {
            xe = i;
            break;
        }

        tref.push(SEQ_NT16_INT[usize::from(SEQ_NT16_TABLE[usize::from(reference[i as usize])])]);
    }

    let qual: Vec<u8> = read.quality_scores().to_vec();
    let mut state = vec![0i32; l_qseq];
    let mut q = vec![0u8; l_qseq];

    if xe < xb {
        return Err(BaqSkipped::Invalid);
    }

    let tref = &tref[..(xe - xb) as usize];

    if !probaln_glocal(tref, &tseq, &qual, &params, &mut state, &mut q) {
        return Err(BaqSkipped::Invalid);
    }

    // htslib starts from the qualities, so bases outside matches get no adjustment.
    let mut bq = qual.clone();

    if extend {
        extended_baq(read.cigar(), read.position(), xb, &state, &q, &mut bq);

        for (b, &q) in bq.iter_mut().zip(&qual) {
            // u8 arithmetic as in htslib: qualities above 191 wrap.
            *b = q.saturating_sub(*b).wrapping_add(64);
        }
    } else {
        capped_baq(read.cigar(), read.position(), xb, &state, &q, &mut bq);

        for (b, &q) in bq.iter_mut().zip(&qual) {
            *b = q.wrapping_sub(*b).wrapping_add(64);
        }
    }

    if apply {
        for (q, &b) in read.quality_scores_mut().iter_mut().zip(&bq) {
            *q = q.wrapping_sub(b.wrapping_sub(64));
        }

        read.append_string_tag(*b"ZQ", &bq);
    } else {
        read.append_string_tag(*b"BQ", &bq);
    }

    Ok(())
}

/// Whether the realignment put query base `i` on the reference base the CIGAR puts it on.
fn on_cigar(state: &[i32], i: usize, expected: i64) -> bool {
    (state[i] & 3) == 0 && i64::from(state[i] >> 2) == expected
}

/// BAQ capped by the base quality: `bq` holds the qualities and becomes min(quality, BAQ) in
/// matches, or 0 where the realignment disagrees with the CIGAR.
fn capped_baq(cigar: &[u32], pos: i64, xb: i64, state: &[i32], q: &[u8], bq: &mut [u8]) {
    let l_qseq = bq.len() as i64;
    let (mut x, mut y) = (pos, 0i64);

    for &op in cigar {
        let kind = op & 0xf;
        let mut l = i64::from(op >> 4);

        if l == 0 {
            continue;
        }

        match kind {
            0 | 7 | 8 => {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }

                for i in y..y + l {
                    let i_us = i as usize;

                    bq[i_us] = if on_cigar(state, i_us, x - xb + (i - y)) {
                        bq[i_us].min(q[i_us])
                    } else {
                        0
                    };
                }

                x += l;
                y += l;
            }
            4 | 1 => {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }

                y += l;
            }
            2 => x += l,
            _ => {}
        }
    }
}

/// Extended BAQ, which can exceed the base quality: in each run of matches, the BAQ of a base is
/// the smaller of the running maxima from either side.
fn extended_baq(cigar: &[u32], pos: i64, xb: i64, state: &[i32], q: &[u8], bq: &mut [u8]) {
    let l_qseq = bq.len() as i64;
    let mut left = vec![0u8; bq.len()];
    let mut rght = vec![0u8; bq.len()];
    let (mut x, mut y) = (pos, 0i64);
    let mut len = 0i64;

    for k in 0..cigar.len() {
        let op = cigar[k] & 0xf;
        let mut l = i64::from(cigar[k] >> 4);

        // Adjacent match ops count as one, so that 50M50M is the same as 100M.
        if matches!(op, 0 | 7 | 8) {
            if k + 1 < cigar.len() && matches!(cigar[k + 1] & 0xf, 0 | 7 | 8) {
                len += l;
                continue;
            }

            l += len;
            len = 0;
        }

        if l == 0 {
            continue;
        }

        match op {
            0 | 7 | 8 => {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }

                // Only a CIGAR longer than the sequence leaves nothing here.
                if l <= 0 {
                    x += l;
                    y += l;
                    continue;
                }

                let (ys, ls) = (y as usize, l as usize);

                for i in ys..ys + ls {
                    bq[i] = if on_cigar(state, i, x - xb + (i as i64 - y)) {
                        q[i]
                    } else {
                        0
                    };
                }

                left[ys] = bq[ys];

                for i in ys + 1..ys + ls {
                    left[i] = bq[i].max(left[i - 1]);
                }

                rght[ys + ls - 1] = bq[ys + ls - 1];

                for i in (ys..ys + ls - 1).rev() {
                    rght[i] = bq[i].max(rght[i + 1]);
                }

                for i in ys..ys + ls {
                    bq[i] = left[i].min(rght[i]);
                }

                x += l;
                y += l;
            }
            4 | 1 => {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }

                y += l;
            }
            2 => x += l,
            _ => {}
        }
    }
}

/// `sam_cap_mapq`: the capped mapping quality, or `None` to skip the read.
#[must_use]
pub fn cap_mapq(read: &Read, reference: &[u8], thres: i32) -> Option<i32> {
    let thres = if thres < 0 { 40 } else { thres };
    let ref_len = reference.len() as i64;

    let (mut mm, mut q, mut len, mut clip_q) = (0i32, 0i32, 0i32, 0i32);
    let (mut x, mut y) = (read.position(), 0usize);

    'cigar: for &op in read.cigar() {
        let (kind, l) = (op & 0xf, (op >> 4) as usize);

        match kind {
            0 | 7 | 8 => {
                for j in 0..l {
                    let pos = x + j as i64;

                    if pos >= ref_len || reference[pos as usize] == 0 {
                        break 'cigar;
                    }

                    // Past the stored sequence, the base is unknown (N) and its quality
                    // missing.
                    let z = y + j;
                    let c1 = read.base(z);
                    let c2 = SEQ_NT16_TABLE[usize::from(reference[pos as usize])];
                    let qual = read.quality_score(z);

                    if c2 != 15 && c1 != 15 && qual >= 13 {
                        len += 1;

                        if c1 != 0 && c1 != c2 && qual >= 13 {
                            mm += 1;
                            q += i32::from(qual.min(33));
                        }
                    }
                }

                x += l as i64;
                y += l;
                len += l as i32;
            }
            2 => {
                for j in 0..l {
                    let pos = x + j as i64;

                    if pos >= ref_len || reference[pos as usize] == 0 {
                        break 'cigar;
                    }
                }

                x += l as i64;
            }
            4 => {
                clip_q += (y..y + l)
                    .map(|z| i32::from(read.quality_score(z)))
                    .sum::<i32>();
                y += l;
            }
            5 => clip_q += 13 * l as i32,
            1 => y += l,
            3 => x += l as i64,
            _ => {}
        }
    }

    let mut t = 1.0f64;

    for i in 0..mm {
        t *= f64::from(len) / f64::from(i + 1);
    }

    let mut t = f64::from(q) - 4.343 * t.ln() + f64::from(clip_q) / 5.0;

    if t > f64::from(thres) {
        return None;
    }

    if t < 0.0 {
        t = 0.0;
    }

    let thres = f64::from(thres);
    let t = ((thres - t) / thres).sqrt() * thres;

    Some(c_int(t + 0.499))
}

/// A C `(int)` conversion as x86-64 performs it: values that are NaN or out of range become
/// `INT_MIN` (where a Rust cast would saturate).
fn c_int(value: f64) -> i32 {
    if value.is_nan() || !(-2_147_483_648.0..2_147_483_648.0).contains(&value) {
        i32::MIN
    } else {
        #[expect(clippy::cast_possible_truncation, reason = "the value is in range")]
        let n = value as i32;
        n
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_probaln_glocal_with_a_reference_shorter_than_the_band() {
        // With the band covering the whole reference, htslib reads one value past the end of a
        // backward matrix row (into the next row), which must not go out of bounds here.
        let reference = [0, 1, 2, 3];
        let query = [0, 1, 2, 3, 0, 1];
        let qual = [30; 6];
        let params = Params {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        let mut state = [0; 6];
        let mut q = [0; 6];

        assert!(probaln_glocal(
            &reference, &query, &qual, &params, &mut state, &mut q
        ));
        assert_eq!(state[0] >> 2, 0);
    }

    #[test]
    fn test_probaln_glocal_fails_with_a_zero_likelihood() {
        // A read whose overlap with its mate left 39 of its 60 qualities at 0 (htslib returns
        // INT_MIN for the NaN likelihood, and the read keeps its qualities).
        let to_int = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .map(|&c| SEQ_NT16_INT[usize::from(SEQ_NT16_TABLE[usize::from(c)])])
                .collect()
        };
        let reference =
            to_int(b"TNTTTGTGCTTCAAGGGCGGGGGGGGGCTTACACCGCTTTTTTTTTTTTTTTTTTTTAAGTTCATT");
        let query = to_int(b"TTGTGCTTCAAGGCCGGGGGGGGGCTTACACCGCTTTTTTTTTTTTTTTTTTTTAAGTTC");
        let mut qual = vec![0u8; 60];
        qual[..21].copy_from_slice(&[
            30, 20, 30, 30, 30, 30, 40, 30, 30, 20, 40, 30, 40, 40, 40, 20, 20, 20, 30, 40, 30,
        ]);
        let params = Params {
            d: 0.001,
            e: 0.1,
            bw: 7,
        };
        let (mut state, mut q) = ([0; 60], [0; 60]);

        assert!(!probaln_glocal(
            &reference, &query, &qual, &params, &mut state, &mut q
        ));
    }

    #[test]
    fn test_probaln_glocal_gives_a_certain_base_the_highest_baq() {
        // In a long perfect match the posterior of the matching state rounds to 1; htslib's
        // `(int)` of the infinite phred value gives 0 on x86-64, and 99 on arm64, as here.
        let mut x = 1u32;
        let reference: Vec<u8> = (0..30_000)
            .map(|_| {
                x = x.wrapping_mul(69_069).wrapping_add(1);
                (x >> 30) as u8
            })
            .collect();
        let qual = vec![40; reference.len()];
        // `prob_realn`'s parameters for reads longer than 1,000 bases.
        let params = Params {
            d: 1e-7,
            e: 0.1,
            bw: 7,
        };
        let (mut state, mut q) = (vec![0; reference.len()], vec![0; reference.len()]);

        assert!(probaln_glocal(
            &reference, &reference, &qual, &params, &mut state, &mut q
        ));
        assert!(q.contains(&99));
        assert!(!q.contains(&0));
    }

    #[test]
    fn test_glocal_in_blocks_matches_the_whole_matrix() {
        let mut x = 1u32;
        let mut random = |n: u32| {
            x = x.wrapping_mul(69_069).wrapping_add(1);
            (x >> 16) % n
        };

        for l_query in (1..40).chain([99, 100, 101, 257, 1000]) {
            for bw in [2, 7, 60] {
                let reference: Vec<u8> = (0..l_query + random(9) as usize)
                    .map(|_| random(5) as u8)
                    .collect();
                // A read of the reference with a few other bases.
                let query: Vec<u8> = (0..l_query)
                    .map(|i| match random(8) {
                        0 => random(5) as u8,
                        _ => reference[i],
                    })
                    .collect();
                let qual: Vec<u8> = (0..l_query).map(|_| 2 + random(50) as u8).collect();
                let params = Params {
                    d: 0.001,
                    e: 0.1,
                    bw,
                };

                let run = |whole_matrix| {
                    let (mut state, mut q) = (vec![0; l_query], vec![0; l_query]);
                    let is_ok = glocal(
                        &reference,
                        &query,
                        &qual,
                        &params,
                        &mut state,
                        &mut q,
                        whole_matrix,
                    );
                    (is_ok, state, q)
                };

                assert!(run(0) == run(usize::MAX), "{l_query} bases, band {bw}");
            }
        }
    }

    #[test]
    fn test_backward_rows_match_single_rows() {
        for (l_ref, l_query, bw) in [
            (60, 60, 7),
            (12, 30, 18),
            (30, 12, 18),
            (9, 9, 7),
            (9, 9, 9),
        ] {
            let reference: Vec<u8> = (0..l_ref).map(|i| (i * i % 11 % 5) as u8).collect();
            let query: Vec<u8> = (0..l_query).map(|i| (i * i % 13 % 5) as u8).collect();
            let qual: Vec<f32> = (0..l_query).map(|i| 0.01 * (1 + i % 7) as f32).collect();
            let i_dim = (2 * bw + 1).min(l_ref) as usize * 3 + 6;
            let model = Model {
                reference: &reference,
                query: &query,
                qual: &qual,
                bw,
                m: [0.9, 0.05, 0.04, 0.8, 0.2, 0.0, 0.7, 0.0, 0.3],
            };
            let scales: Vec<f64> = (0..l_query + 2)
                .map(|i| 0.5 + 0.01 * f64::from(i))
                .collect();

            let mut rows = std::array::from_fn(|_| vec![0.0; i_dim]);
            for k in 1..=l_ref {
                let u = band_index(bw, l_query, k);
                if (3..i_dim).contains(&u) {
                    rows[0][u] = 0.1 * f64::from(k);
                    rows[0][u + 1] = 0.2;
                }
            }

            let mut single = rows.clone();
            let mut i = l_query - 1;

            while i > BACKWARD_ROWS as i32 {
                rows[1..].iter_mut().for_each(|row| row.fill(0.0));
                model.backward_rows::<BACKWARD_ROWS>(i, &mut rows, &scales);

                for row in &rows[1..] {
                    single[1].fill(0.0);
                    model.backward_rows::<1>(i, &mut single, &scales);
                    single.swap(0, 1);
                    assert!(row == &single[0], "{l_ref} {l_query} {bw}, row {i}");
                    i -= 1;
                }

                rows.swap(0, BACKWARD_ROWS);
            }
        }
    }

    #[test]
    fn test_zeroed() {
        assert_eq!(zeroed(3), Some(vec![0.0; 3]));
        assert_eq!(zeroed(usize::MAX / 4), None);
    }

    #[test]
    fn test_cap_mapq_of_a_read_without_its_sequence() {
        use crate::pileup::read::tests::record;

        let reference = b"ACGTACGTACGTACGT";

        // No base can mismatch, so the mapping quality is capped at the threshold, as for a
        // read that matches; a soft clip of unknown bases weighs as clipped bases with missing
        // qualities (0xff) do.
        let read = record(b"r", 0, 2, "4M", b"", -1, 0);
        assert_eq!(cap_mapq(&read, reference, 50), Some(50));
        let read = record(b"r", 0, 2, "4M", b"GTAC", -1, 0);
        assert_eq!(cap_mapq(&read, reference, 50), Some(50));

        let read = record(b"r", 0, 2, "1S4M", b"", -1, 0);
        assert_eq!(cap_mapq(&read, reference, 50), None);
    }
}
