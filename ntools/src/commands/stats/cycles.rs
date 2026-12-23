//! Per-cycle base and quality counts, gathered in batches and counted a block of cycles at a time.

use crate::sequence::Strand;

use super::{COMPLEMENT, CodeCounts, Stats};

/// `acgtno_count_t`
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct BaseCounts {
    pub(super) a: u64,
    pub(super) c: u64,
    pub(super) g: u64,
    pub(super) t: u64,
    pub(super) n: u64,
    pub(super) other: u64,
}

impl From<&CodeCounts> for BaseCounts {
    fn from(counts: &CodeCounts) -> Self {
        let (a, c, g, t, n) = (counts[1], counts[2], counts[4], counts[8], counts[15]);
        let other = counts.iter().sum::<u64>() - a - c - g - t - n;
        Self {
            a,
            c,
            g,
            t,
            n,
            other,
        }
    }
}

/// A read whose per-cycle base and quality counts are pending, with its sequence and qualities in
/// [`PendingCycles::data`].
pub(super) struct PendingRead {
    pub(super) start: usize,
    pub(super) len: usize,
    pub(super) strand: Strand,
    pub(super) segment: Segment,
}

/// Which per-cycle tables a read is counted in.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Segment {
    /// The first segment of a template.
    First,
    /// Any other read.
    Other,
}

/// Reads whose per-cycle counts are deferred so that they can be counted together, by each worker
/// thread over its own range of cycles. The counts are sums, so this gives the same tables as
/// counting each read as it is read.
#[derive(Default)]
pub(super) struct PendingCycles {
    pub(super) data: Vec<u8>,
    pub(super) reads: Vec<PendingRead>,
    pub(super) max_len: usize,
}

/// The per-cycle tables for cycles `lo..lo + revcomp.len()`.
pub(super) struct CycleTables<'a> {
    pub(super) lo: usize,
    pub(super) first: &'a mut [CodeCounts],
    pub(super) last: &'a mut [CodeCounts],
    pub(super) revcomp: &'a mut [CodeCounts],
    pub(super) quals_first: &'a mut [u64],
    pub(super) quals_last: &'a mut [u64],
    pub(super) rows: usize,
}

/// The cycles counted at a time. The tables of one cycle take over 1 KB, so those of a whole long
/// read do not fit in the cache: every base would miss it.
const BLOCK_LEN: usize = 128;

/// Base counts by cycle for a block of cycles, for one strand of one segment.
type BlockCounts = [[u32; 16]; BLOCK_LEN];

/// Counts the bases and qualities of `reads`, whose sequences and qualities are in `data`, at the
/// cycles `tables` covers (`collect_orig_read_stats`), a block of cycles at a time over all reads.
fn count_cycles(reads: &[PendingRead], data: &[u8], tables: &mut CycleTables<'_>) {
    let rows = tables.rows;
    let end = tables.lo + tables.revcomp.len();
    // By segment, then strand.
    let mut counts = Box::new([[[[0; 16]; BLOCK_LEN]; 2]; 2]);

    for lo in (tables.lo..end).step_by(BLOCK_LEN) {
        let len = BLOCK_LEN.min(end - lo);
        let block = lo - tables.lo..lo - tables.lo + len;
        let mut used = [[false; 2]; 2];

        for read in reads {
            if read.len <= lo {
                continue;
            }

            let quals = match read.segment {
                Segment::First => &mut *tables.quals_first,
                Segment::Other => &mut *tables.quals_last,
            };
            let quals = &mut quals[block.start * rows..block.end * rows];
            let (i, j) = (read.segment as usize, read.strand as usize);
            used[i][j] = true;
            count_block(read, data, lo, &mut counts[i][j], quals, rows);
        }

        let segments = [&mut *tables.first, &mut *tables.last];

        for ((by_strand, used), cycles) in counts.iter_mut().zip(used).zip(segments) {
            for ((counts, used), complement) in
                by_strand.iter_mut().zip(used).zip([None, Some(COMPLEMENT)])
            {
                if !used {
                    continue;
                }

                for ((counts, cycle), revcomp) in counts
                    .iter_mut()
                    .zip(&mut cycles[block.clone()])
                    .zip(&mut tables.revcomp[block.clone()])
                {
                    for (code, n) in counts.iter_mut().enumerate() {
                        let n = u64::from(std::mem::take(n));
                        cycle[code] += n;
                        revcomp[complement.map_or(code, |c| usize::from(c[code]))] += n;
                    }
                }
            }
        }
    }
}

/// Counts one read at the cycles from `lo` on that `quals`, with `rows` counts for each, covers.
/// Cycle `c` holds base `c` of the read as sequenced: from the end of the stored sequence for a
/// reverse-strand read.
fn count_block(
    read: &PendingRead,
    data: &[u8],
    lo: usize,
    counts: &mut BlockCounts,
    quals: &mut [u64],
    rows: usize,
) {
    let (seq, qual) = data[read.start..].split_at(read.len.div_ceil(2));
    let qual = &qual[..read.len];
    let base = |i: usize| usize::from((seq[i / 2] >> ((!i & 1) << 2)) & 0xf);
    let cycles = counts.iter_mut().zip(quals.chunks_exact_mut(rows));

    match read.strand {
        Strand::Forward => {
            for ((i, &q), (counts, quals)) in qual.iter().enumerate().skip(lo).zip(cycles) {
                counts[base(i)] += 1;
                quals[usize::from(q)] += 1;
            }
        }
        Strand::Reverse => {
            for ((i, &q), (counts, quals)) in qual.iter().enumerate().rev().skip(lo).zip(cycles) {
                counts[base(i)] += 1;
                quals[usize::from(q)] += 1;
            }
        }
    }
}

/// Ends of up to `workers` cycle ranges covering `0..max_len` with about equal numbers of bases:
/// cycle `c` has a base from every read longer than `c`.
pub(super) fn balanced_bounds(reads: &[PendingRead], max_len: usize, workers: usize) -> Vec<usize> {
    let mut ending = vec![0u64; max_len + 1];

    for read in reads {
        ending[read.len] += 1;
    }

    let total: u64 = reads.iter().map(|read| read.len as u64).sum();
    let target = total.div_ceil(workers as u64).max(1);

    let mut bounds = Vec::with_capacity(workers);
    let mut active = reads.len() as u64;
    let mut work = 0;

    for (cycle, &n) in ending.iter().enumerate().take(max_len) {
        active -= n;
        work += active;

        if work >= target && bounds.len() + 1 < workers {
            bounds.push(cycle + 1);
            work = 0;
        }
    }

    bounds.push(max_len);
    bounds.dedup();
    bounds
}

impl Stats {
    /// Counts the pending reads on `workers` threads, splitting the cycles among them.
    pub(super) fn flush_cycles(&mut self) {
        let pending = std::mem::take(&mut self.pending);

        if pending.reads.is_empty() {
            self.pending = pending;
            return;
        }

        let workers = self.workers.max(1);
        let rows = self.quals_rows;
        let bounds = balanced_bounds(&pending.reads, pending.max_len, workers);

        let mut first = &mut self.acgtno_cycles_1st[..];
        let mut last = &mut self.acgtno_cycles_2nd[..];
        let mut revcomp = &mut self.acgtno_revcomp[..];
        let mut quals_first = &mut self.quals_1st[..];
        let mut quals_last = &mut self.quals_2nd[..];

        let mut parts = Vec::with_capacity(workers);
        let mut lo = 0;

        for &hi in &bounds {
            let n = hi - lo;

            let (a, rest) = first.split_at_mut(n);
            first = rest;
            let (b, rest) = last.split_at_mut(n);
            last = rest;
            let (c, rest) = revcomp.split_at_mut(n);
            revcomp = rest;
            let (d, rest) = quals_first.split_at_mut(n * rows);
            quals_first = rest;
            let (e, rest) = quals_last.split_at_mut(n * rows);
            quals_last = rest;

            parts.push(CycleTables {
                lo,
                first: a,
                last: b,
                revcomp: c,
                quals_first: d,
                quals_last: e,
                rows,
            });

            lo += n;
        }

        let reads = &pending.reads;
        let data = &pending.data;

        if let [tables] = &mut parts[..] {
            count_cycles(reads, data, tables);
        } else {
            std::thread::scope(|scope| {
                for mut tables in parts {
                    scope.spawn(move || count_cycles(reads, data, &mut tables));
                }
            });
        }

        let mut pending = pending;
        pending.data.clear();
        pending.reads.clear();
        pending.max_len = 0;
        self.pending = pending;
    }
}
