//! RGEA V14 8-mer bounded exact threshold-decision DP (+2/-3/-4).
//! Experimental read-only mmap packed-target cache loader; search logic unchanged.
//!
//! This is a standalone audit/benchmark program. It does not modify the
//! project's frozen O(H^2) reference implementation.
//!
//! Algorithms:
//!   1. quadratic_min_cost: exact O(H^2) minimum-chain reference.
//!   2. bounded_has_chain: exact threshold decision using
//!        gamma(m, delta) >= 4 * max(m, |delta|)
//!      and per-query-block diagonal range searches.
//!
//! The bounded routine answers only whether C_min <= slack. It is not an
//! approximation: every predecessor capable of participating in a chain
//! within the requested slack is enumerated.

use std::collections::{BTreeSet, HashMap};
use std::env;
use std::fs;
use std::io::{BufWriter, Read, Write};
use std::fs::File;
#[cfg(unix)] use std::os::fd::AsRawFd;
#[cfg(unix)] use std::ptr::NonNull;
#[cfg(unix)] use std::slice;
#[cfg(unix)] use std::ffi::c_void;
use std::time::{Instant, UNIX_EPOCH};
use std::path::Path;
use parasail_rs::prelude::{Aligner, InstructionSet, Matrix, Profile, SolutionWidth};
#[path = "rgea_weighted_bridge.rs"]
mod weighted_bridge;

const Q: usize = 8;
const KMER_CODES: usize = 1usize << (2 * Q); // 65,536 DNA 8-mer codes
const INF: i64 = i64::MAX / 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VerificationMode {
    Scalar,
    Parasail,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Hit {
    block: usize,
    pos: usize,
    diag: i64,
}

impl Hit {
    fn new(block: usize, pos: usize) -> Self {
        Self {
            block,
            pos,
            diag: pos as i64 - (Q as i64) * (block as i64),
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct RefStats {
    pair_checks: u64,
    legal_predecessors: u64,
    transition_evaluations: u64,
}

#[derive(Clone, Copy, Debug, Default)]
struct BoundedStats {
    predecessor_blocks_scanned: u64,
    diagonal_range_hits: u64,
    target_order_passes: u64,
    transition_evaluations: u64,
    dp_nodes_kept: u64,
    terminal_checks: u64,
}

#[derive(Clone, Copy, Debug)]
struct DpNode {
    hit: Hit,
    dp: i64,
}

// Reused across all target windows and thresholds in one FASTA run.
#[derive(Default)]
struct BoundedScratch {
    offsets: Vec<usize>,
    nodes: Vec<DpNode>,
    min_dp: Vec<i64>,
    best_dp: Vec<i64>,
}


#[inline(always)]
fn gamma(m: usize, delta: i64) -> i64 {
    // Exact specialization of the generalized weighted bridge for a=5,b=6,c=4:
    // gamma(m,delta) = max(5m-delta, 4delta, -6delta).
    //
    // i128 intermediates preserve the checked general implementation's
    // representable-result behavior without allocating error strings
    // or returning Result on every DP transition.
    let m128 = m as i128;
    let d128 = delta as i128;
    let loss = (5 * m128 - d128)
        .max(4 * d128)
        .max(-6 * d128);

    i64::try_from(loss)
        .expect("specialized RGEA bridge cost does not fit i64")
}


// Specialized exact bridge formula for a=5, b=6, c=4.
//
// The FASTA runner checks the coordinate range before using this path.
// This ensures the following i64 operations cannot overflow.
#[inline(always)]
fn gamma_fast(five_m: i64, delta: i64) -> i64 {
    (five_m - delta)
        .max(4 * delta)
        .max(-6 * delta)
}


fn sigma(first_block: usize) -> i64 {
    if first_block == 0 {
        0
    } else {
        4 * first_block as i64 - 2
    }
}

fn epsilon(suffix_blocks: usize, residual: usize) -> i64 {
    if suffix_blocks == 0 {
        0
    } else if residual == 0 {
        4 * suffix_blocks as i64 - 2
    } else {
        4 * suffix_blocks as i64
    }
}

fn kill_cost(blocks: usize, residual: usize) -> i64 {
    if blocks == 0 {
        0
    } else if residual == 0 {
        if blocks == 1 {
            2
        } else {
            4 * blocks as i64 - 4
        }
    } else {
        4 * blocks as i64 - 2
    }
}

fn canonical_hits(hits: &[Hit], blocks: usize) -> Vec<Hit> {
    let mut out: Vec<Hit> = hits
        .iter()
        .copied()
        .filter(|h| h.block < blocks)
        .collect();
    out.sort_unstable_by_key(|h| (h.block, h.pos));
    out.dedup_by_key(|h| (h.block, h.pos));
    out
}

/// Exact reference minimum chain cost, O(H^2) after sorting the hits.
fn quadratic_min_cost(
    hits_in: &[Hit],
    blocks: usize,
    residual: usize,
) -> (Option<i64>, RefStats) {
    let hits = canonical_hits(hits_in, blocks);
    let mut dp = vec![INF; hits.len()];
    let mut stats = RefStats::default();

    for i in 0..hits.len() {
        let current = hits[i];
        let mut best = sigma(current.block);

        for j in 0..i {
            stats.pair_checks += 1;
            let previous = hits[j];
            if previous.block >= current.block {
                continue;
            }
            if previous.pos.checked_add(Q).map_or(true, |end| end > current.pos) {
                continue;
            }

            stats.legal_predecessors += 1;
            let missing = current.block - previous.block - 1;
            let delta = current.diag - previous.diag;
            stats.transition_evaluations += 1;
            let candidate = dp[j].saturating_add(gamma(missing, delta));
            if candidate < best {
                best = candidate;
            }
        }
        dp[i] = best;
    }

    let mut answer: Option<i64> = None;
    for (hit, &cost) in hits.iter().zip(dp.iter()) {
        let tail = epsilon(blocks - 1 - hit.block, residual);
        let total = cost.saturating_add(tail);
        answer = Some(answer.map_or(total, |old| old.min(total)));
    }
    (answer, stats)
}


fn lower_bound_diag(bucket: &[DpNode], value: i64) -> usize {
    bucket.partition_point(|node| node.hit.diag < value)
}

fn upper_bound_diag(bucket: &[DpNode], value: i64) -> usize {
    bucket.partition_point(|node| node.hit.diag <= value)
}

/// Fast exact decision for sorted, unique hits ordered by (block, pos).
///
/// Production exact_hits() naturally produces this ordering:
/// blocks are visited in ascending order, and each target occurrence list
/// is built in ascending target-position order.
///
/// Within one block, diag = pos - 8*block, so target-position order
/// is also diagonal order. Therefore no bucket sort is needed.
fn bounded_has_chain_sorted(
    hits: &[Hit],
    blocks: usize,
    residual: usize,
    slack: i64,
) -> (bool, BoundedStats) {
    let mut scratch = BoundedScratch::default();

    bounded_has_chain_sorted_with_scratch(
        hits,
        blocks,
        residual,
        slack,
        &mut scratch,
    )
}


/// Exact sorted-hit implementation with reusable allocations.
fn bounded_has_chain_sorted_with_scratch(
    hits: &[Hit],
    blocks: usize,
    residual: usize,
    slack: i64,
    scratch: &mut BoundedScratch,
) -> (bool, BoundedStats) {
    let mut stats = BoundedStats::default();

    if slack < 0 || blocks == 0 {
        return (false, stats);
    }

    debug_assert!(hits.iter().all(|h| h.block < blocks));
    debug_assert!(
        hits.windows(2).all(|p| {
            (p[0].block, p[0].pos) < (p[1].block, p[1].pos)
        }),
        "fast path requires sorted, unique (block,pos) hits"
    );

    let w = (slack / 4) as usize;

    let BoundedScratch {
        offsets,
        nodes,
        min_dp,
        best_dp,
    } = scratch;

    offsets.clear();
    offsets.resize(blocks + 1, 0);

    let mut cursor = 0usize;
    for block in 0..blocks {
        offsets[block] = cursor;
        while cursor < hits.len() && hits[cursor].block == block {
            cursor += 1;
        }
    }
    offsets[blocks] = cursor;

    if cursor != hits.len() {
        return (false, stats);
    }

    nodes.clear();
    nodes.extend(
        hits.iter()
            .copied()
            .map(|hit| DpNode { hit, dp: INF })
    );

    min_dp.clear();
    min_dp.resize(blocks, INF);

    for current_block in 0..blocks {
        let current_start = offsets[current_block];
        let current_end = offsets[current_block + 1];
        let current_len = current_end - current_start;

        best_dp.clear();
        best_dp.resize(current_len, sigma(current_block));

        let first_previous =
            current_block.saturating_sub(w.saturating_add(1));

        let (previous_nodes, current_and_later) =
            nodes.split_at_mut(current_start);
        let current_nodes =
            &mut current_and_later[..current_len];

        // Previous block outer loop; current hits are visited in
        // increasing diagonal order, allowing monotonic two pointers.
        for previous_block in first_previous..current_block {
            stats.predecessor_blocks_scanned += 1;

            let bucket_start = offsets[previous_block];
            let bucket_end = offsets[previous_block + 1];

            if bucket_start == bucket_end {
                continue;
            }

            let min_d = min_dp[previous_block];
            if min_d == INF {
                continue;
            }

            let missing = current_block - previous_block - 1;
            let four_m = 4i64.saturating_mul(missing as i64);

            if min_d.saturating_add(four_m) > slack {
                continue;
            }

            let w_eff = ((slack - min_d) / 4) as usize;
            let upper_drift = w_eff.min(
                4usize.saturating_mul(missing)
            );

            let five_m = 5i64.saturating_mul(missing as i64);
            let slack_minus_4m = slack.saturating_sub(four_m);

            let bucket = &previous_nodes[bucket_start..bucket_end];
            let mut lo = 0usize;
            let mut hi = 0usize;

            for current_index in 0..current_len {
                let current = current_nodes[current_index].hit;

                let diag_low =
                    current.diag.saturating_sub(w_eff as i64);
                let diag_high =
                    current.diag.saturating_add(upper_drift as i64);

                while lo < bucket.len()
                    && bucket[lo].hit.diag < diag_low
                {
                    lo += 1;
                }

                if hi < lo {
                    hi = lo;
                }

                while hi < bucket.len()
                    && bucket[hi].hit.diag <= diag_high
                {
                    hi += 1;
                }

                let range_count = (hi - lo) as u64;
                stats.diagonal_range_hits += range_count;
                stats.target_order_passes += range_count;

                for previous_node in &bucket[lo..hi] {
                    if previous_node.dp > slack_minus_4m {
                        continue;
                    }

                    let delta =
                        current.diag - previous_node.hit.diag;

                    stats.transition_evaluations += 1;

                    let candidate = previous_node.dp
                        .saturating_add(gamma_fast(five_m, delta));

                    if candidate < best_dp[current_index] {
                        best_dp[current_index] = candidate;
                    }
                }
            }
        }

        let mut block_min = INF;

        for current_index in 0..current_len {
            let best = best_dp[current_index];

            if best <= slack {
                current_nodes[current_index].dp = best;
                stats.dp_nodes_kept += 1;

                block_min = block_min.min(best);

                let total = best.saturating_add(
                    epsilon(
                        blocks - 1 - current_block,
                        residual
                    )
                );

                stats.terminal_checks += 1;

                if total <= slack {
                    return (true, stats);
                }
            }
        }

        min_dp[current_block] = block_min;
    }

    (false, stats)
}

/// General adapter for arbitrary hit lists, including unordered test inputs.
/// Production uses bounded_has_chain_sorted() directly.
fn bounded_has_chain(
    hits_in: &[Hit],
    blocks: usize,
    residual: usize,
    slack: i64,
) -> (bool, BoundedStats) {
    if slack < 0 || blocks == 0 {
        return (false, BoundedStats::default());
    }

    let hits = canonical_hits(hits_in, blocks);
    bounded_has_chain_sorted(&hits, blocks, residual, slack)
}


#[inline(always)]
fn encode8(seq: &[u8], start: usize) -> usize {
    let mut code = 0usize;
    for &base in &seq[start..start + Q] {
        code = (code << 2) | base as usize;
    }
    code
}

/// Complete exact-hit enumeration using a sparse query 8-mer index.
/// Query blocks are non-overlapping; target occurrences are overlapping.
/// This avoids allocating 65,536 per-code vectors for every target window.
fn exact_hits(query: &[u8], target: &[u8]) -> Vec<Hit> {
    let blocks = query.len() / Q;
    if blocks == 0 || target.len() < Q {
        return Vec::new();
    }

    let mut query_blocks: HashMap<usize, Vec<usize>> =
        HashMap::with_capacity(blocks);
    for block in 0..blocks {
        query_blocks
            .entry(encode8(query, block * Q))
            .or_default()
            .push(block);
    }

    let mut hits = Vec::new();
    let mut code = 0usize;
    for (i, &base) in target.iter().enumerate() {
        code = ((code << 2) | base as usize) & (KMER_CODES - 1);
        if i + 1 < Q {
            continue;
        }
        let pos = i + 1 - Q;
        if let Some(blocks_for_code) = query_blocks.get(&code) {
            for &block in blocks_for_code {
                hits.push(Hit::new(block, pos));
            }
        }
    }

    hits.sort_unstable_by_key(|h| (h.block, h.pos));
    debug_assert!(
        hits.windows(2).all(|p| {
            (p[0].block, p[0].pos) < (p[1].block, p[1].pos)
        }),
        "exact_hits must produce sorted, unique hits"
    );
    hits
}

// ============================================================
// EXPERIMENTAL PIECEWISE EXACT-CHAIN LOWER BOUND
// TEST-ONLY: NOT CONNECTED TO THE PRODUCTION FILTER
// ============================================================

/// Calculates an independent exact-chain lower-bound certificate
/// for each consecutive query piece.
///
/// piece_len must be a multiple of Q so that all query pieces
/// preserve the original non-overlapping 8-mer block partition.
///
/// A piece with no complete exact 8-mer hit receives certificate 0.
/// This is deliberately conservative.
fn piecewise_chain_lower_bounds(
    query: &[u8],
    target: &[u8],
    piece_len: usize,
) -> Vec<i64> {
    assert!(
        piece_len >= Q && piece_len % Q == 0,
        "piece length must be a positive multiple of Q"
    );

    let mut bounds = Vec::new();

    for piece in query.chunks(piece_len) {
        let blocks = piece.len() / Q;
        let residual = piece.len() % Q;

        if blocks == 0 {
            bounds.push(0);
            continue;
        }

        let hits = exact_hits(piece, target);

        let lower_bound = quadratic_min_cost(
            &hits,
            blocks,
            residual,
        ).0.unwrap_or(0);

        bounds.push(lower_bound);
    }

    bounds
}

// ============================================================
//
// A qualifying chain with cost <= slack must contain at least
//
//     pstar = K - floor(slack/4) - 1
//
// distinct query blocks in a diagonal interval of width
// floor(slack/4).
//
// This is only a necessary-condition filter. Passing windows
// still use the unchanged V7-B bounded DP.
//
// Multiword diagonal masks: each diagonal owns enough u64 words
// to represent every indexed query block. Maximum supported blocks
// are 256 (query length 2048 bp for Q=8).
// Unsupported cases fall back to the original V7-B path.

const STAGE0_MAX_BLOCKS: usize = 256;

// Diagnostic-only counters for decomposing the packed-native Stage-0 scan.
// These timers do not alter filtering decisions or data structures.
#[derive(Default, Clone, Copy)]
struct Stage0Profile {
    prepare_ms: f64,
    packed_iter_and_mask_ms: f64,
    diagonal_order_ms: f64,
    sliding_window_ms: f64,
    hit_reconstruct_ms: f64,
    cleanup_ms: f64,
    scan_calls: u64,
    target_bases: u64,
}

struct Stage0Index {
    starts: Vec<usize>,
    block_ids: Vec<u8>,
    blocks: usize,
    w: usize,
    pstar: usize,
    offset: usize,
    words_per_diag: usize,
    mask: Vec<u64>,
    block_counts: Vec<usize>,
    keep_diag: Vec<u8>,
    touched: Vec<usize>,
    mask_may_be_dirty: bool,
    sparse_keep: Vec<u32>,
    sparse_touched: Vec<u32>,
    sparse_epoch: u32,

    // Reusable binned-filter workspaces.
    binned_masks: Vec<u64>,
    binned_prefix: Vec<u64>,
    profile: Stage0Profile,
}

impl Stage0Index {
    fn new(query: &[u8], slack: i64) -> Option<Self> {
        let blocks = query.len() / Q;
        let residual = query.len() % Q;

        if blocks == 0
            || blocks > STAGE0_MAX_BLOCKS
            || slack < 0
            || slack >= kill_cost(blocks, residual)
        {
            return None;
        }

        let w = (slack / 4) as usize;

        // Experimental Q8 reuse of the V13 integer bound: K - floor(slack/4) - 1.
        // Dedicated Q8 chain/SW differential tests guard this inherited rule.
        let pstar = blocks.saturating_sub(w.saturating_add(1));

        // No useful Stage-0 rejection is available when pstar is 0.
        if pstar == 0 {
            return None;
        }

        let offset = Q.checked_mul(blocks - 1)?;
        let words_per_diag = blocks.checked_add(63)? / 64;

        let mut counts = vec![0usize; KMER_CODES];

        for block in 0..blocks {
            counts[encode8(query, block * Q)] += 1;
        }

        let mut starts = vec![0usize; KMER_CODES + 1];

        for code in 0..KMER_CODES {
            starts[code + 1] = starts[code].checked_add(counts[code])?;
        }

        let mut next = starts.clone();
        let mut block_ids = vec![0u8; blocks];

        for block in 0..blocks {
            let code = encode8(query, block * Q);
            let index = next[code];

            block_ids[index] = block as u8;
            next[code] += 1;
        }

        Some(Self {
            starts,
            block_ids,
            blocks,
            w,
            pstar,
            offset,
            words_per_diag,
            mask: Vec::new(),
            block_counts: vec![0usize; blocks],
            keep_diag: Vec::new(),
            touched: Vec::new(),
            mask_may_be_dirty: false,
            sparse_keep: Vec::new(),
            sparse_touched: Vec::new(),
            sparse_epoch: 0,

            binned_masks: Vec::new(),
            binned_prefix: Vec::new(),
            profile: Stage0Profile::default(),
        })
    }

    /// Returns:
    ///   Ok(None)       = sound Stage-0 rejection
    ///   Ok(Some(band)) = window passes; run exact DP
    ///   Err(())        = unsupported coordinate/size; use V7-B fallback
    ///
    /// The returned pair contains conservative diagonal bounds
    /// covering every passing band. It is retained for a later
    /// sliced-verification experiment; V11 currently uses full SW.
    fn scan_band(
        &mut self,
        target: &[u8],
    ) -> Result<Option<(i64, i64)>, ()> {
        self.keep_diag.clear();

        if target.len() < Q {
            return Ok(None);
        }

        let mask_len = target
            .len()
            .checked_add(self.offset)
            .and_then(|x| x.checked_add(1))
            .ok_or(())?;

        let mask_cells = mask_len
            .checked_mul(self.words_per_diag)
            .ok_or(())?;

        self.mask.clear();
        self.mask.resize(mask_cells, 0u64);
        self.mask_may_be_dirty = true;
        self.keep_diag.resize(mask_len, 0);

        // Rolling 8-mer code. FASTA parser encodes A/C/G/T as 0/1/2/3.
        let mut code = 0usize;

        for (i, &base) in target.iter().enumerate() {
            code = ((code << 2) | base as usize) & (KMER_CODES - 1);

            if i + 1 < Q {
                continue;
            }

            let pos = i + 1 - Q;
            let begin = self.starts[code];
            let end = self.starts[code + 1];

            for index in begin..end {
                let block = self.block_ids[index] as usize;

                // shifted diagonal = pos - Q*block + offset
                // offset = Q*(blocks-1), so this is nonnegative.
                let diagonal = pos + self.offset - Q * block;

                if diagonal >= mask_len {
                    return Err(());
                }

                let row = diagonal
                    .checked_mul(self.words_per_diag)
                    .ok_or(())?;

                let word = block / 64;
                if word >= self.words_per_diag {
                    return Err(());
                }

                self.mask[row + word] |= 1u64 << (block % 64);
            }
        }

        self.block_counts.fill(0);
        let mut distinct = 0usize;

        let mut first: Option<usize> = None;
        let mut last = 0usize;

        // Merged union of intervals [max(0,d-w), d] for all
        // passing endpoints d. Intervals arrive in sorted order.
        let mut keep_interval: Option<(usize, usize)> = None;

        // Sliding interval [d-w, d], using all words per diagonal.
        for d in 0..mask_len {
            let row = d * self.words_per_diag;

            for word in 0..self.words_per_diag {
                let mut bits = self.mask[row + word];

                while bits != 0 {
                    let block = word * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;

                    if block >= self.blocks {
                        return Err(());
                    }

                    if self.block_counts[block] == 0 {
                        distinct += 1;
                    }
                    self.block_counts[block] += 1;
                }
            }

            if d > self.w {
                let expired_row = (d - self.w - 1) * self.words_per_diag;

                for word in 0..self.words_per_diag {
                    let mut remove = self.mask[expired_row + word];

                    while remove != 0 {
                        let block = word * 64 + remove.trailing_zeros() as usize;
                        remove &= remove - 1;

                        if block >= self.blocks {
                            return Err(());
                        }

                        self.block_counts[block] =
                            self.block_counts[block].checked_sub(1).ok_or(())?;

                        if self.block_counts[block] == 0 {
                            distinct -= 1;
                        }
                    }
                }
            }

            if distinct >= self.pstar {
                if first.is_none() {
                    first = Some(d);
                }
                last = d;

                let interval_start = d.saturating_sub(self.w);

                match keep_interval {
                    None => {
                        keep_interval = Some((interval_start, d));
                    }
                    Some((start, end))
                        if interval_start <= end.saturating_add(1) =>
                    {
                        keep_interval = Some((start, d));
                    }
                    Some((start, end)) => {
                        self.keep_diag[start..=end].fill(1);
                        keep_interval = Some((interval_start, d));
                    }
                }
            }
        }

        if let Some((start, end)) = keep_interval {
            self.keep_diag[start..=end].fill(1);
        }

        let first = match first {
            Some(value) => value,
            None => return Ok(None),
        };

        let first_i64 = i64::try_from(first).map_err(|_| ())?;
        let last_i64 = i64::try_from(last).map_err(|_| ())?;
        let w_i64 = i64::try_from(self.w).map_err(|_| ())?;
        let offset_i64 = i64::try_from(self.offset).map_err(|_| ())?;

        let first_start = first_i64
            .checked_sub(w_i64)
            .and_then(|x| x.checked_sub(offset_i64))
            .ok_or(())?;

        let last_end = last_i64.checked_sub(offset_i64).ok_or(())?;

        Ok(Some((first_start, last_end)))
    }


    /// Sparse scan: visit only diagonals containing exact 8-mer hits.
    ///
    /// It preserves the dense scan's PASS/REJECT result and the union
    /// of all passing intervals. The returned upper endpoint is
    /// deliberately conservative; the diagnostic uses the decision
    /// and sparse membership mask, not this interval for slicing.
    fn scan_band_sparse_internal<I: Iterator<Item = u8>>(
        &mut self,
        target_len: usize,
        target_bases: I,
        packed_direct: Option<(&[u8], usize)>,
        mut out_hits: Option<&mut Vec<Hit>>,
    ) -> Result<Option<(i64, i64)>, ()> {
        let profile_prepare_start = Instant::now();
        self.profile.scan_calls += 1;
        self.profile.target_bases += target_len as u64;
        if let Some(out) = out_hits.as_deref_mut() {
            out.clear();
        }
        // Recover any stale touched cells before reusing the mask.
        for &d in &self.touched {
            let row = d * self.words_per_diag;
            self.mask[row..row + self.words_per_diag].fill(0);
        }
        self.touched.clear();

        // A previous dense scan can have populated the entire mask.
        if self.mask_may_be_dirty {
            self.mask.fill(0);
            self.mask_may_be_dirty = false;
        }

        if target_len < Q {
            return Ok(None);
        }

        let mask_len = target_len
            .checked_add(self.offset)
            .and_then(|x| x.checked_add(1))
            .ok_or(())?;

        let mask_cells = mask_len
            .checked_mul(self.words_per_diag)
            .ok_or(())?;

        if self.mask.len() < mask_cells {
            self.mask.resize(mask_cells, 0);
        }

        if self.sparse_keep.len() < mask_len {
            self.sparse_keep.resize(mask_len, 0);
        }

        if self.sparse_touched.len() < mask_len {
            self.sparse_touched.resize(mask_len, 0);
        }

        self.sparse_epoch = self.sparse_epoch.wrapping_add(1);

        if self.sparse_epoch == 0 {
            self.sparse_keep.fill(0);
            self.sparse_touched.fill(0);
            self.sparse_epoch = 1;
        }

        let epoch = self.sparse_epoch;
        self.profile.prepare_ms += profile_prepare_start.elapsed().as_secs_f64() * 1000.0;

        let result = (|| -> Result<Option<(i64, i64)>, ()> {
            // Populate only occupied diagonals.
            let profile_stream_start = Instant::now();
            let mut code = 0usize;

            let mut bases_seen = 0usize;

            // This macro expands the existing per-base Q8 recurrence
            // directly at each call site. No callback or trait dispatch.
            macro_rules! process_stage0_base {
                ($base_index:expr, $base:expr) => {{
                    let base_index: usize = $base_index;
                    let base_value: u8 = $base;
                    bases_seen = base_index + 1;

                    if base_value > 3 {
                        return Err(());
                    }

                    code = ((code << 2) | base_value as usize)
                        & (KMER_CODES - 1);

                    if base_index + 1 >= Q {
                        let pos = base_index + 1 - Q;

                        for index in self.starts[code]..self.starts[code + 1] {
                            let block = self.block_ids[index] as usize;
                            let shift = Q.checked_mul(block).ok_or(())?;

                            let diagonal = pos
                                .checked_add(self.offset)
                                .and_then(|x| x.checked_sub(shift))
                                .ok_or(())?;

                            if diagonal >= mask_len {
                                return Err(());
                            }

                            let row = diagonal
                                .checked_mul(self.words_per_diag)
                                .ok_or(())?;

                            let word = block / 64;
                            if word >= self.words_per_diag {
                                return Err(());
                            }

                            if self.sparse_touched[diagonal] != epoch {
                                self.sparse_touched[diagonal] = epoch;
                                self.touched.push(diagonal);
                            }

                            self.mask[row + word] |= 1u64 << (block % 64);
                        }
                    }
                }};
            }

            if let Some((packed, base_start)) = packed_direct {
                // Direct packed-byte path is applicable only when both
                // the start and full target length are byte-aligned.
                if (base_start & 3) == 0 && (target_len & 3) == 0 {
                    let byte_start = base_start >> 2;
                    let byte_count = target_len >> 2;
                    let byte_end = byte_start.checked_add(byte_count).ok_or(())?;

                    let bytes = packed.get(byte_start..byte_end).ok_or(())?;

                    let mut i = 0usize;

                    for &byte in bytes {
                        process_stage0_base!(i,     (byte >> 6) & 3);
                        process_stage0_base!(i + 1, (byte >> 4) & 3);
                        process_stage0_base!(i + 2, (byte >> 2) & 3);
                        process_stage0_base!(i + 3,  byte       & 3);

                        i += 4;
                    }
                } else {
                    // Preserve arbitrary offsets and incomplete-byte tails.
                    for (i, base) in target_bases.take(target_len).enumerate() {
                        process_stage0_base!(i, base);
                    }
                }
            } else {
                // Original byte-slice path.
                for (i, base) in target_bases.take(target_len).enumerate() {
                    process_stage0_base!(i, base);
                }
            }

            if bases_seen != target_len {
                return Err(());
            }

            self.profile.packed_iter_and_mask_ms += profile_stream_start.elapsed().as_secs_f64() * 1000.0;

            // The insertion-time list already contains each occupied
            // diagonal exactly once (generation stamps deduplicate it).
            // Sort sparse lists; for unusually dense/repetitive targets,
            // retain the linear stamped-array walk when it is cheaper.
            let profile_order_start = Instant::now();
            let touched_n = self.touched.len();
            let log_factor = (usize::BITS
                - touched_n.max(2).leading_zeros()) as usize;
            let estimated_sort_work = touched_n.saturating_mul(log_factor);
            if estimated_sort_work < mask_len {
                self.touched.sort_unstable();
            } else {
                self.touched.clear();
                for diagonal in 0..mask_len {
                    if self.sparse_touched[diagonal] == epoch {
                        self.touched.push(diagonal);
                    }
                }
            }
            self.profile.diagonal_order_ms += profile_order_start.elapsed().as_secs_f64() * 1000.0;

            let profile_window_start = Instant::now();
            self.block_counts.fill(0);
            let mut distinct = 0usize;
            let mut tail = 0usize;
            let mut first: Option<usize> = None;

            // Merge the union of intervals [d-w,d] for passing
            // occupied endpoints. Empty endpoints cannot introduce
            // new hits and are covered by their preceding occupied
            // endpoint whenever their band passes.
            let mut keep_interval: Option<(usize, usize)> = None;

            for head in 0..self.touched.len() {
                let d = self.touched[head];

                let row = d * self.words_per_diag;

                for word in 0..self.words_per_diag {
                    let mut bits = self.mask[row + word];

                    while bits != 0 {
                        let block =
                            word * 64 + bits.trailing_zeros() as usize;
                        bits &= bits - 1;

                        if block >= self.blocks {
                            return Err(());
                        }

                        if self.block_counts[block] == 0 {
                            distinct += 1;
                        }

                        self.block_counts[block] += 1;
                    }
                }

                let lower = d.saturating_sub(self.w);

                while tail <= head && self.touched[tail] < lower {
                    let expired = self.touched[tail];
                    let expired_row = expired * self.words_per_diag;

                    for word in 0..self.words_per_diag {
                        let mut remove = self.mask[expired_row + word];

                        while remove != 0 {
                            let block =
                                word * 64 + remove.trailing_zeros() as usize;
                            remove &= remove - 1;

                            if block >= self.blocks {
                                return Err(());
                            }

                            self.block_counts[block] =
                                self.block_counts[block]
                                    .checked_sub(1)
                                    .ok_or(())?;

                            if self.block_counts[block] == 0 {
                                distinct -= 1;
                            }
                        }
                    }

                    tail += 1;
                }

                if distinct >= self.pstar {
                    if first.is_none() {
                        first = Some(d);
                    }

                    match keep_interval {
                        None => {
                            keep_interval = Some((lower, d));
                        }
                        Some((start, end))
                            if lower <= end.saturating_add(1) =>
                        {
                            keep_interval = Some((start, d));
                        }
                        Some((start, end)) => {
                            self.sparse_keep[start..=end].fill(epoch);
                            keep_interval = Some((lower, d));
                        }
                    }
                }
            }

            if let Some((start, end)) = keep_interval {
                self.sparse_keep[start..=end].fill(epoch);
            }
            self.profile.sliding_window_ms += profile_window_start.elapsed().as_secs_f64() * 1000.0;

            let first = match first {
                Some(d) => d,
                None => return Ok(None),
            };

            // Fused sparse hit collection: the Stage-0 mask already stores
            // every exact (query-block, target-position) hit by diagonal.
            // Reconstruct retained hits from those occupied mask cells,
            // avoiding a second complete pass over the target sequence.
            let profile_hits_start = Instant::now();
            if let Some(out) = out_hits.as_deref_mut() {
                for &diagonal in &self.touched {
                    if self.sparse_keep[diagonal] != epoch {
                        continue;
                    }

                    let row = diagonal
                        .checked_mul(self.words_per_diag)
                        .ok_or(())?;

                    for word in 0..self.words_per_diag {
                        let mut bits = self.mask[row + word];

                        while bits != 0 {
                            let block = word * 64 + bits.trailing_zeros() as usize;
                            bits &= bits - 1;

                            if block >= self.blocks {
                                return Err(());
                            }

                            let block_shift = Q.checked_mul(block).ok_or(())?;
                            let pos = diagonal
                                .checked_add(block_shift)
                                .and_then(|x| x.checked_sub(self.offset))
                                .ok_or(())?;

                            if pos.checked_add(Q).map_or(true, |end| end > target_len) {
                                return Err(());
                            }

                            out.push(Hit::new(block, pos));
                        }
                    }
                }

                out.sort_unstable_by_key(|hit| (hit.block, hit.pos));
            }
            self.profile.hit_reconstruct_ms += profile_hits_start.elapsed().as_secs_f64() * 1000.0;

            let first_i64 = i64::try_from(first).map_err(|_| ())?;
            let w_i64 = i64::try_from(self.w).map_err(|_| ())?;
            let offset_i64 = i64::try_from(self.offset).map_err(|_| ())?;

            let first_start = first_i64
                .checked_sub(w_i64)
                .and_then(|x| x.checked_sub(offset_i64))
                .ok_or(())?;

            let target_end = i64::try_from(target_len).map_err(|_| ())?;

            Ok(Some((first_start, target_end)))
        })();

        // Cleanup on both successful and ordinary error returns.
        let profile_cleanup_start = Instant::now();
        for &d in &self.touched {
            let row = d * self.words_per_diag;
            self.mask[row..row + self.words_per_diag].fill(0);
        }

        self.touched.clear();
        self.mask_may_be_dirty = false;
        self.profile.cleanup_ms += profile_cleanup_start.elapsed().as_secs_f64() * 1000.0;

        if result.is_err() {
            if let Some(out) = out_hits.as_deref_mut() {
                out.clear();
            }
        }

        result
    }

    /// Sparse Stage-0 scan with the original separate hit collector.
    fn scan_band_sparse(
        &mut self,
        target: &[u8],
    ) -> Result<Option<(i64, i64)>, ()> {
        self.scan_band_sparse_internal(target.len(), target.iter().copied(), None, None)
    }

    /// Scan a record directly from a concatenated 2-bit packed target store.
    /// No expanded target vector is constructed. This is the exact same sparse
    /// Stage-0 recurrence and fused hit reconstruction as the byte-slice path.
    #[cfg(unix)]
    fn scan_band_sparse_collect_hits_packed(
        &mut self,
        packed: &[u8],
        base_start: usize,
        target_len: usize,
        out: &mut Vec<Hit>,
    ) -> Result<Option<(i64, i64)>, ()> {
        let bases = PackedBaseIter::new(packed, base_start, target_len)?;
        self.scan_band_sparse_internal(
            target_len,
            bases,
            Some((packed, base_start)),
            Some(out),
        )
    }

    /// Fused sparse Stage-0 scan and restricted hit collection.
    /// The resulting hit list is exactly the same as calling
    /// scan_band_sparse() followed by collect_hits_restricted_sparse().
    fn scan_band_sparse_collect_hits(
        &mut self,
        target: &[u8],
        out: &mut Vec<Hit>,
    ) -> Result<Option<(i64, i64)>, ()> {
        self.scan_band_sparse_internal(target.len(), target.iter().copied(), None, Some(out))
    }

    /// Decision-only sparse Stage-0 scan.
    ///
    /// Used only when the caller does not need the sparse membership mask
    /// for restricted hit collection.
    ///
    /// It uses the same exact 8-mer diagonal construction and sliding
    /// distinct-block count as scan_band_sparse, but:
    ///   1. Does not allocate or populate sparse_keep intervals.
    ///   2. Stops at the first passing diagonal.
    ///
    /// A passing diagonal is sufficient to establish that Stage 0 must
    /// preserve the target. A rejecting result still scans every occupied
    /// diagonal. The result has the same Some/None semantics as the full scan.
    fn scan_band_sparse_decision(
        &mut self,
        target: &[u8],
    ) -> Result<Option<(i64, i64)>, ()> {
        // Recover stale mask cells before reusing the workspace.
        for &d in &self.touched {
            let row = d * self.words_per_diag;
            self.mask[row..row + self.words_per_diag].fill(0);
        }
        self.touched.clear();

        // A previous dense scan may have dirtied the complete mask.
        if self.mask_may_be_dirty {
            self.mask.fill(0);
            self.mask_may_be_dirty = false;
        }

        if target.len() < Q {
            return Ok(None);
        }

        let mask_len = target.len()
            .checked_add(self.offset)
            .and_then(|x| x.checked_add(1))
            .ok_or(())?;

        let mask_cells = mask_len
            .checked_mul(self.words_per_diag)
            .ok_or(())?;

        if self.mask.len() < mask_cells {
            self.mask.resize(mask_cells, 0);
        }

        // sparse_keep is deliberately not resized or populated here.
        if self.sparse_touched.len() < mask_len {
            self.sparse_touched.resize(mask_len, 0);
        }

        self.sparse_epoch = self.sparse_epoch.wrapping_add(1);

        if self.sparse_epoch == 0 {
            // Clear both stamp arrays before reusing epoch 1.
            self.sparse_keep.fill(0);
            self.sparse_touched.fill(0);
            self.sparse_epoch = 1;
        }

        let epoch = self.sparse_epoch;

        let result = (|| -> Result<Option<(i64, i64)>, ()> {
            // Construct the exact occupied-diagonal masks.
            let mut code = 0usize;

            for (i, &base) in target.iter().enumerate() {
                code = ((code << 2) | base as usize) & (KMER_CODES - 1);

                if i + 1 < Q {
                    continue;
                }

                let pos = i + 1 - Q;

                for index in self.starts[code]..self.starts[code + 1] {
                    let block = self.block_ids[index] as usize;
                    let shift = Q.checked_mul(block).ok_or(())?;

                    let diagonal = pos
                        .checked_add(self.offset)
                        .and_then(|x| x.checked_sub(shift))
                        .ok_or(())?;

                    if diagonal >= mask_len {
                        return Err(());
                    }

                    let row = diagonal
                        .checked_mul(self.words_per_diag)
                        .ok_or(())?;

                    let word = block / 64;

                    if word >= self.words_per_diag {
                        return Err(());
                    }

                    if self.sparse_touched[diagonal] != epoch {
                        self.sparse_touched[diagonal] = epoch;
                        self.touched.push(diagonal);
                    }

                    self.mask[row + word] |= 1u64 << (block % 64);
                }
            }

            // Rebuild occupied diagonals in ascending order.
            // This preserves the current linear-sweep implementation.
            self.touched.clear();

            for diagonal in 0..mask_len {
                if self.sparse_touched[diagonal] == epoch {
                    self.touched.push(diagonal);
                }
            }

            self.block_counts.fill(0);

            let mut distinct = 0usize;
            let mut tail = 0usize;

            for head in 0..self.touched.len() {
                let d = self.touched[head];
                let row = d * self.words_per_diag;

                // Add the current diagonal's query blocks.
                for word in 0..self.words_per_diag {
                    let mut bits = self.mask[row + word];

                    while bits != 0 {
                        let block =
                            word * 64 + bits.trailing_zeros() as usize;
                        bits &= bits - 1;

                        if block >= self.blocks {
                            return Err(());
                        }

                        if self.block_counts[block] == 0 {
                            distinct += 1;
                        }

                        self.block_counts[block] += 1;
                    }
                }

                // Expire diagonals outside [d-w, d].
                let lower = d.saturating_sub(self.w);

                while tail <= head && self.touched[tail] < lower {
                    let expired = self.touched[tail];
                    let expired_row = expired * self.words_per_diag;

                    for word in 0..self.words_per_diag {
                        let mut remove = self.mask[expired_row + word];

                        while remove != 0 {
                            let block =
                                word * 64 + remove.trailing_zeros() as usize;
                            remove &= remove - 1;

                            if block >= self.blocks {
                                return Err(());
                            }

                            self.block_counts[block] =
                                self.block_counts[block]
                                    .checked_sub(1)
                                    .ok_or(())?;

                            if self.block_counts[block] == 0 {
                                distinct -= 1;
                            }
                        }
                    }

                    tail += 1;
                }

                // First passing diagonal is sufficient in decision-only mode.
                if distinct >= self.pstar {
                    let first_i64 = i64::try_from(d).map_err(|_| ())?;
                    let w_i64 = i64::try_from(self.w).map_err(|_| ())?;
                    let offset_i64 = i64::try_from(self.offset).map_err(|_| ())?;

                    let first_start = first_i64
                        .checked_sub(w_i64)
                        .and_then(|x| x.checked_sub(offset_i64))
                        .ok_or(())?;

                    let target_end =
                        i64::try_from(target.len()).map_err(|_| ())?;

                    return Ok(Some((first_start, target_end)));
                }
            }

            Ok(None)
        })();

        // Cleanup on both successful and ordinary error returns.
        for &d in &self.touched {
            let row = d * self.words_per_diag;
            self.mask[row..row + self.words_per_diag].fill(0);
        }

        self.touched.clear();
        self.mask_may_be_dirty = false;

        result
    }



    /// Conservative binned Stage-0 decision filter.
    ///
    /// Every exact diagonal interval of width w+1 is contained in
    /// R consecutive bins. Therefore, an exact Stage-0 passing
    /// interval must also pass this binned necessary-condition test.
    ///
    /// Binned rejection is sound. Binned passing windows proceed
    /// directly to exact Parasail verification.
    fn scan_band_binned_decision(
        &mut self,
        target: &[u8],
    ) -> Result<Option<(i64, i64)>, ()> {
        if target.len() < Q {
            return Ok(None);
        }

        let width = self.w.checked_add(1).ok_or(())?;
        let quotient = width / 16;

        // Same bin-width rule as the frozen V13 implementation.
        let b_shift = if quotient == 0 {
            0usize
        } else {
            (usize::BITS - 1 - quotient.leading_zeros()) as usize
        };

        let bin_width = 1usize
            .checked_shl(b_shift as u32)
            .ok_or(())?;

        let rounded_width = width
            .checked_add(bin_width - 1)
            .ok_or(())?;

        let r = (rounded_width / bin_width)
            .checked_add(1)
            .ok_or(())?;

        let max_diagonal = target.len()
            .checked_add(self.offset)
            .ok_or(())?;

        let nb = (max_diagonal >> b_shift)
            .checked_add(1)
            .ok_or(())?;

        let words = self.words_per_diag;

        if words == 0 || words > STAGE0_MAX_BLOCKS / 64 {
            return Err(());
        }

        let cells = nb.checked_mul(words).ok_or(())?;

        if self.binned_masks.len() < cells {
            self.binned_masks.resize(cells, 0);
        }

        if self.binned_prefix.len() < cells {
            self.binned_prefix.resize(cells, 0);
        }

        self.binned_masks[..cells].fill(0);

        // Construct exactly the same block masks in the same diagonal bins.
        let mut code = 0usize;

        for (i, &base) in target.iter().enumerate() {
            code = ((code << 2) | base as usize) & (KMER_CODES - 1);

            if i + 1 < Q {
                continue;
            }

            let pos = i + 1 - Q;

            for index in self.starts[code]..self.starts[code + 1] {
                let block = self.block_ids[index] as usize;

                if block >= self.blocks {
                    return Err(());
                }

                let shift = Q.checked_mul(block).ok_or(())?;

                let diagonal = pos
                    .checked_add(self.offset)
                    .and_then(|x| x.checked_sub(shift))
                    .ok_or(())?;

                if diagonal > max_diagonal {
                    return Err(());
                }

                let bin = diagonal >> b_shift;

                if bin >= nb {
                    return Err(());
                }

                let word = block / 64;

                if word >= words {
                    return Err(());
                }

                let cell = bin
                    .checked_mul(words)
                    .and_then(|x| x.checked_add(word))
                    .ok_or(())?;

                self.binned_masks[cell] |= 1u64 << (block % 64);
            }
        }

        let target_end = i64::try_from(target.len()).map_err(|_| ())?;

        // Preserve the exact original short-target union condition.
        if nb < r {
            let mut union = [0u64; STAGE0_MAX_BLOCKS / 64];

            for bin in 0..nb {
                let row = bin * words;

                for word in 0..words {
                    union[word] |= self.binned_masks[row + word];
                }
            }

            let mut distinct = 0usize;

            for word in 0..words {
                distinct += union[word].count_ones() as usize;
            }

            if distinct >= self.pstar {
                return Ok(Some((0, target_end)));
            }

            return Ok(None);
        }

        // Prefix OR is unchanged and is still calculated within R-bin groups.
        for i in 0..nb {
            let row = i * words;
            let reset = i % r == 0;

            for word in 0..words {
                let cell = row + word;

                self.binned_prefix[cell] = if reset {
                    self.binned_masks[cell]
                } else {
                    self.binned_masks[cell]
                        | self.binned_prefix[cell - words]
                };
            }
        }

        // Instead of storing every suffix row in a second large vector,
        // maintain only the current within-group suffix in local registers.
        let mut suffix = [0u64; STAGE0_MAX_BLOCKS / 64];

        // The reverse traversal calculates suffix[start] and immediately
        // checks suffix[start] | prefix[start + R - 1].
        for i in (0..nb).rev() {
            let row = i * words;

            let reset = i == nb - 1 || (i + 1) % r == 0;

            for word in 0..words {
                let cell = row + word;

                suffix[word] = if reset {
                    self.binned_masks[cell]
                } else {
                    self.binned_masks[cell] | suffix[word]
                };
            }

            if i <= nb - r {
                let last_row = (i + r - 1) * words;
                let mut distinct = 0usize;

                for word in 0..words {
                    let union =
                        suffix[word]
                        | self.binned_prefix[last_row + word];

                    distinct += union.count_ones() as usize;

                    if distinct >= self.pstar {
                        return Ok(Some((0, target_end)));
                    }
                }
            }
        }

        Ok(None)
    }


    /// Enumerate exact hits only after Stage 0 passes.
    /// Uses the query index built once for this query/threshold.
    fn collect_hits(
        &self,
        target: &[u8],
        out: &mut Vec<Hit>,
    ) -> Result<(), ()> {
        out.clear();

        if target.len() < Q {
            return Ok(());
        }

        let mut code = 0usize;

        for (i, &base) in target.iter().enumerate() {
            code = ((code << 2) | base as usize) & (KMER_CODES - 1);

            if i + 1 < Q {
                continue;
            }

            let pos = i + 1 - Q;

            for index in self.starts[code]..self.starts[code + 1] {
                let block = self.block_ids[index] as usize;
                out.push(Hit::new(block, pos));
            }
        }

        // Target-position-first enumeration is not in DP order.
        // Restore the exact V7-B ordering.
        out.sort_unstable_by_key(|h| (h.block, h.pos));

        debug_assert!(
            out.windows(2).all(|p| {
                (p[0].block, p[0].pos) < (p[1].block, p[1].pos)
            }),
            "Stage-0 hit collection must produce sorted unique hits"
        );

        Ok(())
    }

    /// Diagnostic collector: keep exact 8-mer hits whose shifted
    /// diagonal belongs to at least one passing Stage-0 interval.
    ///
    /// The original collect_hits() remains unchanged and continues
    /// to enumerate the complete exact hit set.
    fn collect_hits_restricted(
        &self,
        target: &[u8],
        out: &mut Vec<Hit>,
    ) -> Result<(), ()> {
        out.clear();

        if target.len() < Q {
            return Ok(());
        }

        let expected_len = target
            .len()
            .checked_add(self.offset)
            .and_then(|x| x.checked_add(1))
            .ok_or(())?;

        if self.keep_diag.len() != expected_len {
            return Err(());
        }

        let mut code = 0usize;

        for (i, &base) in target.iter().enumerate() {
            code = ((code << 2) | base as usize) & (KMER_CODES - 1);

            if i + 1 < Q {
                continue;
            }

            let pos = i + 1 - Q;
            let begin = self.starts[code];
            let end = self.starts[code + 1];

            for index in begin..end {
                let block = self.block_ids[index] as usize;
                let block_shift = Q.checked_mul(block).ok_or(())?;

                let shifted_diag = pos
                    .checked_add(self.offset)
                    .and_then(|x| x.checked_sub(block_shift))
                    .ok_or(())?;

                if shifted_diag >= self.keep_diag.len() {
                    return Err(());
                }

                if self.keep_diag[shifted_diag] != 0 {
                    out.push(Hit::new(block, pos));
                }
            }
        }

        out.sort_unstable_by_key(|h| (h.block, h.pos));

        debug_assert!(
            out.windows(2).all(|p| {
                (p[0].block, p[0].pos) < (p[1].block, p[1].pos)
            }),
            "restricted Stage-0 hits must be sorted and unique"
        );

        Ok(())
    }


    /// Collect hits using the sparse scan's generation-stamped union.
    fn collect_hits_restricted_sparse(
        &self,
        target: &[u8],
        out: &mut Vec<Hit>,
    ) -> Result<(), ()> {
        out.clear();

        if target.len() < Q {
            return Ok(());
        }

        if self.sparse_epoch == 0 {
            return Err(());
        }

        let expected_len = target.len()
            .checked_add(self.offset)
            .and_then(|x| x.checked_add(1))
            .ok_or(())?;

        if self.sparse_keep.len() < expected_len {
            return Err(());
        }

        let mut code = 0usize;

        for (i, &base) in target.iter().enumerate() {
            code = ((code << 2) | base as usize) & (KMER_CODES - 1);

            if i + 1 < Q {
                continue;
            }

            let pos = i + 1 - Q;

            for index in self.starts[code]..self.starts[code + 1] {
                let block = self.block_ids[index] as usize;
                let shift = Q.checked_mul(block).ok_or(())?;

                let diagonal = pos
                    .checked_add(self.offset)
                    .and_then(|x| x.checked_sub(shift))
                    .ok_or(())?;

                if diagonal >= expected_len {
                    return Err(());
                }

                if self.sparse_keep[diagonal] == self.sparse_epoch {
                    out.push(Hit::new(block, pos));
                }
            }
        }

        out.sort_unstable_by_key(|h| (h.block, h.pos));

        debug_assert!(
            out.windows(2).all(|p| {
                (p[0].block, p[0].pos) < (p[1].block, p[1].pos)
            }),
            "sparse restricted hits must be sorted and unique"
        );

        Ok(())
    }


}

fn smith_waterman(query: &[u8], target: &[u8]) -> i64 {
    let mut previous = vec![0i64; target.len() + 1];
    let mut current = vec![0i64; target.len() + 1];
    let mut best = 0i64;

    for &query_base in query {
        current[0] = 0;
        for j in 1..=target.len() {
            let substitution = if query_base == target[j - 1] { 2 } else { -3 };
            current[j] = 0
                .max(previous[j - 1] + substitution)
                .max(previous[j] - 4)
                .max(current[j - 1] - 4);
            best = best.max(current[j]);
        }
        std::mem::swap(&mut previous, &mut current);
    }
    best
}

fn encoded_to_ascii(sequence: &[u8]) -> Result<Vec<u8>, String> {
    let mut out = Vec::with_capacity(sequence.len());

    for (index, &base) in sequence.iter().enumerate() {
        let ascii = match base {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            3 => b'T',
            _ => {
                return Err(format!(
                    "invalid encoded DNA base {} at position {}",
                    base, index
                ));
            }
        };
        out.push(ascii);
    }

    Ok(out)
}

#[derive(Clone, Copy)]
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        if n == 0 { 0 } else { (self.next() as usize) % n }
    }
}

fn all_binary_sequences(n: usize) -> Vec<Vec<u8>> {
    (0..(1usize << n))
        .map(|mask| (0..n).map(|i| ((mask >> i) & 1) as u8).collect())
        .collect()
}

// A deterministic exhaustive 2-block panel: all 256 binary 8-mers
// form 256 queries with complementary second blocks (65,536 pair comparisons).
fn binary_two_block_sequences() -> Vec<Vec<u8>> {
    let words = all_binary_sequences(Q);
    let mut sequences = Vec::with_capacity(words.len());
    for left in &words {
        let mut sequence = Vec::with_capacity(2 * Q);
        sequence.extend_from_slice(left);
        sequence.extend(left.iter().map(|base| 1u8 - *base));
        sequences.push(sequence);
    }
    sequences
}

fn test_gamma_reach_bound() -> u64 {
    let mut checks = 0u64;
    for m in 0..=100usize {
        for delta in -400i64..=400 {
            let g = gamma(m, delta);
            let lower = 4 * (m as i64).max(delta.abs());
            assert!(g >= lower, "gamma bound failed m={m}, delta={delta}, gamma={g}");
            checks += 1;
        }
    }
    checks
}


fn test_gamma_current_model_equivalence() -> u64 {
    let mut checks = 0u64;
    for m in 0..=100usize {
        for delta in -400i64..=400 {
            let weighted = gamma(m, delta);
            let generalized =
                weighted_bridge::weighted_bridge_loss_lower_bound(
                    m, delta, 5, 6, 4
                ).unwrap();
            assert_eq!(weighted, generalized,
                "specialized gamma differs from generalized theorem");
            let mm = m as i64;
            let original = (5 * mm - delta).max(4 * delta).max(-6 * delta);
            assert_eq!(weighted, original,
                "weighted bridge/current formula mismatch m={m} delta={delta}");
            checks += 1;
        }
    }
    checks
}

fn test_abstract_hit_sets() -> (u64, u64, u64) {
    let mut rng = Rng(0xB0_0D_ED_2026_1210);
    let mut set_count = 0u64;
    let mut hit_count = 0u64;
    let mut decision_count = 0u64;

    for case in 0..10_000usize {
        let blocks = 1 + rng.below(50);
        let target_span = Q + rng.below(500);
        let desired = rng.below(1 + (blocks * 8).min(300));
        let mut set = BTreeSet::new();
        for _ in 0..desired {
            set.insert((rng.below(blocks), rng.below(target_span)));
        }
        if case % 4 == 0 {
            for k in 0..blocks.min(20) {
                set.insert((k, (Q * k).saturating_sub(case % (Q - 1))));
            }
        }
        if case % 7 == 0 {
            for k in 0..blocks.min(20) {
                set.insert((k, 100 + 7 * k));
                set.insert((k, 200 + 3 * k));
            }
        }

        let hits: Vec<Hit> = set.into_iter().map(|(k, p)| Hit::new(k, p)).collect();
        let residual = case % Q;
        let (reference, _) = quadratic_min_cost(&hits, blocks, residual);
        hit_count += hits.len() as u64;

        for _ in 0..4 {
            let slack = rng.below(401) as i64;
            let expected = reference.map_or(false, |cost| cost <= slack);
            let (observed, _) = bounded_has_chain(&hits, blocks, residual, slack);
            assert_eq!(observed, expected,
                "abstract hit-set mismatch case={case}, blocks={blocks}, slack={slack}, ref={reference:?}, hits={hits:?}");
            decision_count += 1;
        }
        set_count += 1;
    }
    (set_count, hit_count, decision_count)
}

fn test_exhaustive_binary_sw() -> (u64, u64, u64) {
    let mut pairs = 0u64;
    let mut thresholds = 0u64;
    let mut maximum_hits = 0u64;

    for n in Q..=Q + 1 {
        let sequences = all_binary_sequences(n);
        for query in &sequences {
            for target in &sequences {
                let score = smith_waterman(query, target);
                let blocks = query.len() / Q;
                let residual = query.len() % Q;
                let hits = exact_hits(query, target);
                maximum_hits = maximum_hits.max(hits.len() as u64);
                let (reference, _) = quadratic_min_cost(&hits, blocks, residual);

                for threshold in 1..=score {
                    let slack = checked_threshold_slack(query.len(), threshold)
                        .expect("test threshold slack must be representable");
                    let expected = reference.map_or(false, |cost| cost <= slack);
                    let (observed, _) = bounded_has_chain_sorted(&hits, blocks, residual, slack);
                    assert_eq!(observed, expected,
                        "SW-chain decision mismatch query={query:?}, target={target:?}, threshold={threshold}");

                    let rejects = slack < kill_cost(blocks, residual) && !observed;
                    assert!(!rejects || score < threshold,
                        "FALSE REJECTION: score={score}, threshold={threshold}, slack={slack}");
                    thresholds += 1;
                }
                pairs += 1;
            }
        }
    }
    (pairs, thresholds, maximum_hits)
}


fn stage0_brute_band_pass(
    hits: &[Hit],
    blocks: usize,
    w: usize,
    pstar: usize,
) -> bool {
    let mut ends: Vec<i64> = hits.iter().map(|h| h.diag).collect();
    ends.sort_unstable();
    ends.dedup();

    for &end in &ends {
        let lower = end - w as i64;
        let mut seen = vec![false; blocks];
        let mut distinct = 0usize;

        for hit in hits {
            if hit.diag >= lower && hit.diag <= end && !seen[hit.block] {
                seen[hit.block] = true;
                distinct += 1;
            }
        }

        if distinct >= pstar {
            return true;
        }
    }

    false
}


// Exhaustive two-block Q8 query-target panel (256 sequences).
// Every Stage-0 rejection must agree with the exact O(H^2)
// minimum-chain recurrence and must be below the SW threshold.
fn test_stage0_exhaustive_binary() -> (u64, u64, u64, u64) {
    let mut pairs = 0u64;
    let mut checks = 0u64;
    let mut rejects = 0u64;
    let mut fallback_pairs = 0u64;
    let mut full_dp_scratch = BoundedScratch::default();
    let mut restricted_dp_scratch = BoundedScratch::default();

    let sequences = binary_two_block_sequences();
    let n = 2 * Q;
    let blocks = 2usize;
    let residual = 0usize;
    let kill = kill_cost(blocks, residual);

        for query in &sequences {
            let mut filters: Vec<(i64, Stage0Index)> = Vec::new();

            for slack in 0..kill {
                if let Some(stage0) = Stage0Index::new(query, slack) {
                    filters.push((slack, stage0));
                }
            }

            for target in &sequences {
                pairs += 1;

                if filters.is_empty() {
                    fallback_pairs += 1;
                    continue;
                }

                let hits = exact_hits(query, target);
                let (reference_cost, _) =
                    quadratic_min_cost(&hits, blocks, residual);

                let score = smith_waterman(query, target);

                for (slack, stage0) in filters.iter_mut() {
                    let band = stage0
                        .scan_band(target)
                        .expect("Stage-0 scan unexpectedly unavailable");
                    let binned_band = stage0
                        .scan_band_binned_decision(target)
                        .expect("binned Stage-0 scan unexpectedly unavailable");
                    assert!(
                        band.is_none() || binned_band.is_some(),
                        "binned Stage-0 rejected a dense Stage-0 passing target"
                    );

                    let reference_survives =
                        reference_cost.map_or(false, |cost| cost <= *slack);

                    let threshold = 2 * n as i64 - *slack;

                    if reference_survives && band.is_none() {
                        panic!(
                            "Stage-0 false rejection: n={n}, slack={slack}, \
                             query={query:?}, target={target:?}, cost={reference_cost:?}"
                        );
                    }

                    if binned_band.is_none() && score >= threshold {
                        panic!(
                            "BINNED Stage-0 false rejection: n={n}, slack={slack}, \
                             score={score}, threshold={threshold}"
                        );
                    }

                    if band.is_none() {
                        rejects += 1;

                        if reference_survives {
                            panic!("Stage-0 rejection contradicts O(H^2) reference");
                        }

                        if score >= threshold {
                            panic!(
                                "Stage-0 rejection contradicts Smith-Waterman: \
                                 n={n}, slack={slack}, score={score}, threshold={threshold}"
                            );
                        }
                    } else {
                        let mut collected = Vec::new();
                        stage0.collect_hits(target, &mut collected)
                            .expect("Stage-0 hit collection failed");

                        assert_eq!(
                            collected,
                            hits,
                            "Stage-0 hit collection differs from exact_hits"
                        );
                    }

                    let mut restricted = Vec::new();
                    stage0.collect_hits_restricted(target, &mut restricted)
                        .expect("restricted Stage-0 hit collection failed");

                    assert!(
                        restricted.iter().all(|h| hits.binary_search(h).is_ok()),
                        "restricted collector produced a non-exact hit"
                    );

                    let full_dp = bounded_has_chain_sorted_with_scratch(
                        &hits, blocks, residual, *slack,
                        &mut full_dp_scratch
                    ).0;

                    let restricted_dp = bounded_has_chain_sorted_with_scratch(
                        &restricted, blocks, residual, *slack,
                        &mut restricted_dp_scratch
                    ).0;

                    assert_eq!(
                        full_dp,
                        reference_survives,
                        "full-hit bounded DP differs from O(H^2) reference"
                    );

                    assert_eq!(
                        restricted_dp,
                        reference_survives,
                        "restricted-hit DP differs from O(H^2) reference"
                    );

                    checks += 1;
                }
            }
        }

    (pairs, checks, rejects, fallback_pairs)
}


// Randomized tests with more than two query blocks. Compare the
// bit-mask scan to a straightforward explicit diagonal-band count.
fn test_stage0_randomized() -> u64 {
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let mut checks = 0u64;
    let mut full_dp_scratch = BoundedScratch::default();
    let mut restricted_dp_scratch = BoundedScratch::default();

    let slack_values = [
        0i64, 1, 2, 3, 4, 5, 7, 8, 11, 12, 15, 16, 19, 20, 23, 24, 27, 28
    ];

    for case_index in 0..1500 {
        let lengths = [16usize, 17, 23, 24, 31, 32, 39, 40, 47, 48, 63, 64];
        let query_len = lengths[rng.below(lengths.len())];
        let target_len = query_len + rng.below(65);

        let query: Vec<u8> = (0..query_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        let target: Vec<u8> = (0..target_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        let blocks = query.len() / Q;
        let residual = query.len() % Q;
        let kill = kill_cost(blocks, residual);

        let hits = exact_hits(&query, &target);
        let (reference_cost, _) =
            quadratic_min_cost(&hits, blocks, residual);
        let score = smith_waterman(&query, &target);

        for &slack in &slack_values {
            if slack >= kill {
                continue;
            }

            let mut stage0 = match Stage0Index::new(&query, slack) {
                Some(value) => value,
                None => continue,
            };

            let band = stage0.scan_band(&target)
                .expect("randomized Stage-0 scan unavailable");
            let binned_band = stage0.scan_band_binned_decision(&target)
                .expect("randomized binned Stage-0 scan unavailable");

            let brute = stage0_brute_band_pass(
                &hits,
                blocks,
                stage0.w,
                stage0.pstar,
            );

            assert_eq!(
                band.is_some(),
                brute,
                "Stage-0 bit-mask scan differs from brute band count: case={case_index}, slack={slack}"
            );

            let reference_survives =
                reference_cost.map_or(false, |cost| cost <= slack);

            assert!(
                !reference_survives || band.is_some(),
                "Stage-0 rejected randomized reference survivor"
            );
            assert!(
                !band.is_some() || binned_band.is_some(),
                "binned Stage-0 rejected randomized dense-stage survivor"
            );
            if binned_band.is_none() {
                assert!(
                    score < 2 * query_len as i64 - slack,
                    "BINNED Stage-0 FALSE REJECTION: case={case_index}, slack={slack}, score={score}"
                );
            }

            if band.is_some() {
                let mut collected = Vec::new();

                stage0.collect_hits(&target, &mut collected)
                    .expect("randomized hit collection failed");

                assert_eq!(
                    collected,
                    hits,
                    "randomized Stage-0 hit collection mismatch"
                );
            }

            let mut restricted = Vec::new();
            stage0.collect_hits_restricted(&target, &mut restricted)
                .expect("randomized restricted hit collection failed");

            assert!(
                restricted.iter().all(|h| hits.binary_search(h).is_ok()),
                "randomized restricted collector produced a non-exact hit"
            );

            let full_dp = bounded_has_chain_sorted_with_scratch(
                &hits, blocks, residual, slack,
                &mut full_dp_scratch
            ).0;

            let restricted_dp = bounded_has_chain_sorted_with_scratch(
                &restricted, blocks, residual, slack,
                &mut restricted_dp_scratch
            ).0;

            assert_eq!(
                full_dp,
                reference_survives,
                "randomized full-hit DP differs from O(H^2) reference"
            );

            assert_eq!(
                restricted_dp,
                reference_survives,
                "randomized restricted-hit DP differs from O(H^2) reference"
            );

            checks += 1;
        }
    }

    checks
}


// Deliberately mutate pstar to pstar+1. The test must detect
// that this incorrect threshold rejects a chain that the exact
// O(H^2) recurrence says can survive.
fn test_stage0_pstar_mutation() {
    let mut query = vec![0u8; Q]; // first block: AAAAAAAA
    query.extend(vec![1u8; Q]);   // second block: CCCCCCCC
    let target = vec![0u8; Q];   // only the first 8-mer is present
    let slack = 2i64;

    let mut correct = Stage0Index::new(&query, slack)
        .expect("correct Stage-0 configuration should be eligible");

    let correct_band = correct.scan_band(&target)
        .expect("correct Stage-0 scan should complete");

    assert!(
        correct_band.is_some(),
        "correct pstar unexpectedly rejected mutation fixture"
    );

    let hits = exact_hits(&query, &target);
    let (reference_cost, _) = quadratic_min_cost(&hits, 2, 0);

    assert!(
        reference_cost.map_or(false, |cost| cost <= slack),
        "mutation fixture does not survive the exact chain reference"
    );

    let mut mutated = Stage0Index::new(&query, slack)
        .expect("mutated Stage-0 configuration should be eligible");

    mutated.pstar += 1;

    let mutant_band = mutated.scan_band(&target)
        .expect("mutated Stage-0 scan should complete");

    assert!(
        mutant_band.is_none(),
        "mutation test failed: pstar+1 did not reject the fixture"
    );

    // The fixture is a reference-surviving chain, so mutant rejection
    // is demonstrably a false rejection.
    println!(
        "PASS Stage-0 mutation guard: pstar+1 rejects a reference-surviving fixture"
    );
}



fn assert_piecewise_certificate_case(
    query: &[u8],
    target: &[u8],
    piece_len: usize,
    context: &str,
) {
    let bounds = piecewise_chain_lower_bounds(
        query,
        target,
        piece_len,
    );

    let full_score = smith_waterman(query, target);
    let full_max_score = checked_threshold_slack(query.len(), 0)
        .expect("test query length must fit score-loss arithmetic");
    let full_loss = full_max_score.checked_sub(full_score)
        .expect("test full-alignment score-loss arithmetic overflow or invalid score");

    let mut total_bound = 0i64;
    let mut sum_piece_losses = 0i64;

    let pieces: Vec<&[u8]> = query.chunks(piece_len).collect();

    assert_eq!(
        bounds.len(),
        pieces.len(),
        "piece count mismatch: {context}"
    );

    for (index, (piece, &bound)) in
        pieces.iter().zip(bounds.iter()).enumerate()
    {
        let piece_score = smith_waterman(piece, target);
        let piece_max_score = checked_threshold_slack(piece.len(), 0)
            .expect("test piece length must fit score-loss arithmetic");
        let piece_loss = piece_max_score.checked_sub(piece_score)
            .expect("test piece score-loss arithmetic overflow or invalid score");

        assert!(
            bound >= 0 && bound <= piece_loss,
            "PIECE CERTIFICATE FAILURE: {context}, \
             piece={index}, bound={bound}, piece_loss={piece_loss}, \
             query={query:?}, target={target:?}"
        );

        total_bound = total_bound.checked_add(bound)
            .expect("piecewise certificate sum overflow");

        sum_piece_losses = sum_piece_losses.checked_add(piece_loss)
            .expect("piecewise loss sum overflow");
    }

    // Independent local alignments cannot have a lower combined
    // score than the corresponding slices of one complete alignment.
    assert!(
        sum_piece_losses <= full_loss,
        "PIECE LOSS ADDITIVITY FAILURE: {context}, \
         piece_losses={sum_piece_losses}, full_loss={full_loss}, \
         score={full_score}"
    );

    // Main necessary-condition certificate.
    assert!(
        total_bound <= full_loss,
        "PIECEWISE LOWER-BOUND FAILURE: {context}, \
         bound={total_bound}, loss={full_loss}, \
         score={full_score}, query={query:?}, target={target:?}"
    );

    // Verify that every tested threshold rejection is safe.
    let maximum_loss = full_max_score;
    let budgets = [
        0,
        full_loss / 2,
        full_loss,
        maximum_loss,
    ];

    for slack in budgets {
        if total_bound > slack {
            let threshold = maximum_loss.checked_sub(slack)
                .expect("test threshold arithmetic overflow");

            assert!(
                full_score < threshold,
                "PIECEWISE FALSE REJECTION: {context}, \
                 bound={total_bound}, slack={slack}, \
                 score={full_score}, threshold={threshold}"
            );
        }
    }
}


fn run_piecewise_certificate_tests() {
    println!("RGEA V14 8-MER PIECEWISE CERTIFICATE TESTS");

    let mut exhaustive_checks = 0u64;

    // Exhaustive binary DNA, including partitions that cross
    // different numbers of complete 8-mer blocks.
    for n in Q..=Q + 1 {
        let sequences = all_binary_sequences(n);

        for query in &sequences {
            for target in &sequences {
                for piece_len in [Q, 2 * Q, 3 * Q] {
                    assert_piecewise_certificate_case(
                        query,
                        target,
                        piece_len,
                        "exhaustive binary DNA",
                    );
                    exhaustive_checks += 1;
                }
            }
        }

        println!(
            "PASS exhaustive binary query length {n}: {} cases",
            sequences.len() * sequences.len() * 3
        );
    }

    println!(
        "PASS exhaustive piecewise certificate: {exhaustive_checks} cases"
    );

    // Random DNA, variable target lengths, embedded matches,
    // substitutions, insertions, and deletions.
    let mut rng = Rng(0xA17E_2026_1214_200);

    let mut random_checks = 0u64;
    let mut indel_cases = 0u64;
    let mut embedded_cases = 0u64;

    for case_index in 0..2_000usize {
        let query_len = if case_index % 100 == 0 {
            1000usize
        } else if case_index % 20 == 0 {
            400usize
        } else {
            [16usize, 32, 64, 100, 200][rng.below(5)]
        };

        let piece_len = if query_len >= 400 {
            200
        } else if query_len >= 200 {
            40
        } else if query_len >= 100 {
            24
        } else if query_len >= 64 {
            16
        } else {
            8
        };

        let query: Vec<u8> = (0..query_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        let target_len = query_len + rng.below(81);

        let mut target: Vec<u8> = (0..target_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        match case_index % 4 {
            0 => {
                // Embedded query with controlled substitutions.
                let pos = rng.below(target_len - query_len + 1);

                target[pos..pos + query_len]
                    .copy_from_slice(&query);

                for i in (17..query_len).step_by(29) {
                    target[pos + i] =
                        (target[pos + i] + 1) & 3;
                }

                embedded_cases += 1;
            }

            1 => {
                // Indel-rich target constructed from the query.
                let mut edited = Vec::with_capacity(query_len + 40);

                for _ in 0..5 {
                    edited.push(rng.below(4) as u8);
                }

                for (i, &base) in query.iter().enumerate() {
                    if i % 43 == 0 {
                        edited.push(rng.below(4) as u8);
                    }

                    if i % 61 == 0 {
                        continue;
                    }

                    let emitted = if i % 29 == 0 {
                        (base + 1) & 3
                    } else {
                        base
                    };

                    edited.push(emitted);

                    if i % 47 == 0 {
                        edited.push(rng.below(4) as u8);
                    }
                }

                for _ in 0..5 {
                    edited.push(rng.below(4) as u8);
                }

                target = edited;
                indel_cases += 1;
            }

            _ => {
                // Unrelated random target.
            }
        }

        assert_piecewise_certificate_case(
            &query,
            &target,
            piece_len,
            &format!("random case {case_index}"),
        );

        random_checks += 1;
    }

    println!(
        "PASS randomized DNA piecewise certificates: {random_checks} cases"
    );
    println!("Embedded-match cases: {embedded_cases}");
    println!("Insertion/deletion cases: {indel_cases}");

    println!(
        "RESULT: PASS — piecewise chain certificates never exceeded \
         the exact Smith-Waterman loss in tested cases."
    );
}


fn run_self_tests() {
    println!("RGEA V14 8-MER BOUNDED CHAIN DP — SELF TEST");
    test_fast_fasta_parser();
    println!("PASS FASTA parser compatibility fixtures (case, whitespace, CRLF, preamble, invalid and empty records)");

    let mut gamma_fast_checks = 0usize;

    for m in 0..=49usize {
        for delta in -2192i64..=2192i64 {
            assert_eq!(
                gamma_fast(5 * m as i64, delta),
                gamma(m, delta),
                "gamma_fast mismatch: m={m}, delta={delta}"
            );
            gamma_fast_checks += 1;
        }
    }

    println!(
        "PASS V7-B specialized i64 gamma equivalence: {} checks",
        gamma_fast_checks
    );
    println!("Scoring: match +2, mismatch -3, linear gap -4; q=8");
    println!("Reference: exact O(H^2) minimum-chain recurrence");
    println!("Candidate: exact slack-bounded search; specialized i64 bridge; reusable scratch buffers");

    let start = Instant::now();
    let reach_checks = test_gamma_reach_bound();
    println!("PASS weighted-module gamma reach bound: {reach_checks} (m,delta) checks");
    let current_model_checks = test_gamma_current_model_equivalence();
    println!("PASS generalized-module/current three-plane equivalence: {current_model_checks} checks");

    let (sets, hits, decisions) = test_abstract_hit_sets();
    println!("PASS abstract hit sets: {sets} sets, {hits} hits, {decisions} threshold decisions");

    let (pairs, thresholds, max_hits) = test_exhaustive_binary_sw();
    println!("PASS exhaustive binary DNA: {pairs} query-target pairs, {thresholds} qualifying thresholds, max hits/window={max_hits}");

    let (s0_pairs, s0_checks, s0_rejects, s0_fallback) =
        test_stage0_exhaustive_binary();
    println!(
        "PASS Stage-0 exhaustive binary DNA: {s0_pairs} pairs, {s0_checks} active threshold checks, {s0_rejects} Stage-0 rejects, {s0_fallback} fallback pairs"
    );

    let random_checks = test_stage0_randomized();
    println!(
        "PASS Stage-0 randomized band/reference/collector checks: {random_checks}"
    );

    test_stage0_pstar_mutation();

    println!("RESULT: PASS — V7-B and Stage-0 differential tests passed.");
    println!("Elapsed: {:.3}s", start.elapsed().as_secs_f64());
}

fn parse_fasta(path: &str) -> Result<Vec<Vec<u8>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    parse_fasta_text(path, &text)
}

// Flat target storage avoids one heap allocation per FASTA record. The packed
// cache stores two bits per nucleotide on disk, then expands once into this
// contiguous representation for the existing exact Q8 implementation.
struct FlatTargets {
    bases: Vec<u8>,
    offsets: Vec<usize>,
}

impl FlatTargets {
    fn from_records(records: Vec<Vec<u8>>) -> Result<Self, String> {
        let mut total = 0usize;
        for record in &records {
            total = total.checked_add(record.len())
                .ok_or_else(|| "target base count overflow".to_string())?;
        }
        let mut bases = Vec::with_capacity(total);
        let mut offsets = Vec::with_capacity(records.len() + 1);
        offsets.push(0);
        for record in records {
            if record.is_empty() {
                continue;
            }
            bases.extend_from_slice(&record);
            offsets.push(bases.len());
        }
        if offsets.len() < 2 {
            return Err("no nonempty target records".to_string());
        }
        Ok(Self { bases, offsets })
    }

    fn len(&self) -> usize { self.offsets.len() - 1 }
    fn is_empty(&self) -> bool { self.len() == 0 }
    fn total_bases(&self) -> usize { self.bases.len() }
    fn get(&self, index: usize) -> Option<&[u8]> {
        if index >= self.len() { None } else { Some(&self.bases[self.offsets[index]..self.offsets[index + 1]]) }
    }

    fn truncate(&mut self, records: usize) {
        if records < self.len() {
            self.offsets.truncate(records + 1);
            let keep = *self.offsets.last().unwrap_or(&0);
            self.bases.truncate(keep);
        }
    }

    fn iter(&self) -> impl Iterator<Item = &[u8]> {
        self.offsets.windows(2)
            .map(move |pair| &self.bases[pair[0]..pair[1]])
    }
}

impl std::ops::Index<usize> for FlatTargets {
    type Output = [u8];
    fn index(&self, index: usize) -> &Self::Output {
        &self.bases[self.offsets[index]..self.offsets[index + 1]]
    }
}

const PACKED_CACHE_MAGIC: &[u8; 8] = b"RGEAQ8P1";
// Version 2 adds a SHA-256 fingerprint of the exact source FASTA bytes.
// Version-1 cache files are intentionally rejected and must be rebuilt.
const PACKED_CACHE_VERSION: u32 = 2;

#[derive(Clone, Debug, PartialEq, Eq)]
struct PackedSourceIdentity {
    canonical_path: String,
    source_len: u64,
    modified_secs: u64,
    modified_nanos: u32,
    source_sha256: [u8; 32],
}

// Small streaming SHA-256 implementation so cache identity does not require
// loading a potentially very large FASTA into a second in-memory buffer or
// adding a third-party crate to the frozen project's dependency graph.
struct Sha256 {
    state: [u32; 8],
    buffer: [u8; 64],
    buffer_len: usize,
    total_len: u64,
}

impl Sha256 {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5,
        0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
        0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
        0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
        0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3,
        0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5,
        0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];

    fn new() -> Self {
        Self {
            state: [
                0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
            ],
            buffer: [0; 64],
            buffer_len: 0,
            total_len: 0,
        }
    }

    fn update(&mut self, mut input: &[u8]) -> Result<(), String> {
        let input_len = u64::try_from(input.len())
            .map_err(|_| "SHA-256 input chunk length exceeds u64".to_string())?;
        self.total_len = self.total_len.checked_add(input_len)
            .ok_or_else(|| "SHA-256 input length overflow".to_string())?;

        if self.buffer_len != 0 {
            let take = (64 - self.buffer_len).min(input.len());
            self.buffer[self.buffer_len..self.buffer_len + take]
                .copy_from_slice(&input[..take]);
            self.buffer_len += take;
            input = &input[take..];
            if self.buffer_len == 64 {
                let block = self.buffer;
                self.compress(&block);
                self.buffer_len = 0;
            }
        }

        while input.len() >= 64 {
            let block: &[u8; 64] = input[..64]
                .try_into()
                .map_err(|_| "invalid SHA-256 block length".to_string())?;
            self.compress(block);
            input = &input[64..];
        }

        if !input.is_empty() {
            self.buffer[..input.len()].copy_from_slice(input);
            self.buffer_len = input.len();
        }
        Ok(())
    }

    fn compress(&mut self, block: &[u8; 64]) {
        let mut w = [0u32; 64];
        for (i, chunk) in block.chunks_exact(4).take(16).enumerate() {
            w[i] = u32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7)
                ^ w[i - 15].rotate_right(18)
                ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17)
                ^ w[i - 2].rotate_right(19)
                ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }

        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = self.state;
        for i in 0..64 {
            let big1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let choose = (e & f) ^ ((!e) & g);
            let t1 = h
                .wrapping_add(big1)
                .wrapping_add(choose)
                .wrapping_add(Self::K[i])
                .wrapping_add(w[i]);
            let big0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let majority = (a & b) ^ (a & c) ^ (b & c);
            let t2 = big0.wrapping_add(majority);

            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }

        self.state[0] = self.state[0].wrapping_add(a);
        self.state[1] = self.state[1].wrapping_add(b);
        self.state[2] = self.state[2].wrapping_add(c);
        self.state[3] = self.state[3].wrapping_add(d);
        self.state[4] = self.state[4].wrapping_add(e);
        self.state[5] = self.state[5].wrapping_add(f);
        self.state[6] = self.state[6].wrapping_add(g);
        self.state[7] = self.state[7].wrapping_add(h);
    }

    fn finalize(mut self) -> Result<[u8; 32], String> {
        let bit_len = self.total_len.checked_mul(8)
            .ok_or_else(|| "SHA-256 bit length overflow".to_string())?;

        self.buffer[self.buffer_len] = 0x80;
        self.buffer_len += 1;

        if self.buffer_len > 56 {
            self.buffer[self.buffer_len..].fill(0);
            let block = self.buffer;
            self.compress(&block);
            self.buffer = [0; 64];
            self.buffer_len = 0;
        } else {
            self.buffer[self.buffer_len..56].fill(0);
        }

        self.buffer[56..64].copy_from_slice(&bit_len.to_be_bytes());
        let block = self.buffer;
        self.compress(&block);

        let mut digest = [0u8; 32];
        for (i, word) in self.state.iter().enumerate() {
            digest[i * 4..i * 4 + 4].copy_from_slice(&word.to_be_bytes());
        }
        Ok(digest)
    }
}

fn sha256_bytes(input: &[u8]) -> Result<[u8; 32], String> {
    let mut hasher = Sha256::new();
    hasher.update(input)?;
    hasher.finalize()
}

fn sha256_file(path: &Path) -> Result<[u8; 32], String> {
    let mut file = File::open(path)
        .map_err(|e| format!("cannot open FASTA for SHA-256 {}: {e}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let count = file.read(&mut buffer)
            .map_err(|e| format!("cannot read FASTA for SHA-256 {}: {e}", path.display()))?;
        if count == 0 { break; }
        hasher.update(&buffer[..count])?;
    }
    hasher.finalize()
}

fn packed_source_identity(path: &str) -> Result<PackedSourceIdentity, String> {
    let canonical = Path::new(path).canonicalize()
        .map_err(|e| format!("cannot canonicalize FASTA path {path}: {e}"))?;
    let before = fs::metadata(&canonical)
        .map_err(|e| format!("cannot stat FASTA path {}: {e}", canonical.display()))?;
    let modified_before = before.modified()
        .map_err(|e| format!("cannot read FASTA modification time: {e}"))?;
    let since_epoch = modified_before.duration_since(UNIX_EPOCH)
        .map_err(|e| format!("FASTA modification time predates Unix epoch: {e}"))?;
    let source_sha256 = sha256_file(&canonical)?;
    let after = fs::metadata(&canonical)
        .map_err(|e| format!("cannot restat FASTA path {}: {e}", canonical.display()))?;
    let modified_after = after.modified()
        .map_err(|e| format!("cannot reread FASTA modification time: {e}"))?;
    if before.len() != after.len() || modified_before != modified_after {
        return Err(format!("FASTA changed while its cache identity was being computed: {}", canonical.display()));
    }
    Ok(PackedSourceIdentity {
        canonical_path: canonical.to_string_lossy().into_owned(),
        source_len: after.len(),
        modified_secs: since_epoch.as_secs(),
        modified_nanos: since_epoch.subsec_nanos(),
        source_sha256,
    })
}

fn validate_mmap_slice_len(len: usize) -> Result<(), String> {
    if len == 0 {
        return Err("cannot mmap empty cache file".to_string());
    }
    if len > isize::MAX as usize {
        return Err(format!("mmap cache length {len} exceeds Rust slice limit {}", isize::MAX));
    }
    Ok(())
}

fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut hash = 0xcbf29ce484222325u64;
    for &byte in bytes {
        hash ^= byte as u64;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}

fn packed_cache_hash(path: &str) -> u64 {
    // FNV-1a is used only to select a cache filename. The full canonical path
    // and source metadata are also stored and checked inside the cache.
    fnv1a64(path.as_bytes())
}

fn packed_cache_path(source_path: &str, cache_dir: &str) -> Result<std::path::PathBuf, String> {
    // The path hash only chooses a stable per-source cache filename. Freshness
    // is determined by the SHA-256 fingerprint stored in and checked from the
    // version-2 cache header, not by this non-cryptographic filename hash.
    let canonical = Path::new(source_path).canonicalize()
        .map_err(|e| format!("cannot canonicalize FASTA path {source_path}: {e}"))?;
    let canonical = canonical.to_string_lossy().into_owned();
    Ok(Path::new(cache_dir).join(format!("{:016x}.rgeapack", packed_cache_hash(&canonical))))
}

fn pack_flat_targets(targets: &FlatTargets) -> Vec<u8> {
    let mut packed = vec![0u8; targets.bases.len() / 4 + if targets.bases.len() % 4 != 0 { 1 } else { 0 }];
    for (index, &base) in targets.bases.iter().enumerate() {
        debug_assert!(base < 4);
        let shift = 6 - 2 * (index % 4);
        packed[index / 4] |= (base & 3) << shift;
    }
    packed
}

fn unpack_flat_targets(packed: &[u8], lengths: &[usize], total_bases: usize) -> Result<FlatTargets, String> {
    let expected = total_bases / 4 + if total_bases % 4 != 0 { 1 } else { 0 };
    if packed.len() != expected {
        return Err(format!("packed cache payload length mismatch: expected {expected}, found {}", packed.len()));
    }
    let mut offsets = Vec::with_capacity(lengths.len() + 1);
    let mut sum = 0usize;
    offsets.push(0);
    for &length in lengths {
        if length == 0 {
            return Err("packed cache contains an empty target record".to_string());
        }
        sum = sum.checked_add(length)
            .ok_or_else(|| "packed cache record lengths overflow".to_string())?;
        offsets.push(sum);
    }
    if sum != total_bases || lengths.is_empty() {
        return Err(format!("packed cache record lengths sum to {sum}, expected {total_bases}"));
    }
    let mut bases = Vec::with_capacity(total_bases);
    for index in 0..total_bases {
        let shift = 6 - 2 * (index % 4);
        bases.push((packed[index / 4] >> shift) & 3);
    }
    Ok(FlatTargets { bases, offsets })
}

fn push_u32(out: &mut Vec<u8>, value: u32) { out.extend_from_slice(&value.to_le_bytes()); }
fn push_u64(out: &mut Vec<u8>, value: u64) { out.extend_from_slice(&value.to_le_bytes()); }

fn take_bytes<'a>(data: &'a [u8], cursor: &mut usize, count: usize) -> Result<&'a [u8], String> {
    let end = (*cursor).checked_add(count)
        .ok_or_else(|| "packed cache cursor overflow".to_string())?;
    if end > data.len() {
        return Err("packed cache is truncated".to_string());
    }
    let slice = &data[*cursor..end];
    *cursor = end;
    Ok(slice)
}

fn take_u32(data: &[u8], cursor: &mut usize) -> Result<u32, String> {
    let bytes: [u8; 4] = take_bytes(data, cursor, 4)?.try_into()
        .map_err(|_| "invalid packed cache u32".to_string())?;
    Ok(u32::from_le_bytes(bytes))
}

fn take_u64(data: &[u8], cursor: &mut usize) -> Result<u64, String> {
    let bytes: [u8; 8] = take_bytes(data, cursor, 8)?.try_into()
        .map_err(|_| "invalid packed cache u64".to_string())?;
    Ok(u64::from_le_bytes(bytes))
}

fn build_packed_target_cache(source_path: &str, cache_dir: &str) -> Result<(), String> {
    let build_start = Instant::now();
    // Hash the exact in-memory FASTA bytes that are parsed, then verify that
    // the on-disk source still has the same digest before installing the cache.
    let source_text = fs::read_to_string(source_path)
        .map_err(|e| format!("cannot read {source_path}: {e}"))?;
    let parsed_source_sha256 = sha256_bytes(source_text.as_bytes())?;
    let records = parse_fasta_text(source_path, &source_text)?;
    drop(source_text);
    let identity = packed_source_identity(source_path)?;
    if identity.source_len != fs::metadata(source_path)
        .map_err(|e| format!("cannot restat FASTA {source_path}: {e}"))?.len()
        || identity.source_sha256 != parsed_source_sha256
    {
        return Err("FASTA changed while packed cache was being built; refusing to install stale cache".to_string());
    }
    let canonical = identity.canonical_path.clone();
    let source_len = identity.source_len;
    let mtime_secs = identity.modified_secs;
    let mtime_nanos = identity.modified_nanos;
    let source_sha256 = identity.source_sha256;
    let targets = FlatTargets::from_records(records)?;
    let packed = pack_flat_targets(&targets);

    let canonical_bytes = canonical.as_bytes();
    let path_len = u32::try_from(canonical_bytes.len())
        .map_err(|_| "canonical FASTA path is too long for cache format".to_string())?;
    let record_count = u64::try_from(targets.len())
        .map_err(|_| "target record count does not fit cache format".to_string())?;
    let total_bases = u64::try_from(targets.total_bases())
        .map_err(|_| "target base count does not fit cache format".to_string())?;

    let mut bytes = Vec::with_capacity(64 + canonical_bytes.len() + targets.len() * 8 + packed.len());
    bytes.extend_from_slice(PACKED_CACHE_MAGIC);
    push_u32(&mut bytes, PACKED_CACHE_VERSION);
    push_u64(&mut bytes, source_len);
    push_u64(&mut bytes, mtime_secs);
    push_u32(&mut bytes, mtime_nanos);
    bytes.extend_from_slice(&source_sha256);
    push_u32(&mut bytes, path_len);
    push_u64(&mut bytes, record_count);
    push_u64(&mut bytes, total_bases);
    push_u64(&mut bytes, fnv1a64(&packed));
    bytes.extend_from_slice(canonical_bytes);
    for pair in targets.offsets.windows(2) {
        push_u64(&mut bytes, (pair[1] - pair[0]) as u64);
    }
    bytes.extend_from_slice(&packed);

    fs::create_dir_all(cache_dir)
        .map_err(|e| format!("cannot create packed cache directory {cache_dir}: {e}"))?;
    let destination = packed_cache_path(source_path, cache_dir)?;
    let temporary = destination.with_extension(format!("rgeapack.tmp.{}", std::process::id()));
    fs::write(&temporary, &bytes)
        .map_err(|e| format!("cannot write packed cache {}: {e}", temporary.display()))?;
    fs::rename(&temporary, &destination)
        .map_err(|e| format!("cannot atomically install packed cache {}: {e}", destination.display()))?;

    println!("PACKED CACHE BUILT source={} records={} bases={} packed_bytes={} prepare_ms={:.3} cache={}",
        canonical, targets.len(), targets.total_bases(), packed.len(),
        build_start.elapsed().as_secs_f64() * 1000.0, destination.display());
    Ok(())
}

// Read-only POSIX memory mapping for the persistent packed-target cache.
// The mapped cache is immutable for the lifetime of this object. Cache writers
// install new files by atomic rename, so an existing mapping is never modified.
#[cfg(unix)]
unsafe extern "C" {
    fn mmap(addr: *mut c_void, length: usize, prot: i32, flags: i32, fd: i32, offset: i64) -> *mut c_void;
    fn munmap(addr: *mut c_void, length: usize) -> i32;
}

#[cfg(unix)]
struct ReadOnlyMmap {
    ptr: NonNull<u8>,
    len: usize,
    _file: File,
}

#[cfg(unix)]
impl ReadOnlyMmap {
    fn open(path: &Path) -> Result<Self, String> {
        const PROT_READ: i32 = 0x1;
        const MAP_PRIVATE: i32 = 0x02;
        let file = File::open(path)
            .map_err(|e| format!("cannot open mmap cache {}: {e}", path.display()))?;
        let len_u64 = file.metadata()
            .map_err(|e| format!("cannot stat mmap cache {}: {e}", path.display()))?
            .len();
        let len = usize::try_from(len_u64)
            .map_err(|_| format!("mmap cache is too large for this platform: {}", path.display()))?;
        validate_mmap_slice_len(len)
            .map_err(|e| format!("{e}: {}", path.display()))?;
        // SAFETY: file remains owned by this object, the mapping is read-only,
        // and the cache is atomically replaced rather than modified in place.
        let raw = unsafe {
            mmap(std::ptr::null_mut(), len, PROT_READ, MAP_PRIVATE, file.as_raw_fd(), 0)
        };
        if raw as isize == -1 {
            return Err(format!("mmap failed for {}: {}", path.display(), std::io::Error::last_os_error()));
        }
        let ptr = NonNull::new(raw.cast::<u8>())
            .ok_or_else(|| format!("mmap returned a null pointer for {}", path.display()))?;
        Ok(Self { ptr, len, _file: file })
    }

    fn as_slice(&self) -> &[u8] {
        // SAFETY: ptr points to len mapped bytes and the mapping is kept alive
        // by self for the lifetime of the returned borrow.
        unsafe { slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

#[cfg(unix)]
impl Drop for ReadOnlyMmap {
    fn drop(&mut self) {
        // SAFETY: this is the exact pointer/length returned by mmap above.
        unsafe { let _ = munmap(self.ptr.as_ptr().cast::<c_void>(), self.len); }
    }
}

#[cfg(unix)]
struct MappedPackedTargets {
    mapping: ReadOnlyMmap,
    offsets: Vec<usize>,
    packed_start: usize,
    packed_len: usize,
    total_bases: usize,
}

#[cfg(unix)]
impl MappedPackedTargets {
    fn len(&self) -> usize { self.offsets.len().saturating_sub(1) }
    fn is_empty(&self) -> bool { self.len() == 0 }
    fn total_bases(&self) -> usize { self.total_bases }

    fn max_record_len(&self) -> usize {
        self.offsets.windows(2).map(|p| p[1] - p[0]).max().unwrap_or(0)
    }

    fn truncate(&mut self, records: usize) {
        if records < self.len() {
            self.offsets.truncate(records + 1);
            self.total_bases = *self.offsets.last().unwrap_or(&0);
        }
    }

    fn packed_payload(&self) -> &[u8] {
        &self.mapping.as_slice()[self.packed_start..self.packed_start + self.packed_len]
    }

    fn base_range(&self, index: usize) -> Result<(usize, usize), String> {
        let start = *self.offsets.get(index)
            .ok_or_else(|| format!("mapped target index {index} is out of range"))?;
        let end = *self.offsets.get(index + 1)
            .ok_or_else(|| format!("mapped target end index {} is out of range", index + 1))?;
        if end < start || end > self.total_bases {
            return Err(format!("invalid mapped target bounds at index {index}"));
        }
        Ok((start, end - start))
    }

    fn decode_into(&self, index: usize, out: &mut Vec<u8>) -> Result<(), String> {
        let start = *self.offsets.get(index)
            .ok_or_else(|| format!("mapped target index {index} is out of range"))?;
        let end = *self.offsets.get(index + 1)
            .ok_or_else(|| format!("mapped target end index {} is out of range", index + 1))?;
        if end < start || end > self.total_bases {
            return Err(format!("invalid mapped target bounds at index {index}"));
        }
        let len = end - start;
        out.clear();
        if out.capacity() < len {
            out.reserve(len);
        }

        let packed = self.packed_payload();
        let mut base_index = start;

        // Align to a four-base packed-byte boundary. This path is normally
        // empty for 2 kb target windows, but supports arbitrary record lengths.
        while base_index < end && base_index % 4 != 0 {
            let byte = *packed.get(base_index / 4)
                .ok_or_else(|| "mapped packed target payload is truncated".to_string())?;
            let shift = 6 - 2 * (base_index % 4);
            out.push((byte >> shift) & 3);
            base_index += 1;
        }

        // Decode four bases per iteration. Reusing the output vector avoids
        // the 10 MB full-database expansion and 5,000 per-record allocations.
        while end - base_index >= 4 {
            let byte = *packed.get(base_index / 4)
                .ok_or_else(|| "mapped packed target payload is truncated".to_string())?;
            out.extend_from_slice(&[
                (byte >> 6) & 3,
                (byte >> 4) & 3,
                (byte >> 2) & 3,
                byte & 3,
            ]);
            base_index += 4;
        }

        while base_index < end {
            let byte = *packed.get(base_index / 4)
                .ok_or_else(|| "mapped packed target payload is truncated".to_string())?;
            let shift = 6 - 2 * (base_index % 4);
            out.push((byte >> shift) & 3);
            base_index += 1;
        }

        if out.len() != len {
            return Err(format!("mapped target decode length mismatch at index {index}"));
        }
        Ok(())
    }
}

#[cfg(unix)]
struct PackedBaseIter<'a> {
    packed: &'a [u8],
    base_start: usize,
    len: usize,
    cursor: usize,
}

#[cfg(unix)]
impl<'a> PackedBaseIter<'a> {
    fn new(packed: &'a [u8], base_start: usize, len: usize) -> Result<Self, ()> {
        let end = base_start.checked_add(len).ok_or(())?;
        let required_bytes = end / 4 + if end % 4 != 0 { 1 } else { 0 };
        if required_bytes > packed.len() {
            return Err(());
        }
        Ok(Self { packed, base_start, len, cursor: 0 })
    }
}

#[cfg(unix)]
impl Iterator for PackedBaseIter<'_> {
    type Item = u8;

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.len {
            return None;
        }
        let global_base = self.base_start + self.cursor;
        let byte = *self.packed.get(global_base >> 2)?;
        let shift = 6 - 2 * (global_base & 3);
        self.cursor += 1;
        Some((byte >> shift) & 3)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.len - self.cursor;
        (remaining, Some(remaining))
    }
}

#[cfg(unix)]
impl ExactSizeIterator for PackedBaseIter<'_> {}

#[cfg(unix)]
fn map_packed_target_cache(source_path: &str, cache_file: &Path) -> Result<MappedPackedTargets, String> {
    let identity = packed_source_identity(source_path)?;
    let mapping = ReadOnlyMmap::open(cache_file)?;
    let bytes = mapping.as_slice();
    if !bytes.starts_with(&PACKED_CACHE_MAGIC[..]) {
        return Err("packed mmap cache magic mismatch".to_string());
    }
    let mut cursor = PACKED_CACHE_MAGIC.len();
    let version = take_u32(bytes, &mut cursor)?;
    if version != PACKED_CACHE_VERSION {
        return Err(format!("unsupported packed mmap cache version {version}"));
    }
    let cached_source_len = take_u64(bytes, &mut cursor)?;
    let cached_mtime_secs = take_u64(bytes, &mut cursor)?;
    let cached_mtime_nanos = take_u32(bytes, &mut cursor)?;
    let cached_source_sha256: [u8; 32] = take_bytes(bytes, &mut cursor, 32)?
        .try_into().map_err(|_| "invalid packed mmap source SHA-256".to_string())?;
    let path_len = usize::try_from(take_u32(bytes, &mut cursor)?)
        .map_err(|_| "packed mmap path length exceeds platform size".to_string())?;
    let record_count = usize::try_from(take_u64(bytes, &mut cursor)?)
        .map_err(|_| "packed mmap record count exceeds platform size".to_string())?;
    let total_bases = usize::try_from(take_u64(bytes, &mut cursor)?)
        .map_err(|_| "packed mmap base count exceeds platform size".to_string())?;
    let expected_packed_hash = take_u64(bytes, &mut cursor)?;
    let cached_path = take_bytes(bytes, &mut cursor, path_len)?;

    if cached_source_len != identity.source_len
        || cached_mtime_secs != identity.modified_secs
        || cached_mtime_nanos != identity.modified_nanos
        || cached_source_sha256 != identity.source_sha256
        || cached_path != identity.canonical_path.as_bytes()
    {
        return Err(format!("packed mmap cache is stale or belongs to another FASTA source: {}", cache_file.display()));
    }
    if record_count == 0 || record_count > bytes.len().saturating_sub(cursor) / 8 {
        return Err("packed mmap record count is invalid".to_string());
    }

    let mut offsets = Vec::with_capacity(record_count + 1);
    let mut sum = 0usize;
    offsets.push(0);
    for _ in 0..record_count {
        let length = usize::try_from(take_u64(bytes, &mut cursor)?)
            .map_err(|_| "packed mmap record length exceeds platform size".to_string())?;
        if length == 0 {
            return Err("packed mmap cache contains an empty target record".to_string());
        }
        sum = sum.checked_add(length)
            .ok_or_else(|| "packed mmap record lengths overflow".to_string())?;
        offsets.push(sum);
    }
    if sum != total_bases {
        return Err(format!("packed mmap record lengths sum to {sum}, expected {total_bases}"));
    }
    let packed_len = total_bases / 4 + usize::from(total_bases % 4 != 0);
    let packed_start = cursor;
    let packed = take_bytes(bytes, &mut cursor, packed_len)?;
    if cursor != bytes.len() {
        return Err("packed mmap cache contains unexpected trailing bytes".to_string());
    }
    if fnv1a64(packed) != expected_packed_hash {
        return Err("packed mmap payload checksum mismatch".to_string());
    }

    Ok(MappedPackedTargets { mapping, offsets, packed_start, packed_len, total_bases })
}

// Unified target store. FASTA fallback keeps the validated flat representation;
// cache mode maps the packed file and decodes only one record at a time.
enum TargetStore {
    Flat(FlatTargets),
    #[cfg(unix)]
    Mapped(MappedPackedTargets),
}

impl TargetStore {
    fn len(&self) -> usize {
        match self {
            Self::Flat(x) => x.len(),
            #[cfg(unix)] Self::Mapped(x) => x.len(),
        }
    }
    fn is_empty(&self) -> bool { self.len() == 0 }
    fn total_bases(&self) -> usize {
        match self {
            Self::Flat(x) => x.total_bases(),
            #[cfg(unix)] Self::Mapped(x) => x.total_bases(),
        }
    }
    fn max_record_len(&self) -> usize {
        match self {
            Self::Flat(x) => x.iter().map(|s| s.len()).max().unwrap_or(0),
            #[cfg(unix)] Self::Mapped(x) => x.max_record_len(),
        }
    }
    fn truncate(&mut self, records: usize) {
        match self {
            Self::Flat(x) => x.truncate(records),
            #[cfg(unix)] Self::Mapped(x) => x.truncate(records),
        }
    }
    fn decode_into(&self, index: usize, out: &mut Vec<u8>) -> Result<(), String> {
        match self {
            Self::Flat(x) => {
                let record = x.get(index).ok_or_else(|| format!("target index {index} is out of range"))?;
                out.clear();
                out.extend_from_slice(record);
                Ok(())
            }
            #[cfg(unix)] Self::Mapped(x) => x.decode_into(index, out),
        }
    }
    fn record_len(&self, index: usize) -> Result<usize, String> {
        match self {
            Self::Flat(x) => x.get(index).map(|s| s.len())
                .ok_or_else(|| format!("target index {index} is out of range")),
            #[cfg(unix)] Self::Mapped(x) => x.base_range(index).map(|(_, len)| len),
        }
    }
    fn is_mapped(&self) -> bool {
        match self {
            Self::Flat(_) => false,
            #[cfg(unix)] Self::Mapped(_) => true,
        }
    }
    #[cfg(unix)]
    fn scan_sparse_packed(
        &self,
        stage0: &mut Stage0Index,
        index: usize,
        out: &mut Vec<Hit>,
    ) -> Result<Option<(i64, i64)>, ()> {
        match self {
            Self::Mapped(mapped) => {
                let (base_start, target_len) = mapped.base_range(index).map_err(|_| ())?;
                stage0.scan_band_sparse_collect_hits_packed(
                    mapped.packed_payload(), base_start, target_len, out
                )
            }
            Self::Flat(_) => Err(()),
        }
    }
}

fn read_packed_target_cache(source_path: &str, cache_file: &Path) -> Result<FlatTargets, String> {
    let identity = packed_source_identity(source_path)?;
    let bytes = fs::read(cache_file)
        .map_err(|e| format!("cannot read packed cache {}: {e}", cache_file.display()))?;
    if !bytes.starts_with(&PACKED_CACHE_MAGIC[..]) {
        return Err("packed cache magic mismatch".to_string());
    }
    let mut cursor = PACKED_CACHE_MAGIC.len();
    let version = take_u32(&bytes, &mut cursor)?;
    if version != PACKED_CACHE_VERSION {
        return Err(format!("unsupported packed cache version {version}"));
    }
    let cached_source_len = take_u64(&bytes, &mut cursor)?;
    let cached_mtime_secs = take_u64(&bytes, &mut cursor)?;
    let cached_mtime_nanos = take_u32(&bytes, &mut cursor)?;
    let cached_source_sha256: [u8; 32] = take_bytes(&bytes, &mut cursor, 32)?
        .try_into().map_err(|_| "invalid packed cache source SHA-256".to_string())?;
    let path_len = take_u32(&bytes, &mut cursor)? as usize;
    let record_count = usize::try_from(take_u64(&bytes, &mut cursor)?)
        .map_err(|_| "packed cache record count exceeds platform size".to_string())?;
    let total_bases = usize::try_from(take_u64(&bytes, &mut cursor)?)
        .map_err(|_| "packed cache base count exceeds platform size".to_string())?;
    let expected_packed_hash = take_u64(&bytes, &mut cursor)?;
    let cached_path = take_bytes(&bytes, &mut cursor, path_len)?;

    if cached_source_len != identity.source_len
        || cached_mtime_secs != identity.modified_secs
        || cached_mtime_nanos != identity.modified_nanos
        || cached_source_sha256 != identity.source_sha256
        || cached_path != identity.canonical_path.as_bytes()
    {
        return Err(format!("packed cache is stale or belongs to another FASTA source: {}", cache_file.display()));
    }
    if record_count == 0 || record_count > bytes.len().saturating_sub(cursor) / 8 {
        return Err("packed cache record count is invalid".to_string());
    }

    let mut lengths = Vec::with_capacity(record_count);
    for _ in 0..record_count {
        let length = usize::try_from(take_u64(&bytes, &mut cursor)?)
            .map_err(|_| "packed cache record length exceeds platform size".to_string())?;
        lengths.push(length);
    }
    let packed_len = total_bases / 4 + if total_bases % 4 != 0 { 1 } else { 0 };
    let packed = take_bytes(&bytes, &mut cursor, packed_len)?;
    if cursor != bytes.len() {
        return Err("packed cache contains unexpected trailing bytes".to_string());
    }
    if fnv1a64(packed) != expected_packed_hash {
        return Err("packed cache payload checksum mismatch".to_string());
    }
    unpack_flat_targets(packed, &lengths, total_bases)
}

#[cfg(test)]
mod packed_cache_hardening_tests {
    use super::{
        build_packed_target_cache, packed_cache_path, packed_source_identity,
        read_packed_target_cache, sha256_bytes, validate_mmap_slice_len,
    };
    use std::env;
    use std::fs;

    fn hex(bytes: &[u8]) -> String {
        bytes.iter().map(|b| format!("{b:02x}")).collect()
    }

    #[test]
    fn sha256_matches_standard_test_vectors_and_chunk_boundaries() {
        assert_eq!(
            hex(&sha256_bytes(b"").unwrap()),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            hex(&sha256_bytes(b"abc").unwrap()),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        let payload = vec![b'a'; 1_000_003];
        let one_shot = sha256_bytes(&payload).unwrap();
        let mut streaming = super::Sha256::new();
        for chunk in payload.chunks(65_537) {
            streaming.update(chunk).unwrap();
        }
        assert_eq!(streaming.finalize().unwrap(), one_shot);
    }

    #[test]
    fn cache_rejects_same_length_source_change_even_if_metadata_matches() {
        let root = env::temp_dir().join(format!("bher_cache_sha256_test_{}", std::process::id()));
        let cache_dir = root.join("cache");
        let source = root.join("targets.fasta");
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        fs::write(&source, b">x\nACGTACGT\n").unwrap();
        let source_text = source.to_string_lossy().into_owned();
        let cache_text = cache_dir.to_string_lossy().into_owned();
        build_packed_target_cache(&source_text, &cache_text).unwrap();
        let cache_file = packed_cache_path(&source_text, &cache_text).unwrap();
        assert!(read_packed_target_cache(&source_text, &cache_file).is_ok());

        // Same byte length, different bases. Adjust the cached size/time fields
        // to the new metadata so the test isolates the content-digest check.
        fs::write(&source, b">x\nTTTTACGT\n").unwrap();
        let current = packed_source_identity(&source_text).unwrap();
        let mut cache = fs::read(&cache_file).unwrap();
        cache[12..20].copy_from_slice(&current.source_len.to_le_bytes());
        cache[20..28].copy_from_slice(&current.modified_secs.to_le_bytes());
        cache[28..32].copy_from_slice(&current.modified_nanos.to_le_bytes());
        fs::write(&cache_file, cache).unwrap();

        // Avoid unwrap_err(): its generic bound requires FlatTargets: Debug,
        // which is not needed by the production type or by this test.
        let error = match read_packed_target_cache(&source_text, &cache_file) {
            Err(error) => error,
            Ok(_) => panic!("flat cache loader accepted a same-length changed FASTA"),
        };
        assert!(error.contains("stale") || error.contains("another FASTA"));
        #[cfg(unix)]
        {
            let mmap_error = match super::map_packed_target_cache(&source_text, &cache_file) {
                Err(error) => error,
                Ok(_) => panic!("mmap cache loader accepted a same-length changed FASTA"),
            };
            assert!(mmap_error.contains("stale") || mmap_error.contains("another FASTA"));
        }
        fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn mmap_slice_length_guard_enforces_rust_isize_limit() {
        assert!(validate_mmap_slice_len(1).is_ok());
        assert!(validate_mmap_slice_len(isize::MAX as usize).is_ok());
        assert!(validate_mmap_slice_len(0).is_err());
        let first_too_large = (isize::MAX as usize).checked_add(1)
            .expect("usize must represent one value above isize::MAX");
        assert!(validate_mmap_slice_len(first_too_large).is_err());
    }
}

fn test_packed_target_cache_roundtrip() {
    let records = vec![vec![0, 1, 2, 3, 3, 2, 1], vec![3, 0, 0, 2], vec![1, 1, 1, 1, 2]];
    let original = FlatTargets::from_records(records.clone()).expect("flat target fixture");
    let packed = pack_flat_targets(&original);
    let lengths: Vec<usize> = original.offsets.windows(2).map(|p| p[1] - p[0]).collect();
    let decoded = unpack_flat_targets(&packed, &lengths, original.total_bases()).expect("packed target decode");
    assert_eq!(original.bases, decoded.bases);
    assert_eq!(original.offsets, decoded.offsets);
    assert_eq!(decoded.iter().collect::<Vec<_>>(), records.iter().map(Vec::as_slice).collect::<Vec<_>>());

    // Exercise the complete on-disk header, source-freshness check, checksum,
    // record-boundary restoration, and packed payload loader.
    let temp_root = env::temp_dir().join(format!("rgea_packed_cache_selftest_{}", std::process::id()));
    let cache_dir = temp_root.join("cache");
    let source = temp_root.join("fixture.fasta");
    let _ = fs::remove_dir_all(&temp_root);
    fs::create_dir_all(&temp_root).expect("create packed-cache test directory");
    fs::write(&source, b">a\nACGTACG\n>b\nTACA\n>c\nCCCCG\n")
        .expect("write packed-cache FASTA fixture");
    let source_text = source.to_string_lossy().into_owned();
    let cache_text = cache_dir.to_string_lossy().into_owned();
    build_packed_target_cache(&source_text, &cache_text).expect("build packed cache fixture");
    let cache_file = packed_cache_path(&source_text, &cache_text).expect("packed cache fixture path");
    let file_loaded = read_packed_target_cache(&source_text, &cache_file).expect("read packed cache fixture");
    let expected = vec![vec![0, 1, 2, 3, 0, 1, 2], vec![3, 0, 1, 0], vec![1, 1, 1, 1, 2]];
    assert_eq!(file_loaded.iter().collect::<Vec<_>>(), expected.iter().map(Vec::as_slice).collect::<Vec<_>>());
    #[cfg(unix)]
    {
        let mapped = map_packed_target_cache(&source_text, &cache_file)
            .expect("map packed cache fixture");
        assert_eq!(mapped.len(), expected.len());
        let mut scratch = Vec::with_capacity(16);
        let mut mapped_records = Vec::new();
        for index in 0..mapped.len() {
            mapped.decode_into(index, &mut scratch).expect("mapped record decode");
            mapped_records.push(scratch.clone());
        }
        assert_eq!(mapped_records, expected);
        println!("PASS read-only mmap packed-cache roundtrip: {} records, {} bases", mapped.len(), mapped.total_bases());
    }
    fs::remove_dir_all(&temp_root).expect("remove packed-cache test directory");

    println!("PASS packed-target 2-bit and file-cache roundtrip: {} records, {} bases, {} packed bytes", decoded.len(), decoded.total_bases(), packed.len());
}

// Parser core separated from file I/O so its semantics can be tested directly.
// The optimization is deliberately limited to allocation strategy and repeated
// Vec access; line trimming, accepted symbols, errors, and record semantics
// remain the same as the phase-timed baseline.
fn parse_fasta_text(path: &str, text: &str) -> Result<Vec<Vec<u8>>, String> {
    // A valid FASTA file has one '>' per record. Counting these bytes is a
    // cheap capacity estimate; it does not inspect or reinterpret sequences.
    let header_count = text.as_bytes().iter().filter(|&&byte| byte == b'>').count();
    let record_slots = header_count.saturating_add(1).max(1);
    let capacity_hint = if header_count == 0 {
        text.len()
    } else {
        text.len() / header_count
    }
    .min(1024 * 1024);

    let mut records: Vec<Vec<u8>> = Vec::with_capacity(record_slots);

    for (line_index, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() { continue; }
        if line.starts_with('>') {
            records.push(Vec::with_capacity(capacity_hint));
            continue;
        }
        if records.is_empty() {
            records.push(Vec::with_capacity(capacity_hint));
        }

        // Resolve the current record once per line, rather than once per base.
        let record = records.last_mut().unwrap();
        for byte in line.bytes() {
            let encoded = match byte.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                other => {
                    return Err(format!(
                        "unsupported FASTA symbol '{}' at line {}; only A/C/G/T are accepted (split or clean ambiguous records first)",
                        other as char,
                        line_index + 1
                    ));
                }
            };
            record.push(encoded);
        }
    }

    records.retain(|record| !record.is_empty());
    if records.is_empty() {
        return Err(format!("no nonempty FASTA records in {path}"));
    }
    Ok(records)
}

fn test_fast_fasta_parser() {
    let input = " \t>q1 description\r\n acgt \r\nAGTC\n>empty\n>q2\nTTtt\n";
    let parsed = parse_fasta_text("<parser-test>", input).expect("valid FASTA fixture");
    assert_eq!(parsed, vec![vec![0, 1, 2, 3, 0, 2, 3, 1], vec![3, 3, 3, 3]]);

    let preamble = parse_fasta_text("<preamble-test>", "ACGT\n>q2\nTTTT\n")
        .expect("valid preamble fixture");
    assert_eq!(preamble, vec![vec![0, 1, 2, 3], vec![3, 3, 3, 3]]);

    let invalid = parse_fasta_text("<invalid-test>", ">q\nACGX\n")
        .expect_err("invalid alphabet must be rejected");
    assert!(invalid.contains("line 2"), "unexpected parser error: {invalid}");

    let empty = parse_fasta_text("<empty-test>", ">q\n\n")
        .expect_err("empty records must be rejected");
    assert!(empty.contains("no nonempty FASTA records"));
}

/// Compute score-loss slack 2*query_len - threshold without signed overflow.
fn checked_threshold_slack(query_len: usize, threshold: i64) -> Result<i64, String> {
    let query_len_i64 = i64::try_from(query_len)
        .map_err(|_| "query length exceeds the supported i64 score range".to_string())?;
    let max_score = query_len_i64
        .checked_mul(2)
        .ok_or_else(|| "maximum query score (2 * query length) exceeds i64".to_string())?;
    max_score.checked_sub(threshold).ok_or_else(|| {
        format!("threshold {threshold} is outside the representable score-loss range for query length {query_len}")
    })
}

fn parse_thresholds(text: &str) -> Result<Vec<i64>, String> {
    let mut out = Vec::new();
    for part in text.split(',') {
        let value: i64 = part.trim().parse()
            .map_err(|e| format!("invalid threshold '{}': {e}", part))?;
        out.push(value);
    }
    if out.is_empty() { return Err("no thresholds supplied".to_string()); }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}


#[derive(Clone, Copy, Debug)]
struct AdaptiveCostModel {
    hit_scale: f64,
    a: f64,
    b: f64,
    c: f64,
    ns_per_transition: f64,
    parasail_ns_per_window: f64,
    samples: usize,
}

impl AdaptiveCostModel {
    #[inline]
    fn predicted_transitions(&self, hits: usize) -> f64 {
        let x = hits as f64 / self.hit_scale;
        (self.a * x * x + self.b * x + self.c).max(0.0)
    }

    #[inline]
    fn predicted_dp_ns(&self, hits: usize) -> f64 {
        self.predicted_transitions(hits) * self.ns_per_transition
    }
}

fn solve_adaptive_3x3(mut m: [[f64; 4]; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut pivot = col;
        for row in (col + 1)..3 {
            if m[row][col].abs() > m[pivot][col].abs() {
                pivot = row;
            }
        }
        if m[pivot][col].abs() < 1e-11 {
            return None;
        }
        if pivot != col {
            m.swap(pivot, col);
        }
        let d = m[col][col];
        for j in col..4 {
            m[col][j] /= d;
        }
        for row in 0..3 {
            if row == col { continue; }
            let factor = m[row][col];
            for j in col..4 {
                m[row][j] -= factor * m[col][j];
            }
        }
    }
    Some([m[0][3], m[1][3], m[2][3]])
}

// samples are (restricted_hit_count, observed_transition_count, measured_dp_ns).
// The fit is ordinary least squares in normalized hit-count space. It falls
// back to a linear/constant fit for degenerate calibration samples.
fn fit_adaptive_cost_model(
    samples: &[(usize, u64, u64)],
    parasail_ns_per_window: f64,
) -> Option<AdaptiveCostModel> {
    if samples.len() < 4 || !parasail_ns_per_window.is_finite() || parasail_ns_per_window <= 0.0 {
        return None;
    }
    let hit_scale = samples.iter().map(|s| s.0).max().unwrap_or(1).max(1) as f64;
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut sum_xx = 0.0;
    let mut sum_xy = 0.0;
    let mut total_transitions: u128 = 0;
    let mut total_dp_ns: u128 = 0;
    let mut normal = [[0.0f64; 4]; 3];

    for &(hits, transitions, dp_ns) in samples {
        let x = hits as f64 / hit_scale;
        let y = transitions as f64;
        let x2 = x * x;
        let powers = [1.0, x, x2, x2 * x, x2 * x2];
        for r in 0..3 {
            for c in 0..3 {
                normal[r][c] += powers[r + c];
            }
            normal[r][3] += y * powers[r];
        }
        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        total_transitions += transitions as u128;
        total_dp_ns += dp_ns as u128;
    }

    if total_transitions == 0 || total_dp_ns == 0 {
        return None;
    }
    let n = samples.len() as f64;
    let (a, b, c) = if let Some(v) = solve_adaptive_3x3(normal) {
        (v[0], v[1], v[2])
    } else {
        let denom = n * sum_xx - sum_x * sum_x;
        if denom.abs() > 1e-12 {
            let b = (n * sum_xy - sum_x * sum_y) / denom;
            let c = (sum_y - b * sum_x) / n;
            (0.0, b, c)
        } else {
            (0.0, 0.0, sum_y / n)
        }
    };
    let ns_per_transition = total_dp_ns as f64 / total_transitions as f64;
    if !ns_per_transition.is_finite() || ns_per_transition <= 0.0 {
        return None;
    }
    Some(AdaptiveCostModel {
        hit_scale, a, b, c, ns_per_transition,
        parasail_ns_per_window, samples: samples.len(),
    })
}

#[derive(Clone)]
struct GateSampleWindow {
    stage0_rejected: bool,
    stage0_decided: bool,
    stage0_passed: bool,
    stage0_fallback: bool,
    hits: Vec<Hit>,
    survives: bool,
    bounded_ms: f64,
    stats: BoundedStats,
    verified_score: i64,
}

#[derive(Default)]
struct ThresholdTotals {
    chain_survivors: usize,
    rejected: usize,
    false_rejections: usize,
    reference_mismatches: usize,
    reference_checked: usize,
    reference_skipped: usize,
    bounded_ms: f64,
    bounded_stats: BoundedStats,
    adaptive_bypassed: usize,
    scan_only_bypassed: usize,
    whole_query_bypassed: usize,
}

fn run_fasta_benchmark(
    query_path: &str,
    windows_path: &str,
    thresholds: &[i64],
    repeats: usize,
    max_windows: usize,
    reference_max_hits: usize,
    query_id: &str,
    decision_tsv: Option<&str>,
    filter_only: bool,
    skip_quadratic_reference: bool,
    stage0_enabled: bool,
    stage0_sparse: bool,
    stage0_restricted: bool,
    verifier: VerificationMode,
    cross_check_verifier: bool,
    adaptive_bypass_hit_cutoff: Option<usize>,
    adaptive_cost_auto: bool,
    adaptive_calibration_windows: usize,
    gate_margin: f64,
    stage0_scan_only: bool,
) -> Result<(), String> {
    if !gate_margin.is_finite() || gate_margin < 0.0 {
        return Err("--gate-margin must be a finite non-negative number".to_string());
    }

    if gate_margin > 0.0 {
        if adaptive_bypass_hit_cutoff.is_some()
            || adaptive_cost_auto
            || stage0_scan_only
        {
            return Err(
                "--gate-margin cannot be combined with scan-only or existing adaptive DP bypass modes"
                    .to_string()
            );
        }

        if verifier != VerificationMode::Parasail
            || !filter_only
            || !stage0_enabled
            || !stage0_restricted
            || !skip_quadratic_reference
            || repeats != 1
            || thresholds.len() != 1
        {
            return Err(
                "--gate-margin requires Parasail, filter-only, restricted Stage-0, "
                    .to_string()
                    + "skip-quadratic-reference, repeats=1 and one threshold"
            );
        }
    }

    if stage0_scan_only {
        if gate_margin > 0.0
            || adaptive_bypass_hit_cutoff.is_some()
            || adaptive_cost_auto
        {
            return Err(
                "--stage0-scan-only cannot be combined with gate or adaptive DP bypass modes"
                    .to_string()
            );
        }

        if verifier != VerificationMode::Parasail
            || !filter_only
            || !stage0_enabled
            || !stage0_restricted
            || !skip_quadratic_reference
            || repeats != 1
            || thresholds.len() != 1
        {
            return Err(
                "--stage0-scan-only requires Parasail, filter-only, restricted Stage-0, "
                    .to_string()
                    + "--skip-quadratic-reference, repeats=1 and one threshold"
            );
        }
    }

    let end_to_end_start = Instant::now();
    let phase_query_parse_start = Instant::now();
    let query_records = parse_fasta(query_path)?;
    let phase_query_parse_ms = phase_query_parse_start.elapsed().as_secs_f64() * 1000.0;
    if query_records.len() != 1 {
        return Err(format!("query FASTA must contain exactly one record; found {}", query_records.len()));
    }
    let mut phase_targets_parse_ms = 0.0f64;
    let mut phase_target_cache_load_ms = 0.0f64;
    let mut target_load_mode = "FASTA_PARSE";
    let mut windows = if let Some(cache_dir) = env::var_os("RGEA_PACKED_CACHE_DIR") {
        let cache_dir = cache_dir.to_string_lossy().into_owned();
        let cache_file = packed_cache_path(windows_path, &cache_dir)?;
        if cache_file.exists() {
            let cache_start = Instant::now();
            #[cfg(unix)]
            let loaded = TargetStore::Mapped(map_packed_target_cache(windows_path, &cache_file)?);
            #[cfg(not(unix))]
            let loaded = TargetStore::Flat(read_packed_target_cache(windows_path, &cache_file)?);
            phase_target_cache_load_ms = cache_start.elapsed().as_secs_f64() * 1000.0;
            #[cfg(unix)] { target_load_mode = "PACKED_2BIT_MMAP"; }
            #[cfg(not(unix))] { target_load_mode = "PACKED_2BIT_CACHE_FALLBACK"; }
            loaded
        } else {
            let parse_start = Instant::now();
            let loaded = TargetStore::Flat(FlatTargets::from_records(parse_fasta(windows_path)?)?);
            phase_targets_parse_ms = parse_start.elapsed().as_secs_f64() * 1000.0;
            loaded
        }
    } else {
        let parse_start = Instant::now();
        let loaded = TargetStore::Flat(FlatTargets::from_records(parse_fasta(windows_path)?)?);
        phase_targets_parse_ms = parse_start.elapsed().as_secs_f64() * 1000.0;
        loaded
    };
    let mut target_decode_ms_total = 0.0f64;
    let mut target_decode_count = 0usize;
    let query = &query_records[0];
    println!("PHASE DIAGNOSTIC query_fasta_read_parse_ms={:.3} target_fasta_read_parse_ms={:.3} target_cache_load_ms={:.3} target_load_mode={} target_records={} target_bases={}",
        phase_query_parse_ms, phase_targets_parse_ms, phase_target_cache_load_ms, target_load_mode,
        windows.len(), windows.total_bases());

    if verifier == VerificationMode::Parasail && !filter_only {
        return Err(
            "Parasail verifier currently requires --filter-only".to_string()
        );
    }

    if cross_check_verifier && verifier != VerificationMode::Parasail {
        return Err(
            "--cross-check-verifier requires --verifier parasail".to_string()
        );
    }

    if let Some(cutoff) = adaptive_bypass_hit_cutoff {
        if cutoff == 0 {
            return Err("--adaptive-dp-bypass-hits must be positive".to_string());
        }
        if verifier != VerificationMode::Parasail
            || !filter_only
            || !stage0_enabled
            || !stage0_restricted
            || !skip_quadratic_reference
            || repeats != 1
            || thresholds.len() != 1
        {
            return Err(
                "adaptive DP bypass requires --verifier parasail --filter-only "
                    .to_string()
                    + "--stage0-dense-restricted or --stage0-sparse-restricted "
                    + "--skip-quadratic-reference --repeats 1 and one threshold"
            );
        }
    }

    if adaptive_cost_auto {
        if adaptive_bypass_hit_cutoff.is_some() {
            return Err("choose either --adaptive-dp-bypass-hits or --adaptive-dp-bypass-auto, not both".to_string());
        }
        if verifier != VerificationMode::Parasail
            || !filter_only
            || !stage0_enabled
            || !stage0_restricted
            || !skip_quadratic_reference
            || repeats != 1
            || thresholds.len() != 1
            || adaptive_calibration_windows < 4
        {
            return Err(
                "adaptive cost mode requires --verifier parasail --filter-only "
                    .to_string()
                    + "--stage0-sparse-restricted or --stage0-dense-restricted "
                    + "--skip-quadratic-reference --repeats 1, one threshold, and >=4 calibration windows"
            );
        }
    }

    // Conservative empirical dispatch: calibration-based bypass was
    // beneficial on the tested 1000 bp queries, but not on 100/400 bp.
    // Keep the requested-mode validation above, then disable its runtime
    // overhead below this length. This does not change default V13 behavior.
    const ADAPTIVE_AUTO_MIN_QUERY_LEN: usize = 800;
    let adaptive_cost_auto_requested = adaptive_cost_auto;
    let adaptive_cost_auto =
        adaptive_cost_auto_requested && query.len() >= ADAPTIVE_AUTO_MIN_QUERY_LEN;

    // Construct one query profile and reuse it for every survivor.
    let parasail_setup_start = Instant::now();

    let parasail_matrix = if verifier == VerificationMode::Parasail {
        let max_possible_score = query.len()
            .checked_mul(2)
            .ok_or_else(|| "query maximum score overflow".to_string())?;

        if max_possible_score > i16::MAX as usize {
            return Err(format!(
                "query length {} exceeds safe Parasail 16-bit score range",
                query.len()
            ));
        }

        #[cfg(target_arch = "x86_64")]
        if !std::is_x86_feature_detected!("avx2") {
            return Err(
                "Parasail AVX2 verifier requested but AVX2 is unavailable"
                    .to_string()
            );
        }

        #[cfg(not(target_arch = "x86_64"))]
        {
            return Err(
                "Parasail AVX2 verifier requires x86_64".to_string()
            );
        }

        Some(
            Matrix::create(b"ACGT", 2, -3)
                .map_err(|e| format!("Parasail matrix creation failed: {e}"))?
        )
    } else {
        None
    };

    let parasail_query_ascii = if verifier == VerificationMode::Parasail {
        Some(encoded_to_ascii(query)?)
    } else {
        None
    };

    let parasail_profile = match (
        parasail_query_ascii.as_ref(),
        parasail_matrix.as_ref(),
    ) {
        (Some(query_ascii), Some(matrix)) => {
            Some(
                Profile::builder(query_ascii, matrix)
                    .solution_width(SolutionWidth::Bit16)
                    .instruction_set(InstructionSet::AVX2)
                    .build()
                    .map_err(|e| {
                        format!("Parasail profile creation failed: {e}")
                    })?
            )
        }
        _ => None,
    };

    let parasail_aligner = parasail_profile.map(|profile| {
        Aligner::new()
            .local()
            .gap_open(4)
            .gap_extend(4)
            .profile(profile)
            .scan()
            .solution_width(16)
            .build()
    });

    let parasail_setup_ms =
        parasail_setup_start.elapsed().as_secs_f64() * 1000.0;

    windows.truncate(max_windows);
    if adaptive_cost_auto && adaptive_calibration_windows >= windows.len() {
        return Err(format!("adaptive calibration windows ({}) must be less than selected windows ({})", adaptive_calibration_windows, windows.len()));
    }
    let phase_output_open_start = Instant::now();
    let mut decision_writer: Option<BufWriter<fs::File>> = if let Some(path) = decision_tsv {
        let file = fs::File::create(path).map_err(|e| format!("cannot create decision TSV {path}: {e}"))?;
        let mut writer = BufWriter::new(file);
        writeln!(writer, "query_id\ttarget_index\tthreshold\tfilter_decision\tverified_score\tfinal_decision")
            .map_err(|e| format!("cannot write decision TSV header: {e}"))?;
        Some(writer)
    } else {
        None
    };
    let phase_output_open_ms = phase_output_open_start.elapsed().as_secs_f64() * 1000.0;
    let mut phase_decision_write_ms = 0.0_f64;
    if windows.is_empty() {
        return Err("no windows selected; check --max-windows".to_string());
    }
    let blocks = query.len() / Q;
    let residual = query.len() % Q;
    if blocks == 0 {
        return Err(format!("query length {} is shorter than one 8-mer block", query.len()));
    }

    let max_target_len = windows.max_record_len();

    let diagonal_span_bound =
        query.len() as u128 + max_target_len as u128;

    if diagonal_span_bound > (i64::MAX as u128) / 6 {
        return Err(
            "sequence coordinates exceed the safe i64 gamma_fast range"
                .to_string()
        );
    }

    if repeats == 0 {
        return Err("repeats must be at least 1".to_string());
    }

    if stage0_enabled && thresholds.len() != 1 {
        return Err(
            "--stage0 currently requires exactly one threshold".to_string()
        );
    }

    if stage0_enabled && repeats != 1 {
        return Err(
            "--stage0 currently requires --repeats 1".to_string()
        );
    }

    println!(
        "RGEA V14 Q8 — FASTA EXPERIMENT{}",
        if stage0_enabled { " + STAGE0" } else { "" }
    );

    let stage0_description = if !stage0_enabled {
        "disabled"
    } else if stage0_sparse && stage0_restricted {
        "sparse scan + restricted exact-hit collection"
    } else if stage0_restricted {
        "dense scan + restricted exact-hit collection"
    } else {
        "dense scan + complete exact-hit collection"
    };
    println!("Stage-0 implementation: {}", stage0_description);
    println!("Query length: {}; blocks: {}; residual: {}", query.len(), blocks, residual);
    println!("Windows: {}; thresholds: {:?}; repeats: {}", windows.len(), thresholds, repeats);
    println!("Quadratic reference limit: {} hits/window", reference_max_hits);
    println!("Mode: {}", if filter_only { "FILTER + VERIFY SURVIVORS (no all-target SW audit)" } else { "FULL-SW AUDIT MODE (scores every target; not a search-pipeline timing)" });
    println!("Quadratic reference: {}", if skip_quadratic_reference { "disabled for runtime profile" } else { "enabled as a differential audit (not part of the production filter)" });
    println!(
        "Verifier: {}",
        match verifier {
            VerificationMode::Scalar => "original scalar Smith-Waterman",
            VerificationMode::Parasail => "Parasail AVX2 Scan-16",
        }
    );
    println!("Parasail query profile setup: {:.3} ms", parasail_setup_ms);
    println!("Adaptive DP bypass: {}", adaptive_bypass_hit_cutoff
        .map(|n| format!("ON (restricted hits >= {})", n))
        .unwrap_or_else(|| "OFF".to_string()));
    println!(
        "Stage-0 scan-only mode: {}",
        if stage0_scan_only {
            "ON (Stage-0 rejects; all other targets go to exact Parasail)"
        } else {
            "OFF"
        }
    );
    let adaptive_cost_status = if adaptive_cost_auto {
        format!(
            "ON ({} calibration windows; quadratic transitions-vs-hits model)",
            adaptive_calibration_windows
        )
    } else if adaptive_cost_auto_requested {
        format!(
            "AUTO-DISABLED (query length {} bp < empirical minimum {} bp)",
            query.len(),
            ADAPTIVE_AUTO_MIN_QUERY_LEN
        )
    } else {
        "OFF".to_string()
    };
    println!("Adaptive cost mode: {}", adaptive_cost_status);
    println!("Bridge transition: specialized exact gamma=max(5m-delta,4delta,-6delta)");

    let stage0_setup_start = Instant::now();

    let mut stage0 = if stage0_enabled {
        let slack = checked_threshold_slack(query.len(), thresholds[0])?;
        Stage0Index::new(query, slack)
    } else {
        None
    };

    let stage0_setup_ms = if stage0_enabled {
        stage0_setup_start.elapsed().as_secs_f64() * 1000.0
    } else {
        0.0
    };

    let packed_lazy_requested = env::var("RGEA_MMAP_LAZY_STAGE0").map(|v| v == "1").unwrap_or(false);
    let packed_lazy_stage0 = if packed_lazy_requested {
        if !windows.is_mapped()
            || !filter_only
            || !skip_quadratic_reference
            || !stage0_enabled
            || !stage0_sparse
            || !stage0_restricted
            || stage0.is_none()
            || verifier != VerificationMode::Parasail
            || repeats != 1
            || thresholds.len() != 1
            || gate_margin != 0.0
            || stage0_scan_only
            || adaptive_bypass_hit_cutoff.is_some()
            || adaptive_cost_auto
            || cross_check_verifier
        {
            return Err("RGEA_MMAP_LAZY_STAGE0=1 requires mapped packed targets, Parasail filter-only, sparse restricted Stage-0, an eligible Stage-0 index, skip-quadratic-reference, repeats=1, one threshold, and no gate/adaptive/cross-check mode".to_string());
        }
        println!("PACKED LAZY STAGE-0: enabled; rejected targets will not be expanded to byte vectors");
        println!("PHASE DIAGNOSTIC target_scan_mode=PACKED_2BIT_MMAP_LAZY_STAGE0 decode_policy=survivors_and_fallbacks_only");
        true
    } else {
        false
    };
    if packed_lazy_stage0 {
        target_load_mode = "PACKED_2BIT_MMAP_LAZY_STAGE0";
    }

    if stage0_enabled {
        if let Some(index) = stage0.as_ref() {
            println!(
                "Stage-0 active: blocks={}, w={}, pstar={}, query index built once",
                index.blocks, index.w, index.pstar
            );
        } else {
            println!(
                "Stage-0 requested but not eligible; using original V7-B path"
            );
        }
    }

    let mut stage0_ms_total = 0.0f64;
    let mut stage0_rejected_windows = 0usize;
    let mut stage0_passed_windows = 0usize;
    let mut stage0_fallback_windows = 0usize;

    let mut hit_ms_total = 0.0f64;
    let mut ref_ms_total = 0.0f64;
    let mut full_sw_audit_ms = 0.0f64;
    let mut verification_ms_total = 0.0f64;
    let mut ref_pair_checks = 0u64;
    let mut ref_legal_predecessors = 0u64;
    let mut ref_transition_evaluations = 0u64;
    let mut total_hits = 0u64;
    let mut maximum_hits = 0usize;
    let mut reference_windows = 0usize;
    let mut skipped_reference_windows = 0usize;
    let mut totals: Vec<ThresholdTotals> =
        (0..thresholds.len())
            .map(|_| ThresholdTotals::default())
            .collect();

    // Retain vector capacities across all windows and thresholds.
    let mut bounded_scratch = BoundedScratch::default();

    // Reuse one target ASCII buffer across all Parasail survivors.
    let mut parasail_target_ascii = if verifier == VerificationMode::Parasail {
        Vec::with_capacity(max_target_len)
    } else {
        Vec::new()
    };

    // Cost-mode calibration: score the first N windows once with Parasail to
    // measure real per-window verification cost and cache their scores. The
    // first N windows also run the ordinary bounded DP below to train the
    // transition-count model. Cached scores prevent duplicate Parasail work.
    let mut adaptive_cached_scores: Vec<Option<i64>> = if adaptive_cost_auto {
        vec![None; adaptive_calibration_windows]
    } else {
        Vec::new()
    };
    let mut adaptive_parasail_cost_samples_ns: Vec<u64> = Vec::new();
    let mut adaptive_calibration_samples: Vec<(usize, u64, u64)> = Vec::new();
    let mut adaptive_cost_model: Option<AdaptiveCostModel> = None;


    // ========================================================
    // Whole-query analytic gate and marginal measured sampler.
    // This chooses an execution route; it never rejects targets.
    // ========================================================

    const GATE_SAMPLE_MAX_WINDOWS: usize = 16;
    const GATE_SAMPLE_MARGINAL_WIDTH: f64 = 1.5;
    const GATE_MIN_QUERY_LENGTH: usize = 400;

    let gate_parameters = stage0
        .as_ref()
        .map(|ix| (ix.blocks, ix.w, ix.pstar));

    let mut whole_query_bypass = false;

    let mut gate_sample_results: Vec<Option<GateSampleWindow>> =
        if gate_margin > 0.0 && query.len() >= GATE_MIN_QUERY_LENGTH {
            vec![None; windows.len()]
        } else {
            Vec::new()
        };

    let mut gate_sample_used = false;
    let mut gate_sample_count = 0usize;
    let mut gate_sample_rejects = 0usize;
    let mut gate_sample_survivors = 0usize;
    let mut gate_sample_filter_cost_per_window = 0.0f64;
    let mut gate_sample_bypass_cost_per_window = 0.0f64;

    if gate_margin > 0.0 {
        if query.len() < GATE_MIN_QUERY_LENGTH {
            println!(
                "Whole-query gate: NOT APPLIED (query length {} bp < {} bp)",
                query.len(),
                GATE_MIN_QUERY_LENGTH
            );
        } else if let Some((gate_blocks, gate_w, gate_pstar)) = gate_parameters {
            let n = query.len() as f64;
            let l = max_target_len as f64;
            let denominator = KMER_CODES as f64 * (l + n);

            let lambda = if denominator > 0.0 {
                gate_blocks as f64 * l * (gate_w as f64 + 1.0) / denominator
            } else {
                0.0
            };

            let sqrt_lambda = lambda.sqrt();
            let boundary = lambda + gate_margin * sqrt_lambda;
            let pstar = gate_pstar as f64;

            let z = if sqrt_lambda > 0.0 {
                (pstar - lambda) / sqrt_lambda
            } else {
                f64::INFINITY
            };

            println!(
                "Whole-query gate calculation: K={} L={} w={} pstar={} lambda={:.4} boundary={:.4} z={:.4} margin={:.3}",
                gate_blocks, max_target_len, gate_w, gate_pstar,
                lambda, boundary, z, gate_margin
            );

            if pstar <= boundary {
                whole_query_bypass = true;
                println!("Whole-query gate decision: BYPASS (analytic gate)");
            } else if z <= gate_margin + GATE_SAMPLE_MARGINAL_WIDTH {
                gate_sample_count = windows.len().min(GATE_SAMPLE_MAX_WINDOWS);

                if gate_sample_count < 4 {
                    gate_sample_count = 0;
                    println!("Gate sample unavailable; selecting exact filter.");
                } else {
                    gate_sample_used = true;

                    println!(
                        "Gate sample: evaluating {} evenly spaced windows",
                        gate_sample_count
                    );

                    let threshold = thresholds[0];
                    let slack = checked_threshold_slack(query.len(), threshold)?;

                    let mut sample_filter_work_ms = 0.0f64;
                    let mut sample_parasail_ms = 0.0f64;

                    let mut gate_window_scratch = Vec::with_capacity(max_target_len);
                    for sample_ordinal in 0..gate_sample_count {
                        let target_index =
                            sample_ordinal * (windows.len() - 1)
                                / (gate_sample_count - 1);

                        let decode_start = Instant::now();
                        windows.decode_into(target_index, &mut gate_window_scratch)?;
                        target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
                        target_decode_count += 1;
                        let window = gate_window_scratch.as_slice();
                        let mut hits = Vec::new();

                        let mut sample_stage0_rejected = false;
                        let mut sample_stage0_decided = false;
                        let mut sample_stage0_passed = false;
                        let mut sample_stage0_fallback = false;
                        let mut sample_hits_ready = false;

                        // Stage-0 scan.
                        let scan_start = Instant::now();

                        let band_result = match stage0.as_mut() {
                            Some(index) => {
                                if stage0_sparse {
                                    index.scan_band_sparse(window)
                                } else {
                                    index.scan_band(window)
                                }
                            }
                            None => Err(()),
                        };

                        let scan_ms =
                            scan_start.elapsed().as_secs_f64() * 1000.0;

                        stage0_ms_total += scan_ms;
                        sample_filter_work_ms += scan_ms;

                        match band_result {
                            Ok(Some(_band)) => {
                                sample_stage0_passed = true;

                                let collect_start = Instant::now();

                                let collect_result = match stage0.as_ref() {
                                    Some(index) => {
                                        if stage0_restricted {
                                            if stage0_sparse {
                                                index.collect_hits_restricted_sparse(window, &mut hits)
                                            } else {
                                                index.collect_hits_restricted(window, &mut hits)
                                            }
                                        } else {
                                            index.collect_hits(window, &mut hits)
                                        }
                                    }
                                    None => Err(()),
                                };

                                if collect_result.is_ok() {
                                    sample_stage0_decided = true;
                                    sample_hits_ready = true;
                                } else {
                                    sample_stage0_fallback = true;
                                }

                                if !sample_hits_ready {
                                    hits.clear();
                                    let fallback_start = Instant::now();
                                    hits = exact_hits(query, window);
                                    let _fallback_ms =
                                        fallback_start.elapsed().as_secs_f64() * 1000.0;
                                    sample_hits_ready = true;
                                }

                                let collection_ms =
                                    collect_start.elapsed().as_secs_f64() * 1000.0;

                                hit_ms_total += collection_ms;
                                sample_filter_work_ms += collection_ms;
                            }

                            Ok(None) => {
                                sample_stage0_rejected = true;
                                sample_stage0_decided = true;
                                sample_hits_ready = true;
                            }

                            Err(()) => {
                                sample_stage0_fallback = true;
                            }
                        }

                        if !sample_stage0_rejected && !sample_hits_ready {
                            let fallback_start = Instant::now();
                            hits = exact_hits(query, window);

                            let fallback_ms =
                                fallback_start.elapsed().as_secs_f64() * 1000.0;

                            hit_ms_total += fallback_ms;
                            sample_filter_work_ms += fallback_ms;
                        }

                        total_hits += hits.len() as u64;
                        maximum_hits = maximum_hits.max(hits.len());

                        // Exact bounded DP for Stage-0 survivors.
                        let (sample_survives, sample_stats, sample_bounded_ms) =
                            if sample_stage0_rejected {
                                (false, BoundedStats::default(), 0.0)
                            } else {
                                let dp_start = Instant::now();

                                let (decision, stats) =
                                    bounded_has_chain_sorted_with_scratch(
                                        &hits,
                                        blocks,
                                        residual,
                                        slack,
                                        &mut bounded_scratch,
                                    );

                                (
                                    decision,
                                    stats,
                                    dp_start.elapsed().as_secs_f64() * 1000.0,
                                )
                            };

                        sample_filter_work_ms += sample_bounded_ms;

                        // Measure real Parasail cost for every sampled target.
                        let verify_start = Instant::now();
                        parasail_target_ascii.clear();

                        for (base_index, &base) in window.iter().enumerate() {
                            let ascii = match base {
                                0 => b'A',
                                1 => b'C',
                                2 => b'G',
                                3 => b'T',
                                _ => {
                                    return Err(format!(
                                        "invalid DNA base {} at sample position {}",
                                        base, base_index
                                    ));
                                }
                            };
                            parasail_target_ascii.push(ascii);
                        }

                        let aligner = parasail_aligner.as_ref()
                            .ok_or_else(|| "Parasail aligner unavailable during gate sampling".to_string())?;

                        let alignment = aligner.align(None, &parasail_target_ascii)
                            .map_err(|e| format!(
                                "Parasail gate-sample alignment failed at target {}: {}",
                                target_index, e
                            ))?;

                        let score = alignment.get_score() as i64;

                        if cross_check_verifier {
                            let scalar_score = smith_waterman(query, window);
                            if scalar_score != score {
                                return Err(format!(
                                    "GATE SAMPLE VERIFIER DIFFERENTIAL FAILURE at target {}: Parasail={}, scalar={}",
                                    target_index, score, scalar_score
                                ));
                            }
                        }

                        let verify_ms =
                            verify_start.elapsed().as_secs_f64() * 1000.0;

                        verification_ms_total += verify_ms;
                        sample_parasail_ms += verify_ms;

                        let sample_reject =
                            slack < kill_cost(blocks, residual)
                                && !sample_survives;

                        if sample_reject && score >= threshold {
                            return Err(format!(
                                "GATE SAMPLE FALSE REJECTION at target {}: score={}, threshold={}",
                                target_index, score, threshold
                            ));
                        }

                        if sample_reject {
                            gate_sample_rejects += 1;
                        } else {
                            gate_sample_survivors += 1;
                        }

                        gate_sample_results[target_index] =
                            Some(GateSampleWindow {
                                stage0_rejected: sample_stage0_rejected,
                                stage0_decided: sample_stage0_decided,
                                stage0_passed: sample_stage0_passed,
                                stage0_fallback: sample_stage0_fallback,
                                hits,
                                survives: sample_survives,
                                bounded_ms: sample_bounded_ms,
                                stats: sample_stats,
                                verified_score: score,
                            });
                    }

                    let sample_n = gate_sample_count as f64;
                    let survivor_fraction =
                        gate_sample_survivors as f64 / sample_n;

                    let filter_work_per_window =
                        sample_filter_work_ms / sample_n;

                    let parasail_per_window =
                        sample_parasail_ms / sample_n;

                    gate_sample_filter_cost_per_window =
                        filter_work_per_window
                            + survivor_fraction * parasail_per_window;

                    gate_sample_bypass_cost_per_window =
                        parasail_per_window;

                    whole_query_bypass =
                        gate_sample_filter_cost_per_window
                            >= gate_sample_bypass_cost_per_window;

                    println!(
                        "Gate sample results: windows={} rejects={} survivors={}",
                        gate_sample_count,
                        gate_sample_rejects,
                        gate_sample_survivors
                    );

                    println!(
                        "Gate sample costs: filter_work={:.5} ms/window Parasail={:.5} ms/window",
                        filter_work_per_window,
                        parasail_per_window
                    );

                    println!(
                        "Gate sample predicted routes: filter={:.5} ms/window bypass={:.5} ms/window",
                        gate_sample_filter_cost_per_window,
                        gate_sample_bypass_cost_per_window
                    );

                    println!(
                        "Whole-query gate decision: {} (16-window measured sample)",
                        if whole_query_bypass { "BYPASS" } else { "FILTER" }
                    );
                }
            } else {
                println!("Whole-query gate decision: FILTER (outside marginal sample band)");
            }
        } else {
            println!("Whole-query gate unavailable; preserving exact filter path.");
        }
    } else {
        println!("Whole-query gate: OFF (gate-margin=0)");
    }

    if whole_query_bypass {
        println!(
            "Whole-query bypass active: all targets receive exact Parasail verification."
        );
    }

    if adaptive_cost_auto {
        let aligner = parasail_aligner.as_ref()
            .ok_or_else(|| "Parasail aligner was not initialized for adaptive calibration".to_string())?;
        let mut calibration_window_scratch = Vec::with_capacity(max_target_len);
        for target_index in 0..adaptive_calibration_windows.min(windows.len()) {
            let decode_start = Instant::now();
            windows.decode_into(target_index, &mut calibration_window_scratch)?;
            target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
            target_decode_count += 1;
            let window = calibration_window_scratch.as_slice();
            let verify_start = Instant::now();
            parasail_target_ascii.clear();
            for (base_index, &base) in window.iter().enumerate() {
                let ascii = match base {
                    0 => b'A', 1 => b'C', 2 => b'G', 3 => b'T',
                    _ => return Err(format!("invalid encoded DNA base {} at position {}", base, base_index)),
                };
                parasail_target_ascii.push(ascii);
            }
            let alignment = aligner.align(None, &parasail_target_ascii)
                .map_err(|e| format!("Parasail calibration alignment failed at target {}: {}", target_index, e))?;
            let score = alignment.get_score() as i64;
            // Include target conversion + alignment, matching the normal verifier path.
            let elapsed = verify_start.elapsed();
            let elapsed_ns = elapsed.as_nanos().min(u64::MAX as u128) as u64;
            adaptive_parasail_cost_samples_ns.push(elapsed_ns);
            verification_ms_total += elapsed.as_secs_f64() * 1000.0;
            adaptive_cached_scores[target_index] = Some(score);
            if cross_check_verifier {
                let scalar_score = smith_waterman(query, window);
                if scalar_score != score {
                    return Err(format!("VERIFIER DIFFERENTIAL FAILURE during adaptive calibration at target {}: Parasail={}, scalar={}", target_index, score, scalar_score));
                }
            }
        }
        adaptive_parasail_cost_samples_ns.sort_unstable();
        let n = adaptive_parasail_cost_samples_ns.len();
        let parasail_median_ns = if n % 2 == 1 {
            adaptive_parasail_cost_samples_ns[n / 2] as f64
        } else {
            (adaptive_parasail_cost_samples_ns[n / 2 - 1] as f64
                + adaptive_parasail_cost_samples_ns[n / 2] as f64) / 2.0
        };
        println!("Adaptive Parasail calibration: {} windows; median {:.0} ns/window; warm-up time included in verification total", n, parasail_median_ns);
    }

    // Reuse hit-vector capacity across all targets; most windows have only
    // a small restricted hit list, so per-target allocation is avoidable.
    let mut hits: Vec<Hit> = Vec::with_capacity(64);
    let mut target_window_scratch = Vec::with_capacity(max_target_len);
    for window_index in 0..windows.len() {
        let mut window_loaded = false;
        if !packed_lazy_stage0 {
            let decode_start = Instant::now();
            windows.decode_into(window_index, &mut target_window_scratch)?;
            target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
            target_decode_count += 1;
            window_loaded = true;
        }
        hits.clear();
        let mut hit_time = 0.0f64;

        let mut stage0_rejected = false;
        let mut stage0_decided = false;

        let cached_gate_sample =
            gate_sample_results.get(window_index).and_then(|x| x.as_ref());

        if let Some(sample) = cached_gate_sample {
            if sample.stage0_rejected {
                stage0_rejected_windows += 1;
            }
            if sample.stage0_passed {
                stage0_passed_windows += 1;
            }
            if sample.stage0_fallback {
                stage0_fallback_windows += 1;
            }

            if !whole_query_bypass {
                hits = sample.hits.clone();
                stage0_rejected = sample.stage0_rejected;
                stage0_decided = sample.stage0_decided;
            }
        }

        if cached_gate_sample.is_none() && !whole_query_bypass {
            if stage0_enabled && stage0.is_none() {
                stage0_fallback_windows += 1;
                if stage0_scan_only {
                    stage0_decided = true;
                }
            }

            if let Some(stage0_index) = stage0.as_mut() {
                let scan_start = Instant::now();
                let mut sparse_hits_collected = false;
                let band_result = if packed_lazy_stage0 {
                    let result = windows.scan_sparse_packed(stage0_index, window_index, &mut hits);
                    sparse_hits_collected = matches!(&result, Ok(Some(_)));
                    result
                } else if stage0_sparse {
                    if stage0_scan_only {
                        stage0_index.scan_band_binned_decision(&target_window_scratch)
                    } else if stage0_restricted {
                        let result = stage0_index
                            .scan_band_sparse_collect_hits(&target_window_scratch, &mut hits);
                        sparse_hits_collected = matches!(&result, Ok(Some(_)));
                        result
                    } else {
                        stage0_index.scan_band_sparse(&target_window_scratch)
                    }
                } else {
                    stage0_index.scan_band(&target_window_scratch)
                };
                stage0_ms_total +=
                    scan_start.elapsed().as_secs_f64() * 1000.0;

                match band_result {
                    Ok(Some(_band)) => {
                        stage0_passed_windows += 1;

                        if stage0_scan_only {
                            // Stage-0 PASS is not a rejection.
                            // Skip hit collection and bounded DP.
                            // Exact Parasail verification still follows.
                            stage0_decided = true;
                        } else {
                        let collect_start = Instant::now();

                        let collect_result = if sparse_hits_collected {
                            Ok(())
                        } else if stage0_restricted {
                            if stage0_sparse {
                                stage0_index.collect_hits_restricted_sparse(
                                    &target_window_scratch, &mut hits
                                )
                            } else {
                                stage0_index.collect_hits_restricted(
                                    &target_window_scratch, &mut hits
                                )
                            }
                        } else {
                            stage0_index.collect_hits(&target_window_scratch, &mut hits)
                        };

                        match collect_result {
                            Ok(()) => {
                                hit_time +=
                                    collect_start.elapsed().as_secs_f64() * 1000.0;
                                stage0_decided = true;
                            }
                            Err(()) => {
                                hits.clear();
                                stage0_fallback_windows += 1;
                            }
                        }
                        }
                    }

                    Ok(None) => {
                        stage0_rejected = true;
                        stage0_decided = true;
                        stage0_rejected_windows += 1;
                    }

                    Err(()) => {
                        stage0_fallback_windows += 1;
                        if stage0_scan_only {
                            stage0_decided = true;
                        }
                    }
                }
            }

            if stage0_rejected {
                // Independent O(H^2) audit needs the original complete hit
                // list even for Stage-0 rejects. Production filter-only mode
                // skips this enumeration when --skip-quadratic-reference is set.
                if !skip_quadratic_reference {
                    if !window_loaded {
                        let decode_start = Instant::now();
                        windows.decode_into(window_index, &mut target_window_scratch)?;
                        target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
                        target_decode_count += 1;
                        window_loaded = true;
                    }
                    let start = Instant::now();
                    hits = exact_hits(query, &target_window_scratch);
                    hit_time += start.elapsed().as_secs_f64() * 1000.0;
                }
            } else if !stage0_decided {
                // Original V7-B fallback path.
                if !window_loaded {
                    let decode_start = Instant::now();
                    windows.decode_into(window_index, &mut target_window_scratch)?;
                    target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
                    target_decode_count += 1;
                    window_loaded = true;
                }
                for _ in 0..repeats {
                    let start = Instant::now();
                    hits = exact_hits(query, &target_window_scratch);
                    hit_time += start.elapsed().as_secs_f64() * 1000.0;
                }
            }

        }

        let hit_average = hit_time / repeats as f64;
        hit_ms_total += hit_average;
        if cached_gate_sample.is_none() {
            total_hits += hits.len() as u64;
            maximum_hits = maximum_hits.max(hits.len());
        }

        let reference_cost: Option<Option<i64>> = if skip_quadratic_reference {
            None
        } else if hits.len() <= reference_max_hits {
            let start = Instant::now();
            let (cost, stats) = quadratic_min_cost(&hits, blocks, residual);
            ref_ms_total += start.elapsed().as_secs_f64() * 1000.0;
            ref_pair_checks += stats.pair_checks;
            ref_legal_predecessors += stats.legal_predecessors;
            ref_transition_evaluations += stats.transition_evaluations;
            reference_windows += 1;
            Some(cost)
        } else {
            skipped_reference_windows += 1;
            None
        };

        // Audit mode evaluates every target. Filter-only mode deliberately does
        // not score rejected targets; it scores only candidates that survive
        // the exact threshold filter, which is the real filter-and-verify path.
        let full_audit_score = if filter_only {
            None
        } else {
            if !window_loaded {
                let decode_start = Instant::now();
                windows.decode_into(window_index, &mut target_window_scratch)?;
                target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
                target_decode_count += 1;
                window_loaded = true;
            }
            let start = Instant::now();
            let score = smith_waterman(query, &target_window_scratch);
            full_sw_audit_ms += start.elapsed().as_secs_f64() * 1000.0;
            Some(score)
        };

        for (threshold_index, &threshold) in thresholds.iter().enumerate() {
            let slack = checked_threshold_slack(query.len(), threshold)?;
            let hit_cutoff_bypass = adaptive_bypass_hit_cutoff
                .map(|cutoff| stage0_decided && !stage0_rejected && hits.len() >= cutoff)
                .unwrap_or(false);
            let cost_model_bypass = if adaptive_cost_auto
                && window_index >= adaptive_calibration_windows
                && stage0_decided && !stage0_rejected
            {
                adaptive_cost_model
                    .map(|model| model.predicted_dp_ns(hits.len()) > model.parasail_ns_per_window)
                    .unwrap_or(false)
            } else {
                false
            };
            let adaptive_bypass = hit_cutoff_bypass || cost_model_bypass;

            let scan_only_survives =
                stage0_scan_only && stage0_decided && !stage0_rejected;

            let mut survives =
                adaptive_bypass
                    || whole_query_bypass
                    || scan_only_survives
                    || cached_gate_sample.map(|s| s.survives).unwrap_or(false);

            let mut last_stats = cached_gate_sample
                .map(|s| s.stats)
                .unwrap_or_default();

            let mut elapsed = cached_gate_sample
                .map(|s| s.bounded_ms)
                .unwrap_or(0.0);
            if adaptive_bypass {
                totals[threshold_index].adaptive_bypassed += 1;
            }
            if whole_query_bypass {
                totals[threshold_index].whole_query_bypassed += 1;
            }
            if scan_only_survives {
                totals[threshold_index].scan_only_bypassed += 1;
            }
            if !stage0_rejected
                && !adaptive_bypass
                && !whole_query_bypass
                && !stage0_scan_only
                && cached_gate_sample.is_none()
            {
                for _ in 0..repeats {
                    let start = Instant::now();
                    let (decision, stats) =
                        bounded_has_chain_sorted_with_scratch(
                            &hits,
                            blocks,
                            residual,
                            slack,
                            &mut bounded_scratch,
                        );
                    elapsed += start.elapsed().as_secs_f64() * 1000.0;
                    survives = decision;
                    last_stats = stats;
                }
            }
            if adaptive_cost_auto
                && window_index < adaptive_calibration_windows
                && stage0_decided && !stage0_rejected
            {
                let dp_ns = ((elapsed / repeats as f64) * 1_000_000.0)
                    .max(0.0).min(u64::MAX as f64) as u64;
                adaptive_calibration_samples.push((hits.len(), last_stats.transition_evaluations, dp_ns));
            }
            if adaptive_cost_auto
                && window_index + 1 == adaptive_calibration_windows
            {
                let parasail_median_ns = if adaptive_parasail_cost_samples_ns.is_empty() {
                    0.0
                } else {
                    let v = &adaptive_parasail_cost_samples_ns;
                    if v.len() % 2 == 1 { v[v.len() / 2] as f64 }
                    else { (v[v.len() / 2 - 1] as f64 + v[v.len() / 2] as f64) / 2.0 }
                };
                adaptive_cost_model = fit_adaptive_cost_model(
                    &adaptive_calibration_samples,
                    parasail_median_ns,
                );
                if let Some(model) = adaptive_cost_model {
                    println!("Adaptive cost model fitted: samples={}; transitions(h)=({:.3})x^2+({:.3})x+({:.3}), x=hits/{:.0}; DP={:.3} ns/transition; Parasail median={:.0} ns/window",
                        model.samples, model.a, model.b, model.c, model.hit_scale,
                        model.ns_per_transition, model.parasail_ns_per_window);
                } else {
                    println!("WARNING: adaptive cost model unavailable ({} usable Stage-0 calibration samples); automatic bypass remains disabled",
                        adaptive_calibration_samples.len());
                }
            }
            let average = elapsed / repeats as f64;
            let total = &mut totals[threshold_index];
            total.bounded_ms += average;
            total.bounded_stats.predecessor_blocks_scanned += last_stats.predecessor_blocks_scanned;
            total.bounded_stats.diagonal_range_hits += last_stats.diagonal_range_hits;
            total.bounded_stats.target_order_passes += last_stats.target_order_passes;
            total.bounded_stats.transition_evaluations += last_stats.transition_evaluations;
            total.bounded_stats.dp_nodes_kept += last_stats.dp_nodes_kept;
            total.bounded_stats.terminal_checks += last_stats.terminal_checks;

            let reference_survives = reference_cost.map(|cost| cost.map_or(false, |v| v <= slack));
            if let Some(expected) = reference_survives.filter(
                |_| !whole_query_bypass && !adaptive_bypass
            ) {
                total.reference_checked += 1;
                if expected != survives {
                    return Err(format!(
                        "DP DIFFERENTIAL FAILURE at window {} threshold {}: reference_survives={}, bounded_survives={}, hits={}, reference_cost={:?}, slack={}",
                        window_index, threshold, expected, survives, hits.len(), reference_cost.unwrap(), slack
                    ));
                }
            }

            let reject = slack < kill_cost(blocks, residual) && !survives;
            let verified_score = if reject {
                None
            } else if let Some(score) = full_audit_score {
                Some(score)
            } else if let Some(sample) = cached_gate_sample {
                Some(sample.verified_score)
            } else if let Some(score) = adaptive_cached_scores.get(window_index).copied().flatten() {
                Some(score)
            } else {
                if !window_loaded {
                    let decode_start = Instant::now();
                    windows.decode_into(window_index, &mut target_window_scratch)?;
                    target_decode_ms_total += decode_start.elapsed().as_secs_f64() * 1000.0;
                    target_decode_count += 1;
                    window_loaded = true;
                }
                let window = target_window_scratch.as_slice();
                let verify_start = Instant::now();

                let score = match verifier {
                    VerificationMode::Scalar => {
                        smith_waterman(query, window)
                    }

                    VerificationMode::Parasail => {
                        // Reuse the allocation across survivors.
                        parasail_target_ascii.clear();

                        for (index, &base) in window.iter().enumerate() {
                            let ascii = match base {
                                0 => b'A',
                                1 => b'C',
                                2 => b'G',
                                3 => b'T',
                                _ => {
                                    return Err(format!(
                                        "invalid encoded DNA base {} at position {}",
                                        base, index
                                    ));
                                }
                            };

                            parasail_target_ascii.push(ascii);
                        }

                        let aligner = parasail_aligner.as_ref().ok_or_else(|| {
                            "Parasail aligner was not initialized".to_string()
                        })?;

                        let alignment = aligner
                            .align(None, &parasail_target_ascii)
                            .map_err(|e| {
                                format!(
                                    "Parasail alignment failed at target {}: {}",
                                    window_index, e
                                )
                            })?;

                        let parasail_score = alignment.get_score() as i64;

                        if cross_check_verifier {
                            let scalar_score = smith_waterman(query, window);

                            if parasail_score != scalar_score {
                                return Err(format!(
                                    "VERIFIER DIFFERENTIAL FAILURE at target {}:                                      Parasail={}, scalar={}",
                                    window_index, parasail_score, scalar_score
                                ));
                            }
                        }

                        parasail_score
                    }
                };

                verification_ms_total +=
                    verify_start.elapsed().as_secs_f64() * 1000.0;

                Some(score)
            };
            if !filter_only {
                if let Some(score) = full_audit_score {
                    if reject && score >= threshold {
                        total.false_rejections += 1;
                        return Err(format!(
                            "FALSE REJECTION at window {} threshold {}: exact SW score={}, slack={}, hits={}",
                            window_index, threshold, score, slack, hits.len()
                        ));
                    }
                }
            }

            let filter_decision = if reject { "REJECT" } else { "SURVIVE" };
            let final_decision = match verified_score {
                Some(score) if score >= threshold => "ACCEPT",
                Some(_) => "BELOW_THRESHOLD",
                None => "NOT_VERIFIED",
            };
            if let Some(writer) = decision_writer.as_mut() {
                let score_field = verified_score.map(|v| v.to_string()).unwrap_or_default();
                let phase_write_start = Instant::now();
                writeln!(writer, "{}\t{}\t{}\t{}\t{}\t{}",
                    query_id, window_index, threshold, filter_decision, score_field, final_decision)
                    .map_err(|e| format!("cannot write decision for {} target {} threshold {}: {e}", query_id, window_index, threshold))?;
                phase_decision_write_ms += phase_write_start.elapsed().as_secs_f64() * 1000.0;
            }
            if survives { total.chain_survivors += 1; }
            if reject { total.rejected += 1; }
        }

        if (window_index + 1) % 100 == 0 || window_index + 1 == windows.len() {
            println!("Processed {}/{} windows; latest hits={}; max hits so far={}",
                window_index + 1, windows.len(), hits.len(), maximum_hits);
        }
    }

    let run_wall_ms = end_to_end_start.elapsed().as_secs_f64() * 1000.0;
    println!("\nSTAGE PROFILE (totals across {} windows)", windows.len());

    if stage0_enabled {
        println!("Stage-0 query-index setup: {:10.3} ms", stage0_setup_ms);
        println!("Stage-0 diagonal-band scan: {:10.3} ms total; {:9.5} ms/window average",
            stage0_ms_total, stage0_ms_total / windows.len() as f64);
        println!("Stage-0 outcomes: rejected {}; passed {}; fallback {}",
            stage0_rejected_windows, stage0_passed_windows, stage0_fallback_windows);
        if let Some(index) = stage0.as_ref() {
            let p = index.profile;
            println!("PHASE DIAGNOSTIC STAGE0_INTERNAL scans={} target_bases={} prepare_ms={:.3} packed_iter_and_mask_ms={:.3} diagonal_order_ms={:.3} sliding_window_ms={:.3} hit_reconstruct_ms={:.3} cleanup_ms={:.3}",
                p.scan_calls, p.target_bases, p.prepare_ms, p.packed_iter_and_mask_ms,
                p.diagonal_order_ms, p.sliding_window_ms, p.hit_reconstruct_ms, p.cleanup_ms);
        }
    }

    println!("Exact 8-mer hit enumeration/collection: {:10.3} ms total; {:9.5} ms/window average", hit_ms_total, hit_ms_total / windows.len() as f64);
    println!("Quadratic O(H^2) reference: {:10.3} ms; {} windows checked; {} skipped by hit cap",
        ref_ms_total, reference_windows, skipped_reference_windows);
    if filter_only {
        println!("Exact SW survivor verification: {:10.3} ms total", verification_ms_total);
        println!("Full-SW audit baseline: NOT RUN (use Parasail frozen truth to detect false rejections)");
    } else {
        println!("Full-SW audit over every target: {:10.3} ms total", full_sw_audit_ms);
        println!("Survivor-only verification time: not separately measured in full-SW audit mode");
    }
    println!("Hit counts: total {}; average {:.1}; maximum {}", total_hits, total_hits as f64 / windows.len() as f64, maximum_hits);
    println!("Reference pair checks: {}; legal predecessors: {}; reference transitions: {}",
        ref_pair_checks, ref_legal_predecessors, ref_transition_evaluations);

    println!("\nTHRESHOLD RESULTS");
    println!("T | survivors | rejects | adaptive bypass | false rejects* | ref checked | DP mismatches | bounded ms | filter ms total | verify ms | pipeline ms | prev-block scans | range hits | target-order passes | transitions");
    for (index, &threshold) in thresholds.iter().enumerate() {
        let total = &totals[index];
        let filter_ms = stage0_setup_ms + stage0_ms_total + hit_ms_total + total.bounded_ms;
        let verify_ms = if filter_only { verification_ms_total } else { 0.0 };
        let pipeline_ms = filter_ms + verify_ms + parasail_setup_ms;
        println!("{} | {} | {} | {} | {} | {} | {} | {:.3} | {:.3} | {:.3} | {:.3} | {} | {} | {} | {}",
            threshold,
            total.chain_survivors,
            total.rejected,
            total.adaptive_bypassed,
            if filter_only { "NA".to_string() } else { total.false_rejections.to_string() },
            total.reference_checked,
            total.reference_mismatches,
            total.bounded_ms,
            filter_ms,
            verify_ms,
            pipeline_ms,
            total.bounded_stats.predecessor_blocks_scanned,
            total.bounded_stats.diagonal_range_hits,
            total.bounded_stats.target_order_passes,
            total.bounded_stats.transition_evaluations);
    }

    for (index, &threshold) in thresholds.iter().enumerate() {
        println!(
            "Whole-query bypass windows at T={}: {}",
            threshold,
            totals[index].whole_query_bypassed
        );
        println!(
            "Stage-0 scan-only bypass windows at T={}: {}",
            threshold,
            totals[index].scan_only_bypassed
        );
    }

    if gate_sample_used {
        println!(
            "Gate sample summary: windows={} rejects={} survivors={} predicted_filter={:.5} ms/window predicted_bypass={:.5} ms/window selected={}",
            gate_sample_count,
            gate_sample_rejects,
            gate_sample_survivors,
            gate_sample_filter_cost_per_window,
            gate_sample_bypass_cost_per_window,
            if whole_query_bypass { "BYPASS" } else { "FILTER" }
        );
    }

    println!("\nInterpretation safeguards:");
    println!("- The quadratic reference is a correctness comparator, not part of the production filter timing.");
    println!("- In filter-only mode, every survivor receives exact SW verification; rejected targets are not scored.");
    println!("- In filter-only mode, false-negative detection must be performed by joining filter decisions to the frozen Parasail truth TSV.");
    println!("- In full-SW audit mode, every processed target is exact-scored and any false rejection aborts the run.");
    println!("- Bounded/reference equality applies only to windows counted as reference-checked.");
    println!("- Filter timing is hit enumeration plus bounded chain decision; pipeline timing adds exact verification of survivors.");
    println!("- Process wall time {:.3} ms includes FASTA parsing and output, and is reported separately from stage totals.", run_wall_ms);
    let phase_flush_start = Instant::now();
    if let Some(writer) = decision_writer.as_mut() {
        writer.flush().map_err(|e| format!("cannot flush decision TSV: {e}"))?;
        println!("Per-pair decision TSV written for query_id={query_id}: {}", decision_tsv.unwrap());
    }
    let phase_flush_ms = phase_flush_start.elapsed().as_secs_f64() * 1000.0;
    println!("PHASE DIAGNOSTIC output_open_header_ms={:.3} decision_write_calls_ms={:.3} output_flush_ms={:.3}",
        phase_output_open_ms, phase_decision_write_ms, phase_flush_ms);
    println!("PHASE DIAGNOSTIC target_decode_ms={:.3} target_decode_count={} target_load_mode={}",
        target_decode_ms_total, target_decode_count, target_load_mode);
    Ok(())
}

fn usage() {
    eprintln!("Usage:");
    eprintln!("  rgea_v14_q8 --build-packed-cache TARGETS.fa CACHE_DIR");
    eprintln!("  Set RGEA_PACKED_CACHE_DIR=CACHE_DIR to auto-load a matching packed target cache during --fasta runs.");
    eprintln!("  Set RGEA_MMAP_LAZY_STAGE0=1 with strict Parasail/filter-only/sparse-restricted settings to scan mapped packed targets before decoding survivors.");
    eprintln!("  rgea_bounded_chain_dp_v6_flat --self-test");
    eprintln!("  rgea_v14_q8 --fasta QUERY.fa WINDOWS.fa --thresholds 270 [--stage0 | --stage0-dense-restricted | --stage0-sparse-restricted] [--query-id q00] [--decision-tsv decisions.tsv] [--filter-only] [--skip-quadratic-reference] [--repeats 1] [--max-windows 520] [--adaptive-dp-bypass-hits N | --adaptive-dp-bypass-auto] [--adaptive-calibration-windows 16] [--gate-margin FLOAT] [--stage0-scan-only]");
}



// ============================================================
// V14 Q8 DIAGNOSTIC-ONLY BAND-RESTRICTED DP MEASUREMENT
// ============================================================



fn run_sparse_dense_equivalence_tests() {
    println!("V14 Q8 SPARSE STAGE-0 DENSE/Sparse DIFFERENTIAL TESTS");

    let mut exhaustive_checks = 0u64;
    let mut full_scratch = BoundedScratch::default();
    let mut dense_scratch = BoundedScratch::default();
    let mut sparse_scratch = BoundedScratch::default();

    // Every eligible slack for the exhaustive two-block Q8 panel (65,536 pairs).
    let sequences = binary_two_block_sequences();
    let n = 2 * Q;
    let blocks = 2usize;
    let residual = 0usize;
    let kill = kill_cost(blocks, residual);

        for query in &sequences {
            for target in &sequences {
                let hits = exact_hits(query, target);
                let (reference_cost, _) =
                    quadratic_min_cost(&hits, blocks, residual);

                let score = smith_waterman(query, target);

                for slack in 0..kill {
                    let dense_opt = Stage0Index::new(query, slack);
                    let sparse_opt = Stage0Index::new(query, slack);

                    assert_eq!(
                        dense_opt.is_some(),
                        sparse_opt.is_some(),
                        "dense/sparse eligibility mismatch"
                    );

                    let (Some(mut dense), Some(mut sparse)) =
                        (dense_opt, sparse_opt)
                    else {
                        continue;
                    };

                    let dense_band = dense.scan_band(target)
                        .expect("dense scan failed");

                    let sparse_band = sparse.scan_band_sparse(target)
                        .expect("sparse scan failed");

                    assert_eq!(
                        dense_band.is_some(),
                        sparse_band.is_some(),
                        "exhaustive dense/sparse PASS/REJECT mismatch"
                    );

                    let brute = stage0_brute_band_pass(
                        &hits, blocks, dense.w, dense.pstar
                    );

                    assert_eq!(
                        dense_band.is_some(),
                        brute,
                        "dense scan differs from brute band reference"
                    );

                    let expected =
                        reference_cost.map_or(false, |cost| cost <= slack);

                    let threshold = 2 * n as i64 - slack;

                    if sparse_band.is_none() {
                        assert!(
                            !expected && score < threshold,
                            "sparse false rejection in exhaustive test"
                        );
                    }

                    let mut dense_hits = Vec::new();
                    let mut sparse_hits = Vec::new();

                    dense.collect_hits_restricted(target, &mut dense_hits)
                        .expect("dense restricted collector failed");

                    // Repeat the sparse scan on the same index to test
                    // touched-cell cleanup and generation-stamp reuse.
                    let repeated = sparse.scan_band_sparse(target)
                        .expect("repeated sparse scan failed");

                    assert_eq!(
                        repeated.is_some(),
                        sparse_band.is_some(),
                        "sparse repeated scan changed its decision"
                    );

                    sparse.collect_hits_restricted_sparse(
                        target, &mut sparse_hits
                    ).expect("sparse restricted collector failed");

                    let mut fused = Stage0Index::new(query, slack)
                        .expect("fused sparse Stage-0 unexpectedly ineligible");
                    let mut fused_hits = Vec::new();
                    let fused_band = fused.scan_band_sparse_collect_hits(
                        target, &mut fused_hits
                    ).expect("fused sparse scan/collection failed");
                    assert_eq!(fused_band.is_some(), sparse_band.is_some(),
                        "fused sparse Stage-0 decision mismatch");
                    assert_eq!(fused_hits, sparse_hits,
                        "fused sparse and separate sparse hit lists differ");

                    assert_eq!(
                        dense_hits,
                        sparse_hits,
                        "exhaustive dense/sparse hit-list mismatch"
                    );

                    assert!(
                        sparse_hits.iter().all(|h| hits.binary_search(h).is_ok()),
                        "sparse collector produced a non-exact hit"
                    );

                    let full_dp = bounded_has_chain_sorted_with_scratch(
                        &hits, blocks, residual, slack, &mut full_scratch
                    ).0;

                    let dense_dp = bounded_has_chain_sorted_with_scratch(
                        &dense_hits, blocks, residual, slack, &mut dense_scratch
                    ).0;

                    let sparse_dp = bounded_has_chain_sorted_with_scratch(
                        &sparse_hits, blocks, residual, slack, &mut sparse_scratch
                    ).0;

                    assert_eq!(full_dp, expected);
                    assert_eq!(dense_dp, expected);
                    assert_eq!(sparse_dp, expected);

                    exhaustive_checks += 1;
                }
            }
        }

    println!(
        "PASS exhaustive dense/sparse binary DNA: {} checks",
        exhaustive_checks
    );

    // 1,500 random cases; examine every eligible slack, not just
    // a short hand-picked list.
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let mut random_checks = 0u64;

    for case_index in 0..1500 {
        let lengths = [16usize, 17, 23, 24, 31, 32, 39, 40, 47, 48, 63, 64];
        let query_len = lengths[rng.below(lengths.len())];
        let target_len = query_len + rng.below(65);

        let query: Vec<u8> = (0..query_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        let target: Vec<u8> = (0..target_len)
            .map(|_| rng.below(4) as u8)
            .collect();

        let blocks = query.len() / Q;
        let residual = query.len() % Q;
        let kill = kill_cost(blocks, residual);

        let hits = exact_hits(&query, &target);
        let (reference_cost, _) =
            quadratic_min_cost(&hits, blocks, residual);
        let score = smith_waterman(&query, &target);

        for slack in 0..kill {
            let dense_opt = Stage0Index::new(&query, slack);
            let sparse_opt = Stage0Index::new(&query, slack);

            assert_eq!(dense_opt.is_some(), sparse_opt.is_some());

            let (Some(mut dense), Some(mut sparse)) =
                (dense_opt, sparse_opt)
            else {
                continue;
            };

            let dense_band = dense.scan_band(&target)
                .expect("random dense scan failed");

            let sparse_band = sparse.scan_band_sparse(&target)
                .expect("random sparse scan failed");

            assert_eq!(
                dense_band.is_some(),
                sparse_band.is_some(),
                "random dense/sparse decision mismatch: case={case_index}, slack={slack}"
            );

            assert_eq!(
                dense_band.is_some(),
                stage0_brute_band_pass(
                    &hits, blocks, dense.w, dense.pstar
                ),
                "dense scan differs from brute reference"
            );

            let expected =
                reference_cost.map_or(false, |cost| cost <= slack);

            let threshold = 2 * query_len as i64 - slack;

            if sparse_band.is_none() {
                assert!(
                    !expected && score < threshold,
                    "random sparse false rejection: case={case_index}, slack={slack}"
                );
            }

            let mut dense_hits = Vec::new();
            let mut sparse_hits = Vec::new();

            dense.collect_hits_restricted(&target, &mut dense_hits)
                .expect("random dense restricted collector failed");

            sparse.collect_hits_restricted_sparse(
                &target, &mut sparse_hits
            ).expect("random sparse restricted collector failed");

            let mut fused = Stage0Index::new(&query, slack)
                .expect("random fused sparse Stage-0 unexpectedly ineligible");
            let mut fused_hits = Vec::new();
            let fused_band = fused.scan_band_sparse_collect_hits(
                &target, &mut fused_hits
            ).expect("random fused sparse scan/collection failed");
            assert_eq!(fused_band.is_some(), sparse_band.is_some(),
                "random fused sparse decision mismatch");
            assert_eq!(fused_hits, sparse_hits,
                "random fused and separate sparse hit lists differ");

            assert_eq!(
                dense_hits,
                sparse_hits,
                "random dense/sparse retained hits differ"
            );

            assert!(
                sparse_hits.iter().all(|h| hits.binary_search(h).is_ok()),
                "random sparse hit is not in exact-hit list"
            );

            let full_dp = bounded_has_chain_sorted_with_scratch(
                &hits, blocks, residual, slack, &mut full_scratch
            ).0;

            let restricted_dp = bounded_has_chain_sorted_with_scratch(
                &sparse_hits, blocks, residual, slack, &mut sparse_scratch
            ).0;

            assert_eq!(full_dp, expected);
            assert_eq!(restricted_dp, expected);

            random_checks += 1;
        }
    }

    println!(
        "PASS randomized dense/sparse tests across every eligible slack: {} checks",
        random_checks
    );

    println!(
        "RESULT: PASS — sparse and dense scans, hit lists and DP decisions agree."
    );
}


fn run_band_diagnostic_cli() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();

    let value = |flag: &str| -> Result<String, String> {
        let i = args.iter().position(|x| x == flag)
            .ok_or_else(|| format!("missing required argument {flag}"))?;

        args.get(i + 1).cloned()
            .ok_or_else(|| format!("missing value after {flag}"))
    };

    let fasta_i = args.iter().position(|x| x == "--fasta")
        .ok_or_else(|| "missing --fasta QUERY.fa WINDOWS.fa".to_string())?;

    let query_path = args.get(fasta_i + 1)
        .cloned().ok_or_else(|| "missing query FASTA path".to_string())?;

    let windows_path = args.get(fasta_i + 2)
        .cloned().ok_or_else(|| "missing windows FASTA path".to_string())?;

    let threshold_text = value("--thresholds")?;
    let query_id = value("--query-id")?;
    let output_text = value("--output")?;
    let thresholds = parse_thresholds(&threshold_text)?;
    let use_sparse = args.iter().any(|x| x == "--sparse");

    if thresholds.is_empty() {
        return Err("no thresholds supplied".to_string());
    }

    let max_windows = match args.iter().position(|x| x == "--max-windows") {
        Some(i) => args.get(i + 1)
            .ok_or_else(|| "missing value after --max-windows".to_string())?
            .parse::<usize>()
            .map_err(|e| format!("invalid --max-windows: {e}"))?,
        None => usize::MAX,
    };

    if max_windows == 0 {
        return Err("--max-windows must be positive".to_string());
    }

    let query_records = parse_fasta(&query_path)?;
    if query_records.len() != 1 {
        return Err(format!(
            "expected one query sequence; found {}",
            query_records.len()
        ));
    }

    let query = query_records.into_iter().next().unwrap();
    let all_windows = parse_fasta(&windows_path)?;
    let windows: Vec<Vec<u8>> = all_windows.into_iter()
        .take(max_windows)
        .collect();

    if windows.is_empty() {
        return Err("no target windows were loaded".to_string());
    }

    let blocks = query.len() / Q;
    let residual = query.len() % Q;

    if blocks == 0 {
        return Err("query must contain at least one complete 8-mer block".to_string());
    }

    let query_len_i64 = i64::try_from(query.len())
        .map_err(|_| "query length does not fit i64".to_string())?;
    let max_score = query_len_i64.checked_mul(2)
        .ok_or_else(|| "maximum score overflow".to_string())?;

    let mut indexes: Vec<Option<Stage0Index>> = Vec::new();

    for &threshold in &thresholds {
        let slack = max_score.checked_sub(threshold)
            .ok_or_else(|| "threshold slack overflow".to_string())?;
        indexes.push(Stage0Index::new(&query, slack));
    }

    let mut full_scratch: Vec<BoundedScratch> = thresholds.iter()
        .map(|_| BoundedScratch::default()).collect();

    let mut restricted_scratch: Vec<BoundedScratch> = thresholds.iter()
        .map(|_| BoundedScratch::default()).collect();

    #[derive(Default)]
    struct Totals {
        passed: u64,
        rejected: u64,
        fallback: u64,
        windows: u64,
        full_hits: u64,
        restricted_hits: u64,
        full_transitions: u64,
        restricted_transitions: u64,
        full_range_hits: u64,
        restricted_range_hits: u64,
        full_dp_ms: f64,
        restricted_dp_ms: f64,
        stage0_scan_ms: f64,
        full_hit_collection_ms: f64,
        restricted_collection_ms: f64,
        mismatches: u64,
        subset_errors: u64,
    }

    let mut totals: Vec<Totals> = thresholds.iter()
        .map(|_| Totals::default()).collect();

    let output_path = Path::new(&output_text);

    if output_path.exists() {
        return Err(format!(
            "refusing to overwrite diagnostic output: {output_text}"
        ));
    }

    if let Some(parent) = output_path.parent()
        .filter(|p| !p.as_os_str().is_empty())
    {
        fs::create_dir_all(parent)
            .map_err(|e| format!("cannot create output directory: {e}"))?;
    }

    let file = fs::File::create(output_path)
        .map_err(|e| format!("cannot create output TSV: {e}"))?;

    let mut writer = BufWriter::new(file);

    writeln!(
        writer,
        "query_id\ttarget_index\tthreshold\tstage0_status\tw\tpstar\tfull_hits\trestricted_hits\thits_removed\tfull_dp_survives\trestricted_dp_survives\tfull_transition_evaluations\trestricted_transition_evaluations\tfull_range_hits\trestricted_range_hits\tfull_hit_collection_ms\trestricted_collection_ms\tstage0_scan_ms\tfull_dp_ms\trestricted_dp_ms"
    ).map_err(|e| e.to_string())?;

    for (target_index, window) in windows.iter().enumerate() {
        let full_collect_start = Instant::now();
        let full_hits = exact_hits(&query, window);
        let full_collect_ms = full_collect_start.elapsed().as_secs_f64() * 1000.0;

        for ti in 0..thresholds.len() {
            let threshold = thresholds[ti];
            let slack = checked_threshold_slack(query.len(), threshold)?;

            let (w, pstar) = indexes[ti].as_ref()
                .map(|x| (x.w, x.pstar))
                .unwrap_or((0, 0));

            let mut restricted_hits: Vec<Hit> = Vec::new();
            let mut status = "FALLBACK";
            let mut stage0_scan_ms = 0.0f64;
            let mut restricted_collect_ms = 0.0f64;

            if let Some(index) = indexes[ti].as_mut() {
                let scan_start = Instant::now();
                let scan_result = if use_sparse {
                    index.scan_band_sparse(window)
                } else {
                    index.scan_band(window)
                };
                stage0_scan_ms =
                    scan_start.elapsed().as_secs_f64() * 1000.0;

                match scan_result {
                    Ok(None) => {
                        status = "REJECT";
                    }
                    Ok(Some(_band)) => {
                        let collect_start = Instant::now();
                        let collect_result = if use_sparse {
                            index.collect_hits_restricted_sparse(
                                window, &mut restricted_hits
                            )
                        } else {
                            index.collect_hits_restricted(
                                window, &mut restricted_hits
                            )
                        };

                        restricted_collect_ms =
                            collect_start.elapsed().as_secs_f64() * 1000.0;

                        match collect_result {
                            Ok(()) => status = "PASS",
                            Err(()) => {
                                status = "FALLBACK";
                                restricted_hits.extend(full_hits.iter().copied());
                            }
                        }
                    }
                    Err(()) => {
                        status = "FALLBACK";
                        restricted_hits.extend(full_hits.iter().copied());
                    }
                }
            } else {
                restricted_hits.extend(full_hits.iter().copied());
            }

            let subset_ok = restricted_hits.iter()
                .all(|h| full_hits.binary_search(h).is_ok());

            if !subset_ok {
                totals[ti].subset_errors += 1;
            }

            let full_dp_start = Instant::now();
            let (full_survives, full_stats) =
                bounded_has_chain_sorted_with_scratch(
                    &full_hits,
                    blocks,
                    residual,
                    slack,
                    &mut full_scratch[ti],
                );
            let full_dp_ms =
                full_dp_start.elapsed().as_secs_f64() * 1000.0;

            let restricted_dp_start = Instant::now();
            let (restricted_survives, restricted_stats) =
                bounded_has_chain_sorted_with_scratch(
                    &restricted_hits,
                    blocks,
                    residual,
                    slack,
                    &mut restricted_scratch[ti],
                );
            let restricted_dp_ms =
                restricted_dp_start.elapsed().as_secs_f64() * 1000.0;

            if full_survives != restricted_survives {
                totals[ti].mismatches += 1;
            }

            let removed = full_hits.len().saturating_sub(restricted_hits.len());

            let t = &mut totals[ti];
            t.windows += 1;
            t.full_hits += full_hits.len() as u64;
            t.restricted_hits += restricted_hits.len() as u64;
            t.full_transitions += full_stats.transition_evaluations;
            t.restricted_transitions += restricted_stats.transition_evaluations;
            t.full_range_hits += full_stats.diagonal_range_hits;
            t.restricted_range_hits += restricted_stats.diagonal_range_hits;
            t.full_dp_ms += full_dp_ms;
            t.restricted_dp_ms += restricted_dp_ms;
            t.stage0_scan_ms += stage0_scan_ms;
            t.full_hit_collection_ms += full_collect_ms;
            t.restricted_collection_ms += restricted_collect_ms;

            match status {
                "PASS" => t.passed += 1,
                "REJECT" => t.rejected += 1,
                _ => t.fallback += 1,
            }

            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
                query_id,
                target_index,
                threshold,
                status,
                w,
                pstar,
                full_hits.len(),
                restricted_hits.len(),
                removed,
                u8::from(full_survives),
                u8::from(restricted_survives),
                full_stats.transition_evaluations,
                restricted_stats.transition_evaluations,
                full_stats.diagonal_range_hits,
                restricted_stats.diagonal_range_hits,
                full_collect_ms,
                restricted_collect_ms,
                stage0_scan_ms,
                full_dp_ms,
                restricted_dp_ms,
            ).map_err(|e| e.to_string())?;
        }
    }

    writer.flush().map_err(|e| e.to_string())?;

    println!("\nV14 Q8 BAND-RESTRICTED DP DIAGNOSTIC");
    println!("Query: {query_id}");
    println!("Query length: {}", query.len());
    println!("Windows: {}", windows.len());
    println!("Output: {output_text}");

    let mut total_mismatches = 0u64;
    let mut total_subset_errors = 0u64;

    for (i, &threshold) in thresholds.iter().enumerate() {
        let t = &totals[i];

        let hit_reduction = if t.full_hits > 0 {
            100.0 * (1.0 - t.restricted_hits as f64 / t.full_hits as f64)
        } else {
            0.0
        };

        let transition_reduction = if t.full_transitions > 0 {
            100.0 * (
                1.0 - t.restricted_transitions as f64
                    / t.full_transitions as f64
            )
        } else {
            0.0
        };

        println!(
            "T={threshold}: pass={} reject={} fallback={} | hits {} -> {} ({:.2}% removed) | transitions {} -> {} ({:.2}% removed) | DP {:.3} -> {:.3} ms | mismatches={} subset_errors={}",
            t.passed,
            t.rejected,
            t.fallback,
            t.full_hits,
            t.restricted_hits,
            hit_reduction,
            t.full_transitions,
            t.restricted_transitions,
            transition_reduction,
            t.full_dp_ms,
            t.restricted_dp_ms,
            t.mismatches,
            t.subset_errors,
        );

        total_mismatches += t.mismatches;
        total_subset_errors += t.subset_errors;
    }

    if total_mismatches != 0 || total_subset_errors != 0 {
        return Err(format!(
            "restricted-hit validation failed: DP mismatches={total_mismatches}, subset errors={total_subset_errors}"
        ));
    }

    println!("RESULT: PASS — restricted DP equals full-hit DP for every window and threshold.");
    Ok(())
}


fn multiword_test_base(state: &mut u64) -> u8 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    ((*state >> 32) & 3) as u8
}

fn run_multiword_stage0_tests() {
    println!("V14 8-MER MULTIWORD STAGE-0 TESTS");

    let query_lengths = [128usize, 512, 1000];
    let mut total_checks = 0u64;

    for query_len in query_lengths {
        let mut length_checks = 0u64;

        for case_index in 0..4usize {
            let mut state =
                0x9e3779b97f4a7c15u64
                ^ ((query_len as u64) << 24)
                ^ case_index as u64;

            let mut query = Vec::with_capacity(query_len);
            for _ in 0..query_len {
                query.push(multiword_test_base(&mut state));
            }

            let target_len = 2000usize;
            let mut target = Vec::with_capacity(target_len);

            for _ in 0..target_len {
                target.push(multiword_test_base(&mut state));
            }

            // Exact embedded positives and controlled mutated matches.
            if case_index == 0 {
                target[500..500 + query_len].copy_from_slice(&query);
            } else if case_index == 2 {
                for i in 0..query_len {
                    target[500 + i] = if i % 8 == 0 {
                        (query[i] + 1) & 3
                    } else {
                        query[i]
                    };
                }
            }

            let blocks = query_len / Q;
            let residual = query_len % Q;

            let mut full_hits = exact_hits(&query, &target);
            full_hits.sort_unstable_by_key(|h| (h.block, h.pos));

            let score = smith_waterman(&query, &target);

            let stage0_kill = kill_cost(blocks, residual);
            let slacks = if query_len == 1000 {
                // Exact direct-test thresholds: T1600 and T1700.
                vec![400i64, 300i64]
            } else {
                vec![(stage0_kill * 65) / 100, stage0_kill / 2]
            };

            for slack in slacks {
                let threshold =
                    2 * query_len as i64 - slack;

                let mut dense = Stage0Index::new(&query, slack)
                    .expect("multiword dense Stage-0 unexpectedly ineligible");

                let mut sparse = Stage0Index::new(&query, slack)
                    .expect("multiword sparse Stage-0 unexpectedly ineligible");

                assert!(
                    blocks <= STAGE0_MAX_BLOCKS,
                    "query exceeds V14 Stage-0 block capacity"
                );

                assert_eq!(
                    dense.words_per_diag,
                    (blocks + 63) / 64
                );

                let dense_band = dense.scan_band(&target)
                    .expect("multiword dense scan failed");

                let sparse_band = sparse.scan_band_sparse(&target)
                    .expect("multiword sparse scan failed");
                let mut binned = Stage0Index::new(&query, slack)
                    .expect("multiword binned Stage-0 unexpectedly ineligible");
                let binned_band = binned.scan_band_binned_decision(&target)
                    .expect("multiword binned scan failed");

                assert_eq!(
                    dense_band.is_some(),
                    sparse_band.is_some(),
                    "multiword dense/sparse Stage-0 decision mismatch"
                );
                assert!(
                    dense_band.is_none() || binned_band.is_some(),
                    "multiword binned Stage-0 rejected a dense-stage survivor"
                );

                if binned_band.is_none() {
                    assert!(
                        score < threshold,
                        "MULTIWORD BINNED FALSE REJECTION: q={query_len}, score={score}, threshold={threshold}"
                    );
                }

                if dense_band.is_none() {
                    assert!(
                        score < threshold,
                        "MULTIWORD FALSE REJECTION: q={query_len}, score={score}, threshold={threshold}"
                    );
                }

                let mut dense_hits = Vec::new();
                let mut sparse_hits = Vec::new();

                dense.collect_hits_restricted(&target, &mut dense_hits)
                    .expect("multiword dense restricted collector failed");

                sparse.collect_hits_restricted_sparse(
                    &target, &mut sparse_hits
                ).expect("multiword sparse restricted collector failed");

                let mut fused = Stage0Index::new(&query, slack)
                    .expect("multiword fused sparse Stage-0 unexpectedly ineligible");
                let mut fused_hits = Vec::new();
                let fused_band = fused.scan_band_sparse_collect_hits(
                    &target, &mut fused_hits
                ).expect("multiword fused sparse scan/collection failed");
                assert_eq!(fused_band.is_some(), sparse_band.is_some(),
                    "multiword fused sparse decision mismatch");
                assert_eq!(fused_hits, sparse_hits,
                    "multiword fused and separate sparse hit lists differ");

                assert_eq!(
                    dense_hits,
                    sparse_hits,
                    "multiword restricted hit lists differ"
                );

                for hit in &dense_hits {
                    let key = (hit.block, hit.pos);
                    assert!(
                        full_hits.binary_search_by_key(
                            &key,
                            |h| (h.block, h.pos)
                        ).is_ok(),
                        "restricted list contains a non-exact hit"
                    );
                }

                let mut full_scratch = BoundedScratch::default();
                let mut restricted_scratch = BoundedScratch::default();

                let (full_decision, _) =
                    bounded_has_chain_sorted_with_scratch(
                        &full_hits,
                        blocks,
                        residual,
                        slack,
                        &mut full_scratch,
                    );

                let (restricted_decision, _) =
                    bounded_has_chain_sorted_with_scratch(
                        &dense_hits,
                        blocks,
                        residual,
                        slack,
                        &mut restricted_scratch,
                    );

                assert_eq!(
                    full_decision,
                    restricted_decision,
                    "multiword restricted DP differs from full-hit DP"
                );

                if !full_decision {
                    assert!(
                        score < threshold,
                        "MULTIWORD FALSE REJECTION after DP: q={query_len}, score={score}, threshold={threshold}"
                    );
                }

                length_checks += 1;
                total_checks += 1;
            }
        }

        println!(
            "PASS multiword q={query_len}: {} differential checks",
            length_checks
        );
    }

    println!(
        "PASS V14 Q8 multiword Stage-0: {} checks",
        total_checks
    );
    println!(
        "RESULT: PASS — multiword dense/sparse scans, restricted hits, \
         DP decisions, and SW rejection guards agree."
    );
}


fn run_piecewise_fasta_cli() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();

    let value = |flag: &str| -> Result<String, String> {
        let i = args.iter().position(|x| x == flag)
            .ok_or_else(|| format!("missing argument {flag}"))?;
        args.get(i + 1).cloned()
            .ok_or_else(|| format!("missing value after {flag}"))
    };

    let fasta_i = args.iter().position(|x| x == "--fasta")
        .ok_or_else(|| "missing --fasta QUERY.fa TARGETS.fa".to_string())?;

    let query_path = args.get(fasta_i + 1)
        .ok_or_else(|| "missing query FASTA".to_string())?;

    let target_path = args.get(fasta_i + 2)
        .ok_or_else(|| "missing target FASTA".to_string())?;

    let thresholds = parse_thresholds(&value("--thresholds")?)?;

    let piece_len = value("--piece-len")?
        .parse::<usize>()
        .map_err(|e| format!("invalid piece length: {e}"))?;

    if piece_len < Q || piece_len % Q != 0 {
        return Err(format!("piece length must be at least {Q} and divisible by {Q}"));
    }

    let query_id = value("--query-id")?;
    let output = value("--output")?;

    let max_windows = match args.iter().position(|x| x == "--max-windows") {
        Some(i) => args.get(i + 1)
            .ok_or_else(|| "missing max-windows value".to_string())?
            .parse::<usize>()
            .map_err(|e| format!("invalid max-windows: {e}"))?,
        None => usize::MAX,
    };

    if max_windows == 0 {
        return Err("max-windows must be positive".to_string());
    }

    let query_records = parse_fasta(query_path)?;
    if query_records.len() != 1 {
        return Err(format!("expected one query; found {}", query_records.len()));
    }

    let query = query_records.into_iter().next().unwrap();
    let all_targets = parse_fasta(target_path)?;

    let targets: Vec<Vec<u8>> = all_targets.into_iter()
        .take(max_windows)
        .collect();

    if targets.is_empty() {
        return Err("no target sequences loaded".to_string());
    }

    let qlen = i64::try_from(query.len())
        .map_err(|_| "query length exceeds i64".to_string())?;

    let max_score = qlen.checked_mul(2)
        .ok_or_else(|| "maximum score overflow".to_string())?;

    let output_path = Path::new(&output);

    if output_path.exists() {
        return Err(format!("refusing to overwrite {output}"));
    }

    if let Some(parent) = output_path.parent()
        .filter(|p| !p.as_os_str().is_empty())
    {
        fs::create_dir_all(parent)
            .map_err(|e| format!("cannot create output directory: {e}"))?;
    }

    let file = fs::File::create(output_path)
        .map_err(|e| format!("cannot create output file: {e}"))?;

    let mut writer = BufWriter::new(file);

    writeln!(
        writer,
        "query_id\ttarget_index\tthreshold\tpiece_len\tpiece_count\tpiece_bounds\ttotal_lower_bound\tloss_budget\tfilter_decision"
    ).map_err(|e| e.to_string())?;

    let mut rejects = vec![0u64; thresholds.len()];
    let mut survivors = vec![0u64; thresholds.len()];

    let started = Instant::now();

    for (target_index, target) in targets.iter().enumerate() {
        let bounds = piecewise_chain_lower_bounds(
            &query,
            target,
            piece_len,
        );

        let total_bound = bounds.iter().try_fold(0i64, |sum, &v| {
            sum.checked_add(v)
        }).ok_or_else(|| "piecewise bound sum overflow".to_string())?;

        let bound_text = bounds.iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",");

        for (ti, &threshold) in thresholds.iter().enumerate() {
            let budget = max_score.checked_sub(threshold)
                .ok_or_else(|| "loss budget overflow".to_string())?;

            let reject = total_bound > budget;

            if reject {
                rejects[ti] += 1;
            } else {
                survivors[ti] += 1;
            }

            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                query_id,
                target_index,
                threshold,
                piece_len,
                bounds.len(),
                bound_text,
                total_bound,
                budget,
                if reject { "REJECT" } else { "SURVIVE" },
            ).map_err(|e| e.to_string())?;
        }
    }

    writer.flush().map_err(|e| e.to_string())?;

    println!("PIECEWISE CERTIFICATE DIAGNOSTIC");
    println!("Query: {query_id}");
    println!("Query length: {}", query.len());
    println!("Piece length: {piece_len}");
    println!("Pieces: {}", query.chunks(piece_len).len());
    println!("Targets: {}", targets.len());

    for (i, threshold) in thresholds.iter().enumerate() {
        println!(
            "T={threshold}: rejects={}, survivors={}",
            rejects[i], survivors[i]
        );
    }

    println!(
        "Certificate calculation time: {:.3} ms",
        started.elapsed().as_secs_f64() * 1000.0
    );
    println!("Output: {output}");

    Ok(())
}


fn run_packed_scan_differential_tests() {
    #[cfg(unix)]
    {
        println!("V14 Q8 PACKED-NATIVE STAGE-0 DIFFERENTIAL TESTS");
        let mut rng = Rng(0x8a17_2026_1217_1042);
        let mut checks = 0usize;
        let mut aligned_fast_path_cases = 0usize;
        for case_index in 0..400usize {
            let query_len = match case_index % 4 {
                0 => 128usize,
                1 => 400usize,
                2 => 1000usize,
                _ => 1008usize,
            };
            let target_len = 2000usize + (case_index % 13);
            let query: Vec<u8> = (0..query_len).map(|_| rng.below(4) as u8).collect();
            let mut target: Vec<u8> = (0..target_len).map(|_| rng.below(4) as u8).collect();
            if case_index % 3 == 0 {
                let start = rng.below(target_len.saturating_sub(query_len).max(1));
                let copied = query_len.min(target_len.saturating_sub(start));
                target[start..start + copied].copy_from_slice(&query[..copied]);
            }
            // Prefix creates all four possible packed-base alignment offsets.
            let prefix_len = case_index % 4;
            let mut packed_input = vec![0u8; prefix_len];
            packed_input.extend_from_slice(&target);
            let packed_targets = FlatTargets::from_records(vec![packed_input])
                .expect("packed test fixture must be nonempty");
            let packed = pack_flat_targets(&packed_targets);

            let blocks = query_len / Q;
            let residual = query_len % Q;
            let slack = (kill_cost(blocks, residual) / 2).max(0);
            {
                let Some(mut byte_index) = Stage0Index::new(&query, slack) else { continue; };
                let Some(mut packed_index) = Stage0Index::new(&query, slack) else { continue; };
                let mut byte_hits = Vec::new();
                let mut packed_hits = Vec::new();
                let byte_result = byte_index.scan_band_sparse_collect_hits(&target, &mut byte_hits);
                let packed_result = packed_index.scan_band_sparse_collect_hits_packed(
                    &packed, prefix_len, target.len(), &mut packed_hits
                );
                assert_eq!(byte_result, packed_result,
                    "packed Stage-0 decision mismatch case={case_index} slack={slack}");
                assert_eq!(byte_hits, packed_hits,
                    "packed Stage-0 hit mismatch case={case_index} slack={slack}");

                if (prefix_len & 3) == 0 && (target.len() & 3) == 0 {
                    aligned_fast_path_cases += 1;
                }

                checks += 1;
            }
        }
        println!(
            "PASS packed-vs-byte Stage-0 decisions and fused hits: {} checks; aligned direct-path cases={}",
            checks, aligned_fast_path_cases
        );
        println!("RESULT: PASS — packed-native scan exactly matches byte-slice Stage-0.");
    }
    #[cfg(not(unix))]
    {
        println!("SKIP packed-native Stage-0 test: mmap target mode requires Unix");
    }
}

fn main() {

    if env::args().nth(1).as_deref() == Some("--build-packed-cache") {
        let args: Vec<String> = env::args().collect();
        if args.len() != 4 {
            eprintln!("Usage: rgea_v14_q8 --build-packed-cache TARGETS.fa CACHE_DIR");
            std::process::exit(2);
        }
        match build_packed_target_cache(&args[2], &args[3]) {
            Ok(()) => std::process::exit(0),
            Err(e) => {
                eprintln!("PACKED CACHE BUILD FAILED: {e}");
                std::process::exit(2);
            }
        }
    }

    if env::args().nth(1).as_deref() == Some("--packed-cache-self-test") {
        test_packed_target_cache_roundtrip();
        std::process::exit(0);
    }

    if env::args().nth(1).as_deref() == Some("--piecewise-fasta") {
        match run_piecewise_fasta_cli() {
            Ok(()) => std::process::exit(0),
            Err(e) => {
                eprintln!("PIECEWISE FASTA FAILED: {e}");
                std::process::exit(2);
            }
        }
    }



    if env::args().nth(1).as_deref() == Some("--piecewise-self-test") {
        run_piecewise_certificate_tests();
        std::process::exit(0);
    }

    if env::args().nth(1).as_deref() == Some("--multiword-self-test") {
        run_multiword_stage0_tests();
        std::process::exit(0);
    }

    if env::args().nth(1).as_deref() == Some("--packed-scan-self-test") {
        run_packed_scan_differential_tests();
        std::process::exit(0);
    }

    if env::args().nth(1).as_deref() == Some("--sparse-self-test") {
        run_sparse_dense_equivalence_tests();
        std::process::exit(0);
    }



    if env::args().nth(1).as_deref() == Some("--band-diagnostic") {
        match run_band_diagnostic_cli() {
            Ok(()) => std::process::exit(0),
            Err(e) => {
                eprintln!("BAND DIAGNOSTIC FAILED: {e}");
                std::process::exit(2);
            }
        }
    }


    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 || args[1] == "--self-test" {
        run_self_tests();
        return;
    }

    if args[1] != "--fasta" || args.len() < 4 {
        usage();
        std::process::exit(2);
    }

    let query_path = &args[2];
    let windows_path = &args[3];
    let mut thresholds = vec![220i64, 246, 280];
    let mut repeats = 3usize;
    let mut max_windows = usize::MAX;
    let mut reference_max_hits = 12_000usize;
    let mut query_id = String::from("q00");
    let mut decision_tsv: Option<String> = None;
    let mut verifier = VerificationMode::Scalar;
    let mut cross_check_verifier = false;
    let mut filter_only = false;
    let mut skip_quadratic_reference = false;
    let mut stage0_enabled = false;
    let mut stage0_dense_restricted = false;
    let mut stage0_sparse_restricted = false;
    let mut adaptive_bypass_hit_cutoff: Option<usize> = None;
    let mut adaptive_cost_auto = false;
    let mut adaptive_calibration_windows = 16usize;
    let mut gate_margin = 0.0f64;
    let mut stage0_scan_only = false;

    let mut index = 4;
    while index < args.len() {
        match args[index].as_str() {
            "--thresholds" if index + 1 < args.len() => {
                thresholds = match parse_thresholds(&args[index + 1]) {
                    Ok(v) => v,
                    Err(e) => { eprintln!("{e}"); std::process::exit(2); }
                };
                index += 2;
            }
            "--repeats" if index + 1 < args.len() => {
                repeats = args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --repeats value: {e}"); std::process::exit(2);
                });
                index += 2;
            }
            "--max-windows" if index + 1 < args.len() => {
                max_windows = args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --max-windows value: {e}"); std::process::exit(2);
                });
                index += 2;
            }
            "--reference-max-hits" if index + 1 < args.len() => {
                reference_max_hits = args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --reference-max-hits value: {e}"); std::process::exit(2);
                });
                index += 2;
            }
            "--query-id" if index + 1 < args.len() => {
                query_id = args[index + 1].clone();
                index += 2;
            }
            "--decision-tsv" if index + 1 < args.len() => {
                decision_tsv = Some(args[index + 1].clone());
                index += 2;
            }
            "--verifier" if index + 1 < args.len() => {
                verifier = match args[index + 1].as_str() {
                    "scalar" => VerificationMode::Scalar,
                    "parasail" => VerificationMode::Parasail,
                    other => {
                        eprintln!(
                            "invalid verifier '{}'; choose scalar or parasail",
                            other
                        );
                        std::process::exit(2);
                    }
                };
                index += 2;
            }
            "--cross-check-verifier" => {
                cross_check_verifier = true;
                index += 1;
            }
            "--filter-only" => {
                filter_only = true;
                index += 1;
            }
            "--skip-quadratic-reference" => {
                skip_quadratic_reference = true;
                index += 1;
            }
            "--adaptive-dp-bypass-hits" if index + 1 < args.len() => {
                adaptive_bypass_hit_cutoff = Some(args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --adaptive-dp-bypass-hits value: {e}");
                    std::process::exit(2);
                }));
                index += 2;
            }
            "--adaptive-dp-bypass-auto" => {
                adaptive_cost_auto = true;
                index += 1;
            }
            "--adaptive-calibration-windows" if index + 1 < args.len() => {
                adaptive_calibration_windows = args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --adaptive-calibration-windows value: {e}");
                    std::process::exit(2);
                });
                index += 2;
            }
            "--gate-margin" if index + 1 < args.len() => {
                gate_margin = args[index + 1].parse().unwrap_or_else(|e| {
                    eprintln!("invalid --gate-margin value: {e}");
                    std::process::exit(2);
                });
                index += 2;
            }
            "--stage0-scan-only" => {
                stage0_scan_only = true;
                index += 1;
            }
            "--stage0-dense-restricted" => {
                stage0_enabled = true;
                stage0_dense_restricted = true;
                index += 1;
            }
            "--stage0-sparse-restricted" => {
                stage0_enabled = true;
                stage0_sparse_restricted = true;
                index += 1;
            }
            "--stage0" => {
                stage0_enabled = true;
                index += 1;
            }
            other => {
                eprintln!("unknown or incomplete option: {other}");
                usage();
                std::process::exit(2);
            }
        }
    }

    if stage0_dense_restricted && stage0_sparse_restricted {
        eprintln!("ERROR: choose only one restricted Stage-0 mode");
        std::process::exit(2);
    }

    if let Err(error) = run_fasta_benchmark(
        query_path,
        windows_path,
        &thresholds,
        repeats,
        max_windows,
        reference_max_hits,
        &query_id,
        decision_tsv.as_deref(),
        filter_only,
        skip_quadratic_reference,
        stage0_enabled,
        stage0_sparse_restricted,
        stage0_dense_restricted || stage0_sparse_restricted,
        verifier,
        cross_check_verifier,
        adaptive_bypass_hit_cutoff,
        adaptive_cost_auto,
        adaptive_calibration_windows,
        gate_margin,
        stage0_scan_only,
    ) {
        eprintln!("ERROR: {error}");
        std::process::exit(1);
    }
}


#[cfg(test)]
mod macro4_checked_threshold_tests {
    use super::checked_threshold_slack;

    #[test]
    fn ordinary_and_boundary_thresholds() {
        assert_eq!(checked_threshold_slack(100, 150).unwrap(), 50);
        assert_eq!(checked_threshold_slack(100, 200).unwrap(), 0);
        assert_eq!(checked_threshold_slack(100, 201).unwrap(), -1);
        assert!(checked_threshold_slack(100, i64::MIN).is_err());
        assert!(checked_threshold_slack(0, i64::MIN).is_err());
        assert!(checked_threshold_slack(0, i64::MAX).is_ok());
    }

    #[test]
    fn rejects_unrepresentable_query_score() {
        let too_long = usize::try_from(i64::MAX).unwrap().checked_add(1).unwrap();
        assert!(checked_threshold_slack(too_long, 0).is_err());
    }
}
