"""Streaming per-cell base counting.

One shard = one contiguous slice of the barcode list. A shard worker opens the
BAM itself, streams chrM once, and accumulates directly into dense per-cell
count arrays. Reads are never materialised as Python objects, so worker memory
is O(cells in shard) rather than O(reads in BAM).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pysam

from core.config import PipelineConfig

# ASCII -> base index; 4 means "not ACGT" and is discarded.
BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _char, _idx in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    BASE_LUT[ord(_char)] = _idx
    BASE_LUT[ord(_char.lower())] = _idx

# Reused so the hot loop never allocates a position vector.
_POSITIONS = np.arange(1 << 16, dtype=np.int32)

# Minimum total observations before the raw strand-imbalance ratio fires
# (at n=3, 3:0 occurs 25% of the time by chance; at n=1, bias is always 1.0).
MIN_STRAND_BIAS_COUNT = 6

# A 12bp UMI can recur by chance across a 16.6kb contig, so UMI deduplication
# only collapses reads within this many bases of the last kept read carrying
# the same UMI and template strand. 500bp covers 10x 3' fragment sizes.
UMI_DEDUP_WINDOW = 500

# Standard ATAC-seq Tn5 homodimer nick offsets (+4 forward, -5 reverse).
TN5_FWD_SHIFT = 4
TN5_REV_SHIFT = 5

CIGAR_MATCH = (0, 7, 8)
CIGAR_REF_ONLY = (2, 3)
CIGAR_QUERY_ONLY = (1, 4)


def aligned_query_bounds(cigar: list[tuple[int, int]], read_length: int) -> tuple[int, int]:
    """Query span [start, end) excluding leading/trailing soft clips."""
    left = 0
    for op, length in cigar:
        if op == 5:
            continue
        if op == 4:
            left = length
        break
    right = 0
    for op, length in reversed(cigar):
        if op == 5:
            continue
        if op == 4:
            right = length
        break
    return left, read_length - right


def is_chimeric_mate(read) -> bool:
    """True when a paired read's mate maps to a different contig (e.g. nuclear NUMT)."""
    return (
        read.is_paired
        and not read.mate_is_unmapped
        and read.next_reference_id >= 0
        and read.next_reference_id != read.reference_id
    )


def is_usable_primary(read) -> bool:
    """True for primary, mapped, QC-passing reads without an inter-chromosomal mate."""
    return not (
        read.is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or read.is_qcfail
        or is_chimeric_mate(read)
    )


@dataclass
class ShardResult:
    """Finished counts for one contiguous block of barcodes."""

    offset: int  # first column index in the output matrices
    counts: np.ndarray  # (n_cells, mito_length, 4, 2) uint16
    tn5: np.ndarray  # (n_cells, mito_length, 2) uint16
    depth: np.ndarray  # (n_cells, mito_length) uint16
    base_totals: np.ndarray  # (mito_length, 4) int64, summed over cells
    n_reads: np.ndarray  # (n_cells,) int64, reads kept per cell
    n_paired: np.ndarray  # (n_cells,) int64, of which flagged as paired
    mean_depth: np.ndarray
    median_depth: np.ndarray
    max_depth: np.ndarray
    total_bases: np.ndarray
    coverage_breadth: np.ndarray
    kept: np.ndarray  # (n_cells,) bool, passed min_reads_per_cell
    total_reads: int  # chrM records seen (identical across shards)
    duplicate_reads: int  # duplicates dropped for this shard's cells
    umi_missing_reads: int  # reads lacking umi_tag in umi mode (fell back to start)
    saturated_positions: int  # (cell, pos) entries exceeding uint16 max (65535)


def plan_shards(n_cells: int, config: PipelineConfig) -> int:
    """Cells per shard, sized so all concurrent shards fit the memory budget."""
    n_cores = max(1, config.n_cores)
    budget = config.max_memory_gb * 1e9 * 0.6
    affordable = max(1, int(budget / (n_cores * config.bytes_per_cell())))
    even_split = max(1, -(-n_cells // n_cores))
    return min(even_split, affordable)


def scan_shard(task: tuple) -> ShardResult:
    """Stream chrM once and count bases for this shard's barcodes."""
    return _Shard(*task).run()


class _Shard:
    def __init__(self, bam_path, config: PipelineConfig, barcodes, offset):
        self.bam_path = str(bam_path)
        self.config = config
        self.offset = offset
        self.index_of = {bc: i for i, bc in enumerate(barcodes)}
        self.n_cells = len(barcodes)
        self.is_bulk = list(barcodes) == ["bulk"]

        length = config.mito_length
        global _POSITIONS
        if length > _POSITIONS.size:
            _POSITIONS = np.arange(length, dtype=np.int32)
        self.counts = np.zeros((self.n_cells, length, 4, 2), dtype=np.uint32)
        self.tn5 = (
            np.zeros((self.n_cells, length, 2), dtype=np.uint32) if config.compute_tn5 else None
        )
        self.n_reads = np.zeros(self.n_cells, dtype=np.int64)
        self.n_paired = np.zeros(self.n_cells, dtype=np.int64)

    def run(self) -> ShardResult:
        total_reads, duplicates, umi_missing = self._accumulate()
        self._apply_strand_bias()
        return self._summarise(total_reads, duplicates, umi_missing)

    def _accumulate(self) -> tuple[int, int, int]:
        config = self.config
        length = config.mito_length
        tag = config.barcode_tag
        umi_tag = config.umi_tag
        nh_max = config.nh_max
        nm_max = config.nm_max
        min_mapq = config.min_mapq
        min_baseq = config.min_baseq
        min_dist = config.min_distance_from_end
        dedup = not config.skip_deduplication
        use_fragment_length = config.use_fragment_length_dedup
        use_umi = config.use_umi_dedup
        index_of = self.index_of
        is_bulk = self.is_bulk
        counts = self.counts
        tn5 = self.tn5
        n_reads = self.n_reads
        n_paired = self.n_paired
        seen: list[set] = [set() for _ in range(self.n_cells)] if dedup else []
        umi_last: list[dict] = [{} for _ in range(self.n_cells)] if dedup and use_umi else []

        total_reads = 0
        duplicates = 0
        umi_missing = 0
        default_quals = np.full(1024, 60, dtype=np.uint8)

        # BGZF decompression threads: the shard's wall time is decode-bound.
        with pysam.AlignmentFile(self.bam_path, "rb", threads=2) as bam:
            for read in bam.fetch(config.mito_chr):
                total_reads += 1

                if not is_usable_primary(read):
                    continue

                if is_bulk:
                    cell = 0
                else:
                    barcode = read.get_tag(tag) if read.has_tag(tag) else None
                    cell = index_of.get(barcode)
                    if cell is None:
                        continue

                # Filters kept in step with mgatk's filterClipBam.py.
                if nh_max > 0 and read.has_tag("NH") and int(read.get_tag("NH")) > nh_max:
                    continue
                if nm_max > 0:
                    nm = next(
                        (int(read.get_tag(t)) for t in ("NM", "nM") if read.has_tag(t)),
                        None,
                    )
                    if nm is not None and nm > nm_max:
                        continue

                if read.mapping_quality < min_mapq:
                    continue
                sequence = read.query_sequence
                # No CIGAR means no aligned span: reference_end is None and the
                # read contributes neither bases nor a Tn5 cut site.
                cigar = read.cigartuples
                if not sequence or not cigar:
                    continue

                read_length = len(sequence)
                aligned_start, aligned_end = aligned_query_bounds(cigar, read_length)
                ref_end = read.reference_end or 0

                # Deduplicate only reads that passed every filter, as mgatk
                # does, so a failing read can never claim a duplicate's key.
                if dedup:
                    umi = read.get_tag(umi_tag) if use_umi and read.has_tag(umi_tag) else None
                    if umi is not None:
                        # Template strand keeps R1/R2 of one PE UMI on the same key.
                        template_strand = (
                            read.is_reverse ^ read.is_read2 if read.is_paired else read.is_reverse
                        )
                        chain_key = (umi, template_strand)
                        last_start = umi_last[cell].get(chain_key)
                        if (
                            last_start is not None
                            and read.reference_start - last_start <= UMI_DEDUP_WINDOW
                        ):
                            duplicates += 1
                            continue
                        umi_last[cell][chain_key] = read.reference_start
                    else:
                        if use_umi:
                            umi_missing += 1
                        # Unclipped 5' coordinate: reverse reads cut at ref_end + right_clip.
                        right_clip = read_length - aligned_end
                        five_prime = (
                            (ref_end + right_clip)
                            if read.is_reverse
                            else (read.reference_start - aligned_start)
                        )
                        key = (max(0, five_prime) << 1) | int(read.is_reverse)
                        if use_fragment_length:
                            key |= abs(read.template_length or 0) << 32
                        cell_seen = seen[cell]
                        if key in cell_seen:
                            duplicates += 1
                            continue
                        cell_seen.add(key)

                # Counted only once the read is certain to contribute bases, so
                # this stays equal to the Tn5 cut total.
                n_reads[cell] += 1
                n_paired[cell] += read.is_paired

                strand = 1 if read.is_reverse else 0

                if tn5 is not None:
                    # Tn5 homodimer center: +4 on forward, -5 on reverse; clamped
                    # to contig bounds so cut totals stay equal to retained reads.
                    cut = (
                        (ref_end - 1 - TN5_REV_SHIFT)
                        if read.is_reverse
                        else (read.reference_start + TN5_FWD_SHIFT)
                    )
                    tn5[cell, min(max(cut, 0), length - 1), strand] += 1

                bases = BASE_LUT[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]
                raw_quals = read.query_qualities
                if raw_quals is None:
                    if read_length > default_quals.size:
                        default_quals = np.full(read_length, 60, dtype=np.uint8)
                    quals = default_quals[:read_length]
                else:
                    quals = np.frombuffer(raw_quals, dtype=np.uint8)

                self._count_read(
                    counts[cell],
                    bases,
                    quals,
                    read.reference_start,
                    cigar,
                    aligned_start,
                    aligned_end,
                    strand,
                    min_baseq,
                    min_dist,
                    length,
                )

        return total_reads, duplicates, umi_missing

    @staticmethod
    def _count_read(
        cell_counts,
        bases,
        quals,
        reference_start,
        cigar,
        aligned_start,
        aligned_end,
        strand,
        min_baseq,
        min_dist,
        mito_length,
    ):
        """Add one read's usable bases into a (mito_length, 4, 2) cell block."""
        # Query positions outside this window are too close to an aligned read end.
        window_start = aligned_start + min_dist
        window_end = aligned_end - min_dist

        ref_pos = reference_start
        query_pos = 0

        for op, op_length in cigar:
            if op in CIGAR_MATCH:
                q_start = max(query_pos, window_start)
                q_end = min(query_pos + op_length, window_end)
                # Clip the same amount off the reference side to stay in register.
                r_start = ref_pos + (q_start - query_pos)
                r_end = r_start + (q_end - q_start)
                if r_start < 0:
                    q_start -= r_start
                    r_start = 0
                if r_end > mito_length:
                    q_end -= r_end - mito_length
                    r_end = mito_length

                if q_start < q_end:
                    block_bases = bases[q_start:q_end]
                    usable = (quals[q_start:q_end] >= min_baseq) & (block_bases < 4)
                    # Reference positions within a block are unique, so a plain
                    # fancy-index add is exact (no np.add.at needed).
                    cell_counts[_POSITIONS[r_start:r_end][usable], block_bases[usable], strand] += 1

                query_pos += op_length
                ref_pos += op_length
            elif op in CIGAR_REF_ONLY:
                ref_pos += op_length
            elif op in CIGAR_QUERY_ONLY:
                query_pos += op_length

    def _apply_strand_bias(self):
        """Zero any base whose observations come too heavily from one strand."""
        max_bias = self.config.max_strand_bias
        if max_bias >= 1.0:
            return  # a ratio can never exceed 1.0, so the filter is a no-op

        # Same metric `paired` applies: |forward - reverse| / total. One cell at
        # a time, so the temporaries stay outside the shard memory budget.
        for cell_counts in self.counts:
            forward = cell_counts[..., 0]
            reverse = cell_counts[..., 1]
            totals = forward + reverse
            imbalance = np.maximum(forward, reverse) - np.minimum(forward, reverse)
            cell_counts[(imbalance > max_bias * totals) & (totals >= MIN_STRAND_BIAS_COUNT)] = 0

    def _summarise(self, total_reads: int, duplicates: int, umi_missing: int) -> ShardResult:
        length = self.config.mito_length
        kept = self.n_reads >= max(1, self.config.min_reads_per_cell)
        if not kept.all():
            self.counts[~kept] = 0
            if self.tn5 is not None:
                self.tn5[~kept] = 0

        depth = self.counts.sum(axis=(2, 3), dtype=np.int64)
        covered = depth > 0
        total_bases = depth.sum(axis=1)
        # Depth statistics stay whole-contig so they stay comparable across
        # runs; only breadth is scoped to the panel.
        positions_covered = covered.sum(axis=1)

        panel = self.config.panel_positions
        if panel:
            targeted = np.zeros(length, dtype=bool)
            index = np.fromiter(panel, dtype=np.int64, count=len(panel)) - 1
            targeted[index[(index >= 0) & (index < length)]] = True
            breadth_covered = (covered & targeted).sum(axis=1)
            breadth_denominator = max(1, int(targeted.sum()))
        else:
            breadth_covered = positions_covered
            breadth_denominator = length

        # Depth statistics ignore uncovered positions, matching mgatk2 <= 1.2.
        covered_only = depth.astype(np.float32)
        covered_only[depth == 0] = np.nan
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            # An entirely uncovered cell is expected, not exceptional.
            warnings.simplefilter("ignore", RuntimeWarning)
            mean_depth = np.where(positions_covered > 0, total_bases / positions_covered, 0.0)
            median_depth = np.nan_to_num(np.nanmedian(covered_only, axis=1))
        del covered_only

        base_totals = self.counts.sum(axis=(0, 3), dtype=np.int64)
        saturated_positions = int(np.count_nonzero(depth > 65535))
        np.minimum(self.counts, 65535, out=self.counts)
        if self.tn5 is None:
            tn5 = np.zeros((self.n_cells, length, 2), dtype=np.uint16)
        else:
            np.minimum(self.tn5, 65535, out=self.tn5)
            tn5 = self.tn5.astype(np.uint16)

        return ShardResult(
            offset=self.offset,
            counts=self.counts.astype(np.uint16),
            tn5=tn5,
            depth=np.minimum(depth, 65535).astype(np.uint16),
            base_totals=base_totals,
            n_reads=self.n_reads,
            n_paired=self.n_paired,
            mean_depth=mean_depth,
            median_depth=median_depth,
            max_depth=np.minimum(depth.max(axis=1), 65535).astype(np.uint16),
            total_bases=total_bases,
            coverage_breadth=breadth_covered / breadth_denominator,
            kept=kept,
            total_reads=total_reads,
            duplicate_reads=duplicates,
            umi_missing_reads=umi_missing,
            saturated_positions=saturated_positions,
        )
