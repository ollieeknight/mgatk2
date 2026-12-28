# mgatk2 maintainer guide

mgatk2 = Python 3.10+ mitochondrial genotyping toolkit. Paired workflow use
somatic tumour/normal vocabulary so output drop straight into standard somatic
tooling. Naming only — no tumour/germline biology assumed, and pairing stay
valid for any two autologous samples.

## Layout

```text
src/
  cli/          Click entry point, command modules, and option decorators
  core/         Configuration, exceptions, and single-cell orchestration
  processing/   Sharded chrM scanning, base counting, and fragment grouping
  analysis/     Paired calling, per-allele quality statistics, QC, HTML reports
  file_io/      Sharded single-cell and atomic paired writers
  data/         Bundled nuclear-side NUMT BEDs
  utils/        Input validation and FASTA masking
R/              HDF5 loading and downstream analysis helpers
tests/          Focused pytest suite and committed integration fixtures
```

Generic top-level package names (`cli`, `core`, etc) historic, form current
installed interface. No move without deliberate package migration.

## Required checks

```bash
make setup   # once, creates .venv
make         # format, lint, ty, pytest, end-to-end fixture runs
```

No commit generated outputs; `make` write them under `.test-work/`.

## Single-cell architecture

Single-cell path = sharded streaming scan. Understand before changing anything
in `processing/` or `file_io/writers.py`.

- Barcode list split into **contiguous** shards by `plan_shards`. Shards must
  stay contiguous: writers depend on it to emit chunk-aligned HDF5 column blocks.
- Each shard worker open BAM itself, stream chrM once. Reads never materialised
  as Python objects, never cross process boundary; only finished NumPy blocks
  travel back.
- Shard width derived from `--memory` and `--threads`, so peak memory track cell
  count and budget, never read count. More cells than budget allow = more,
  narrower shards.
- Each shard decode chrM independently. Total decode work scale with shard count,
  wall time not. Deliberate trade for single-pass, bounded-memory design with no
  inter-process read traffic.
- No reintroduce whole-BAM read buffer, per-cell dict payload, batch barrier, or
  `gc.collect()` in shard loop. Each was measured bottleneck.

## Single-cell invariants

- `run` default HDF5 + fragment-length-aware deduplication.
- `tenx` default Signac-compatible text + alignment-start deduplication.
- `call` treat every BAM in its input directory as one bulk sample.
- Deduplication per cell, keyed on unclipped 5' coordinate (`reference_end +
  right_clip` on reverse), strand, optionally template length. Runs after every
  read filter (`is_usable_primary`, MAPQ, NH/NM, sequence), never before: a
  failing read must not claim a key and displace a passing duplicate.
- `umi` mode keys on cell + `--umi-tag` (default `UB`) + template strand
  (`is_reverse ^ is_read2` for PE so R1/R2 collapse), chained forward through
  the coordinate-sorted stream and bounded to `UMI_DEDUP_WINDOW` (500bp,
  `processing/pileup.py`). UMI alone not safe key on 16.6kb contig: two
  unrelated molecules share 12bp UMI by chance, and unbounded key silently
  dropped one (53,314 reads recovered on one real 10x run once bounded). Read
  without UMI tag fall back to start + strand, never dropped; pipeline warns if
  absent on all reads. Single-cell only.
- `scrna` preset uses `umi`. On real 10x GEX chrM (22,037 cells)
  `alignment_start` kept 17.8M reads where `(CB, UB)` collapse gives 7.2M — a
  2.49x overcount from merging molecules that share a start.
  `test_umi_dedup_*` pin collapse, no-collapse, fallback, and the window.
- chrM name and length come from the BAM header via `resolve_mito_contig`;
  `mito_length` is never assumed to be 16,569.
- CIGAR insertions advance query offset. Lose that = silently shift every base
  after insertion onto wrong reference position.
- Tn5 cut sites record exactly one insertion per retained read, at the Tn5
  homodimer center (`+4` forward, `-5` reverse, clamped to contig bounds). Cut
  totals must equal retained read count, so `n_reads`/`n_paired` increment only
  after the MAPQ and missing-sequence filters. Disable with `--no-tn5` on `run`,
  `tenx`, or `call`.
- `--assay` (on `run` only) fill options user left at default; explicit flag
  always win, warn when the two disagree. Preset set existing options only —
  counting kernel stay assay-blind. Table `ASSAY_PRESETS` in `cli/options.py`.
- Tapestri = amplicon: every molecule of one amplicon share a start coordinate,
  so coordinate deduplication collapse whole amplicon to one read per cell.
  `tapestri` preset therefore force `none`. `tests/test_single_cell.py` pin both
  the preset and the destruction it prevent.
- `tapestri` `barcode_tag: "RG"` verified on a real run: 5,218 `@RG` lines,
  `ID`/`SM` each an 18bp cell barcode, one `RG:Z:` per read. `run --assay
  tapestri` extracted all 5,218 barcodes and kept all 42,213,220 chrM reads;
  mean_depth p50 69x, genome_coverage p50 88%.
- `--panel-bed` scope `coverage_breadth` to targeted bases. `mean_depth` and
  `median_depth` stay whole-contig, so they remain comparable across runs.
- `--max-strand-bias` means `|forward - reverse| / total` everywhere, single-cell
  and paired, gated at `MIN_STRAND_BIAS_COUNT` (6) so low-depth binomial noise
  is not destroyed. Single-cell default `1.0` = no-op.
- `metadata.h5` stores `total_bases` and `n_reads` as `int64`. Positions
  exceeding `uint16` (65,535) emit a warning rather than saturating silently.
- `mean_depth` and `median_depth` average over covered positions only — historic,
  inconsistent with `genome_coverage`. Changing it = QC-visible break.
- HDF5 matrices stored positions × cells; `hdf5r` read transposed cells ×
  positions shape in R.
- Single-cell reference allele inferred from aggregate counts.
- QC report choice go through `core.pipeline.wants_tn5_report`. `--assay` decide
  directly; without it, fall back to historic inference (barcode metadata come
  only from a 10x scATAC `singlecell.csv`).

## Paired invariants

- FASTA define `REF`; observed major alleles never replace it.
- CRAM decoding require same reference FASTA.
- Mates grouped into fragments, overlapping position count once.
- `paired` no realign, no mark duplicates. Expect already-deduplicated input +
  `--deduplication none`. Built-in coordinate dedup = fallback for unmarked
  input only, cruder than MarkDuplicates, degenerate to `(start, strand)` for
  orphans.
- Per-sample evidence = `QualityHistograms`, filled in vectorised batches by
  `fragment_observations`. Never reintroduce a per-base Python object or
  per-position dict table: that was the paired path's bottleneck. Candidate
  statistics that scipy can take as arrays are computed as arrays.
- Quality stats stored as per-allele histograms (`analysis/quality_stats.py`),
  never running sums. Pooled ref+alt mean cannot separate real allele from
  artefact — that was the pre-v1.3 mistake.
- Candidate pass = two independent tests. `EP`/`EQ` = tumour enriched over
  normal. `SEQP` vs `ERR` = tumour alt above learned substitution error rate.
  Fisher alone assume shared error rate, so depth asymmetry alone look
  significant.
- Error rate learned as `max(normal, tumor)` background per substitution,
  excluding sites exceeding both `--max-normal-af` (or `--min-tumor-af` for
  tumour) and `max(2, --min-alt-observations)`. Single error reads at shallow
  depth (`< 1 / max_normal_af`) must not be excluded or `ERR` collapses to
  `1e-6`. Tumour background raises the floor for FFPE-style damage asymmetry.
- Normal-only (`tumor_ac == 0`) sites are not emitted; BH `EQ` runs only over
  callable sites with `tumor_ac >= --min-alt-observations`. VCF `GT` reflects
  observed counts (`0/0`, `0/1`, `1/1`), never hardcoded.
- `POSSIBLE_NUMT` requires `tumor_ac <= --autosomal-median-depth` AND either
  `normal_ac > 0` or `(1 - tumor_af)^normal_dp >= 0.05`, so clean somatic
  variants with deep normal coverage are not flagged as germline NuMTs.
- Inter-chromosomal chimeric mates (`next_reference_id != reference_id`) are
  excluded via shared `is_chimeric_mate`; end-trimming uses shared
  `aligned_query_bounds` (soft-clip aware); overlapping mate disagreements
  downgrade quality to `Q_high - Q_low`.
- `--input-is-consensus` removed: it was inert beyond requiring
  `--deduplication none`.
- Orientation test only valid when both mates present. Single-end/orphan input
  leave F1R2/F2R1 zero; test must return 1.0, never flag.
- Outputs = VCF + `.tbi` + callable BED. No TSV, no sidecar JSON, no log.
  Adding a file need a reason the VCF genuinely cannot serve. Callable BED earn
  its place: VCF hold variant sites only, so callable territory unrecoverable
  after run, and it is the burden denominator.
- QC/provenance ride in one `##mgatk2_qc=` unstructured header line as JSON.
  Survive `bcftools` round-trip. Must stay one line, `allow_nan=False`, and must
  not start with `<` or VCF parser read it as structured meta.
- VCF is the primary artefact, and the only complete one. GATK-compatible
  names, `FORMAT=GT:DP:AD:AF:SB:F1R2:F2R1:AFCI`, `MBQ`/`MMQ`/`MPOS` in `INFO`
  as `Number=R` tumour-derived pairs (Mutect2 layout), one `##fileformat`,
  `##reference`, `QUAL` from phred-scaled `EQ`. Anything computed and not
  surfaced in the VCF is a bug.
- Sample order `NORMAL`, `TUMOR`. Columns lowercase American spelling
  (`tumor_af`, `normal_dp`); prose stay British.
- Quality medians tumour-only. Nothing filter on normal-side `MBQ`/`MMQ`/`MPOS`;
  computing them doubled the record for no reader.
- TSV and VCF `FILTER` both use `;`.
- Rank-sum filters `BASE_QUAL`/`MAP_QUAL`/`POSITION` fire on negative z only.
  Positive skew = alternate better than reference, not evidence against it.
- Caller SNV-only. Linear-reference edge positions flagged until
  shifted-reference evidence implemented.
- Bundled NUMT BEDs mask nuclear reference regions; only user-supplied chrM BED
  may filter mitochondrial positions. `--autosomal-median-depth` enable
  `POSSIBLE_NUMT`.

Paired output version = release version (`##source`, `mgatk2_version` in
`##mgatk2_qc`). No separate schema number. Any field or semantic change need
README migration note + tests.

Scope: mitochondrial heteroplasmy evidence generator, not general somatic
WES/WGS caller. Deliberately no local realignment, no assembly, no indels, no
panel of normals, no contamination estimate, no germline prior. Do not add
them; feed Mutect2/Strelka2/DeepSomatic instead.

`wes` command stay removed: was `paired` plus forced
`--deduplication none --input-is-consensus`. Assay handling belong in options,
never a command alias — `--assay` on `run` is the sanctioned shape; a per-assay
command is not.

Panel of normals rejected on arithmetic, not effort. chrM = 16,569 bp, and at
1,000x depth with Q30 error every site/allele carry >=1 alt read in 63% of
normals, ~100% by 5,000x. Presence-based PON blacklist whole genome. If ever
revisited, must be site-specific beta-binomial background model
(shearwater/deepSNV), never a site list.

## CLI surface

- `run`, `tenx`, and `call` share one option builder, `singlecell_options(preset)`.
  Three verbatim copies is how their defaults, help text, and exposed filters
  drifted apart. Presets are pinned in `tests/test_single_cell.py`; change a
  default there deliberately or not at all.
- Every option on every command carries `help`; `tests/test_single_cell.py`
  enforces it. An undocumented option is unusable from the terminal.
- Every option must do something. `--threads` on `call` was inert for as long
  as `call` looped serially, and `--no-mask-numts` turned `hardmask-fasta` into
  a line-wrapper. An option that cannot change the output is a bug.
- `CONTEXT_SETTINGS` (in `cli/base.py`) goes on every command, not only the
  group: Click resolves `help_option_names` per command context, so a
  standalone-invoked command otherwise loses `-h`.
- `--dry-run` opens every input alignment and checks the mitochondrial contig
  and an index are present, on `run`, `tenx`, `call`, and `paired`. It creates
  no files, indexes included; a dry run that only echoes the configuration
  cannot catch either failure, which are the two that waste a whole run.
- `call` runs one process per BAM. Samples must not share a process: each
  installs its own root-logger file handler via `setup_file_logging`.
- `qc/run_config.json` and `qc/summary.txt` carry the same run metadata: JSON
  for machines, text for people. The HTML report reads the JSON, so nothing
  parses the summary's prose. `paired` writes no sidecar JSON; its
  provenance lives in the VCF header.
- The HTML report reads each HDF5 file once and sums positions x cells in
  column blocks, then passes arrays to the plot functions. No plot may open a
  file or load a whole matrix itself: that cost hundreds of megabytes per plot,
  several times over.
- Bulk runs (`barcode_list == ["bulk"]`) emit no HTML report. It is a per-cell
  QC document and a bulk sample is one pseudo-cell.
- Command modules import at module scope, not inside the command body. Lazy
  imports once hid `hardmask-fasta` importing two deleted modules through a
  whole release.
- `hardmask-fasta` masks nuclear NUMT regions only, so it takes no
  mitochondrial arguments. Output is gzipped when the name ends `.gz`.

## Dependencies and release surfaces

Python runtime dependencies declared only in `pyproject.toml`: Click, pysam,
NumPy, tqdm, h5py, Matplotlib, SciPy. Release-relevant files: `README.md`,
`LICENSE`, `pyproject.toml`, `Makefile`, `Dockerfile`, `.dockerignore`, and
workflows under `.github/workflows/`.