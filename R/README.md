# R analysis scripts for mgatk2 HDF5 output

## Usage

```r
source("R/mgatk2_functions.R")

mgatk_data <- read_mgatk_hdf5("path/to/output_directory")

variants <- identify_variants(mgatk_data, min_cells = 5, min_strand_cor = 0.65, min_vmr = 0.01)
allele_freq <- calculate_allele_freq(mgatk_data, variants)
```

`R/mgatk2_qc_plots.R` walks the same steps with plots:
`Rscript R/mgatk2_qc_plots.R <run_dir> [tenx_dir]`, from the repository root.

`read_mgatk_hdf5` loads both files into memory, closes them, and returns:

- `mats`: sparse cells x positions matrices `coverage`, `A_fwd` ... `T_rev`, `tn5_cuts_fwd`, `tn5_cuts_rev`, with barcodes and positions as dimnames
- `barcodes`, `positions` (`1:<contig length>`), `refallele` (one base per position, `N` where the pipeline never saw coverage)
- `mean_depth`, `median_depth`, `max_depth`, `genome_coverage` (fraction of positions covered), `total_bases`: one value per cell, named by barcode
- `barcode_metadata`: tibble of per-cell metrics if the run had a barcode metadata file, otherwise `NULL`

Memory scales with the number of non-zero counts. Subset early with `subset_mgatk_barcodes` or `filter_cells_by_coverage` on large runs.

## Functions

| Function | Notes |
| --- | --- |
| `read_mgatk_hdf5(dir)` | Loads the pair of HDF5 files. |
| `rbind_mgatk_data(...)` | Combines runs over the same contig, cells stacked. |
| `subset_mgatk_barcodes(data, barcodes)` | Restricts to matching barcodes. |
| `filter_cells_by_coverage(data, min_mean_coverage, min_coverage_breadth)` | Thresholds on the pipeline's per-cell numbers. |
| `calculate_cell_coverage_stats(data, deep = FALSE)` | Uses the pipeline's own per-cell numbers; `deep = TRUE` adds the 10x/50x counts and coefficient of variation from the coverage matrix. |
| `calculate_position_coverage_stats(data)` | Per-position depth summary. |
| `calculate_strand_coverage_stats(data)` | Forward/reverse balance per position; `strand_balance` is the forward fraction. |
| `calculate_transposition_stats(data)` | Tn5 cut sites per position. |
| `recompute_reference_alleles(data)` | Re-derives the major allele from the retained cells; `N` where none is covered. |
| `identify_variants(data, ...)` | mgatk's original statistics. |
| `identify_variants_v2(data, mode, ...)` | Signac-style statistics, sparse throughout. |
| `calculate_allele_freq(data, variants)` | Sparse variants x cells allele-frequency matrix. |
| `probe_variant(data, "13710A>G")` | Statistics and per-cell vectors for one variant. |

`identify_variants` reproduces mgatk: the strand correlation uses cells with forward alt reads, and VMR is variance over bulk frequency with no pseudocount. `identify_variants_v2` follows Signac: the correlation uses cells carrying the alt allele on either strand, and VMR adds a `1e-11` pseudocount. In both, `stabilise_variance = TRUE` holds cells below `low_coverage_threshold` at the bulk frequency.


## HDF5 file structure

Both files live in `output/` and store matrices as (positions x cells), one row per base of the contig (16,569 for human); hdf5r reads them back transposed, as (cells x positions).

### counts.h5

`A_fwd`, `A_rev`, `C_fwd`, `C_rev`, `G_fwd`, `G_rev`, `T_fwd`, `T_rev`, `tn5_cuts_fwd`, `tn5_cuts_rev` (all `uint16`), plus `barcode` (string array, note the singular name). Attributes: `n_cells`, `n_positions`, `mito_chr`.

### metadata.h5

`coverage` (`uint16`), the per-cell vectors `mean_depth`, `median_depth`, `genome_coverage`, `total_bases` (`float32`) and `max_depth` (`uint16`), `reference` (`S1`, one byte per position), and the optional `barcode_metadata/` group with one dataset per metadata column. Attributes: `mito_chr`, `mito_length`.

Matrices are chunked at 128 cells x all positions, so reading blocks of cells is cheap and reading single positions is not.

`genome_coverage` is a fraction, matching the `coverage_breadth` column of `qc/cell_stats.csv`. Files written before this change (including `scrna_realdata_output/`) store it as a percentage; divide by 100 before passing thresholds to `filter_cells_by_coverage`.
