import importlib
import json
import logging
from pathlib import Path

import click
import h5py
import numpy as np
import pytest
from click.testing import CliRunner

from analysis.report import generate_html_report, load_report_data, tn5_dinucleotide_counts
from cli import cli
from cli.options import apply_assay_preset
from cli.utils import auto_detect_10x_structure, check_alignment, load_panel_positions
from core.config import PipelineConfig
from core.exceptions import InvalidInputError, ProcessingError
from core.pipeline import run_pipeline, wants_tn5_report
from file_io.writers import IncrementalHDF5Writer
from processing.pileup import plan_shards, scan_shard
from processing.readers import BAMReader
from utils.utils import load_barcode_csv


def _options(command):
    """A command's options, resolved in its own context.

    A bare Context(cli) would make Click cache the help option without -h.
    """
    context = click.Context(command, **command.context_settings)
    return context, command.get_params(context)


def test_every_command_option_documents_itself():
    """An option with no help text is undiscoverable from the CLI."""
    undocumented = [
        f"{name} {parameter.opts}"
        for name, command in cli.commands.items()
        for parameter in _options(command)[1]
        if isinstance(parameter, click.Option) and not parameter.help
    ]

    assert undocumented == []
    # CONTEXT_SETTINGS must reach every command, not only the group.
    for name in cli.commands:
        assert CliRunner().invoke(cli, [name, "-h"]).exit_code == 0, name


def test_barcode_less_bam_is_rejected(paired_files):
    with pytest.raises(InvalidInputError, match="barcode tag"):
        BAMReader(
            str(paired_files["tumor_bam"]),
            PipelineConfig(mito_length=40),
            check_barcode_tag=True,
        )


A, C, _, T = 0, 1, 2, 3
FWD, REV = 0, 1


def counting_config(**overrides):
    """Config that counts every base, so tests assert on the kernel alone."""
    defaults = {
        "mito_length": 40,
        "min_mapq": 0,
        "min_baseq": 0,
        "min_distance_from_end": 0,
        "max_strand_bias": 1.0,
    }
    return PipelineConfig(**{**defaults, **overrides})


def test_shard_counts_by_strand_and_deduplicates(barcoded_bam):
    result = scan_shard((str(barcoded_bam), counting_config(), ["cell-1", "cell-2"], 0))

    # r2 duplicates r1 exactly; the untagged barcode is never counted.
    assert result.duplicate_reads == 1
    assert result.n_reads.tolist() == [2, 1]

    # cell-1: r1 (ACGT x5 at 0) and r3 (ACGT x5 at 4) both put an A at position 4.
    assert result.counts[0, 0, A, FWD] == 1
    assert result.counts[0, 4, A, FWD] == 2
    assert result.counts[0, 1, C, FWD] == 1

    # cell-2 is a 20bp reverse-strand run of C.
    assert result.counts[1, :20, C, REV].tolist() == [1] * 20
    assert result.counts[1, :, :, FWD].sum() == 0

    # Tn5 cut sites: +4 on forward reads, -5 on reverse reads.
    assert result.tn5[0, 4, FWD] == 1
    assert result.tn5[0, 8, FWD] == 1
    assert result.tn5[1, 14, REV] == 1


def _umi_bam(tmp_path, alignment_factory, name, reads, length=40):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * length + "\n")
    return alignment_factory(
        tmp_path / f"{name}.bam",
        reference,
        [
            {"name": f"r{i}", "start": start, "sequence": "ACGT" * 5, "tags": tags}
            for i, (start, tags) in enumerate(reads)
        ],
    )


def test_umi_dedup_collapses_by_molecule_not_position(tmp_path, alignment_factory):
    umi_a = {"CB": "cell-1", "UB": "AAAACCCCGGGG"}
    umi_b = {"CB": "cell-1", "UB": "TTTTGGGGCCCC"}
    no_umi = {"CB": "cell-1"}
    config = counting_config(use_umi_dedup=True, use_fragment_length_dedup=False)

    # Same UMI at different starts is one molecule; different UMIs at one start
    # are two, which is the overcount alignment_start makes on scRNA data. A
    # read without UB falls back to start and strand rather than being dropped.
    reads = [(0, umi_a), (0, umi_b), (3, umi_a), (5, no_umi)]
    bam = _umi_bam(tmp_path, alignment_factory, "umi", reads)
    result = scan_shard((str(bam), config, ["cell-1"], 0))

    assert result.n_reads.tolist() == [3]
    assert result.duplicate_reads == 1


def test_umi_dedup_window_bounds_chance_collisions(tmp_path, alignment_factory):
    """A 12bp UMI recurs by chance across chrM; only nearby reads collapse."""
    config = counting_config(mito_length=16569, use_umi_dedup=True)
    tags = {"CB": "cell-1", "UB": "AAAACCCCGGGG"}

    def duplicates(gap):
        bam = _umi_bam(tmp_path, alignment_factory, f"gap{gap}", [(0, tags), (gap, tags)], 16569)
        return scan_shard((str(bam), config, ["cell-1"], 0)).duplicate_reads

    assert [duplicates(500), duplicates(501), duplicates(8900)] == [1, 0, 0]


def test_insertion_keeps_query_and_reference_in_register(tmp_path, alignment_factory):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    bam = alignment_factory(
        tmp_path / "insertion.bam",
        reference,
        [
            {
                "name": "ins",
                "start": 0,
                "sequence": "AAAAA" + "TTT" + "CCCCC",
                "cigar": ((0, 5), (1, 3), (0, 5)),
                "tags": {"CB": "cell-1"},
            }
        ],
    )

    result = scan_shard((str(bam), counting_config(), ["cell-1"], 0))

    assert result.counts[0, :5, A, FWD].tolist() == [1] * 5
    assert result.counts[0, 5:10, C, FWD].tolist() == [1] * 5
    assert result.counts[0, :, T, :].sum() == 0


def test_min_distance_from_end_trims_both_read_ends(barcoded_bam):
    result = scan_shard(
        (str(barcoded_bam), counting_config(min_distance_from_end=2), ["cell-2"], 0)
    )

    # 20bp read, 2bp clipped at each end: only reference positions 2..17 survive.
    assert result.counts[0, :2, C, REV].sum() == 0
    assert result.counts[0, 2:18, C, REV].tolist() == [1] * 16
    assert result.counts[0, 18:, C, REV].sum() == 0


def test_min_reads_per_cell_zeroes_failing_cells(barcoded_bam):
    result = scan_shard(
        (str(barcoded_bam), counting_config(min_reads_per_cell=2), ["cell-1", "cell-2"], 0)
    )

    assert result.kept.tolist() == [True, False]
    assert result.counts[1].sum() == 0
    assert result.mean_depth[1] == 0


def test_hdf5_output_and_both_reports(barcoded_bam, tmp_path):
    config = counting_config()
    barcodes = ["cell-1", "cell-2"]
    result = scan_shard((str(barcoded_bam), config, barcodes, 0))

    writer = IncrementalHDF5Writer(tmp_path, config, barcodes)
    writer.write_shard(result, barcodes)
    writer.finalize(tmp_path / "qc")
    (tmp_path / "qc" / "run_config.json").write_text(
        json.dumps({"mgatk_version": "test", "parameters": {"min_base_quality": 20}})
    )

    with h5py.File(tmp_path / "output" / "counts.h5") as handle:
        assert [b.decode() for b in handle["barcode"][:]] == barcodes
        np.testing.assert_array_equal(handle["A_fwd"][:], result.counts[:, :, A, FWD].T)
        np.testing.assert_array_equal(handle["C_rev"][:], result.counts[:, :, C, REV].T)
    with h5py.File(tmp_path / "output" / "metadata.h5") as handle:
        np.testing.assert_array_equal(handle["coverage"][:], result.depth.T)
        np.testing.assert_array_equal(handle["n_reads"][:], result.n_reads)
        assert handle["total_bases"].dtype == np.int64
        assert handle["reference"][0] == b"A"

    # Both report flavours read this layout; neither may drift from it.
    for tn5 in (True, False):
        page = generate_html_report(tmp_path, "sample", tn5=tn5).read_text()
        assert "data:image/png;base64," in page
        assert "min_base_quality" in page


def test_plan_shards_caps_cells_by_memory_budget():
    config = PipelineConfig(n_cores=4, max_memory_gb=1.0)
    per_shard = plan_shards(100_000, config)

    # A tight budget narrows shards below the even split, never to zero.
    assert 1 <= per_shard < 100_000 // 4
    assert plan_shards(100_000, PipelineConfig(n_cores=4, max_memory_gb=2.0)) > per_shard
    # A small run still splits evenly across the cores rather than over-sharding.
    assert plan_shards(40, PipelineConfig(n_cores=4, max_memory_gb=128.0)) == 10


def test_call_rejects_single_bam_file(caplog, tmp_path):
    command_module = importlib.import_module("cli.commands.call")
    bam = tmp_path / "one.bam"
    bam.touch()

    with caplog.at_level(logging.INFO):
        result = CliRunner().invoke(
            command_module.call,
            ["--input", str(bam), "--output", str(tmp_path / "output")],
        )

    assert result.exit_code == 1
    assert "mgatk2 run" in caplog.text


def test_auto_detect_finds_10x_multi_sample(tmp_path):
    count_dir = tmp_path / "outs" / "per_sample_outs" / "sampleA" / "count"
    count_dir.mkdir(parents=True)
    (count_dir / "sample_alignments.bam").touch()
    (count_dir / "sample_filtered_barcodes.csv").write_text("ref,AAAA-1\n")

    bam_path, barcode_file = auto_detect_10x_structure(str(tmp_path))

    assert bam_path.endswith("sample_alignments.bam")
    assert barcode_file.endswith("sample_filtered_barcodes.csv")

    # A second sample makes the choice ambiguous.
    other = tmp_path / "outs" / "per_sample_outs" / "sampleB" / "count"
    other.mkdir(parents=True)
    (other / "sample_alignments.bam").touch()
    with pytest.raises(InvalidInputError, match="sampleA, sampleB"):
        auto_detect_10x_structure(str(tmp_path))


def test_tn5_cut_total_equals_retained_read_count(barcoded_bam):
    """Reads dropped by a filter must not count as retained, or the totals diverge."""
    for min_mapq, retained in ((0, 3), (61, 0)):
        config = counting_config(min_mapq=min_mapq)
        result = scan_shard((str(barcoded_bam), config, ["cell-1", "cell-2"], 0))

        assert result.n_reads.sum() == retained
        assert result.tn5.sum() == retained


def test_strand_bias_is_forward_minus_reverse_over_total(tmp_path, alignment_factory):
    """Same metric as paired: |forward - reverse| / total, gated at >= 6 observations."""
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    reads = [
        # Position 0: 3 fwd + 3 rev (balanced, survives max_strand_bias=0.0).
        *[
            {"name": f"f{i}", "start": 0, "sequence": "A" * 4, "tags": {"CB": "cell-1"}}
            for i in range(3)
        ],
        *[
            {
                "name": f"r{i}",
                "start": 0,
                "sequence": "A" * 4,
                "flag": 16,
                "tags": {"CB": "cell-1"},
            }
            for i in range(3)
        ],
        # Position 10: 6 fwd only (skewed at >= 6, zeroed).
        *[
            {"name": f"s{i}", "start": 10, "sequence": "A" * 4, "tags": {"CB": "cell-1"}}
            for i in range(6)
        ],
        # Position 20: 1 fwd only (below MIN_STRAND_BIAS_COUNT, preserved).
        {"name": "low", "start": 20, "sequence": "A" * 4, "tags": {"CB": "cell-1"}},
    ]
    bam = alignment_factory(tmp_path / "bias.bam", reference, reads)

    config = counting_config(max_strand_bias=0.0, skip_deduplication=True)
    counts = scan_shard((str(bam), config, ["cell-1"], 0)).counts[0, :, A, :].sum(axis=1)

    assert counts[0] == 6
    assert counts[10] == 0
    assert counts[20] == 1


def test_singlecell_softclip_trimming_and_5p_dedup(tmp_path, alignment_factory):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    # Two forward duplicates: one unclipped at 5, one 2S-clipped at 7 (same unclipped 5'=5).
    # Two reverse duplicates: different lengths but same 5' end (ref_end=25).
    reads = [
        {"name": "f1", "start": 5, "sequence": "A" * 10, "cigar": ((0, 10),), "tags": {"CB": "c1"}},
        {
            "name": "f2",
            "start": 7,
            "sequence": "CC" + "A" * 8,
            "cigar": ((4, 2), (0, 8)),
            "tags": {"CB": "c1"},
        },
        {
            "name": "r1",
            "start": 15,
            "sequence": "C" * 10,
            "flag": 16,
            "cigar": ((0, 10),),
            "tags": {"CB": "c1"},
        },
        {
            "name": "r2",
            "start": 17,
            "sequence": "C" * 8,
            "flag": 16,
            "cigar": ((0, 8),),
            "tags": {"CB": "c1"},
        },
    ]
    bam = alignment_factory(tmp_path / "clip.bam", reference, reads)
    result = scan_shard((str(bam), counting_config(use_fragment_length_dedup=False), ["c1"], 0))
    assert result.n_reads.tolist() == [2]
    assert result.duplicate_reads == 2

    # Soft-clip-aware end trimming trims aligned ends, not the soft-clipped bases.
    solo = alignment_factory(
        tmp_path / "solo.bam",
        reference,
        [
            {
                "name": "s",
                "start": 10,
                "sequence": "GG" + "A" * 6,
                "cigar": ((4, 2), (0, 6)),
                "tags": {"CB": "c1"},
            }
        ],
    )
    trimmed = scan_shard((str(solo), counting_config(min_distance_from_end=1), ["c1"], 0))
    assert trimmed.counts[0, 10, A, FWD] == 0
    assert trimmed.counts[0, 11:15, A, FWD].tolist() == [1, 1, 1, 1]
    assert trimmed.counts[0, 15, A, FWD] == 0


def test_singlecell_filters_qcfail_and_chimeric_mates(tmp_path):
    bam_path = tmp_path / "qc_chim.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chrM", "LN": 40}, {"SN": "chr1", "LN": 100}],
    }
    import pysam

    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        for name, flag, next_ref in (
            ("good", 0x1 | 0x40, 0),
            ("qcfail", 0x200, -1),
            ("chimeric", 0x1 | 0x40, 1),
        ):
            read = pysam.AlignedSegment(out.header)
            read.query_name = name
            read.query_sequence = "A" * 10
            read.flag = flag
            read.reference_id = 0
            read.reference_start = 5
            read.mapping_quality = 60
            read.cigar = ((0, 10),)
            read.query_qualities = pysam.qualitystring_to_array("D" * 10)
            read.next_reference_id = next_ref
            read.next_reference_start = 10
            read.set_tag("CB", "c1")
            out.write(read)
    pysam.index(str(bam_path))

    result = scan_shard((str(bam_path), counting_config(skip_deduplication=True), ["c1"], 0))
    assert result.n_reads.tolist() == [1]


def test_umi_tag_configurable_pe_collapse_and_missing_warning(tmp_path, alignment_factory, caplog):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    # Paired-end R1 (fwd) + R2 (rev) carrying the same custom RX UMI collapse as one molecule.
    reads = [
        {
            "name": "p1",
            "start": 0,
            "sequence": "A" * 10,
            "flag": 0x1 | 0x40,
            "tags": {"CB": "c1", "RX": "AAAACCCC"},
        },
        {
            "name": "p1",
            "start": 5,
            "sequence": "A" * 10,
            "flag": 0x1 | 0x80 | 0x10,
            "tags": {"CB": "c1", "RX": "AAAACCCC"},
        },
    ]
    bam = alignment_factory(tmp_path / "pe_umi.bam", reference, reads)
    result = scan_shard((str(bam), counting_config(use_umi_dedup=True, umi_tag="RX"), ["c1"], 0))
    assert result.n_reads.tolist() == [1]
    assert result.duplicate_reads == 1

    # Default UB tag is absent on all reads: pipeline warns clearly.
    with caplog.at_level(logging.WARNING):
        run_pipeline(
            str(bam),
            str(tmp_path / "warn_out"),
            counting_config(use_umi_dedup=True, n_cores=1),
            min_barcode_reads=1,
        )
    assert "No reads carried UMI tag 'UB'" in caplog.text


def test_auto_detect_finds_10x_gex(tmp_path):
    outs = tmp_path / "outs"
    (outs / "filtered_feature_bc_matrix").mkdir(parents=True)
    (outs / "possorted_genome_bam.bam").touch()
    (outs / "filtered_feature_bc_matrix" / "barcodes.tsv.gz").touch()

    bam_path, barcode_file = auto_detect_10x_structure(str(tmp_path))
    assert bam_path.endswith("possorted_genome_bam.bam")
    assert barcode_file.endswith("filtered_feature_bc_matrix/barcodes.tsv.gz")


def test_load_barcode_csv_detects_the_schema(tmp_path):
    atac = tmp_path / "singlecell.csv"
    atac.write_text("barcode,is_cell\nAAAA-1,1\nCCCC-1,0\n")
    multi = tmp_path / "sample_filtered_barcodes.csv"
    multi.write_text("GRCh38,AAAA-1\nGRCh38,CCCC-1\n")

    barcodes, metadata = load_barcode_csv(str(atac))
    assert barcodes == ["AAAA-1"]
    assert metadata["is_cell"] == [1]
    assert load_barcode_csv(str(multi)) == (["AAAA-1", "CCCC-1"], None)


# Pinning every command's defaults is what makes one shared option builder safe.
EXPECTED_DEFAULTS = {
    "run": {
        "bam_path": ".",
        "output_format": "hdf5",
        "dedup_mode": "alignment_and_fragment_length",
        "umi_tag": "UB",
        "base_qual": 20,
        "min_mapq": 30,
        "min_reads": 1,
        "min_distance_from_end": 5,
        "max_strand_bias": 1.0,
        "max_memory": 128.0,
        "barcode_tag": "CB",
        "min_barcode_reads": 10,
        "mito_genome": "chrM",
        "compute_tn5": True,
        "nh_max": 0,
        "nm_max": 0,
        "output_dir": "mgatk2",
    },
    "tenx": {
        "bam_path": ".",
        "output_format": "txt",
        "dedup_mode": "alignment_start",
        "umi_tag": "UB",
        "base_qual": 0,
        "min_mapq": 0,
        "min_reads": 0,
        "min_distance_from_end": 0,
        "max_strand_bias": 1.0,
        "max_memory": 128.0,
        "barcode_tag": "CB",
        "min_barcode_reads": 10,
        "mito_genome": "chrM",
        "compute_tn5": True,
        "nh_max": 0,
        "nm_max": 0,
        "output_dir": "mgatk2",
    },
    "call": {
        "output_format": "hdf5",
        "dedup_mode": "alignment_and_fragment_length",
        "umi_tag": "UB",
        "base_qual": 20,
        "min_mapq": 30,
        "min_distance_from_end": 5,
        "max_strand_bias": 1.0,
        "mito_genome": "chrM",
        "compute_tn5": True,
        "nh_max": 0,
        "nm_max": 0,
        "output_dir": "mgatk2",
    },
    "paired": {
        "min_baseq": 20,
        "min_mapq": 20,
        "min_distance_from_end": 5,
        "max_strand_bias": 0.9,
        "deduplication": "alignment_and_fragment_length",
        "min_tumor_depth": 10,
        "min_normal_depth": 5,
        "min_alt_observations": 3,
        "min_tumor_af": 0.005,
        "max_normal_af": 0.01,
        "circular_edge_bases": 500,
        "mito_chr": "chrM",
        "autosomal_median_depth": None,
        "custom_blacklist": None,
    },
}


def test_umi_deduplication_is_single_cell_only():
    def choices(command):
        _, parameters = _options(cli.commands[command])
        return next(p for p in parameters if p.name in ("dedup_mode", "deduplication")).type.choices

    assert all("umi" in choices(command) for command in ("run", "tenx", "call"))
    assert "umi" not in choices("paired")


@pytest.mark.parametrize("command", sorted(EXPECTED_DEFAULTS))
def test_command_defaults_are_pinned(command):
    context, parameters = _options(cli.commands[command])
    # get_default resolves Click 8.5's UNSET sentinel to the value the command
    # actually receives; parameter.default does not.
    actual = {parameter.name: parameter.get_default(context) for parameter in parameters}

    for name, value in EXPECTED_DEFAULTS[command].items():
        assert actual[name] == value, name


def test_bulk_runs_skip_the_per_cell_html_report(tmp_path, barcoded_bam):
    """One pseudo-cell cannot populate a per-cell QC report."""
    output = tmp_path / "bulk"
    config = PipelineConfig(n_cores=1, min_mapq=0, min_baseq=0)
    run_pipeline(str(barcoded_bam), str(output), config, barcode_file="bulk")

    assert (output / "output" / "counts.h5").exists()
    assert not (output / "mgatk2_report.html").exists()


@pytest.mark.parametrize("status", [0, 1])
def test_call_runs_each_bam_as_a_bulk_sample(monkeypatch, tmp_path, status):
    command_module = importlib.import_module("cli.commands.call")
    for name in ("a", "b"):
        (tmp_path / f"{name}.bam").touch()
    calls = []
    # Samples normally run in child processes, where this patch could not reach.
    monkeypatch.setattr(
        command_module,
        "_run_samples",
        lambda tasks, workers: [calls.append(task) or status for task in tasks],
    )

    result = CliRunner().invoke(
        command_module.call,
        ["--input", str(tmp_path), "--output", str(tmp_path / "out"), "--threads", "1", "--no-tn5"],
    )

    assert result.exit_code == status, result.output
    assert [Path(call["output_dir"]).name for call in calls] == ["a", "b"]
    assert all(call["barcode_file"] == "bulk" for call in calls)
    assert all(call["compute_tn5"] is False for call in calls)


def test_assay_preset_fills_defaults_but_explicit_flags_win(caplog):
    values = {"dedup_mode": "alignment_start", "barcode_tag": "CB", "compute_tn5": True}

    resolved = apply_assay_preset("tapestri", values, explicit=set())
    assert (resolved["dedup_mode"], resolved["barcode_tag"]) == ("none", "RG")
    assert apply_assay_preset("scrna", values, explicit=set())["dedup_mode"] == "umi"

    with caplog.at_level(logging.WARNING):
        resolved = apply_assay_preset("tapestri", values, explicit={"dedup_mode"})
    assert resolved["dedup_mode"] == "alignment_start"
    assert "--deduplication" in caplog.text


def test_panel_bed_scopes_coverage_breadth_to_targeted_bases(tmp_path, barcoded_bam):
    """A panel only targets part of chrM, so untargeted bases are not misses."""
    panel = tmp_path / "panel.bed"
    panel.write_text("chrM\t0\t20\n")  # cell-2's read covers exactly positions 1-20

    def breadth(config):
        return scan_shard((str(barcoded_bam), config, ["cell-2"], 0)).coverage_breadth[0]

    assert breadth(counting_config()) == pytest.approx(0.5)
    panel_positions = load_panel_positions(str(panel), "chrM")
    assert breadth(counting_config(panel_positions=panel_positions)) == pytest.approx(1.0)


def test_panel_bed_matches_a_contig_alias(tmp_path):
    # The panel loads before the BAM resolves -g chrM to MT, as the BAM would.
    bed = tmp_path / "p.bed"
    bed.write_text("MT\t0\t3\n")

    assert load_panel_positions(str(bed), "chrM") == frozenset({1, 2, 3})


@pytest.fixture
def amplicon_bam(tmp_path, alignment_factory):
    """One Tapestri-style amplicon: 30 molecules sharing a start coordinate."""
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    reads = [
        {
            "name": f"mol{i}",
            "start": 5,
            "sequence": "ACGT" * 5,
            "template_length": 20,
            "tags": {"RG": "cell-1"},
        }
        for i in range(30)
    ]
    return alignment_factory(tmp_path / "amplicon.bam", reference, reads)


def test_coordinate_dedup_would_destroy_amplicon_data(amplicon_bam):
    """Why the tapestri preset turns deduplication off."""
    config = counting_config(barcode_tag="RG", skip_deduplication=False)

    result = scan_shard((str(amplicon_bam), config, ["cell-1"], 0))

    assert int(result.n_reads[0]) == 1
    assert result.duplicate_reads == 29


def test_tapestri_assay_keeps_every_amplicon_molecule(tmp_path, amplicon_bam):
    """--assay tapestri reaches the kernel: RG barcodes, no deduplication, no Tn5."""
    output = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        ["run", "-i", str(amplicon_bam), "-o", str(output), "--assay", "tapestri", "-t", "1"]
        + ["--min-barcode-reads", "1"],
    )

    assert result.exit_code == 0, result.output
    rows = (output / "qc" / "cell_stats.csv").read_text().splitlines()
    assert rows[1].split(",")[0] == "cell-1"
    assert rows[1].split(",")[-1] == "30"
    with h5py.File(output / "output" / "counts.h5") as handle:
        assert handle["tn5_cuts_fwd"][:].sum() == handle["tn5_cuts_rev"][:].sum() == 0


@pytest.mark.parametrize("flags", [["--assay", "scrna"], ["--assay", "scatac", "--no-tn5"]])
def test_runs_without_cut_sites_get_the_read_start_report(tmp_path, barcoded_bam, flags):
    """No Tn5 record means no Tn5 plots, even when the assay is ATAC."""
    output = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        ["run", "-i", str(barcoded_bam), "-o", str(output), "-t", "1"]
        + ["--min-barcode-reads", "1", "--mapq", "0", *flags],
    )

    assert result.exit_code == 0, result.output
    with h5py.File(output / "output" / "counts.h5") as handle:
        assert handle["tn5_cuts_fwd"][:].sum() == 0
    page = (output / "mgatk2_report.html").read_text()
    assert "Read start sites" in page
    assert "Tn5 transposition" not in page


def test_assay_selects_the_report_before_metadata_inference():
    # singlecell.csv metadata implies ATAC only when no assay is declared.
    assert wants_tn5_report(barcode_metadata={"a": 1}, assay="tapestri") is False
    assert wants_tn5_report(barcode_metadata={"a": 1}, assay=None) is True
    assert wants_tn5_report(barcode_metadata=None, assay=None) is False
    # --no-tn5 leaves no cut sites to plot, whatever the assay says.
    assert wants_tn5_report(barcode_metadata={"a": 1}, assay="scatac", compute_tn5=False) is False
    assert wants_tn5_report(barcode_metadata={"a": 1}, assay=None, compute_tn5=False) is False


def test_mito_contig_and_length_come_from_the_bam(tmp_path, barcoded_bam):
    """-g MT on a chrM BAM resolves before anything fetches it, at the header's length."""
    run_pipeline(
        str(barcoded_bam),
        str(tmp_path / "out"),
        PipelineConfig(mito_chr="MT", n_cores=1, min_mapq=0, min_baseq=0),
        min_barcode_reads=1,
    )

    with h5py.File(tmp_path / "out" / "output" / "counts.h5") as handle:
        assert handle["A_fwd"].shape[0] == 40
    # The dry run resolves the same alias rather than rejecting it.
    result = CliRunner().invoke(
        cli, ["run", "-i", str(barcoded_bam), "-g", "MT", "-o", str(tmp_path / "dry"), "--dry-run"]
    )
    assert result.exit_code == 0, result.output


def test_low_mapq_read_cannot_claim_a_duplicate_key(tmp_path, alignment_factory):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chrM\n" + "A" * 40 + "\n")
    duplicate = {"start": 0, "sequence": "A" * 10, "tags": {"CB": "cell-1"}}
    bam = alignment_factory(
        tmp_path / "mapq.bam",
        reference,
        [{"name": "low", "mapq": 5, **duplicate}, {"name": "high", "mapq": 60, **duplicate}],
    )

    result = scan_shard((str(bam), counting_config(min_mapq=30), ["cell-1"], 0))

    assert result.n_reads.tolist() == [1]
    assert result.duplicate_reads == 0


def test_dry_run_creates_no_files(tmp_path, barcoded_bam):
    output = tmp_path / "out"
    result = CliRunner().invoke(
        cli, ["run", "--input", str(barcoded_bam), "--output", str(output), "--dry-run"]
    )

    assert result.exit_code == 0, result.output
    assert not output.exists()


def test_dry_run_reports_a_missing_index_without_building_one(tmp_path, barcoded_bam):
    index = Path(f"{barcoded_bam}.bai")
    index.unlink()

    result = CliRunner().invoke(cli, ["run", "-i", str(barcoded_bam), "--dry-run"])

    assert result.exit_code != 0
    assert not index.exists()


def test_empty_barcode_list_is_rejected(tmp_path, barcoded_bam):
    barcodes = tmp_path / "barcodes.tsv"
    barcodes.write_text("")

    with pytest.raises(ProcessingError, match="No barcodes"):
        run_pipeline(str(barcoded_bam), tmp_path / "out", counting_config(), str(barcodes))


def test_failed_run_removes_its_hdf5_staging(monkeypatch, tmp_path, barcoded_bam):
    staging = tmp_path / "staging"
    staging.mkdir()
    monkeypatch.setenv("TMPDIR", str(staging))

    with pytest.raises(ProcessingError, match="No cells passed"):
        run_pipeline(
            str(barcoded_bam),
            tmp_path / "out",
            counting_config(min_reads_per_cell=1000, n_cores=1),
            barcode_file="bulk",
        )

    assert list(staging.iterdir()) == []


def test_dry_run_resolves_contig_aliases_like_the_real_run(tmp_path, alignment_factory):
    reference = tmp_path / "reference.fa"
    reference.write_text(">MT\n" + "A" * 40 + "\n")
    mt = alignment_factory(tmp_path / "mt.bam", reference, [{"name": "r", "start": 0}], "MT")
    nuclear = alignment_factory(
        tmp_path / "chr1.bam", reference, [{"name": "r", "start": 0}], "chr1"
    )

    check_alignment(str(mt), "chrM")
    with pytest.raises(InvalidInputError, match="is absent from"):
        check_alignment(str(nuclear), "chrM")


def test_report_tolerates_barcode_metadata_without_total(tmp_path):
    """A trimmed singlecell.csv must cost one plot, not the whole report."""
    counts, metadata = tmp_path / "counts.h5", tmp_path / "metadata.h5"
    with h5py.File(counts, "w") as f:
        for strand in ("fwd", "rev"):
            f.create_dataset(f"tn5_cuts_{strand}", data=np.zeros((4, 2), dtype=np.uint16))
    with h5py.File(metadata, "w") as f:
        f.create_dataset("coverage", data=np.ones((4, 2), dtype=np.uint16))
        for name in ("mean_depth", "genome_coverage", "total_bases"):
            f.create_dataset(name, data=np.ones(2, dtype=np.float32))
        f.create_dataset("reference", data=np.array([b"A"] * 4))
        f.create_group("barcode_metadata").create_dataset("passed_filters", data=[1, 2])

    assert load_report_data(counts, metadata)["total_fragments"] is None
    assert load_report_data(counts, metadata)["n_reads"] is None


def test_tn5_dinucleotide_context_reverse_complements_reverse_strand():
    # Reference: A C G T (indices 0..3).
    # Forward cut at pos 0 -> "AC"; reverse cut at pos 2 -> revcomp("CG") = "CG",
    # reverse cut at pos 1 -> revcomp("AC") = "GT".
    counts = tn5_dinucleotide_counts(
        np.array([2, 0, 0, 0]),
        np.array([0, 3, 0, 0]),
        ["A", "C", "G", "T"],
    )
    assert counts["AC"] == 2
    assert counts["GT"] == 3
    assert sum(counts.values()) == 5
