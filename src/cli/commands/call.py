"""Call commands for mgatk2"""

import logging
import multiprocessing as mp
from pathlib import Path

import click

from cli.base import CONTEXT_SETTINGS
from core.exceptions import MgatkError
from processing.processors import MP_CONTEXT

from ..options import singlecell_options
from ..utils import check_alignment, determine_cores, run_pipeline_command

logger = logging.getLogger(__name__)


def _run_one_sample(arguments: dict) -> int:
    """Process one bulk BAM in its own process.

    Each sample owns a whole pipeline, including the root-logger file handler
    that `setup_file_logging` installs, so samples must not share a process.
    """
    return run_pipeline_command(**arguments)


def _run_samples(tasks: list[dict], workers: int) -> list[int]:
    """Run every sample, each in a fresh process.

    maxtasksperchild=1 retires a worker after one sample, so no two samples ever
    share a process, even with a single worker.
    """
    with mp.get_context(MP_CONTEXT).Pool(workers, maxtasksperchild=1) as pool:
        return pool.map(_run_one_sample, tasks, chunksize=1)


@click.command(context_settings=CONTEXT_SETTINGS)
@singlecell_options("call")
def call(bam_path, output_dir, ncores, dry_run, **options):
    """Run mgatk2 and treat each bam file as a single cell"""
    input_path = Path(bam_path)
    if input_path.is_file():
        logger.error(
            f"'call' expects a directory of one-BAM-per-cell files, not a single BAM: {bam_path}"
        )
        logger.info(
            "Try: mgatk2 run -i <bam> for a single multi-cell BAM (e.g. Tapestri/10x .cells.bam)"
        )
        raise SystemExit(1)

    bam_files = sorted(input_path.glob("*.bam"))
    if not bam_files:
        logger.error(f"No BAM files (*.bam) found in directory: {bam_path}")
        raise SystemExit(1)

    logger.info("Found %s BAM files:", len(bam_files))
    for bam_file in bam_files:
        logger.info(f"  {bam_file.name} ({bam_file.stat().st_size / (1024**3):.2f} GB)")

    if dry_run:
        try:
            for bam_file in bam_files:
                check_alignment(str(bam_file), options["mito_genome"])
        except MgatkError as e:
            logger.error("%s", e)
            raise SystemExit(1) from None
        return

    tasks = [
        {
            **options,
            "bam_path": str(bam_file),
            "output_dir": str(Path(output_dir) / bam_file.stem),
            "barcode_file": "bulk",
            # Each sample is one bulk pseudo-cell, so a sample never shards;
            # the thread budget buys concurrency across samples.
            "ncores": 1,
            "min_reads": 0,
        }
        for bam_file in bam_files
    ]

    workers = min(determine_cores(ncores), len(tasks))
    logger.info("Processing %s BAM files on %s worker(s)", len(tasks), workers)
    statuses = _run_samples(tasks, workers)

    failed = [bam.name for bam, status in zip(bam_files, statuses, strict=True) if status]
    if failed:
        logger.error("%s of %s BAM files failed: %s", len(failed), len(tasks), ", ".join(failed))
        raise SystemExit(1)
    logger.info("Analysis completed for all %s BAM files", len(tasks))
