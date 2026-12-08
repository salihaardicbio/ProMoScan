"""
main.py

Entry point for MotifScanner.

Ties together the CLI, motif building/loading, scanning,
and report generation.

Author:
    Saliha Ardıç
"""

from __future__ import annotations

import logging
import random
import sys
import time
from concurrent.futures import (
    FIRST_COMPLETED,
    ProcessPoolExecutor,
    as_completed,
    wait,
)
from functools import partial
from pathlib import Path

import yaml
from Bio import SeqIO
from tqdm import tqdm

from motif_scanner.cli import parse_arguments
from motif_scanner.constants import DEFAULT_MATRIX
from motif_scanner.motif_builder import MotifBuilder
from motif_scanner.multi_motif import MultiMotifScanner, load_motifs_from_directory
from motif_scanner.profile_io import ProfileIO
from motif_scanner.report import ReportWriter
from motif_scanner.scanner import Scanner
from motif_scanner.statistics import (
    ExactNullDistribution,
    NullScoreDistribution,
    annotate_results,
    annotate_protein_results,
    annotate_multi_motif_rows,
)

PACKAGE_DIRECTORY = Path(__file__).resolve().parent
PROJECT_ROOT = PACKAGE_DIRECTORY.parent

DEFAULT_CONFIG_FILE = PROJECT_ROOT / "config.yaml"
DEFAULT_PROPERTY_FILE = PACKAGE_DIRECTORY / "aa_properties.csv"


##########################################################################
# Worker-process helpers for --workers > 1.
#
# Each worker process builds its own Scanner / MultiMotifScanner once,
# via the pool initializer, and reuses it for every record handed to
# that process instead of rebuilding it per record. These must stay as
# top-level functions/globals so they can be pickled and sent to
# worker processes.
##########################################################################

_worker_scanner = None
_worker_multi_scanner = None


def _init_single_worker(
    profile, property_file, matrix, blosum_weight, property_weight, exact_weight
):
    global _worker_scanner
    _worker_scanner = Scanner(
        profile=profile,
        property_file=property_file,
        matrix=matrix,
        blosum_weight=blosum_weight,
        property_weight=property_weight,
        exact_weight=exact_weight,
    )


def _scan_chunk_of_records(records, minimum_average_score, best_only=False):
    """
    Scores a whole batch of records in one worker task.

    Batching matters: one task per record means one pickle round-trip
    and one Future object per record, which is what exhausts memory
    on databases with hundreds of thousands of sequences.

    best_only is passed straight through: in protein mode the worker
    returns one result per record instead of one per window, so the
    windows that will be discarded are never built and never pickled
    back to the parent process.
    """

    results = []

    for record in records:
        results.extend(
            _worker_scanner.scan_record(
                record,
                minimum_average_score=minimum_average_score,
                best_only=best_only,
            )
        )

    return results


def _init_multi_worker(
    profiles, property_file, matrix, blosum_weight, property_weight, exact_weight
):
    global _worker_multi_scanner
    _worker_multi_scanner = MultiMotifScanner(
        profiles=profiles,
        property_file=property_file,
        matrix=matrix,
        blosum_weight=blosum_weight,
        property_weight=property_weight,
        exact_weight=exact_weight,
    )


def _scan_chunk_of_multi_records(records):
    """
    Multi-motif equivalent of _scan_chunk_of_records: one task per
    batch of records rather than one per record.
    """

    rows = []

    for record in records:

        row = _worker_multi_scanner.scan_record(record)

        if row is not None:
            rows.append(row)

    return rows


##########################################################################
# Streaming helpers.
#
# A database of a million sequences cannot be held in memory as
# SeqRecord objects, and it must not be turned into a million queued
# tasks either. These helpers read the file as a stream and keep only
# a bounded number of tasks in flight at any moment, so peak memory
# stays flat no matter how large the database is.
##########################################################################

# Records per worker task. Large enough that per-task overhead is
# negligible, small enough that a batch in flight stays cheap.
DEFAULT_CHUNK_SIZE = 500

# How many batches may be queued per worker before the producer
# pauses and waits for results. This is the cap that keeps memory
# bounded.
PENDING_BATCHES_PER_WORKER = 3

# Upper bound on how many database sequences are kept to build the
# shuffled null model. A sample this size already represents the
# database's amino acid composition; keeping every sequence would
# defeat the point of streaming.
NULL_SAMPLE_LIMIT = 20000


def _keep_best(best_by_sequence, results):
    """
    Folds a batch of windows into a running best-per-protein map.

    Protein mode would otherwise have to hold every window of the
    database before collapsing, which is what made large scans run
    out of memory. Collapsing as results arrive bounds memory by the
    number of proteins instead of the number of windows - on a
    900,000-sequence library that is the difference between a few
    hundred megabytes and hundreds of gigabytes.

    Ties keep the earlier window, so the result does not depend on
    the order batches happen to come back from the worker pool.
    """

    for result in results:

        current = best_by_sequence.get(result.sequence_id)

        if current is None or result.average_score > current.average_score:
            best_by_sequence[result.sequence_id] = result


def _chunked(iterable, size):
    """
    Yields successive lists of at most `size` items from `iterable`,
    without materialising the whole input.
    """

    chunk = []

    for item in iterable:

        chunk.append(item)

        if len(chunk) >= size:
            yield chunk
            chunk = []

    if chunk:
        yield chunk


def _stream_through_pool(executor, chunk_worker, records, chunk_size, max_pending):
    """
    Feeds batches of records through a process pool, never letting
    more than `max_pending` batches be outstanding.

    Yields (results, records_in_batch) as each batch completes, so
    the caller can both collect results and advance a progress bar by
    the exact number of records consumed - including records that
    produced no result.
    """

    pending = {}

    for chunk in _chunked(records, chunk_size):

        future = executor.submit(chunk_worker, chunk)

        pending[future] = len(chunk)

        if len(pending) >= max_pending:

            done, _ = wait(set(pending), return_when=FIRST_COMPLETED)

            for future in done:
                yield future.result(), pending.pop(future)

    for future in as_completed(list(pending)):
        yield future.result(), pending.pop(future)


def _plan_batching(total_records, workers):
    """
    Returns (chunk_size, max_pending) for a scan.

    Small databases get small batches so that the workers are not
    left idle waiting for one oversized batch.
    """

    max_pending = max(workers * PENDING_BATCHES_PER_WORKER, workers + 1)

    natural = total_records // (workers * PENDING_BATCHES_PER_WORKER * 2)

    chunk_size = max(1, min(DEFAULT_CHUNK_SIZE, natural or 1))

    return chunk_size, max_pending


def build_null_distribution(scanner, args, sequences, logger):
    """
    Returns the null distribution appropriate to --null-model.

    background
        Exact, by convolution. Positions are independent under this
        model, so the distribution can be computed outright instead
        of sampled - which removes the 1/(N+1) resolution floor and
        is also faster. --null-samples only acts as an on/off switch
        here.

    shuffled
        Sampled. Residues are drawn without replacement from a single
        database sequence, so positions are dependent and the
        convolution does not apply. --null-samples sets the sample
        count, and the resolution floor applies.
    """

    if args.null_model == "shuffled":

        logger.info(
            "Building sampled null distribution "
            "(%d shuffled windows from the database).",
            args.null_samples,
        )

        return NullScoreDistribution(
            scanner=scanner,
            n_samples=args.null_samples,
            sequences=sequences,
        )

    logger.info(
        "Building exact null distribution by convolution "
        "(background model; no sampling, no resolution floor)."
    )

    return ExactNullDistribution(scanner)


def load_config(config_file: Path = DEFAULT_CONFIG_FILE) -> dict:
    """
    Loads config.yaml if it exists.

    Returns an empty dict (falling back to built-in defaults)
    if the file is missing.
    """

    if not config_file.exists():
        return {}

    with open(config_file, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def configure_logging(verbose: bool, level_name: str) -> logging.Logger:
    """
    Configures root logging for the CLI run.
    """

    level = logging.DEBUG if verbose else getattr(
        logging, str(level_name).upper(), logging.INFO
    )

    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    return logging.getLogger("motif_scanner")


def run_multi_motif_scan(args, config, logger) -> int:
    """
    Scans the database against every motif found in --motifs-dir and
    writes a single Excel comparison report.

    Motifs may have different lengths: each one is scanned
    independently and only its best-scoring window per protein is
    kept, then combined into one row per protein.
    """

    scoring_config = config.get("scoring", {})
    weights = scoring_config.get("weights", {})
    matrix_name = scoring_config.get("matrix", DEFAULT_MATRIX)

    motif_config = config.get("motif", {})
    pseudocount = motif_config.get("pseudocount")

    logger.info("Loading motifs from directory: %s", args.motifs_dir)

    profiles = load_motifs_from_directory(args.motifs_dir, pseudocount=pseudocount)

    logger.info(
        "Loaded %d motif(s): %s",
        len(profiles),
        ", ".join(profiles.keys()),
    )

    scanner = MultiMotifScanner(
        profiles=profiles,
        property_file=str(DEFAULT_PROPERTY_FILE),
        matrix=matrix_name,
        blosum_weight=weights.get("blosum", 0.60),
        property_weight=weights.get("property", 0.20),
        exact_weight=weights.get("exact", 0.20),
    )

    logger.info("Scanning database: %s", args.database)

    # ------------------------------------------------------------------
    # First pass: count the database and record which sequences cannot
    # be scored against every motif (as opposed to rows filtered out
    # later by --minimum-score). Records are streamed, never collected,
    # so this costs the same at ten thousand or ten million sequences.
    # ------------------------------------------------------------------

    skipped = []
    total_records = 0

    eligible_sequences = []
    eligible_seen = 0
    sampler = random.Random(0)

    for record in SeqIO.parse(args.database, "fasta"):

        total_records += 1

        sequence = Scanner.clean_sequence(str(record.seq))

        if not Scanner.validate_sequence(sequence):
            skipped.append(
                (record.id, "contains non-standard amino acid(s)")
            )
            continue

        too_short_for = [
            name for name, profile in profiles.items()
            if len(sequence) < profile.length
        ]

        if too_short_for:
            skipped.append((
                record.id,
                f"sequence length ({len(sequence)}) is shorter than "
                "motif(s): " + ", ".join(too_short_for),
            ))
            continue

        # Bounded reservoir sample, only needed by the shuffled null.
        eligible_seen += 1

        if len(eligible_sequences) < NULL_SAMPLE_LIMIT:
            eligible_sequences.append(sequence)
        else:
            position = sampler.randrange(eligible_seen)
            if position < NULL_SAMPLE_LIMIT:
                eligible_sequences[position] = sequence

    logger.info("Database contains %d sequence(s).", total_records)

    all_rows = []

    # ------------------------------------------------------------------
    # Second pass: score. The file is read from disk again rather than
    # kept in memory.
    # ------------------------------------------------------------------

    if args.workers and args.workers > 1:

        chunk_size, max_pending = _plan_batching(total_records, args.workers)

        logger.info(
            "Scanning with %d parallel worker process(es) "
            "(batches of %d, up to %d in flight).",
            args.workers,
            chunk_size,
            max_pending,
        )

        with ProcessPoolExecutor(
            max_workers=args.workers,
            initializer=_init_multi_worker,
            initargs=(
                profiles,
                str(DEFAULT_PROPERTY_FILE),
                matrix_name,
                weights.get("blosum", 0.60),
                weights.get("property", 0.20),
                weights.get("exact", 0.20),
            ),
        ) as executor:

            progress = tqdm(total=total_records, desc="Scanning database", unit="seq")

            for rows, processed in _stream_through_pool(
                executor,
                _scan_chunk_of_multi_records,
                SeqIO.parse(args.database, "fasta"),
                chunk_size,
                max_pending,
            ):

                all_rows.extend(rows)

                progress.update(processed)
                progress.set_postfix(remaining=total_records - progress.n)

            progress.close()

    else:

        progress = tqdm(total=total_records, desc="Scanning database", unit="seq")

        for record in SeqIO.parse(args.database, "fasta"):

            row = scanner.scan_record(record)

            if row is not None:
                all_rows.append(row)

            progress.update(1)
            progress.set_postfix(remaining=total_records - progress.n)

        progress.close()

    all_rows = [
        row for row in all_rows
        if any(
            row[f"{name}_average"] >= args.minimum_score
            for name in scanner.motif_names
        )
    ]

    all_rows.sort(key=lambda row: row["multiplied_average"], reverse=True)

    if args.top_hits is not None:
        all_rows = all_rows[: args.top_hits]

    # ------------------------------------------------------------------
    # Statistical significance, one null per motif. Each row holds a
    # protein's best window, so p-values are corrected for that
    # maximum (see annotate_multi_motif_rows).
    # ------------------------------------------------------------------

    if args.null_samples and args.null_samples > 0 and all_rows:

        nulls = {}

        for name in scanner.motif_names:

            nulls[name] = build_null_distribution(
                scanner.scanners[name],
                args,
                eligible_sequences,
                logger,
            )

        annotate_multi_motif_rows(all_rows, nulls, profiles)

    args.output.mkdir(parents=True, exist_ok=True)

    output_file = args.output / f"{args.prefix}_multi_motif_results.xlsx"

    skipped_file = args.output / f"{args.prefix}_multi_motif_skipped.txt"

    ReportWriter.write_multi_motif_excel(
        all_rows,
        motif_names=scanner.motif_names,
        output_file=output_file,
    )

    ReportWriter.write_skipped(
        skipped,
        skipped_file,
    )

    logger.info("Wrote %d row(s) to: %s", len(all_rows), output_file)
    logger.info(
        "%d sequence(s) could not be scored; see: %s",
        len(skipped),
        skipped_file,
    )

    print()
    print("=" * 60)
    print("Generated Report Files")
    print("=" * 60)
    print(f"{'excel':20s} : {output_file}")
    print(f"{'skipped':20s} : {skipped_file}")
    print("=" * 60)

    return 0


def main() -> int:
    """
    MotifScanner command-line entry point.
    """

    args = parse_arguments()
    config = load_config()

    logger = configure_logging(
        args.verbose,
        config.get("logging", {}).get("level", "INFO"),
    )

    if args.motifs_dir is not None:
        return run_multi_motif_scan(args, config, logger)

    scoring_config = config.get("scoring", {})
    weights = scoring_config.get("weights", {})
    matrix_name = scoring_config.get("matrix", DEFAULT_MATRIX)

    motif_config = config.get("motif", {})
    pseudocount = motif_config.get("pseudocount")

    # --------------------------------------------------------------
    # Build or load the motif profile.
    # --------------------------------------------------------------

    if args.alignment is not None:

        logger.info("Building motif profile from alignment: %s", args.alignment)

        builder = (
            MotifBuilder(pseudocount=pseudocount)
            if pseudocount is not None
            else MotifBuilder()
        )

        profile = builder.build(args.alignment)

    else:

        logger.info("Loading motif profile from: %s", args.profile)

        profile = ProfileIO.load(args.profile)

    logger.info(
        "Motif length: %d, sequences used: %d",
        profile.length,
        profile.sequence_count,
    )

    # --------------------------------------------------------------
    # Scan the database.
    # --------------------------------------------------------------

    scanner = Scanner(
        profile=profile,
        property_file=str(DEFAULT_PROPERTY_FILE),
        matrix=matrix_name,
        blosum_weight=weights.get("blosum", 0.60),
        property_weight=weights.get("property", 0.20),
        exact_weight=weights.get("exact", 0.20),
    )

    logger.info("Scanning database: %s", args.database)

    start_time = time.time()

    per_protein = args.report == "proteins"

    all_results = []
    best_by_sequence = {}
    windows_scored = 0
    skipped = []
    eligible_sequences = []

    total_records = 0
    eligible_seen = 0

    sampler = random.Random(0)

    # ------------------------------------------------------------------
    # First pass: count the database, count windows for the summary,
    # record which sequences can't be scored at all (as opposed to
    # sequences that score below --minimum-score), and collect a
    # bounded sample of sequences for the shuffled null model.
    # Records are streamed, never collected, so peak memory does not
    # grow with the size of the database.
    # ------------------------------------------------------------------

    for record in SeqIO.parse(args.database, "fasta"):

        total_records += 1

        sequence = Scanner.clean_sequence(str(record.seq))

        if not Scanner.validate_sequence(sequence):
            skipped.append(
                (record.id, "contains non-standard amino acid(s)")
            )
            continue

        if len(sequence) < profile.length:
            skipped.append((
                record.id,
                f"sequence length ({len(sequence)}) is shorter than "
                f"the motif length ({profile.length})",
            ))
            continue

        windows_scored += len(sequence) - profile.length + 1

        # Reservoir sample: an unbiased, fixed-size sample of the
        # database's sequences, enough to represent its composition
        # for the shuffled null without holding the whole file.
        eligible_seen += 1

        if len(eligible_sequences) < NULL_SAMPLE_LIMIT:
            eligible_sequences.append(sequence)
        else:
            position = sampler.randrange(eligible_seen)
            if position < NULL_SAMPLE_LIMIT:
                eligible_sequences[position] = sequence

    logger.info("Database contains %d sequence(s).", total_records)

    # ------------------------------------------------------------------
    # Second pass: score. The file is streamed from disk again rather
    # than kept in memory.
    # ------------------------------------------------------------------

    if args.workers and args.workers > 1:

        chunk_size, max_pending = _plan_batching(total_records, args.workers)

        logger.info(
            "Scanning with %d parallel worker process(es) "
            "(batches of %d, up to %d in flight).",
            args.workers,
            chunk_size,
            max_pending,
        )

        with ProcessPoolExecutor(
            max_workers=args.workers,
            initializer=_init_single_worker,
            initargs=(
                profile,
                str(DEFAULT_PROPERTY_FILE),
                matrix_name,
                weights.get("blosum", 0.60),
                weights.get("property", 0.20),
                weights.get("exact", 0.20),
            ),
        ) as executor:

            progress = tqdm(total=total_records, desc="Scanning database", unit="seq")

            # partial (not a lambda or closure) so the callable can be
            # pickled and sent to the worker processes.
            scan_batch = partial(
                _scan_chunk_of_records,
                minimum_average_score=args.minimum_score,
                best_only=per_protein,
            )

            for results, processed in _stream_through_pool(
                executor,
                scan_batch,
                SeqIO.parse(args.database, "fasta"),
                chunk_size,
                max_pending,
            ):

                if per_protein:
                    _keep_best(best_by_sequence, results)
                else:
                    all_results.extend(results)

                progress.update(processed)
                progress.set_postfix(remaining=total_records - progress.n)

            progress.close()

    else:

        progress = tqdm(total=total_records, desc="Scanning database", unit="seq")

        for record in SeqIO.parse(args.database, "fasta"):

            results = scanner.scan_record(
                record,
                minimum_average_score=args.minimum_score,
                best_only=per_protein,
            )

            if per_protein:
                _keep_best(best_by_sequence, results)
            else:
                all_results.extend(results)

            progress.update(1)
            progress.set_postfix(remaining=total_records - progress.n)

        progress.close()

    elapsed_time = time.time() - start_time

    # --------------------------------------------------------------
    # In protein mode the rows were collapsed as they arrived, so
    # the filtering --minimum-score did during scanning is already
    # equivalent to filtering on each protein's best window: taking
    # the maximum of the windows that passed gives the same window
    # as taking the maximum of all of them, unless none passed, in
    # which case the protein is absent either way.
    # --------------------------------------------------------------

    if per_protein:
        all_results = list(best_by_sequence.values())
        best_by_sequence.clear()

    all_results.sort(key=lambda result: result.average_score, reverse=True)

    if args.top_hits is not None:
        all_results = all_results[: args.top_hits]

    # --------------------------------------------------------------
    # Statistical significance (permutation p-values on the
    # composite score, then E-values and BH q-values). The LLR
    # column is computed during scanning; p/E/q are filled in here.
    # --------------------------------------------------------------

    if args.null_samples and args.null_samples > 0 and all_results:

        null_distribution = build_null_distribution(
            scanner, args, eligible_sequences, logger
        )

        if per_protein:
            # One hypothesis per protein, and each row is a maximum
            # over its protein's windows, so both the per-row
            # p-value and the correction differ from window mode.
            annotate_protein_results(
                all_results,
                null_distribution,
                proteins_tested=len(all_results),
            )
        else:
            annotate_results(
                all_results,
                null_distribution,
                windows_scored=windows_scored,
            )

    summary = scanner.summary(
        all_results,
        proteins_scanned=total_records,
        windows_scored=windows_scored,
        elapsed_time=elapsed_time,
        skipped_count=len(skipped),
    )

    # --------------------------------------------------------------
    # Write reports.
    # --------------------------------------------------------------

    files = ReportWriter.write_all(
        all_results,
        summary,
        args.output,
        prefix=args.prefix,
        skipped=skipped,
    )

    ReportWriter.print_report_locations(files)

    return 0


if __name__ == "__main__":
    sys.exit(main())
