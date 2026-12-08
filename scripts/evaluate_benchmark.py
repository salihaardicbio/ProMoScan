"""
evaluate_benchmark.py

Standalone benchmark evaluation script - NOT part of the
MotifScanner package or CLI.

Turns a window-level results file into protein-level ranking
metrics, which is what you need to ask "does this score separate
true positives from negatives?".

It does three things:

1.  Collapses windows to proteins. The scanner reports one row per
    sliding window, so a protein appears many times. Each protein's
    score is taken to be its BEST window score. Skipping this step
    makes every metric meaningless, because long proteins would
    otherwise contribute more rows than short ones.

2.  Assigns labels. By default a protein is positive if its ID
    starts with "POS" and negative if it starts with "NEG"
    (case-insensitive), which matches a common benchmark naming
    convention. Use --labels to supply an explicit TSV instead.

3.  Computes rank-based metrics: ROC-AUC and average precision
    (AUPRC), both tie-aware, plus recall@k, with bootstrap
    confidence intervals over proteins.

Two score columns can be compared in one run (--score-columns).
Because both are evaluated on exactly the same proteins, the
comparison is PAIRED: the bootstrap resamples proteins once per
replicate and recomputes both metrics on that same resample, so
the confidence interval on the difference accounts for the
pairing. A difference whose interval spans zero is not evidence
of a real difference.

No third-party dependencies - metrics are implemented directly so
this runs anywhere the scanner runs.

Usage
-----
    python evaluate_benchmark.py --results results/motif_scan_results.csv

    python evaluate_benchmark.py \
        --results results/motif_scan_results.csv \
        --score-columns Average_Score LLR_Score

    python evaluate_benchmark.py \
        --results results/motif_scan_results.csv \
        --labels truth.tsv \
        --output evaluation.txt
"""

import argparse
import csv
import random
from collections import defaultdict


# ----------------------------------------------------------------------
# Tolerant CSV reading
#
# The scanner writes comma-separated files, but a results file that
# has been opened and re-saved in Excel often comes back using the
# locale's list separator (semicolon in many European locales,
# Turkish included) and a decimal comma. Both are handled here so
# that either version of the file works.
# ----------------------------------------------------------------------

def detect_delimiter(path):
    """
    Picks the delimiter by counting candidates in the header line.
    """

    with open(path, "r", encoding="utf-8-sig") as handle:
        header = handle.readline()

    counts = {d: header.count(d) for d in (",", ";", "\t")}

    best = max(counts, key=counts.get)

    return best if counts[best] > 0 else ","


def parse_number(raw):
    """
    Converts a CSV field to float, tolerating decimal commas.

    Returns None for blanks and "NA".
    """

    if raw is None:
        return None

    raw = raw.strip()

    if not raw or raw.upper() == "NA":
        return None

    # "0,61205" (decimal comma) -> "0.61205"
    if "," in raw and "." not in raw:
        raw = raw.replace(",", ".")

    try:
        return float(raw)
    except ValueError:
        return None


# ----------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------

def roc_auc(scores, labels):
    """
    Tie-aware ROC-AUC via the Mann-Whitney U formulation.

    Equal scores share the average of the ranks they span, which is
    essential here: planted motif instances often produce identical
    scores, and breaking those ties arbitrarily would make the AUC
    depend on row order.

    Returns None if either class is empty.
    """

    positives = sum(labels)
    negatives = len(labels) - positives

    if positives == 0 or negatives == 0:
        return None

    order = sorted(range(len(scores)), key=lambda i: scores[i])

    ranks = [0.0] * len(scores)

    index = 0

    while index < len(order):

        stop = index

        while (
            stop + 1 < len(order)
            and scores[order[stop + 1]] == scores[order[index]]
        ):
            stop += 1

        # Ranks are 1-based; tied entries all get the group average.
        average_rank = (index + stop + 2) / 2.0

        for position in range(index, stop + 1):
            ranks[order[position]] = average_rank

        index = stop + 1

    positive_rank_sum = sum(
        rank for rank, label in zip(ranks, labels) if label == 1
    )

    return (
        positive_rank_sum - positives * (positives + 1) / 2.0
    ) / (positives * negatives)


def average_precision(scores, labels):
    """
    Average precision (area under the precision-recall curve).

    Preferred over ROC-AUC when positives are rare, which is the
    usual case here: a handful of true motif carriers against a
    large background. ROC-AUC stays flatteringly high in that
    regime because it is driven by the many easy negatives.

    Tied scores are consumed as a single group, so the curve does
    not depend on the order of equal-scoring proteins.
    """

    positives = sum(labels)

    if positives == 0:
        return None

    order = sorted(range(len(scores)), key=lambda i: -scores[i])

    total = 0.0
    seen_positives = 0
    seen = 0

    index = 0

    while index < len(order):

        stop = index

        while (
            stop + 1 < len(order)
            and scores[order[stop + 1]] == scores[order[index]]
        ):
            stop += 1

        group = order[index:stop + 1]

        group_positives = sum(labels[i] for i in group)

        seen += len(group)
        seen_positives += group_positives

        if group_positives:
            precision = seen_positives / seen
            recall_gain = group_positives / positives
            total += precision * recall_gain

        index = stop + 1

    return total


def recall_at_k(scores, labels, k):
    """
    Fraction of all positives found in the top k proteins.

    Ties spanning the cut-off are counted proportionally, so the
    value does not depend on arbitrary ordering within a tie group.
    """

    positives = sum(labels)

    if positives == 0:
        return None

    order = sorted(range(len(scores)), key=lambda i: -scores[i])

    found = 0.0
    taken = 0
    index = 0

    while index < len(order) and taken < k:

        stop = index

        while (
            stop + 1 < len(order)
            and scores[order[stop + 1]] == scores[order[index]]
        ):
            stop += 1

        group = order[index:stop + 1]
        group_positives = sum(labels[i] for i in group)

        remaining = k - taken

        if len(group) <= remaining:
            found += group_positives
            taken += len(group)
        else:
            # Only part of this tie group fits; count proportionally.
            found += group_positives * remaining / len(group)
            taken += remaining

        index = stop + 1

    return found / positives


# ----------------------------------------------------------------------
# Bootstrap
# ----------------------------------------------------------------------

def bootstrap_intervals(
    scores_by_column,
    labels,
    n_replicates=2000,
    seed=42,
    confidence=0.95,
):
    """
    Paired bootstrap over proteins.

    Each replicate resamples proteins with replacement ONCE and
    evaluates every score column on that same resample, so the
    columns stay paired and the interval on their difference is
    valid.

    Returns
    -------
    dict
        {column: {"auc": (low, high), "ap": (low, high)}} plus, when
        exactly two columns are given, a "__difference__" entry
        holding intervals for (first - second).
    """

    rng = random.Random(seed)

    n = len(labels)

    columns = list(scores_by_column.keys())

    collected = {c: {"auc": [], "ap": []} for c in columns}
    differences = {"auc": [], "ap": []}

    for _ in range(n_replicates):

        indices = [rng.randrange(n) for _ in range(n)]

        replicate_labels = [labels[i] for i in indices]

        if sum(replicate_labels) in (0, len(replicate_labels)):
            # Degenerate resample (one class missing) - skip it.
            continue

        values = {}

        for column in columns:

            replicate_scores = [scores_by_column[column][i] for i in indices]

            values[column] = (
                roc_auc(replicate_scores, replicate_labels),
                average_precision(replicate_scores, replicate_labels),
            )

            collected[column]["auc"].append(values[column][0])
            collected[column]["ap"].append(values[column][1])

        if len(columns) == 2:
            first, second = columns
            differences["auc"].append(values[first][0] - values[second][0])
            differences["ap"].append(values[first][1] - values[second][1])

    def interval(samples):
        if not samples:
            return (None, None)
        samples = sorted(samples)
        low = (1 - confidence) / 2
        high = 1 - low
        return (
            samples[int(low * (len(samples) - 1))],
            samples[int(high * (len(samples) - 1))],
        )

    result = {
        column: {
            "auc": interval(collected[column]["auc"]),
            "ap": interval(collected[column]["ap"]),
        }
        for column in columns
    }

    if len(columns) == 2:
        result["__difference__"] = {
            "auc": interval(differences["auc"]),
            "ap": interval(differences["ap"]),
        }

    return result


# ----------------------------------------------------------------------
# Input handling
# ----------------------------------------------------------------------

def collapse_to_proteins(
    results_file,
    score_columns,
    id_column="Sequence_ID",
    delimiter=None,
):
    """
    Reads the window-level results CSV and keeps, for every protein,
    its best value in each requested score column.

    Note that the best window may differ between score columns
    (a window can be the best by composite score but not by LLR).
    That is intended: each column is evaluated on its own terms.
    """

    if delimiter is None:
        delimiter = detect_delimiter(results_file)

    best = defaultdict(dict)

    with open(results_file, "r", encoding="utf-8-sig") as handle:

        reader = csv.DictReader(handle, delimiter=delimiter)

        fieldnames = reader.fieldnames or []

        missing = [c for c in score_columns + [id_column]
                   if c not in fieldnames]

        if missing:

            hint = ""

            if len(fieldnames) == 1:
                hint = (
                    "\n\nThe whole header was read as a single column, so the "
                    "delimiter is wrong. This usually means the file was "
                    "re-saved by a spreadsheet program using a different list "
                    "separator. Use the original file written by "
                    "motif-scanner, or pass --delimiter explicitly."
                )

            raise ValueError(
                f"Column(s) not found in {results_file}: {', '.join(missing)}.\n"
                f"Delimiter used: {delimiter!r}\n"
                f"Available columns: {', '.join(fieldnames)}{hint}"
            )

        for row in reader:

            protein = row[id_column]

            for column in score_columns:

                value = parse_number(row.get(column))

                if value is None:
                    continue

                if column not in best[protein] or value > best[protein][column]:
                    best[protein][column] = value

    return best


def label_from_prefix(protein_id):
    """
    Positive if the ID starts with POS, negative if NEG, otherwise
    unlabelled (excluded from the evaluation).
    """

    upper = protein_id.upper()

    if upper.startswith("POS"):
        return 1

    if upper.startswith("NEG"):
        return 0

    return None


def load_labels(labels_file):
    """
    Reads an explicit label table: two columns (sequence id, label),
    tab- or comma-separated, optional header. Labels may be
    1/0, POS/NEG, or true/false.
    """

    mapping = {}

    with open(labels_file, "r", encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            parts = line.replace(";", "\t").replace(",", "\t").split("\t")

            if len(parts) < 2:
                continue

            key, value = parts[0].strip(), parts[1].strip().upper()

            if value in ("1", "POS", "POSITIVE", "TRUE"):
                mapping[key] = 1
            elif value in ("0", "NEG", "NEGATIVE", "FALSE"):
                mapping[key] = 0

    if not mapping:
        raise ValueError(f"No usable labels found in {labels_file}.")

    return mapping


# ----------------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--results",
        required=True,
        help="Window-level results CSV written by motif-scanner.",
    )

    parser.add_argument(
        "--score-columns",
        nargs="+",
        default=["Average_Score"],
        help=(
            "Score column(s) to evaluate. Give two to compare them "
            "with a paired bootstrap, e.g. "
            "--score-columns Average_Score LLR_Score"
        ),
    )

    parser.add_argument(
        "--labels",
        help=(
            "Optional TSV/CSV of 'sequence_id<TAB>label'. Without it, "
            "labels are taken from POS/NEG ID prefixes."
        ),
    )

    parser.add_argument(
        "--recall-at",
        nargs="+",
        type=int,
        default=[10, 50, 100],
        help="k values for recall@k. Default: 10 50 100",
    )

    parser.add_argument(
        "--bootstrap",
        type=int,
        default=2000,
        help="Bootstrap replicates for confidence intervals (0 to skip).",
    )

    parser.add_argument(
        "--delimiter",
        help=(
            "Column separator of the results file. Detected "
            "automatically by default; pass ';' if a spreadsheet "
            "program re-saved the file with a different separator."
        ),
    )

    parser.add_argument(
        "--output",
        help="Optional path to also save the report as a text file.",
    )

    args = parser.parse_args()

    # ------------------------------------------------------------------
    # 1) Collapse windows to proteins.
    # ------------------------------------------------------------------

    best = collapse_to_proteins(
        args.results,
        args.score_columns,
        delimiter=args.delimiter,
    )

    # ------------------------------------------------------------------
    # 2) Attach labels.
    # ------------------------------------------------------------------

    explicit = load_labels(args.labels) if args.labels else None

    proteins = []
    labels = []
    unlabelled = 0
    incomplete = 0

    for protein, values in best.items():

        if len(values) != len(args.score_columns):
            # Protein has no usable value in one of the columns
            # (e.g. the column is entirely "NA" because statistics
            # were disabled with --null-samples 0).
            incomplete += 1
            continue

        label = (
            explicit.get(protein)
            if explicit is not None
            else label_from_prefix(protein)
        )

        if label is None:
            unlabelled += 1
            continue

        proteins.append(protein)
        labels.append(label)

    if not proteins:

        if incomplete:
            raise SystemExit(
                f"No protein had a usable value in every requested score "
                f"column ({incomplete} skipped). A column may be entirely "
                f"'NA' - p/E/q columns are empty when the scan was run "
                f"with --null-samples 0, and are never produced in "
                f"--motifs-dir mode."
            )

        raise SystemExit(
            "No labelled proteins found. Check your ID prefixes "
            "(POS.../NEG...) or supply --labels."
        )

    scores_by_column = {
        column: [best[p][column] for p in proteins]
        for column in args.score_columns
    }

    n_positive = sum(labels)
    n_negative = len(labels) - n_positive

    # ------------------------------------------------------------------
    # 3) Metrics.
    # ------------------------------------------------------------------

    lines = []

    def emit(text=""):
        lines.append(text)
        print(text)

    emit("Benchmark evaluation")
    emit("=" * 68)
    emit(f"Results file      : {args.results}")
    emit(f"Proteins evaluated: {len(proteins)}  "
         f"({n_positive} positive, {n_negative} negative)")

    if unlabelled:
        emit(f"Unlabelled skipped: {unlabelled}")

    if n_positive == 0 or n_negative == 0:
        raise SystemExit(
            "\nBoth classes are needed - found only one. "
            "Check labelling."
        )

    emit(f"Prevalence        : {n_positive / len(labels):.3f} "
         f"(a random ranker scores this as average precision)")
    emit()

    intervals = None

    if args.bootstrap:
        intervals = bootstrap_intervals(
            scores_by_column,
            labels,
            n_replicates=args.bootstrap,
        )

    for column in args.score_columns:

        scores = scores_by_column[column]

        auc = roc_auc(scores, labels)
        ap = average_precision(scores, labels)

        emit(f"--- {column} ---")

        if intervals:
            low, high = intervals[column]["auc"]
            emit(f"  ROC-AUC          : {auc:.4f}   "
                 f"95% CI [{low:.4f}, {high:.4f}]")
            low, high = intervals[column]["ap"]
            emit(f"  Average precision: {ap:.4f}   "
                 f"95% CI [{low:.4f}, {high:.4f}]")
        else:
            emit(f"  ROC-AUC          : {auc:.4f}")
            emit(f"  Average precision: {ap:.4f}")

        for k in args.recall_at:
            if k <= len(proteins):
                emit(f"  Recall@{k:<10}: {recall_at_k(scores, labels, k):.4f}")

        emit()

    # ------------------------------------------------------------------
    # Paired comparison.
    # ------------------------------------------------------------------

    if len(args.score_columns) == 2 and intervals:

        first, second = args.score_columns

        emit(f"--- {first} minus {second} (paired) ---")

        for metric, name in (("auc", "ROC-AUC"), ("ap", "Average precision")):

            observed = (
                roc_auc(scores_by_column[first], labels)
                - roc_auc(scores_by_column[second], labels)
            ) if metric == "auc" else (
                average_precision(scores_by_column[first], labels)
                - average_precision(scores_by_column[second], labels)
            )

            low, high = intervals["__difference__"][metric]

            verdict = (
                "no significant difference (interval spans 0)"
                if low <= 0 <= high
                else "difference is significant at this level"
            )

            emit(f"  {name:<18}: {observed:+.4f}   "
                 f"95% CI [{low:+.4f}, {high:+.4f}]")
            emit(f"  {'':<18}  -> {verdict}")

        emit()

    emit("Note: metrics are protein-level (best window per protein) and")
    emit("rank-based, so the two score columns are comparable even though")
    emit("their raw scales are not.")

    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write("\n".join(lines) + "\n")
        print(f"\nSaved to: {args.output}")


if __name__ == "__main__":
    main()
