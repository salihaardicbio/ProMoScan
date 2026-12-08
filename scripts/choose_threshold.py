"""
choose_threshold.py

Standalone helper - NOT part of the MotifScanner package or CLI.

Helps decide where to put a score cut-off on a scan of a real
database, where there are no positive/negative labels to optimise
against.

It brings together the two independent pieces of evidence you do
have:

1.  What a GENUINE motif instance scores. Each sequence of the motif
    alignment is scored against a profile rebuilt from the other
    sequences (leave-one-out), so the number is not inflated by
    scoring a sequence against a profile it helped build. This gives
    the score range real instances occupy.

2.  What the DATABASE scores. In a large database the overwhelming
    majority of proteins do not carry the motif, so their best-window
    scores form a background bulk. Real hits sit in the right tail
    that departs from it.

A defensible threshold sits above the background bulk and at or below
the weakest genuine instance. When those two landmarks agree, the
cut-off is supported by two independent arguments rather than taste.

The script reports both, prints a table of candidate thresholds with
the number of proteins each would retain, and writes a self-contained
HTML page showing the database distribution with the leave-one-out
reference band drawn on top.

Usage
-----
    python choose_threshold.py \
        --results results/motif_scan_multi_motif_results.xlsx \
        --motifs-dir motifpe \
        --output-prefix threshold_report

    python choose_threshold.py \
        --results results/motif_scan_results.csv \
        --alignment motifs/my_motif.fasta \
        --output-prefix threshold_report
"""

import argparse
import csv
import html
import os
import statistics
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from motif_scanner.constants import DEFAULT_MATRIX
from motif_scanner.main import DEFAULT_PROPERTY_FILE, load_config
from motif_scanner.motif_builder import MotifBuilder
from motif_scanner.scanner import Scanner


# ----------------------------------------------------------------------
# Tolerant CSV reading (a results file re-saved by a spreadsheet may
# come back semicolon-separated with decimal commas).
# ----------------------------------------------------------------------

def detect_delimiter(path):

    with open(path, "r", encoding="utf-8-sig") as handle:
        header = handle.readline()

    counts = {d: header.count(d) for d in (",", ";", "\t")}

    best = max(counts, key=counts.get)

    return best if counts[best] > 0 else ","


def parse_number(raw):

    if raw is None:
        return None

    raw = str(raw).strip()

    if not raw or raw.upper() == "NA":
        return None

    if "," in raw and "." not in raw:
        raw = raw.replace(",", ".")

    try:
        return float(raw)
    except ValueError:
        return None


# ----------------------------------------------------------------------
# Reading the scan output
# ----------------------------------------------------------------------

def best_scores_from_excel(path):
    """
    Reads a multi-motif Excel report in streaming mode and returns
    {motif name: [best score per protein]}.

    read_only streaming matters: a report covering a million proteins
    must not be loaded into memory as a whole workbook.
    """

    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)

    sheet = workbook.active

    rows = sheet.iter_rows(values_only=True)

    header = next(rows)

    columns = {}

    for index, name in enumerate(header):

        if name and str(name).endswith(" - Average_Score"):
            columns[str(name)[: -len(" - Average_Score")]] = index

    if not columns:
        raise ValueError(
            f"No '<motif> - Average_Score' columns found in {path}. "
            f"Header was: {header}"
        )

    scores = {motif: [] for motif in columns}

    for row in rows:
        for motif, index in columns.items():
            value = parse_number(row[index])
            if value is not None:
                scores[motif].append(value)

    workbook.close()

    return scores


def best_scores_from_csv(path, motif_name):
    """
    Reads a single-motif CSV report and collapses it to the best
    window score per protein.
    """

    delimiter = detect_delimiter(path)

    best = {}

    with open(path, "r", encoding="utf-8-sig") as handle:

        reader = csv.DictReader(handle, delimiter=delimiter)

        fields = reader.fieldnames or []

        for needed in ("Sequence_ID", "Average_Score"):
            if needed not in fields:
                raise ValueError(
                    f"Column '{needed}' not found in {path}.\n"
                    f"Delimiter used: {delimiter!r}\n"
                    f"Available columns: {', '.join(fields)}"
                )

        for row in reader:

            value = parse_number(row.get("Average_Score"))

            if value is None:
                continue

            key = row["Sequence_ID"]

            if key not in best or value > best[key]:
                best[key] = value

    return {motif_name: list(best.values())}


# ----------------------------------------------------------------------
# Leave-one-out reference scores
# ----------------------------------------------------------------------

def leave_one_out_scores(alignment_path, config):
    """
    Scores every sequence of a motif alignment against a profile built
    from the OTHER sequences.

    Returns (scores, note). `scores` is empty when the alignment is
    unusable, with the reason in `note`.
    """

    records = list(SeqIO.parse(alignment_path, "fasta"))

    sequences = [str(record.seq).strip().upper() for record in records]

    if len(sequences) < 3:
        return [], (
            f"only {len(sequences)} sequence(s) in the alignment - "
            "leave-one-out needs at least 3 to be meaningful"
        )

    if any("-" in sequence for sequence in sequences):
        return [], (
            "alignment contains gap characters; the profile builder "
            "treats '-' as a residue, so reference scores would be "
            "wrong. Extract an ungapped core block first"
        )

    lengths = {len(sequence) for sequence in sequences}

    if len(lengths) != 1:
        return [], f"alignment sequences differ in length: {sorted(lengths)}"

    scoring = config.get("scoring", {})
    weights = scoring.get("weights", {})
    matrix_name = scoring.get("matrix", DEFAULT_MATRIX)
    pseudocount = config.get("motif", {}).get("pseudocount")

    scores = []

    for index, held_out in enumerate(sequences):

        rest = sequences[:index] + sequences[index + 1:]

        handle = tempfile.NamedTemporaryFile(
            "w", suffix=".fasta", delete=False, encoding="utf-8"
        )

        try:
            for number, sequence in enumerate(rest):
                handle.write(f">s{number}\n{sequence}\n")
            handle.close()

            builder = (
                MotifBuilder(pseudocount=pseudocount)
                if pseudocount is not None
                else MotifBuilder()
            )

            profile = builder.build(handle.name)

        finally:
            os.unlink(handle.name)

        scanner = Scanner(
            profile=profile,
            property_file=str(DEFAULT_PROPERTY_FILE),
            matrix=matrix_name,
            blosum_weight=weights.get("blosum", 0.60),
            property_weight=weights.get("property", 0.20),
            exact_weight=weights.get("exact", 0.20),
        )

        record = SeqRecord(Seq(held_out), id=f"loo_{index}", description="")

        hits = scanner.scan_record(record, minimum_average_score=float("-inf"))

        if hits:
            scores.append(max(hit.average_score for hit in hits))

    return scores, ""


# ----------------------------------------------------------------------
# Summarising
# ----------------------------------------------------------------------

def percentile(sorted_values, fraction):

    if not sorted_values:
        return None

    position = fraction * (len(sorted_values) - 1)

    low = int(position)
    high = min(low + 1, len(sorted_values) - 1)

    weight = position - low

    return sorted_values[low] * (1 - weight) + sorted_values[high] * weight


def count_at_or_above(sorted_values, threshold):
    """
    Number of entries >= threshold, via binary search.
    """

    import bisect

    return len(sorted_values) - bisect.bisect_left(sorted_values, threshold)


def histogram(sorted_values, bins=40):

    if not sorted_values:
        return []

    low = sorted_values[0]
    high = sorted_values[-1]

    if high <= low:
        return [(low, high, len(sorted_values))]

    width = (high - low) / bins

    counts = [0] * bins

    for value in sorted_values:
        index = min(int((value - low) / width), bins - 1)
        counts[index] += 1

    return [
        (low + i * width, low + (i + 1) * width, counts[i])
        for i in range(bins)
    ]


# ----------------------------------------------------------------------
# HTML report
# ----------------------------------------------------------------------

def render_html(sections, output_path):
    """
    Writes a self-contained page: no external scripts, styles or
    fonts, so it renders anywhere including offline.
    """

    blocks = []

    for section in sections:

        bars = section["histogram"]

        if not bars:
            continue

        peak = max(count for _, _, count in bars) or 1

        low = bars[0][0]
        high = bars[-1][1]
        span = (high - low) or 1

        width = 760
        height = 240

        def to_x(value):
            return (value - low) / span * width

        rects = []

        for start, end, count in bars:

            # Log scale: the background bulk dwarfs the tail, and the
            # tail is the part that matters.
            import math
            bar_height = (math.log10(count + 1) / math.log10(peak + 1)) * height

            rects.append(
                f'<rect x="{to_x(start):.1f}" y="{height - bar_height:.1f}" '
                f'width="{max(to_x(end) - to_x(start) - 1, 1):.1f}" '
                f'height="{bar_height:.1f}" fill="#8aa6c8"/>'
            )

        overlay = ""

        if section["loo"]:

            loo_low = min(section["loo"])
            loo_high = max(section["loo"])

            x1 = to_x(max(loo_low, low))
            x2 = to_x(min(loo_high, high))

            overlay = (
                f'<rect x="{x1:.1f}" y="0" width="{max(x2 - x1, 2):.1f}" '
                f'height="{height}" fill="#e0a030" opacity="0.30"/>'
                f'<line x1="{x1:.1f}" y1="0" x2="{x1:.1f}" y2="{height}" '
                f'stroke="#c07000" stroke-width="2"/>'
            )

        blocks.append(f"""
<h2>{html.escape(section['motif'])}</h2>
<svg viewBox="0 0 {width} {height + 30}" style="width:100%;max-width:{width}px">
  {''.join(rects)}
  {overlay}
  <text x="0" y="{height + 20}" font-size="12" fill="#444">{low:.3f}</text>
  <text x="{width - 40}" y="{height + 20}" font-size="12" fill="#444">{high:.3f}</text>
</svg>
<p class="caption">Blue: database score distribution (log counts, so the
sparse right tail stays visible). Orange band: range covered by genuine
motif instances under leave-one-out. A threshold at the left edge of the
orange band keeps every known instance.</p>
<pre>{html.escape(section['text'])}</pre>
""")

    page = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Threshold report</title>
<style>
 body {{ font-family: system-ui, sans-serif; margin: 2rem auto; max-width: 820px;
        color: #222; line-height: 1.5; }}
 h1 {{ font-size: 1.4rem; }} h2 {{ font-size: 1.1rem; margin-top: 2rem; }}
 pre {{ background: #f6f7f9; padding: 1rem; overflow-x: auto; font-size: 13px; }}
 .caption {{ color: #555; font-size: 13px; }}
</style></head><body>
<h1>Threshold report</h1>
{''.join(blocks)}
</body></html>"""

    Path(output_path).write_text(page, encoding="utf-8")


# ----------------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--results",
        required=True,
        help="Scan output: a multi-motif .xlsx or a single-motif .csv.",
    )

    source = parser.add_mutually_exclusive_group(required=True)

    source.add_argument(
        "--motifs-dir",
        help="Folder of motif alignments used for the scan.",
    )

    source.add_argument(
        "--alignment",
        help="Single motif alignment used for the scan.",
    )

    parser.add_argument(
        "--output-prefix",
        default="threshold_report",
        help="Written as <prefix>.txt and <prefix>.html.",
    )

    args = parser.parse_args()

    config = load_config()

    # ------------------------------------------------------------------
    # Database scores
    # ------------------------------------------------------------------

    results_path = Path(args.results)

    if results_path.suffix.lower() in (".xlsx", ".xlsm"):
        database_scores = best_scores_from_excel(results_path)
    else:
        name = Path(args.alignment).stem if args.alignment else "motif"
        database_scores = best_scores_from_csv(results_path, name)

    # ------------------------------------------------------------------
    # Alignments
    # ------------------------------------------------------------------

    alignments = {}

    if args.motifs_dir:
        folder = Path(args.motifs_dir)
        for path in sorted(list(folder.glob("*.fasta")) + list(folder.glob("*.fa"))):
            alignments[path.stem] = path
    else:
        alignments[Path(args.alignment).stem] = Path(args.alignment)

    # ------------------------------------------------------------------

    lines = []
    sections = []

    def emit(text=""):
        lines.append(text)
        print(text)

    emit("Threshold report")
    emit("=" * 70)
    emit(f"Results   : {args.results}")
    emit()

    for motif, scores in database_scores.items():

        if not scores:
            continue

        scores.sort()

        emit(f"--- {motif} ---")
        emit(f"  proteins scored : {len(scores):,}")
        emit(f"  median          : {statistics.median(scores):.4f}")

        for fraction, label in (
            (0.99, "99th pct"),
            (0.999, "99.9th pct"),
            (0.9999, "99.99th pct"),
        ):
            emit(f"  {label:<16}: {percentile(scores, fraction):.4f}")

        emit(f"  maximum         : {scores[-1]:.4f}")
        emit()

        # --------------------------------------------------------------
        # Leave-one-out reference
        # --------------------------------------------------------------

        alignment_path = alignments.get(motif)

        loo = []

        if alignment_path is None:
            emit(f"  No alignment found for '{motif}' - reference scores "
                 f"skipped.")
            emit(f"  (alignments seen: {', '.join(alignments) or 'none'})")
            emit()
        else:
            loo, note = leave_one_out_scores(alignment_path, config)

            if not loo:
                emit(f"  Reference scores unavailable: {note}.")
                emit()
            else:
                loo.sort()
                emit("  Genuine instances (leave-one-out):")
                emit(f"    weakest       : {loo[0]:.4f}")
                emit(f"    median        : {statistics.median(loo):.4f}")
                emit(f"    strongest     : {loo[-1]:.4f}")
                emit()

        # --------------------------------------------------------------
        # Candidate thresholds
        # --------------------------------------------------------------

        candidates = []

        if loo:
            candidates.append(("weakest genuine instance", loo[0]))
            if len(loo) >= 4:
                candidates.append(
                    ("25th pct of genuine instances", percentile(loo, 0.25))
                )

        for fraction, label in (
            (0.999, "database 99.9th pct"),
            (0.9999, "database 99.99th pct"),
        ):
            candidates.append((label, percentile(scores, fraction)))

        emit("  Candidate thresholds:")
        emit(f"    {'basis':<32}{'score':>9}{'kept':>12}{'% of db':>10}")

        for label, value in sorted(candidates, key=lambda item: item[1]):
            kept = count_at_or_above(scores, value)
            emit(f"    {label:<32}{value:>9.4f}{kept:>12,}"
                 f"{100 * kept / len(scores):>9.3f}%")

        emit()

        if loo:
            above = count_at_or_above(scores, loo[0])
            emit(f"  At the weakest genuine instance ({loo[0]:.4f}), "
                 f"{above:,} protein(s) qualify.")
            if above > len(scores) * 0.05:
                emit("  That is a large fraction of the database - the motif "
                     "may be too permissive,")
                emit("  or the alignment too small to pin the score range down.")
            emit()

        section_text = "\n".join(lines[-20:])

        sections.append({
            "motif": motif,
            "histogram": histogram(scores),
            "loo": loo,
            "text": section_text,
        })

    emit("How to read this")
    emit("-" * 70)
    emit("A threshold is defensible when two independent landmarks agree:")
    emit("it sits above the background bulk of the database, and at or")
    emit("below the weakest genuine instance. If they do not agree, say so")
    emit("rather than picking the number that gives the nicest result - and")
    emit("consider reporting tiers instead of one cut-off.")

    text_path = f"{args.output_prefix}.txt"
    html_path = f"{args.output_prefix}.html"

    Path(text_path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    render_html(sections, html_path)

    print(f"\nSaved: {text_path}")
    print(f"Saved: {html_path}")


if __name__ == "__main__":
    main()
