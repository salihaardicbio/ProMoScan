"""
list_unprocessable_sequences.py

Standalone, one-off helper script. NOT part of the MotifScanner
package or its CLI - it is not imported anywhere else in the
project. Just a quick way to check, ahead of time, which sequences
in a FASTA database MotifScanner would be unable to score at all,
and why:

  - the sequence contains non-standard (non 20 standard) amino acids
  - the sequence is shorter than the motif length

Usage
-----
    python list_unprocessable_sequences.py --database proteins.fasta --motif-length 6

or, to read the motif length from an aligned motif FASTA instead of
typing it in by hand:

    python list_unprocessable_sequences.py --database proteins.fasta --alignment motif.fasta

Add --output to also save the list to a text file:

    python list_unprocessable_sequences.py --database proteins.fasta --alignment motif.fasta --output skipped.txt
"""

import argparse

from Bio import SeqIO

STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


def unprocessable_sequences(database_path, motif_length):
    """
    Returns a list of (sequence_id, reason) tuples for every sequence
    in database_path that MotifScanner could not score.
    """

    problems = []

    for record in SeqIO.parse(database_path, "fasta"):

        sequence = str(record.seq).strip().upper()

        if not sequence or any(
            residue not in STANDARD_AMINO_ACIDS for residue in sequence
        ):
            problems.append(
                (record.id, "contains non-standard amino acid(s)")
            )
            continue

        if len(sequence) < motif_length:
            problems.append((
                record.id,
                f"sequence length ({len(sequence)}) is shorter than "
                f"the motif length ({motif_length})",
            ))

    return problems


def motif_length_from_alignment(alignment_path):
    """
    Reads the (single, shared) length of an aligned motif FASTA.
    """

    lengths = {
        len(str(record.seq).strip())
        for record in SeqIO.parse(alignment_path, "fasta")
    }

    if len(lengths) != 1:
        raise ValueError(
            f"Motif alignment sequences are not all the same "
            f"length: {sorted(lengths)}"
        )

    return lengths.pop()


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--database", required=True, help="Protein FASTA database to check."
    )

    length_group = parser.add_mutually_exclusive_group(required=True)

    length_group.add_argument(
        "--motif-length", type=int, help="Motif length to check against."
    )

    length_group.add_argument(
        "--alignment",
        help="Aligned motif FASTA; its length is read automatically.",
    )

    parser.add_argument(
        "--output",
        help="Optional path to also save the list to a text file.",
    )

    args = parser.parse_args()

    motif_length = (
        args.motif_length
        if args.motif_length is not None
        else motif_length_from_alignment(args.alignment)
    )

    problems = unprocessable_sequences(args.database, motif_length)

    if not problems:
        summary_line = (
            f"All sequences in {args.database} can be processed "
            f"(motif length {motif_length})."
        )
        report_lines = [summary_line]
    else:
        summary_line = (
            f"{len(problems)} sequence(s) in {args.database} cannot "
            f"be processed (motif length {motif_length}):"
        )
        report_lines = [summary_line, ""]
        report_lines += [
            f"  {sequence_id}\t{reason}" for sequence_id, reason in problems
        ]

    print("\n".join(report_lines))

    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write("\n".join(report_lines) + "\n")
        print(f"\nSaved to: {args.output}")
