"""
cli.py

Command-line interface for ProMoScan.

Author:
    Saliha Ardıç
"""

from __future__ import annotations

import argparse
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """
    Build the command-line argument parser.

    Returns
    -------
    argparse.ArgumentParser
    """

    parser = argparse.ArgumentParser(

        prog="ProMoScan",

        description=(
            "Scan protein databases using a motif profile "
            "built from aligned protein sequences."
        )

    )

    ##############################################################
    # Input
    ##############################################################

    input_group = parser.add_argument_group(
        "Input"
    )

    input_group.add_argument(

        "--database",

        required=True,

        type=Path,

        help="Protein FASTA database."

    )

    ##############################################################
    # Motif input
    ##############################################################

    motif_group = parser.add_argument_group(
        "Motif"
    )

    motif = motif_group.add_mutually_exclusive_group(
        required=True
    )

    motif.add_argument(

        "--alignment",

        type=Path,

        help="Aligned motif FASTA."

    )

    motif.add_argument(

        "--profile",

        type=Path,

        help="Saved motif profile (.json)."

    )

    motif.add_argument(

        "--motifs-dir",

        type=Path,

        help=(
            "Directory containing multiple aligned motif FASTA files "
            "(one motif per file, filename used as motif name). Scans "
            "the database against every motif at once (motifs may be "
            "different lengths) and writes a single Excel report "
            "comparing each protein's best match to every motif."
        )

    )

    ##############################################################
    # Output
    ##############################################################

    output_group = parser.add_argument_group(
        "Output"
    )

    output_group.add_argument(

        "--output",

        required=True,

        type=Path,

        help="Output directory."

    )

    output_group.add_argument(

        "--prefix",

        default="motif_scan",

        help="Prefix for output files."

    )

    ##############################################################
    # Scanning options
    ##############################################################

    scan_group = parser.add_argument_group(
        "Scanning"
    )

    scan_group.add_argument(

        "--report",

        choices=["proteins", "windows"],

        default="proteins",

        help=(
            "What one output row represents. 'proteins' (default) "
            "reports each protein once, by its highest-scoring "
            "window, with the p-value corrected for having taken a "
            "maximum over that protein's windows. 'windows' reports "
            "every window that passes --minimum-score, one row each, "
            "with raw per-window p-values; use it when you need the "
            "full score profile along a sequence, or several hits "
            "per protein. Default: proteins."
        )

    )

    scan_group.add_argument(

        "--minimum-score",

        type=float,

        default=0.0,

        help=(
            "Minimum average score. In protein mode this is applied "
            "to each protein's best window, so a protein is either "
            "reported or absent; in window mode it is applied to "
            "every window separately."
        )

    )

    scan_group.add_argument(

        "--top-hits",

        type=int,

        default=None,

        help="Keep only the top N hits."

    )

    scan_group.add_argument(

        "--workers",

        type=int,

        default=1,

        help=(
            "Number of parallel worker processes to use for scanning "
            "(default: 1 = sequential). Set this to your CPU's core "
            "count for large databases to speed up scanning."
        )

    )

    scan_group.add_argument(

        "--null-samples",

        type=int,

        default=10000,

        help=(
            "Sample count for the SHUFFLED null model only; the "
            "background model is computed exactly and ignores this "
            "number. Set to 0 to skip p/E/q-value computation "
            "entirely, in either mode. Default: 10000."
        )

    )

    scan_group.add_argument(

        "--null-model",

        choices=["background", "shuffled"],

        default="background",

        help=(
            "Null model for p-values. 'background' assumes residues "
            "drawn independently from generic background amino acid "
            "frequencies, and is computed EXACTLY by convolution - "
            "no sampling, no resolution floor. Right for scanning a "
            "real proteome. 'shuffled' draws windows from shuffled "
            "copies of your own database sequences, preserving their "
            "composition - right for curated or designed sets "
            "(benchmarks, variant panels), where the background "
            "model calls almost everything significant; it is "
            "sampled, so --null-samples applies. Default: background."
        )

    )

    ##############################################################
    # Miscellaneous
    ##############################################################

    parser.add_argument(

        "--verbose",

        action="store_true",

        help="Enable verbose logging."

    )

    parser.add_argument(

        "--version",

        action="version",

        version="ProMoScan 1.0.0"

    )

    return parser


######################################################################


def parse_arguments():
    """
    Parse command-line arguments.
    """

    parser = build_parser()

    return parser.parse_args()