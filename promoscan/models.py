"""
models.py

Core data models used throughout ProMoScan.

Author:
    Saliha Ardıç
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Set


# ============================================================
# Position within a motif profile
# ============================================================

@dataclass
class MotifPosition:
    """
    Represents one column of the motif alignment.
    """

    index: int

    consensus: str

    observed_residues: Set[str]

    counts: Dict[str, int]

    frequencies: Dict[str, float]

    entropy: float

    conservation_weight: float


# ============================================================
# Complete motif profile
# ============================================================

@dataclass
class MotifProfile:
    """
    Complete motif profile.
    """

    length: int

    sequence_count: int

    positions: List[MotifPosition]


# ============================================================
# Score of a single motif position
# ============================================================

@dataclass
class PositionScore:
    """
    Score of one motif position.
    """

    position: int

    query_residue: str

    blosum: float

    property: float

    exact: float

    conservation: float

    final: float


# ============================================================
# One motif hit
# ============================================================

@dataclass
class WindowResult:
    """
    One sliding-window hit.

    Notes
    -----
    llr_score is the window's log-likelihood ratio
    (sum over positions of log2(p(a,j)/q(a))), reported
    separately from the composite similarity score.

    p_value, e_value, bonferroni_p and q_value are filled in
    after scanning (computed on the composite average score); they
    stay None when statistics are disabled.

    What those numbers mean depends on the reporting mode.

    In window mode each row is one window that nobody selected, so
    p_value is the raw per-window probability and the
    multiple-testing corrections use the total number of windows
    scored in the whole run.

    In protein mode each row is the best of that protein's windows.
    Reporting the raw p-value of a maximum would understate it
    badly - picking the largest of several hundred draws makes a
    small p-value the expected outcome, not a finding - so p_value
    holds the max-statistic corrected value
    1 - (1 - p)^windows_in_sequence, and the corrections use the
    number of proteins tested.

    windows_in_sequence is how many windows the source sequence
    yielded in total, before any score filtering. It is what the
    max-statistic correction needs, and it stays meaningful in
    window mode as context for the row.
    """

    sequence_id: str

    description: str

    start: int

    end: int

    peptide: str

    total_score: float

    average_score: float

    position_scores: List[PositionScore] = field(
        default_factory=list
    )

    llr_score: float = 0.0

    windows_in_sequence: int = 0

    p_value: float | None = None

    e_value: float | None = None

    bonferroni_p: float | None = None

    q_value: float | None = None