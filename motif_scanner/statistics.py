"""
statistics.py

Statistical significance for motif hits.

Three things live here:

1.  llr_score() - the log-likelihood ratio of a window under the
    motif model versus the background model:

        LLR(window) = sum_j log2( p(x_j, j) / q(x_j) )

    where p(a, j) is the pseudocount-corrected frequency of amino
    acid a at motif position j and q(a) is the background
    frequency. This is reported as a SEPARATE column - it is
    intentionally NOT folded into the composite similarity score,
    because the two answer different questions (probabilistic
    motif-vs-background evidence versus biochemical similarity).

2.  NullScoreDistribution - an empirical null distribution of the
    tool's own composite average score, built by scoring random
    windows drawn from the background amino acid frequencies with
    the exact same scorer used for real scanning. This yields a
    permutation p-value that matches the tool's actual hypothesis
    ("how often would a random window score this high under MY
    scoring function?"), rather than an LLR-based p-value.

        p = ( 1 + #{null >= observed} ) / ( n_samples + 1 )

    The +1 correction keeps p strictly positive; the smallest
    reportable p-value is 1/(n_samples+1).

3.  E-values and Benjamini-Hochberg q-values:

        E = p * N_windows_scored

        q(i) = min_{k >= i} ( p(k) * n / k )   (BH, monotone)

Author:
    Saliha Ardıç
"""

from __future__ import annotations

import bisect
import math
import random

from motif_scanner.constants import AMINO_ACIDS, BACKGROUND_FREQUENCIES

# Frequencies can be vanishingly small (pseudocount only); guard the
# log against exact zeros (e.g. profiles built with pseudocount=0).
MINIMUM_FREQUENCY = 1e-12

DEFAULT_NULL_SAMPLES = 10000
DEFAULT_SEED = 42

# Score-grid resolution for the exact null distribution. Each
# position's score is rounded to a multiple of this before the
# convolution, so the error on a window's AVERAGE score is at most
# half a step - far below anything that changes a conclusion.
DEFAULT_GRID_STEP = 0.001


def max_statistic_p_value(p_single: float, windows: int) -> float:
    """
    Converts a single-window p-value into the p-value of the BEST of
    `windows` windows.

    Multi-motif mode reports each protein's best-scoring window. The
    maximum of k draws is systematically larger than one draw, so
    comparing it against a single-window null would overstate
    significance badly. For k independent draws:

        P(max >= s) = 1 - (1 - P(one >= s))^k

    Windows overlap (the step is one residue) and are therefore
    positively correlated, so treating them as k independent tests
    over-corrects. That errs towards larger p-values, which is the
    safe direction, but it should be stated when reporting.

    Computed as -expm1(k * log1p(-p)) rather than literally
    1 - (1 - p)**k. The exact null routinely produces p-values below
    machine epsilon, where (1 - p) rounds to exactly 1.0 and the
    direct form collapses to 0. log1p/expm1 keep full precision in
    that range.
    """

    if windows <= 1:
        return p_single

    if p_single <= 0.0:
        return 0.0

    if p_single >= 1.0:
        return 1.0

    return -math.expm1(windows * math.log1p(-p_single))


class ExactNullDistribution:
    """
    Exact null distribution of the composite score, computed by
    convolution instead of sampling.

    A window's score is the sum of its per-position scores, and under
    the background model each position independently draws a residue
    with probability q(a), contributing a known score. The score at
    one position is therefore a discrete random variable over 20
    values, and the total is the sum of L independent such variables
    - whose distribution is their convolution.

    Convolving the L position distributions gives the complete null
    distribution directly. This is the approach FIMO uses, and it
    removes the resolution floor that limits sampling: a permutation
    estimate cannot report a p-value below 1/(N+1) and is noisy near
    it, while the convolution yields exact tail probabilities of any
    magnitude at fixed cost.

    Only valid for the background model, where positions really are
    independent. The shuffled model draws residues without
    replacement from a single sequence, so its positions are
    dependent and sampling remains the right tool there.
    """

    def __init__(self, scanner, grid_step: float = DEFAULT_GRID_STEP):
        """
        Parameters
        ----------
        scanner
            The Scanner used for the real scan. Its precomputed
            score_table supplies the per-position scores, so the null
            is built from exactly the values real windows are scored
            with.

        grid_step
            Score quantum for the convolution.
        """

        import numpy as np

        self.length = scanner.motif_length
        self.grid_step = grid_step
        self.null_model = "background"

        # Distribution over total score, in grid units. Starts as "a
        # window of zero positions scores exactly 0".
        distribution = np.array([1.0])

        for row in scanner.score_table:

            shifts = {
                residue: int(round(score.final / grid_step))
                for residue, score in row.items()
            }

            widest = max(shifts[residue] for residue in AMINO_ACIDS)

            extended = np.zeros(len(distribution) + widest)

            for residue in AMINO_ACIDS:

                offset = shifts[residue]

                extended[offset:offset + len(distribution)] += (
                    distribution * BACKGROUND_FREQUENCIES[residue]
                )

            distribution = extended

        # Survival function: entry i is P(total score >= i steps).
        self._survival = np.cumsum(distribution[::-1])[::-1]

    ##################################################################

    def p_value(self, average_score: float) -> float:
        """
        Exact P(random window scores >= average_score).
        """

        index = int(round(average_score * self.length / self.grid_step))

        if index <= 0:
            return 1.0

        # A score at (or, through grid rounding, just past) the
        # highest achievable total gets the smallest tail probability
        # the distribution holds, rather than a spurious exact zero.
        if index >= len(self._survival):
            return float(self._survival[-1])

        return float(self._survival[index])

    ##################################################################

    def p_value_max(self, average_score: float, windows: int) -> float:
        """
        Exact p-value for the best of `windows` windows.
        """

        return max_statistic_p_value(self.p_value(average_score), windows)


def llr_score(peptide: str, profile) -> float:
    """
    Log-likelihood ratio of one window against the background.

    Parameters
    ----------
    peptide
        Window sequence (same length as the profile).

    profile
        MotifProfile whose positions carry pseudocount-corrected
        frequencies.

    Returns
    -------
    float
        Sum over positions of log2(p(a,j)/q(a)), in bits.
        Positive = more likely under the motif model than under
        the background; negative = the reverse.
    """

    total = 0.0

    for offset, position in enumerate(profile.positions):

        residue = peptide[offset]

        frequency = position.frequencies.get(residue, 0.0)

        if frequency < MINIMUM_FREQUENCY:
            frequency = MINIMUM_FREQUENCY

        total += math.log2(frequency / BACKGROUND_FREQUENCIES[residue])

    return total


def build_llr_table(profile):
    """
    Precomputes a per-position lookup of log2(p(a,j)/q(a)).

    llr_score is a pure function of (residue, position) - the rest
    of the window does not enter it - so the same argument that
    justifies the scanner's score table applies here. Only 20 * L
    distinct values exist, and computing them once turns the
    per-window loop of dictionary lookups and logarithms into L
    additions.

    This matters more than it looks. Profiling a 357-protein scan
    showed llr_score called 144,103 times, taking over half the
    time spent scanning, purely because it was recomputing the same
    twenty values at each position for every window.

    Returns
    -------
    list[dict[str, float]]
        One dict per motif position, keyed by amino acid. Results
        are identical to calling llr_score.
    """

    table = []

    for position in profile.positions:

        row = {}

        for residue, background in BACKGROUND_FREQUENCIES.items():

            frequency = position.frequencies.get(residue, 0.0)

            if frequency < MINIMUM_FREQUENCY:
                frequency = MINIMUM_FREQUENCY

            row[residue] = math.log2(frequency / background)

        table.append(row)

    return table


class NullScoreDistribution:
    """
    Empirical null distribution of the composite AVERAGE score,
    built once per motif profile by scoring random background
    windows with the same PositionScorer used for real scanning.
    """

    def __init__(
        self,
        scanner,
        n_samples: int = DEFAULT_NULL_SAMPLES,
        seed: int = DEFAULT_SEED,
        sequences=None,
    ):
        """
        Parameters
        ----------
        scanner
            The Scanner used for the real scan. Its precomputed
            score_table is reused here, so the null windows are
            scored with exactly the same weights, matrix and
            conservation handling as real windows - and no scoring
            work is duplicated.

        n_samples
            Number of random windows to draw. Determines p-value
            resolution: smallest reportable p is 1/(n_samples+1).

        seed
            RNG seed, fixed by default so runs are reproducible.

        sequences
            Optional list of cleaned database sequences. When given,
            null windows are drawn by shuffling real sequences
            instead of sampling from the generic background
            frequencies (see the two null models below).

        Null models
        -----------
        background (sequences=None)
            Residues are drawn independently from the generic
            background amino acid frequencies. Answers: "how often
            would a window of random protein-like sequence score
            this high?" Appropriate when scanning a real proteome,
            where the overwhelming majority of windows genuinely are
            unrelated to the motif.

        shuffled (sequences=[...])
            A random database sequence is picked and L of its
            residues are drawn without replacement - equivalent to
            shuffling that sequence and taking a window from it.
            This preserves the amino acid composition of the actual
            database, so the question becomes: "how often would this
            score arise from the same residues in scrambled order?"
            Appropriate for curated or designed sets (benchmarks,
            variant panels) whose composition is far from generic
            background, where the background model would call
            essentially everything significant.
        """

        self.length = scanner.motif_length
        self.n_samples = n_samples

        # Reuse the Scanner's 20 x L table; only the final score of
        # each (residue, position) pair is needed here.
        self._score_table = [
            {residue: score.final for residue, score in row.items()}
            for row in scanner.score_table
        ]

        rng = random.Random(seed)

        # ------------------------------------------------------------
        # Choose how a single random window is generated.
        # ------------------------------------------------------------

        if sequences is None:

            self.null_model = "background"

            weights = [BACKGROUND_FREQUENCIES[aa] for aa in AMINO_ACIDS]

            def draw_residues():
                return rng.choices(AMINO_ACIDS, weights=weights, k=self.length)

        else:

            usable = [s for s in sequences if len(s) >= self.length]

            if not usable:
                raise ValueError(
                    "The shuffled null model needs at least one database "
                    f"sequence of length >= {self.length}."
                )

            self.null_model = "shuffled"

            def draw_residues():
                # Sampling L residues without replacement from one
                # sequence is exactly a window of that sequence
                # shuffled, but avoids copying the whole sequence.
                return rng.sample(rng.choice(usable), self.length)

        # ------------------------------------------------------------
        # Draw n_samples random windows and record their average
        # scores.
        # ------------------------------------------------------------

        samples = []

        for _ in range(n_samples):

            total = 0.0

            for offset, residue in enumerate(draw_residues()):
                total += self._score_table[offset][residue]

            samples.append(total / self.length)

        samples.sort()

        self._samples = samples

    ##################################################################

    def p_value(self, average_score: float) -> float:
        """
        Permutation p-value for one observed average score.

        p = (1 + #{null >= observed}) / (n_samples + 1)
        """

        index = bisect.bisect_left(self._samples, average_score)

        greater_or_equal = self.n_samples - index

        return (1 + greater_or_equal) / (self.n_samples + 1)

    ##################################################################

    def p_value_max(self, average_score: float, windows: int) -> float:
        """
        p-value for the best of `windows` windows.

        Inherits the resolution floor of the sampled distribution:
        when p_single is already at 1/(n_samples+1), the floor of
        p_max is roughly windows/(n_samples+1), which saturates
        quickly on long proteins. The exact distribution does not
        have this problem.
        """

        return max_statistic_p_value(self.p_value(average_score), windows)


def benjamini_hochberg(
    p_values: list[float],
    n_tests: int | None = None,
) -> list[float]:
    """
    Benjamini-Hochberg q-values (monotone, clipped to <= 1).

        q(i) = min_{k >= i} ( p(k) * n_tests / k )

    Parameters
    ----------
    p_values
        Raw p-values, in any order.

    n_tests
        Total number of hypotheses tested. For a motif scan this is
        every window scored, NOT just the ones reported: filtering
        by --minimum-score or --top-hits hides results but does not
        undo the tests. Defaults to len(p_values) when omitted.

        Passing the true test count is what keeps q-values stable
        regardless of how many rows the user chose to report.

    Returns
    -------
    list[float]
        q-values in the SAME order as the input.

    Notes
    -----
    Only the supplied (reported) p-values are ranked. This is valid
    here because p decreases monotonically with the composite score,
    so the reported hits are exactly the smallest p-values and their
    ranks within the full set are their positions in this list. The
    unreported windows scored poorly, so their BH terms sit at or
    near 1.0 - which is where the running minimum already starts.
    """

    n = len(p_values)

    if n == 0:
        return []

    if n_tests is None:
        n_tests = n

    order = sorted(range(n), key=lambda i: p_values[i])

    q_values = [0.0] * n

    previous = 1.0

    for rank in range(n, 0, -1):

        index = order[rank - 1]

        value = min(previous, p_values[index] * n_tests / rank)

        q_values[index] = value

        previous = value

    return q_values


def bonferroni(p_value: float, n_tests: int) -> float:
    """
    Bonferroni-adjusted p-value, clipped to <= 1.

        p_adj = min(1, p * n_tests)

    Controls the family-wise error rate (the probability of making
    even one false positive) rather than the false discovery rate.
    Much stricter than Benjamini-Hochberg, and valid regardless of
    how the tests are correlated - which matters here, since
    overlapping sliding windows are strongly correlated.

    Note that with permutation p-values the smallest attainable raw
    p is 1/(n_samples+1), so on a large scan this adjustment
    saturates at 1.0 unless --null-samples is raised substantially.
    """

    return min(1.0, p_value * n_tests)


def annotate_multi_motif_rows(rows, nulls, profiles) -> None:
    """
    Fills per-motif p/E/q values on multi-motif rows, in place.

    Differs from the single-motif case in two ways.

    First, each row holds a protein's BEST window for a motif, not an
    arbitrary window, so the p-value must be corrected for having
    taken a maximum over however many windows that protein offered
    (see max_statistic_p_value).

    Second, the unit of multiple testing is the protein rather than
    the window: one maximum is taken per protein per motif. E-values
    therefore multiply by the number of proteins, and the
    Benjamini-Hochberg correction runs over proteins, separately for
    each motif.

    Parameters
    ----------
    rows
        Row dicts from MultiMotifScanner, each carrying
        "sequence_length".

    nulls
        {motif name: null distribution}.

    profiles
        {motif name: MotifProfile}, for the motif lengths.
    """

    if not rows:
        return

    proteins = len(rows)

    for name, null in nulls.items():

        length = profiles[name].length

        p_values = []

        for row in rows:

            windows = max(1, row["sequence_length"] - length + 1)

            p = null.p_value_max(row[f"{name}_average"], windows)

            row[f"{name}_p"] = p
            row[f"{name}_e"] = p * proteins

            p_values.append(p)

        for row, q in zip(rows, benjamini_hochberg(p_values, n_tests=proteins)):
            row[f"{name}_q"] = q


def annotate_results(
    results,
    null_distribution: NullScoreDistribution,
    windows_scored: int,
) -> None:
    """
    Fills p_value, e_value, bonferroni_p and q_value in-place on a
    list of WindowResult objects (llr_score is computed during
    scanning).

    Parameters
    ----------
    results
        List of WindowResult objects.

    null_distribution
        NullScoreDistribution built for this profile.

    windows_scored
        Total number of windows scored in the whole scan. Used as
        the number of hypotheses tested for the E-value
        (E = p * windows_scored) and for BOTH multiple-testing
        corrections, so the corrections do not change when the user
        reports more or fewer rows.
    """

    if not results:
        return

    p_values = []

    for result in results:

        p = null_distribution.p_value(result.average_score)

        result.p_value = p
        result.e_value = p * windows_scored
        result.bonferroni_p = bonferroni(p, windows_scored)

        p_values.append(p)

    q_values = benjamini_hochberg(p_values, n_tests=windows_scored)

    for result, q in zip(results, q_values):
        result.q_value = q


def annotate_protein_results(
    results,
    null_distribution: NullScoreDistribution,
    proteins_tested: int,
) -> None:
    """
    Fills p_value, e_value, bonferroni_p and q_value for rows that
    each represent one protein's best-scoring window.

    Parameters
    ----------
    results
        List of WindowResult objects, one per protein, each already
        chosen as that protein's highest-scoring window.

    null_distribution
        NullScoreDistribution built for this profile.

    proteins_tested
        Number of proteins scanned. One hypothesis was tested per
        protein, so this is the number of hypotheses.

    Notes
    -----
    The raw p-value of a best window is not the p-value of the
    protein. Taking the largest of k draws from the null makes a
    small value expected rather than surprising: with k = 500 and a
    per-window p of 0.002, the chance that some window reaches that
    score is about 0.63, not 0.002. Reporting the raw value would
    overstate significance by roughly k.

    Each row is therefore corrected by the max statistic,
    1 - (1 - p)^k, using that protein's own window count. Proteins
    differ in length and so in k, which is why the correction is
    per-row rather than a single factor applied to all of them.

    The E-value and both multiple-testing corrections then use the
    protein count, because one test was performed per protein.
    """

    if not results:
        return

    p_values = []

    for result in results:

        p_single = null_distribution.p_value(result.average_score)

        windows = result.windows_in_sequence or 1

        p = max_statistic_p_value(p_single, windows)

        result.p_value = p
        result.e_value = p * proteins_tested
        result.bonferroni_p = bonferroni(p, proteins_tested)

        p_values.append(p)

    q_values = benjamini_hochberg(p_values, n_tests=proteins_tested)

    for result, q in zip(results, q_values):
        result.q_value = q
