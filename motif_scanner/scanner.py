"""
scanner.py

Slides a motif profile across protein sequences and scores
every window.

Author:
    Saliha Ardıç
"""

from __future__ import annotations

import logging

from motif_scanner.constants import AMINO_ACIDS, WINDOW_STEP
from motif_scanner.models import WindowResult
from motif_scanner.scorer import PositionScorer
from motif_scanner.statistics import build_llr_table, llr_score

logger = logging.getLogger(__name__)

STANDARD_AMINO_ACIDS = set(AMINO_ACIDS)


class Scanner:
    """
    Scans protein sequences against a MotifProfile using a
    PositionScorer.
    """

    def __init__(
        self,
        profile,
        property_file,
        matrix="BLOSUM80",
        blosum_weight=0.60,
        property_weight=0.20,
        exact_weight=0.20,
    ):
        """
        Parameters
        ----------
        profile
            MotifProfile object built by MotifBuilder or loaded
            via ProfileIO.

        property_file
            Path to the amino acid physicochemical properties CSV.

        matrix
            Substitution matrix name (e.g. "BLOSUM80").

        blosum_weight, property_weight, exact_weight
            Component weights used by the PositionScorer.
        """

        self.profile = profile
        self.motif_length = profile.length

        self.scorer = PositionScorer(
            property_file,
            matrix=matrix,
            blosum_weight=blosum_weight,
            property_weight=property_weight,
            exact_weight=exact_weight,
        )

        self.score_table = self._build_score_table()

        # Same caching argument as the score table, applied to the
        # log-likelihood ratio: 20 * L values, computed once.
        self.llr_table = build_llr_table(profile)

    ##################################################################

    def _build_score_table(self):
        """
        Precomputes a 20 x L table of PositionScore objects.

        scorer.score() is a pure function of (residue, motif
        position): the rest of the window has no influence on it.
        Since only 20 * L distinct (residue, position) pairs exist,
        every one is computed once here and scanning becomes a table
        lookup instead of a fresh computation.

        This costs 20 * L scorer calls once, and saves
        (windows_scanned * L) - (20 * L) of them - typically millions
        on a real database. Results are bit-for-bit identical to
        calling the scorer each time.

        Returns
        -------
        list[dict[str, PositionScore]]
            One dict per motif position, keyed by amino acid.
        """

        return [
            {
                residue: self.scorer.score(residue, position)
                for residue in AMINO_ACIDS
            }
            for position in self.profile.positions
        ]

    ##################################################################

    @staticmethod
    def clean_sequence(sequence: str) -> str:
        """
        Normalizes a raw sequence string.

        Strips whitespace and converts to uppercase.
        """

        return sequence.strip().upper()

    ##################################################################

    @staticmethod
    def validate_sequence(sequence: str) -> bool:
        """
        Returns True only if every residue is one of the 20
        standard amino acids.
        """

        if not sequence:
            return False

        return all(
            residue in STANDARD_AMINO_ACIDS
            for residue in sequence
        )

    ##################################################################

    def _scan_sequence(
        self,
        sequence_id,
        description,
        sequence,
        minimum_average_score=0.0,
        best_only=False,
    ):
        """
        Slides the motif window across a single cleaned, validated
        sequence and scores every window.

        Parameters
        ----------
        best_only
            Return at most one WindowResult, the highest-scoring
            window. Every window is still scored; what changes is
            that only the winner is turned into an object.

            This is not just a convenience for protein mode. Scoring
            a window is a few additions, while building a
            WindowResult and its list of per-position objects costs
            far more, and in protein mode all but one of them is
            discarded immediately. Deferring construction removed
            most of what remained of the scan cost after the lookup
            tables, and it keeps peak memory proportional to the
            number of proteins rather than the number of windows.

            Ties keep the earliest window, matching how results are
            merged across worker batches.

        Returns
        -------
        list[WindowResult]
        """

        results = []
        best = None

        sequence_length = len(sequence)

        if sequence_length < self.motif_length:
            return results

        last_start = sequence_length - self.motif_length

        # Every window this sequence yields, counted before any
        # score filtering. The max-statistic correction in protein
        # mode needs the number of windows actually looked at, not
        # the number that survived --minimum-score.
        windows_in_sequence = len(
            range(0, last_start + 1, WINDOW_STEP)
        )

        for start in range(0, last_start + 1, WINDOW_STEP):

            end = start + self.motif_length

            peptide = sequence[start:end]

            # Both sums come from precomputed (residue, position)
            # tables, so this loop is additions and dict lookups
            # only - no scoring and no logarithms per window. The
            # per-position objects are built afterwards, and only
            # for windows that are kept, because a window below the
            # cut-off is discarded and never needs them.
            total_score = 0.0
            llr_total = 0.0

            for offset in range(self.motif_length):

                query_residue = peptide[offset]

                total_score += self.score_table[offset][query_residue].final
                llr_total += self.llr_table[offset][query_residue]

            average_score = total_score / self.motif_length

            if average_score < minimum_average_score:
                continue

            if best_only:
                # Remember the numbers, build nothing yet.
                if best is None or average_score > best[0]:
                    best = (average_score, total_score, start, llr_total)
                continue

            results.append(
                    WindowResult(
                        sequence_id=sequence_id,
                        description=description,
                        start=start + 1,
                        end=end,
                        peptide=peptide,
                        total_score=total_score,
                        average_score=average_score,
                        position_scores=[
                            self.score_table[offset][peptide[offset]]
                            for offset in range(self.motif_length)
                        ],
                        llr_score=llr_total,
                        windows_in_sequence=windows_in_sequence,
                    )
                )

        if best_only and best is not None:

            average_score, total_score, start, llr_total = best

            peptide = sequence[start:start + self.motif_length]

            results.append(
                WindowResult(
                    sequence_id=sequence_id,
                    description=description,
                    start=start + 1,
                    end=start + self.motif_length,
                    peptide=peptide,
                    total_score=total_score,
                    average_score=average_score,
                    position_scores=[
                        self.score_table[offset][peptide[offset]]
                        for offset in range(self.motif_length)
                    ],
                    llr_score=llr_total,
                    windows_in_sequence=windows_in_sequence,
                )
            )

        return results

    ##################################################################

    def scan_record(
        self,
        record,
        minimum_average_score=0.0,
        best_only=False,
    ):
        """
        Scan a single Bio.SeqRecord object.

        Parameters
        ----------
        record
            Bio.SeqRecord object.

        minimum_average_score : float

        Returns
        -------
        list[WindowResult]
        """

        sequence = self.clean_sequence(
            str(record.seq)
        )

        if not self.validate_sequence(
            sequence
        ):
            logger.warning(
                "Skipping '%s' because it contains "
                "non-standard amino acids.",
                record.id
            )
            return []

        return self._scan_sequence(
            sequence_id=record.id,
            description=record.description,
            sequence=sequence,
            minimum_average_score=minimum_average_score,
            best_only=best_only,
        )

    ##################################################################

    def scan_records(
        self,
        records,
        minimum_average_score=0.0
    ):
        """
        Scan an iterable of SeqRecord objects.

        Parameters
        ----------
        records
            Iterable of Bio.SeqRecord objects.

        minimum_average_score : float

        Returns
        -------
        list[WindowResult]
        """

        results = []

        for record in records:

            results.extend(

                self.scan_record(

                    record,

                    minimum_average_score

                )

            )

        return results

    ##################################################################

    def summary(
        self,
        results,
        proteins_scanned,
        windows_scored,
        elapsed_time,
        skipped_count=0,
    ):
        """
        Builds a summary dictionary describing a completed scan.

        Parameters
        ----------
        results
            Final (filtered) list of WindowResult objects (hits).

        proteins_scanned
            Number of database sequences that were scanned.

        windows_scored
            Total number of sliding windows that were scored,
            before filtering by minimum_average_score.

        elapsed_time
            Wall-clock time in seconds.

        skipped_count
            Number of database sequences that could not be scored at
            all (non-standard amino acids, or shorter than the
            motif), regardless of minimum_average_score.

        Returns
        -------
        dict
        """

        best_score = max(
            (result.average_score for result in results),
            default=0.0,
        )

        return {
            "proteins": proteins_scanned,
            "windows": windows_scored,
            "hits": len(results),
            "best_score": best_score,
            "elapsed_time": elapsed_time,
            "skipped": skipped_count,
        }

    ##################################################################

    def __repr__(self):
        """
        String representation of the Scanner.
        """

        return (

            f"{self.__class__.__name__}("

            f"motif_length={self.motif_length}, "

            f"sequence_count={self.profile.sequence_count})"

        )


##########################################################################
# End of file
##########################################################################
