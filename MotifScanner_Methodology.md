# Methodology: MotifScanner — A Property-Augmented, Conservation-Weighted Protein Motif Scanner

*The description below was written directly from the tool's source code (verified file by file) rather than from memory, so it should match the actual implementation. Where a value is a configurable default, this is noted explicitly — actual results depend on the weights, matrix, and pseudocount used for a given run, which should be reported alongside any results derived from this tool.*

## 1. Overview

MotifScanner is a command-line tool for detecting local sequence motifs in a protein database given a small set of aligned example sequences representing the motif of interest. Unlike a simple consensus-sequence or position-weight-matrix (PWM) search, MotifScanner combines three complementary sources of evidence for every candidate window: (i) substitution-matrix-based amino acid similarity, (ii) similarity in physicochemical descriptor space, and (iii) an exact-match indicator, each computed relative to the observed amino acid distribution at every alignment column, and each pooled across the full uncertainty of that distribution via Bayesian pseudocount correction. Each position's contribution to the final score is further scaled by a Shannon-entropy-derived conservation weight, so that variable positions in the training alignment contribute less to the total score than conserved ones. The remainder of this section describes each step of the pipeline in the order it is executed.

## 2. Motif Profile Construction

The input to profile construction is a multiple sequence alignment of *N* example sequences, of length *L* each, provided as an aligned FASTA file (all sequences must already be the same length; unequal lengths are rejected as an error). For each alignment column *j* = 1 … *L*, MotifScanner computes two independent frequency estimates over the residues observed at that column:

**Raw (observed) frequency.** For amino acid *a* at column *j*, the raw frequency is simply the empirical proportion of the *N* aligned sequences carrying *a* at that column:

  p_raw(a, j) = count(a, j) / N

This raw frequency is used exclusively for the conservation calculation described in Section 3, and is *not* the frequency used for scoring.

**Pseudocount-corrected frequency.** For scoring, a Bayesian pseudocount correction is applied to shrink small-sample column frequencies toward a background amino acid distribution, following the standard formulation used in PSSM/PSI-BLAST-style profile construction:

  p(a, j) = ( count(a, j) + λ · q(a) ) / ( N + λ )

where q(a) is the background frequency of amino acid *a* (the tool's default background table is labeled in the source as being drawn from Robinson & Robinson, 1991; this attribution is taken from the code's internal documentation and was not independently re-verified against the primary source for this write-up), and λ is a pseudocount weight (default λ = 0.001, configurable — see Section 9 for the distinction between the package's built-in fallback and the value actually shipped in this repository's configuration file). This correction is computed independently for all 20 standard amino acids at every column, so every column receives a small non-zero probability mass even for residues that were never observed in the training alignment — this is what allows the substitution- and property-similarity components (Section 4) to remain well-defined even for columns built from very few example sequences.

The consensus residue for each column is simply the most frequent observed residue (arg max of the raw counts, ties broken by encounter order).

## 3. Conservation Weighting

Column-wise conservation is estimated from Shannon entropy computed on the **raw** (non-pseudocount-corrected) frequency distribution at that column:

  H(j) = − Σ_a p_raw(a, j) · log2( p_raw(a, j) )     (summed over amino acids with p_raw > 0)

Entropy is maximal (log2(20) ≈ 4.32 bits) when all 20 amino acids are equally represented at a column, and zero when the column is invariant. This is converted into a conservation weight bounded in [0, 1]:

  C(j) = 1 − H(j) / log2(20)

C(j) = 1 corresponds to a perfectly conserved column; C(j) → 0 as the column approaches a uniform (uninformative) distribution. This weight is applied multiplicatively to every position's composite score during scanning (Section 4.5), so that variable columns in the training alignment are systematically down-weighted relative to conserved ones, independent of which residue is being queried.

## 4. Position-Level Scoring

Once a motif profile has been built, the database is scanned using a sliding window of length *L* (the motif length) with a step size of 1 residue, so that every possible window of length *L* in every database sequence is evaluated (subject to the exclusions in Section 4.6). For each window, each of its *L* positions is scored independently against the corresponding motif-profile column, and the *L* position scores are then summed and averaged (Section 5). Each position score is itself a weighted combination of four components, described below.

### 4.1 BLOSUM Substitution Component

For a query residue *x* observed at a given window position, and a motif-profile column with pseudocount-corrected frequencies p(a, j) over the 20 amino acids, the BLOSUM component is the frequency-weighted average of the row-wise-normalized substitution score between *x* and every possible reference residue *a*:

  S_blosum(x, j) = Σ_a p(a, j) · score_norm(x, a)

where score_norm is a **row-wise (query-residue-relative) min–max normalization** of the raw BLOSUM score (BLOSUM80 by default; BLOSUM62 and PAM250 are also nominally supported via the same loading mechanism, though only BLOSUM80/62 were exercised during development), rather than a normalization against the matrix's single global minimum and maximum:

  score_norm(x, a) = ( raw(x, a) − min_a'[ raw(x, a') ] ) / ( max_a'[ raw(x, a') ] − min_a'[ raw(x, a') ] )

Here the minimum and maximum in the denominator are taken over *a'* ranging across all 20 standard amino acids, for the fixed query residue *x* — i.e., each residue is normalized against its own best- and worst-case substitution score, rather than against the matrix's overall extremes (which for BLOSUM matrices are typically dominated by residues, such as tryptophan, that are not representative of most substitutions). This keeps the full [0, 1] range meaningfully populated for every query residue. The row minima/maxima are precomputed once per matrix at initialization.

### 4.2 Physicochemical Property Similarity Component

Independently of the substitution matrix, each amino acid is also represented by an 8-dimensional physicochemical descriptor vector (hydrophobicity, side-chain volume, polarity, net charge, backbone flexibility, aromaticity, α-helix propensity, β-sheet propensity), loaded from a bundled reference table. Each descriptor is z-score normalized across the 20 standard amino acids (mean 0, standard deviation 1) before use.

For a query residue *x* and a reference residue *a*, per-descriptor similarity is defined as:

  sim_d(x, a) = 1 − | z_d(x) − z_d(a) | / range_d

where z_d is the z-score-normalized value of descriptor *d*, and range_d is the max-minus-min of that descriptor's z-scores across the 20 amino acids (guarded to 1.0 if a descriptor were constant, to avoid division by zero — this does not occur with the shipped 8-descriptor table). The overall property similarity between *x* and *a* is the unweighted mean across all 8 descriptors:

  sim(x, a) = ( 1/8 ) Σ_d sim_d(x, a)

As with the BLOSUM component, the property-similarity contribution at a motif position is the pseudocount-frequency-weighted average over all 20 reference residues:

  S_property(x, j) = Σ_a p(a, j) · sim(x, a)

### 4.3 Exact-Match Component

A binary indicator rewards a query residue that was directly observed (at any frequency) in the training alignment at that column:

  S_exact(x, j) = 1  if x ∈ observed_residues(j),  else 0

Note that this uses set membership in the raw observed residues at that column, not the pseudocount-corrected frequency table (which technically assigns non-zero probability to every residue).

### 4.4 Composite Base Score

The three components above are combined into a base score using configurable weights w_blosum, w_property, w_exact (defaults 0.60, 0.20, 0.20 respectively, summing to 1.0, overridable via a YAML configuration file):

  base(x, j) = w_blosum · S_blosum(x, j) + w_property · S_property(x, j) + w_exact · S_exact(x, j)

### 4.5 Conservation-Weighted Final Position Score

The base score is then scaled **multiplicatively** by the column's conservation weight C(j) from Section 3:

  final(x, j) = base(x, j) · C(j)

This is a deliberate design choice: conservation acts as a per-column scaling factor on the already-computed similarity evidence, rather than as an additive term or a pre-filter, so that even a perfect substitution/property/exact match at a highly variable (low-conservation) column contributes proportionally little to the total window score.

### 4.6 Sequence Eligibility

Before scanning, each database sequence is validated to contain only the 20 standard amino acid letters; sequences containing any other character (e.g., ambiguity codes such as X, B, Z, U, or non-alphabetic characters) are excluded from scanning entirely, as are sequences shorter than the motif length. In the current implementation, these sequences are logged and — as of this version — explicitly reported in a companion output file distinguishing them from sequences that were scored but fell below the reporting threshold (Section 6).

## 5. Window Score Aggregation

For a candidate window of length *L* starting at sequence position *s*, the total score is the sum of the *L* per-position final scores computed in Section 4.5, and the average score is that total divided by *L*:

  Total(s) = Σ_{j=1}^{L} final( x_{s+j−1}, j )

  Average(s) = Total(s) / L

Average(s) is the primary ranking and filtering statistic reported for each hit; Total(s) is also retained.

## 6. Hit Definition, Filtering, and Reporting

A window is retained as a "hit" if Average(s) meets or exceeds a user-specified minimum-average-score threshold (default: no filtering, i.e., threshold 0). Because the window step size is 1, overlapping windows within the same sequence are scored and reported independently rather than merged into a single best match per sequence (in single-motif scanning mode); results across the whole database are then sorted by descending average score, and optionally truncated to the top *N* hits. Sequences that could not be scored at all (Section 4.6) are tracked and reported separately from sequences that were scored but did not meet the minimum-score threshold, since these represent two distinct failure modes (data-quality/length exclusion versus a genuine low-similarity result).

## 6a. Log-Likelihood Ratio Reporting and Statistical Significance

In addition to the composite similarity score, each hit is annotated with a log-likelihood ratio (LLR) reported as a separate statistic:

  LLR(window) = Σ_{j=1}^{L} log2( p(x_j, j) / q(x_j) )

where p(a, j) is the pseudocount-corrected frequency of amino acid *a* at motif position *j* and q(a) is the background frequency (Section 2). A positive LLR indicates the window is more probable under the motif's frequency model than under the background model. The LLR is deliberately not folded into the composite score: the composite score credits biochemically similar but unobserved residues (via the substitution and property components), whereas the LLR credits only residues actually frequent in the training alignment. The two therefore answer complementary questions, and their disagreement is itself informative — a hit with high composite similarity but low LLR flags a biochemically plausible variant never observed in the training alignment.

Statistical significance is assessed against the tool's own composite score rather than the LLR, so that the null hypothesis matches the hypothesis actually being tested ("how often would a random window achieve this composite score?"). An empirical null distribution is constructed once per motif profile by drawing N random windows (default N = 10,000; fixed random seed for reproducibility) and scoring each with the identical composite scoring function used for real scanning.

Two null models are available. Under the *background* model, residues are drawn independently from the background amino acid frequencies; this is appropriate when scanning a proteome, in which the overwhelming majority of windows are genuinely unrelated to the motif. Because positions are independent under this model and the window score is their sum, the null distribution is obtained exactly rather than by sampling: each position's score is a discrete random variable taking one of twenty values with probability q(a), and the distribution of the total is the convolution of the L position distributions, computed by dynamic programming over a score grid (default quantum 0.001, bounding the error on a window's average score at half a step). This is the strategy FIMO employs, and it removes the resolution floor inherent to sampling — a permutation estimate cannot report a p-value below 1/(N+1) and is unreliable near it, whereas the convolution yields exact tail probabilities of arbitrarily small magnitude at fixed computational cost. Under the *shuffled* model, a database sequence is chosen at random and the window's residues are drawn from it without replacement, which is equivalent to shuffling that sequence and extracting a window; this preserves the amino acid composition of the database being scanned. The shuffled model is the appropriate choice for curated or designed sequence sets — benchmark panels, engineered variants, motif-like negative controls — whose composition departs substantially from generic background. Applying the background model to such a set yields uninformative significance estimates, since even the designed negatives are far more motif-like than random sequence, and every reported p-value collapses onto the resolution floor 1/(N+1).

It should be noted that neither null model is an appropriate instrument for measuring discrimination between labelled positive and negative sets. That question concerns the ranking induced by the score and is properly addressed with rank-based measures (ROC-AUC, average precision) evaluated against the labels, after collapsing each protein to its best-scoring window. The permutation p-value for an observed average score S is:

  p = ( 1 + #{ null windows with score ≥ S } ) / ( N + 1 )

where the +1 correction keeps p strictly positive; the smallest reportable p-value is therefore 1/(N+1). The E-value is obtained by multiplying by the total number of windows scored in the scan:

  E = p × N_windows

interpretable as the expected number of equally good hits under the null across the entire search.

Two multiple-testing corrections are reported. Both take the number of hypotheses tested to be N_windows, the total number of windows scored in the run, rather than the number of hits displayed: filtering by minimum score or truncating to the top N hides results but does not undo the tests, so this choice keeps the corrections invariant to reporting decisions. Family-wise error rate control uses the Bonferroni adjustment:

  p_adj = min( 1, p × N_windows )

which bounds the probability of even a single false positive and, via Boole's inequality, remains valid irrespective of dependence between tests — relevant here because consecutive sliding windows overlap and are therefore strongly correlated. False discovery rate control uses Benjamini–Hochberg q-values: with the reported hits' p-values sorted ascending (p(1) ≤ … ≤ p(n)),

  q(i) = min_{k ≥ i} ( p(k) · N_windows / k ),  clipped to ≤ 1

computed by a reverse cumulative-minimum pass so that q-values are monotone in p. Ranking only the reported hits is valid because the permutation p-value is monotonically decreasing in the composite score, so the reported (highest-scoring) hits are exactly the smallest p-values and their ranks in the full set coincide with their positions in the reported list.

Three limitations should be stated when reporting results. First, the null model assumes positional independence and an i.i.d. background composition, standard in PSSM-based motif statistics but not strictly true of real protein sequences. Second, the Bonferroni-adjusted value is by construction the clipped E-value (min(1, p × N_windows)), so the two columns differ in interpretation rather than in information content. Third, the permutation p-value has a resolution floor of 1/(N_samples + 1); on large scans both corrections saturate at 1 unless N_samples is raised accordingly, and p-values lying exactly at the floor should be reported as upper bounds rather than point estimates.

### 6b. Significance in Multi-Motif Mode

When several motifs are scanned together (Section 7), each protein is represented by the single best-scoring window per motif. The maximum of k draws is stochastically larger than one draw, so comparing it against the single-window null would overstate significance substantially. The reported p-value is therefore corrected for the maximum:

  P(max of k ≥ s) = 1 − (1 − P(one ≥ s))^k

with k the number of windows that motif had available in that protein (sequence length − motif length + 1). The expression is evaluated as −expm1(k · log1p(−p)) to retain precision when p falls below machine epsilon, as the exact null routinely produces. Because one maximum is taken per protein per motif, the unit of multiple testing in this mode is the protein rather than the window: E-values are obtained by multiplying by the number of proteins, and Benjamini–Hochberg correction is applied across proteins separately for each motif.

The correction treats the k windows as independent. Consecutive windows overlap by all but one residue and are strongly positively correlated, so the effective number of independent tests is smaller than k and the correction is conservative; reported p-values are therefore upper bounds. This assumption should be stated alongside results.

## 7. Multi-Motif Comparative Scanning

MotifScanner additionally supports scanning a database against several independently built motif profiles in a single run, which may be of different lengths (each column-count/window-length is handled independently; there is no requirement that motifs share a common length, since each motif is scored against its own dedicated sliding window). For each database sequence and each motif, only that motif's single best-scoring window (by Average(s)) is retained; if any one motif has no valid window in a given sequence (Section 4.6), that sequence is excluded from the combined comparison for all motifs, since a fair cross-motif comparison requires a result for every motif. For sequences with a valid best hit against every motif, two combined summary statistics are computed as the product across all motifs of (i) each motif's best average score, and (ii) each motif's best total score. Because these are products rather than sums, a sequence must score reasonably well against *every* motif simultaneously to achieve a high combined score — a single poor match pulls the combined statistic down disproportionately, which is the intended behavior for identifying sequences that are strong candidates across an entire panel of motifs rather than a strong match to only one. A sequence is retained in the combined report if at least one motif's best average score meets the minimum-score threshold (i.e., filtering uses OR logic across motifs, not a requirement that every motif individually clear the threshold).

## 8. Computational Implementation

The scanning step — evaluating every valid window in every database sequence — is embarrassingly parallel across sequences and is optionally distributed across multiple worker processes (via Python's `concurrent.futures.ProcessPoolExecutor`), with each worker process constructing its own copy of the scoring machinery once and reusing it across all sequences it is assigned, rather than reconstructing it per sequence. Parallel and single-process execution were verified on synthetic and real test data to produce identical scoring output, differing only in wall-clock runtime and the order in which results are returned (final results are always sorted deterministically before being written, so output ordering is unaffected).

## 9. Summary of Default Parameters

| Parameter | Default | Configurable via |
|---|---|---|
| Substitution matrix | BLOSUM80 | `config.yaml` (`scoring.matrix`) |
| BLOSUM component weight | 0.60 | `config.yaml` (`scoring.weights.blosum`) |
| Property-similarity component weight | 0.20 | `config.yaml` (`scoring.weights.property`) |
| Exact-match component weight | 0.20 | `config.yaml` (`scoring.weights.exact`) |
| Pseudocount λ | 0.001 | `config.yaml` (`motif.pseudocount`) |
| Window step size | 1 residue | fixed (not currently exposed as a parameter) |
| Minimum average score for a reported hit | 0.0 (no filtering) | CLI `--minimum-score` |
| Null model | background, computed exactly by convolution | CLI `--null-model` (`background` / `shuffled`) |
| Null-distribution sample count | 10,000 (shuffled model only; 0 disables statistics) | CLI `--null-samples` |
| Score grid quantum for the exact null | 0.001 | not exposed |

These are the built-in fallback defaults used when no configuration file is supplied or a given key is omitted; any specific run's actual parameters (which may differ, since they are user-configurable) should be reported alongside results derived from this tool for reproducibility.
