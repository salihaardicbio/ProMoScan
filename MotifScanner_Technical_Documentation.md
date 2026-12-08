# MotifScanner — Technical Documentation

**Version:** 1.0.0
**Author:** Saliha Ardıç
**Status of this document:** internal design record

---

## 0. Purpose of this document

This is a design record, not a user manual. `README.md` explains how to
run the tool; `MotifScanner_Methodology.md` states the method in the
register a journal expects. This document explains **why the tool is
built the way it is** — which alternatives were considered, which were
rejected and on what grounds, what has actually been verified, and what
is known to be broken or missing.

It exists so that the reasoning survives. Six months from now the code
will still say *what* it does; only this file will say *why*.

Sections 1–8 describe work that is complete and tested. Section 10
describes work that is planned but **not yet carried out** — nothing in
it should be read as a result.

---

## 1. What the tool does

MotifScanner detects local sequence motifs in a protein database, given
a small alignment of example instances of the motif.

The distinguishing design choice is this: a residue that never appears
in the training alignment can still score well, if it is biochemically
similar to residues that do. A conventional position-weight-matrix
scanner credits only what it has observed. MotifScanner additionally
credits substitutability, through a BLOSUM matrix and a physicochemical
descriptor table.

The motivating case is a motif characterised from a handful of
sequences — far too few to estimate twenty frequencies per column
reliably. In that regime a frequency-only model is brittle: it has not
seen isoleucine at a leucine position simply because it has seen eight
sequences, not because isoleucine is forbidden there.

This choice is also the tool's main liability, and Section 9 records
where it costs rather than helps.

---

## 2. Scoring model

### 2.1 Profile construction

Input is an aligned FASTA of *N* sequences, each of length *L*. Unequal
lengths are rejected outright.

For each column *j*, two independent frequency estimates are computed,
and the distinction between them matters:

**Raw frequencies** — the empirical proportions, `count(a,j) / N`. Used
**only** for the conservation calculation.

**Pseudocount-corrected frequencies** — used **only** for scoring:

```
p(a, j) = ( count(a, j) + λ · q(a) ) / ( N + λ )
```

where `q(a)` is the background frequency of amino acid *a* and λ is the
pseudocount weight.

*Why two.* The two serve opposite purposes. Scoring needs smoothing: a
residue absent from eight training sequences should not be treated as
impossible, because the substitution and property components need a
non-zero weight on every reference residue to contribute anything.
Conservation measurement needs the opposite — it asks how variable the
column *actually was*, and smoothing would make every column look more
diverse than it is, systematically eroding the signal that conservation
weighting exists to capture.

Getting this backwards would be a silent error: scores would still land
in a plausible range, and nothing would flag it.

### 2.2 Conservation weighting

Shannon entropy on the raw distribution:

```
H(j) = − Σ_a p_raw(a, j) · log2( p_raw(a, j) )        (over a with p_raw > 0)
C(j) = 1 − H(j) / log2(20)
```

`C(j) = 1` for an invariant column, approaching 0 as the column
approaches uniform.

*Why log base 2.* Convention, not necessity. The ratio `H / log_b(20)`
is invariant under change of base — both numerator and denominator
scale identically — so `C(j)` would be unchanged in nats or dits. Base 2
is used because bits are the standard unit in sequence information
content.

*Why terms with p = 0 are skipped.* `0 · log(0)` is indeterminate; its
limit is 0. Unobserved residues contribute nothing to entropy, which is
correct: entropy measures the diversity actually present.

### 2.3 The three score components

For query residue *x* at profile column *j*:

**Substitution component.** Frequency-weighted mean of normalised
BLOSUM scores over all twenty reference residues:

```
S_blosum(x, j) = Σ_a p(a, j) · score_norm(x, a)
```

**Property component.** Same structure, over an eight-descriptor
physicochemical space (hydrophobicity, side-chain volume, polarity, net
charge, flexibility, aromaticity, helix propensity, sheet propensity).
Descriptors are z-score normalised across the twenty amino acids; the
per-descriptor similarity is `1 − |Δz| / range_d`, and the pair
similarity is their unweighted mean.

**Exact-match component.** 1 if *x* was observed at column *j*, else 0.
This tests set membership in the raw observed residues, not the
smoothed frequency table — otherwise it would be 1 everywhere, since
pseudocounts give every residue non-zero probability.

### 2.4 Row-wise BLOSUM normalisation

BLOSUM scores are normalised **per query residue**, against that
residue's own best and worst substitution:

```
score_norm(x, a) = ( raw(x,a) − min_a' raw(x,a') ) / ( max_a' raw(x,a') − min_a' raw(x,a') )
```

*Why not global min–max.* The global extremes of a BLOSUM matrix are
driven by a few unusual residues — tryptophan self-identity at one end,
its worst mismatches at the other. Normalising everything against that
span compresses the majority of substitutions into a narrow middle
band, discarding resolution exactly where most comparisons live.
Row-wise normalisation gives each residue the full [0, 1] range over
its own realistic best and worst case.

Row minima and maxima are precomputed once per matrix.

### 2.5 Composite score

```
base(x, j)  = w_blosum·S_blosum + w_property·S_property + w_exact·S_exact
final(x, j) = base(x, j) × C(j)
```

*Why conservation multiplies rather than adds.* Conservation is a
statement about how much the column's evidence can be trusted, not a
separate piece of evidence about this residue. Scaling the assembled
evidence expresses that; adding it would let a highly variable column
contribute a fixed bonus regardless of match quality.

Note that `C(j)` is a property of the **column**, identical for every
query residue at that position. The distinction between a good and a
bad residue lives entirely in `base(x, j)`. This is deliberate but
counterintuitive, and it has been a recurring source of confusion:
"why do an observed residue and a never-observed one get the same
conservation weight?" — because conservation is not what separates
them.

### 2.6 Window aggregation

Window length equals motif length; step size is one residue.

```
Total(s)   = Σ_{j=1..L} final( x_{s+j−1}, j )
Average(s) = Total(s) / L
```

`Average` is the primary ranking statistic.

### 2.7 Sequence eligibility

A sequence is excluded entirely if it contains any character outside
the twenty standard amino acids, or if it is shorter than the motif.
Such sequences are counted and listed separately from sequences that
were scored but fell below the reporting threshold — two genuinely
different outcomes that were previously indistinguishable in the
output.

---

## 3. Statistical framework

### 3.1 Log-likelihood ratio, reported separately

Each hit carries an LLR in bits:

```
LLR = Σ_j log2( p(x_j, j) / q(x_j) )
```

*Why it is a separate column and not part of the score.* Three reasons,
and all three were weighed before deciding:

1. **Scale.** The composite components are bounded in [0, 1] and their
   weights are meaningful because of that shared scale. LLR is
   unbounded — a single unobserved residue can reach −12 bits — and
   would dominate any weighted sum, making the weights arbitrary.
2. **Redundancy.** LLR draws on `p(a,j)`, which already enters the
   composite score through both frequency-weighted components and
   through conservation. Adding it re-counts the same signal.
3. **Contradiction.** The composite score credits biochemical
   similarity; LLR is blind to it. Blending two opposed philosophies
   produces a quantity that is neither a clean similarity measure nor a
   clean likelihood ratio, and is hard to defend.

Kept apart, the two are informative in combination: high similarity
with low LLR flags exactly the case the tool was built for — a
biochemically plausible variant absent from the training alignment.

LLR is also, in substance, FIMO's score, which makes it a built-in
baseline for comparison.

### 3.2 Significance is computed on the composite score

p-values test the composite score, not the LLR, so that the hypothesis
tested is the one the tool actually asserts: *how often would a random
window score this high under this scoring function?*

### 3.3 Null models

**`background` (default).** Residues drawn independently from
background frequencies. Appropriate for a real proteome, where almost
every window genuinely is unrelated to the motif.

**`shuffled`.** A random database sequence is chosen and *L* of its
residues are drawn without replacement — equivalent to shuffling that
sequence and taking a window. Preserves the database's own composition.

*When shuffled is needed.* On a curated or designed set — a benchmark
panel, engineered variants, motif-like negative controls — the
background model calls essentially everything significant, because even
the designed negatives are far more motif-like than random sequence.
The symptom is unmistakable: every p-value pinned at the resolution
floor, with E, Bonferroni and q columns collapsing to one repeated
number. This was observed on real benchmark output before the cause was
identified.

### 3.4 Exact null by convolution

Under the background model the null distribution is computed
**exactly**, not sampled.

A window's score is the sum of its per-position scores. Under the null
each position independently draws a residue with probability `q(a)`,
contributing a known value — so each position is a discrete random
variable over twenty values, and the total is a sum of *L* independent
such variables. The distribution of that sum is their convolution.

Implementation: per-position scores are quantised onto a grid (default
0.001, bounding the error on an average score at half a step), and the
*L* distributions are convolved by dynamic programming. The survival
function is taken once, and p-values are a lookup.

*Why this replaced Monte Carlo.* Sampling has a resolution floor at
`1/(N+1)` and is unreliable near it: the relative error of a tail
estimate is roughly `1/√(N·p)`, so resolving p = 10⁻⁸ to ten percent
needs on the order of 10¹⁰ samples. Measured on the same motif and
scanner:

| average score | Monte Carlo (200 000) | exact DP |
|---|---|---|
| 0.45 | 2.22 × 10⁻² | 2.23 × 10⁻² |
| 0.55 | 2.90 × 10⁻⁴ | 3.44 × 10⁻⁴ |
| 0.65 | 5.00 × 10⁻⁶ | 1.45 × 10⁻⁶ |
| 0.75 | 5.00 × 10⁻⁶ *(floor)* | 1.52 × 10⁻⁹ |
| 0.85 | 5.00 × 10⁻⁶ *(floor)* | 2.19 × 10⁻¹³ |

The two agree where sampling has enough data. Above the floor, Monte
Carlo returns the same number for every score; the discrepancy at 0.85
is seven orders of magnitude. The convolution is also *faster*, and its
cost does not grow as the probabilities shrink.

*Why this mattered in practice.* On a 967 101-sequence library, an
E-value below 1 requires p < 1.03 × 10⁻⁶. By sampling that would have
needed roughly 374 million null draws — infeasible. With the exact null
it is routine. Significance testing is usable at this scale only
because of this change.

*Why `shuffled` is not converted.* Its residues are drawn without
replacement from a single sequence and are therefore not independent;
the convolution's premise fails. It remains sampled, and retains the
floor.

### 3.5 Multiple testing

**Single-motif mode.** Each window is one test.

```
E = p × windows_scored
Bonferroni = min(1, p × windows_scored)
q(i) = min_{k ≥ i} ( p(k) · windows_scored / k )        (Benjamini–Hochberg)
```

*Why `windows_scored` and not the number of reported rows.* Filtering
with `--minimum-score` or `--top-hits` hides results; it does not undo
the tests. Using the reported count would make q-values depend on how
many rows the user chose to display — a number could be improved by
displaying fewer of them. Verified: `--top-hits 3` and the unfiltered
run now produce identical q-values.

*Note on redundancy.* `Bonferroni_P` is by construction `min(1, E)`.
It carries no information the E-value lacks; the two differ in
interpretation only. It is reported because reviewers expect the name.

**Multi-motif mode.** Each protein is represented by its best window
per motif. A maximum over *k* draws is stochastically larger than one
draw, so the p-value is corrected:

```
p_max = 1 − (1 − p_single)^k            (k = windows that motif had in that protein)
```

Because one maximum is taken per protein per motif, the unit of
multiple testing here is the **protein**: E multiplies by the protein
count, and Benjamini–Hochberg runs across proteins, separately per
motif.

*Known conservatism.* The correction assumes the *k* windows are
independent. They overlap by all but one residue and are strongly
positively correlated, so the effective number of independent tests is
smaller than *k* and the correction overshoots. Reported p-values are
therefore upper bounds — the safe direction, but it must be stated.

*Numerical note.* `p_max` is evaluated as `−expm1(k · log1p(−p))`, not
literally `1 − (1−p)^k`. The exact null routinely returns p below
machine epsilon, where `1 − p` rounds to exactly 1.0 and the direct
form collapses to zero. This was found in testing: planted positives
were reporting `p = 0.00e+00` until the formulation was changed.

### 3.6 Score ranking versus p-value ranking

In **single-motif** mode the two orderings are identical. p is a
monotone decreasing function of score, and all windows share one null,
so sorting by score descending equals sorting by p ascending. The p
column adds interpretation, not ordering.

In **multi-motif** mode they diverge, and the reason is a real bias.
Since p is corrected for the number of windows a protein offered, two
proteins with the same score but different lengths receive different
p-values. Measured, at score 0.70:

| protein length | windows | p_max | relative |
|---|---|---|---|
| 60 | 47 | 2.68 × 10⁻⁶ | 1.0× |
| 400 | 387 | 2.20 × 10⁻⁵ | 8.2× |
| 3000 | 2987 | 1.70 × 10⁻⁴ | 63.5× |

Ranking by score therefore enriches the top of the list for long
proteins by chance alone. Ranking by E removes that bias. The default
sort in multi-motif mode is `Multiplied_Average_Score`, which carries
the bias — for candidate selection, re-sort by E.

---

## 4. Implementation and performance

Three performance problems were found and fixed. All three were
verified to leave output bit-for-bit unchanged.

### 4.1 Position-score caching

`scorer.score(residue, position)` is a pure function of its two
arguments — the rest of the window has no influence. Only `20 × L`
distinct results exist, so all are computed once at Scanner
construction and scanning becomes a table lookup.

Measured: **71 → ~443 000 windows/second.** A 590 000-window scan went
from an estimated 138 minutes to 1.33 seconds; end-to-end CLI time on a
small database from 12.26 s to 0.68 s.

The gain is large because a single `score()` call loops twice over
twenty amino acids and performs a pandas `.loc` lookup, which is
expensive in Python and was being repeated millions of times for
120 distinct answers.

Correctness was established by comparing 74 250 individual float values
at full `repr()` precision against the pre-change implementation —
identical.

### 4.2 Streaming and bounded parallelism

The original parallel path built one task and one Future per record,
all submitted before the progress bar was created:

```python
futures = [executor.submit(scan_one, record) for record in records]   # 200 000 of them
```

Combined with `list(SeqIO.parse(...))` holding every record in memory,
this exhausted RAM at roughly 200 000 sequences. The observed signature
was memory at 89 % with CPU at 7 % — processes blocked on paging, not
computing — and a progress bar frozen at 0 %.

Replaced with: two streaming passes over the file (one to count and
detect skips, one to scan), records batched into chunks, and at most a
bounded number of batches in flight. For 200 000 records with ten
workers: batches of 500, at most 30 outstanding — 30 Futures instead of
200 000, and roughly 15 000 records in flight regardless of database
size. **Peak memory is now flat in the size of the database.**

The shuffled-null sequence sample is capped by reservoir sampling
(20 000 sequences), for the same reason.

### 4.3 Packaging

`[tool.setuptools] packages = ["motif_scanner"]` is declared
explicitly. Without it, setuptools auto-discovery treats any stray
top-level folder — a results directory, a scratch folder — as a second
package and the build fails with *"Multiple top-level packages
discovered in a flat-layout"*. This had made `pip install -e .`
impossible while a `test_run/` folder existed.

---

## 5. Output

**Single-motif mode:** CSV (one row per hit), JSON (including
per-position breakdown), a summary, a per-position detail CSV, a
human-readable top-hits report, and a list of unscoreable sequences
with reasons.

Score columns: `Total_Score`, `Average_Score`, `LLR_Score`, `P_Value`,
`E_Value`, `Bonferroni_P`, `Q_Value`.

**Multi-motif mode:** one Excel sheet, one row per protein, with a
column group per motif (`Start`, `End`, `Peptide`, `Total_Score`,
`Average_Score`, `LLR_Score`, `P_Value`, `E_Value`, `Q_Value`) plus
`Multiplied_Average_Score` and `Multiplied_Total_Score`, and a separate
list of unscoreable sequences.

*On the multiplied columns.* They are products, so a protein must score
well against **every** motif to rank highly — one weak match drags the
product down. That is the intended behaviour for finding candidates
against a panel. It also means the product hides imbalance: 0.9/0.9/0.3
out-ranks 0.6/0.6/0.6 despite failing one motif badly. Thresholds
should be applied per motif, with the product used for overview only.

*Filtering semantics.* In multi-motif mode `--minimum-score` uses OR
logic: a protein is kept if **at least one** motif's best average score
clears the threshold.

---

## 6. Auxiliary tooling

Three standalone scripts in `scripts/`, none wired into the CLI, none
requiring dependencies beyond the tool's own.

**`list_unprocessable_sequences.py`** — lists which sequences a scan
would skip, without running one.

**`evaluate_benchmark.py`** — turns window-level results into
protein-level ranking metrics. Collapses each protein to its best
window, labels from `POS`/`NEG` prefixes or an explicit table, and
reports tie-aware ROC-AUC, average precision and recall@k with
bootstrap confidence intervals. Two score columns can be compared under
a **paired** bootstrap, so the interval on their difference accounts
for both being measured on the same proteins.

*Design notes.* Collapsing to best-window-per-protein is mandatory —
without it long proteins contribute more rows and every metric is
distorted. Metrics are tie-aware because planted instances produce
identical scores and arbitrary tie-breaking would make results depend
on row order. Average precision is the headline figure rather than
ROC-AUC, because ROC-AUC stays flatteringly high when easy negatives
dominate.

**`choose_threshold.py`** — supports choosing a cut-off on an unlabelled
scan. Combines two independent lines of evidence: what genuine
instances score (each alignment sequence scored against a profile
rebuilt from the others — leave-one-out, so the figure is not inflated
by self-scoring) and what the database scores. A defensible threshold
sits above the background bulk and at or below the weakest genuine
instance. Emits a text report and a self-contained HTML page with the
distribution and the reference band.

Validated on synthetic data with exactly 60 planted instances: the
weakest genuine instance landed at 0.9309 and precisely 60 proteins
qualified, with the database's 99.9th percentile pointing to the same
cut. For a motif absent from the database it correctly returned zero
candidates.

---

## 7. Configuration

`config.yaml` as shipped:

```yaml
scoring:
  matrix: BLOSUM80
  weights: { blosum: 0.34, property: 0.33, exact: 0.33 }
motif:
  pseudocount: 0.001
logging:
  level: INFO
```

Only `scoring`, `motif` and `logging` are read. The file also contains
`scanner:` and `report:` sections that **no code consults** — see
Section 9.

Built-in fallbacks, used only when a key is absent: weights
0.60 / 0.20 / 0.20, matrix BLOSUM80, pseudocount 0.001, log level INFO.
Note that the shipped weights differ from the fallbacks, so the
effective values are 0.34 / 0.33 / 0.33.

CLI flags: `--database`, `--alignment`, `--profile`, `--motifs-dir`,
`--output`, `--prefix`, `--minimum-score`, `--top-hits`, `--workers`,
`--null-samples`, `--null-model`, `--verbose`, `--version`.

`--null-samples` sets the sample count for the shuffled model only; for
the background model it acts purely as an on/off switch, since that
model is not sampled.

---

## 8. Verification performed

- Unit tests: 4 files, 7 tests, passing.
- Parallel and sequential output compared directly: identical, across
  single-motif, multi-motif, and both null models.
- Score caching validated against the pre-cache implementation on
  74 250 individual float values at full precision: identical.
- Exact null validated against a 200 000-sample Monte Carlo estimate:
  agreement to 1–2 % in the body of the distribution; total probability
  sums to 1.0000000000.
- Benjamini–Hochberg monotonicity checked by hand against worked
  examples.
- `choose_threshold.py` validated on synthetic data with a known
  planted-instance count: exact recovery, and correct zero for an
  absent motif.
- Streaming path exercised end-to-end at 3 000 sequences with batching
  active; memory behaviour confirmed by construction (bounded in-flight
  count).
- All CLI mode combinations exercised: single/multi motif,
  background/shuffled null, statistics on/off, parallel/sequential.

**Not verified:** behaviour on the full 967 101-sequence library after
the streaming fix; any result on real biological data.

---

## 9. Known limitations and open issues

**Gapped alignments are not handled.** `MotifBuilder` counts `-` as if
it were an amino acid: it inflates the pseudocount denominator,
corrupts the entropy and therefore the conservation weight, and can
become the consensus residue. This blocks using structure-based
alignments (FoldMason, BAliBASE, HOMSTRAD) directly — ungapped core
blocks must be extracted first. `choose_threshold.py` detects gaps and
refuses rather than reporting wrong numbers. **Deferred by decision,
not oversight.**

**Excel row ceiling.** Multi-motif output is one row per protein and
Excel's limit is 1 048 576 rows. With 967 101 sequences this fits only
just, and openpyxl holding that many rows is heavy. `--minimum-score`
is effectively mandatory at this scale.

**`--minimum-score` default is 0.0.** In single-motif mode this retains
every window as a hit, each with its full per-position breakdown. On a
large database this exhausts memory. The default is wrong for large
scans but kept for backward compatibility.

**`ProfileIO.save()` is never called.** The `--profile` flag can load a
saved profile, but no CLI path produces one; it must be written
programmatically. Documented in the README rather than fixed.

**Dead configuration.** `config.yaml` carries `scanner:`
(`minimum_average_score`, `top_hits`) and `report:` (`prefix`) sections
that no code reads. Setting them has no effect; the corresponding CLI
flags are the only control. Documented, not removed.

**Dead constants.** Seven constants in `constants.py` are defined and
never used: `DEFAULT_SCORING_WEIGHTS` (0.70/0.20/0.10 — and notably
*not* the weights the code actually falls back to), `SUPPORTED_MATRICES`,
`EXACT_MATCH_SCORE`, `NO_MATCH_SCORE`, `DEFAULT_OUTPUT_DIRECTORY`,
`DEFAULT_PROFILE_NAME`, `DEFAULT_REPORT_DIRECTORY`.

**Test coverage is thin.** The seven tests cover string utilities, one
entropy value, and three range assertions. `scorer.py`, `statistics.py`,
`multi_motif.py`, `report.py`, `motif_builder.py`, `pseudocount.py`,
`property_similarity.py` and `main.py` have no direct tests. The
existing tests assert that values lie in [0, 1] — a check almost any
bug would also pass. The score-cache refactor, which touched the
hottest path in the tool, would not have been caught by them; it was
caught by an ad-hoc comparison that no longer exists as a regression
test.

**Window step is fixed at 1** and not exposed.

**Background frequency attribution unverified.** The table is labelled
in the source as Robinson & Robinson (1991). This has not been checked
against the primary source and should be before citing it.

---

## 10. Planned work — not yet carried out

*Nothing in this section has been performed. No result below exists.*

### 10.1 Benchmark

Two datasets are intended, differing in one controlled respect —
sequence conservation — with motif length, positive count and
background held comparable:

- **Sequence-conserved**, from PROSITE patterns, which by construction
  encode the most strongly conserved residues and ship with curated
  true-positive lists.
- **Structurally conserved, sequence-divergent**, from BAliBASE RV11
  (<20 % identity, built on structural superposition), HOMSTRAD, or
  alignments produced in-house with FoldMason. *Blocked on gap
  handling (Section 9).*

Both sets are to be characterised quantitatively rather than asserted —
mean pairwise identity and mean conservation weight `C(j)`, the latter
computed by the tool itself.

With 10–30 positives per motif and protein-level labels only,
leave-one-out is the appropriate protocol; a held-out split would leave
too few test proteins. Protein-level ranking metrics with bootstrap
intervals, as implemented in `evaluate_benchmark.py`.

### 10.2 Comparison against FIMO

FIMO scores a log-odds PSSM — frequencies and background only, no
substitution matrix. The composite score's `LLR_Score` column is
substantially the same quantity, differing in pseudocount (FIMO
defaults to 0.1, this tool to 0.001) and background source.

Two comparisons are planned:

- **Internal ablation** — rank by `Average_Score` versus `LLR_Score` on
  one run. Isolates the scoring philosophy with every other variable
  held fixed. This is the cleaner scientific test.
- **External comparison against FIMO itself** — necessary for
  credibility, but confounded by profile construction, p-value method
  and pseudocount, which must be matched as far as possible.

Three caveats recorded in advance:

1. FIMO's `--max-stored-scores` defaults to 100 000 and discards the
   least significant half beyond that, after which its own
   documentation states the result list may be incomplete and q-values
   approximate. It must be raised for a fair comparison at this scale.
2. Thresholds are not directly comparable — FIMO thresholds on p
   (default 10⁻⁴), this tool on score. Comparison should be at a matched
   operating point (fixed k, fixed recall, or fixed FPR) rather than at
   each tool's own cut-off.
3. The author of one tool is evaluating it against another. Either both
   are tuned with equal effort, or the asymmetry is stated.

**Pre-registered expectation:** comparable performance on the
sequence-conserved set, an advantage for the composite score on the
divergent set. Recording this in advance guards against rationalising
whatever emerges. If the divergent set shows no advantage, that is a
finding about the scoring function and must be reported as one.

A ceiling check is also planned on the divergent set: if both tools
fail, establish whether any sequence-based method could succeed, rather
than attributing to the tools what belongs to the problem.

### 10.3 Deferred items

- Gap handling in `MotifBuilder` (blocks 10.1).
- Converting the shuffled null to an exact method, if a tractable one
  exists for sampling without replacement.
- Tests for the statistics module, multi-motif mode and the score
  cache, including a regression test pinning known values.
- Renaming the tool — `MotifScanner` collides with existing software.

---

## 11. File inventory

| Module | Lines | Role |
|---|---|---|
| `main.py` | 768 | Entry point, scan orchestration, streaming, parallelism |
| `report.py` | 864 | CSV / JSON / text / Excel output |
| `statistics.py` | 580 | LLR, null models, exact convolution, multiple testing |
| `scanner.py` | 350 | Sliding-window scanning, score cache |
| `cli.py` | 258 | Argument parsing |
| `profile_io.py` | 228 | Profile serialisation |
| `multi_motif.py` | 216 | Multi-motif scanning |
| `motif_builder.py` | 190 | Profile construction from alignment |
| `scorer.py` | 162 | Per-position composite scoring |
| `constants.py` | 144 | Amino acids, background frequencies, defaults |
| `models.py` | 132 | Dataclasses |
| `property_similarity.py` | 123 | Physicochemical similarity |
| `blosum.py` | 112 | Row-wise normalised substitution scores |
| `conservation.py` | 113 | Entropy and conservation weight |
| `amino_acid_properties.py` | 103 | Descriptor table loading, z-scoring |
| `pseudocount.py` | 54 | Bayesian frequency correction |
| `__init__.py` | 22 | Public API |

| Script | Lines | Role |
|---|---|---|
| `evaluate_benchmark.py` | 717 | Protein-level ranking metrics, paired bootstrap |
| `choose_threshold.py` | 609 | Threshold support from LOO and distribution |
| `list_unprocessable_sequences.py` | 138 | Pre-scan eligibility check |

Tests: 4 files, 7 tests.
