# ProMoScan


promoscan \
  --database your_database.fasta \
  --motifs-dir motifs/ \
  --output results/

A protein motif scanning tool that combines BLOSUM substitution scores,
physicochemical property similarity, and conservation-weighted scoring
to find matches to a motif profile in a protein database.

Author: Saliha Ardıç

## How it works

1. **Build a motif profile** from an aligned set of example sequences
   (a FASTA file where every sequence has the same length). For each
   column of the alignment, ProMoScan computes amino acid
   frequencies (with pseudocount correction), Shannon entropy, and a
   conservation weight.
2. **Scan a protein database** by sliding a window the length of the
   motif across every sequence. Each window is scored against the
   motif profile using a weighted combination of:
   - **BLOSUM substitution score** (default: BLOSUM80)
   - **Physicochemical property similarity** (hydrophobicity, volume,
     polarity, charge, flexibility, aromaticity, helix/sheet
     propensity)
   - **Exact match bonus**
   - A **conservation weight**, which down-weights positions that are
     highly variable in the original alignment.
3. **Reports** are written as CSV, JSON, and plain-text files (or a
   single Excel file when comparing multiple motifs — see below).

## Installation

```bash
pip install -r requirements.txt
pip install -e .
```

This installs the `promoscan` command-line tool.

## Project Structure

```text
ProMoScan/
├── promoscan/
│   ├── models.py                  # Data classes (MotifProfile, WindowResult, ...)
│   ├── motif_builder.py           # Builds a MotifProfile from an aligned FASTA
│   ├── scorer.py                  # Scores one residue against one motif position
│   ├── scanner.py                 # Slides the motif across a database and scores windows
│   ├── profile_io.py              # Save/load motif profiles as JSON
│   ├── report.py                  # Writes CSV/JSON/text reports
│   ├── cli.py                     # Command-line argument parsing
│   ├── main.py                    # Entry point (ties everything together)
│   ├── blosum.py                  # Normalized substitution matrix scoring
│   ├── conservation.py            # Shannon entropy and conservation weights
│   ├── pseudocount.py             # Pseudocount-corrected amino acid frequencies
│   ├── property_similarity.py     # Physicochemical similarity between amino acids
│   ├── amino_acid_properties.py   # Loads and normalizes aa_properties.csv
│   ├── multi_motif.py             # Scans a database against several motifs at once (any lengths)
│   └── aa_properties.csv          # Amino acid physicochemical descriptor table
├── scripts/
│   └── list_unprocessable_sequences.py  # Standalone helper, not part of the CLI
├── tests/                         # Unit tests (pytest)
├── config.yaml                    # Default scoring weights, matrix, logging, etc.
├── requirements.txt
├── pyproject.toml
└── README.md
```

## Usage

### Build a profile from an alignment and scan a database

```bash
promoscan \
  --database your_database.fasta \
  --alignment your_motif_alignment.fasta \
  --output results/
```

No example FASTA files ship with this repository — substitute your
own protein database and aligned motif FASTA paths above.

### Scan using a previously saved profile

`--profile` loads a motif profile from ProMoScan's own JSON
schema (as written by `ProfileIO.save()`), so you can reuse a motif
without re-parsing its alignment on every run:

```bash
promoscan \
  --database your_database.fasta \
  --profile your_motif_profile.json \
  --output results/
```

Note: the CLI does not currently save a profile automatically after
a scan — `--alignment` always rebuilds the profile from the FASTA
each run. To create a `--profile`-compatible JSON file, save one
programmatically:

```python
from promoscan import MotifBuilder, ProfileIO

profile = MotifBuilder().build("your_motif_alignment.fasta")
ProfileIO.save(profile, "your_motif_profile.json")
```

### Scan a database against multiple motifs at once (Excel report)

If you have several motifs and want to compare how a database scores
against all of them side by side, put one aligned FASTA file per
motif into a folder (the filename becomes the motif's name in the
report) and use `--motifs-dir` instead of `--alignment`/`--profile`:

```bash
promoscan \
  --database your_database.fasta \
  --motifs-dir motifs/ \
  --output results/
```

**Motifs can be different lengths.** Each motif is scanned
independently against every protein, and only that motif's single
best-scoring window is kept. Those best hits are then combined into
one row per protein. If a protein is shorter than one of the motifs
(or otherwise has no valid window for it), that protein is skipped
for the whole comparison, with a warning logged, since a fair
combined score needs a result from every motif.

This produces a single Excel file,
`<prefix>_multi_motif_results.xlsx`, with one row per protein:
`Sequence_ID`, `Description`, then for every motif a column group
describing that motif's own best window in this protein —
`<name> - Start`, `<name> - End`, `<name> - Peptide`,
`<name> - Total_Score`, `<name> - Average_Score`,
`<name> - LLR_Score`, `<name> - P_Value`, `<name> - E_Value` and
`<name> - Q_Value` — and finally two
combined columns — `Multiplied_Average_Score` and
`Multiplied_Total_Score` — which are the product of every motif's
best average (respectively total) score for that protein. A protein
that scores well against every motif will have a much higher
multiplied score than one that only matches a single motif, since a
single low score pulls the whole product down. Rows are sorted by
`Multiplied_Average_Score`, highest first.

### Options

| Flag | Description | Default |
|---|---|---|
| `--database` | Protein FASTA database to scan (required) | — |
| `--alignment` | Aligned motif FASTA (mutually exclusive with `--profile`/`--motifs-dir`) | — |
| `--profile` | Saved motif profile JSON (mutually exclusive with `--alignment`/`--motifs-dir`) | — |
| `--motifs-dir` | Folder of aligned motif FASTA files, one per motif — motifs can be different lengths (mutually exclusive with `--alignment`/`--profile`) — produces an Excel comparison report instead of the usual CSV/JSON/text reports | — |
| `--output` | Output directory for reports (required) | — |
| `--prefix` | Prefix for output filenames | `motif_scan` |
| `--minimum-score` | Minimum average score for a hit to be kept (in `--motifs-dir` mode, a protein's row is kept if **at least one** motif's best average score meets this threshold) | `0.0` |
| `--top-hits` | Keep only the top N hits | all hits |
| `--workers` | Number of parallel worker processes used to scan the database. Set this to your CPU's core count to speed up large scans. `1` scans sequentially | `1` |
| `--null-samples` | Sample count for the `shuffled` null model only — the `background` model is computed exactly and ignores it. `0` disables p/E/q-value computation in either mode | `10000` |
| `--null-model` | `background` (generic amino acid frequencies, computed **exactly** by convolution — no sampling, no resolution floor) or `shuffled` (shuffled copies of your own database sequences, sampled). See "Choosing a null model" below | `background` |
| `--verbose` | Enable verbose (debug-level) logging | off |
| `--version` | Print the version and exit | — |

A progress bar showing sequences remaining is always shown while scanning, regardless of `--verbose`.

`--alignment`, `--profile`, and `--motifs-dir` are mutually exclusive:
use `--alignment` to build a fresh profile, `--profile` to reuse one
saved earlier, or `--motifs-dir` to compare several motifs at once.

## Configuration

`config.yaml` sets defaults that aren't exposed as CLI flags. This is
the actual file shipped in this repository:

```yaml
scoring:
  matrix: BLOSUM80
  weights:
    blosum: 0.34
    property: 0.33
    exact: 0.33

motif:
  pseudocount: 0.001

logging:
  level: INFO
```

Only the `scoring`, `motif`, and `logging` sections are read by the
tool. If `config.yaml` is missing entirely, or a section/key is
omitted, ProMoScan falls back to these built-in defaults:
`matrix: BLOSUM80`, `weights: {blosum: 0.60, property: 0.20, exact:
0.20}`, `pseudocount: 0.001`, `logging level: INFO`.

**Note:** `config.yaml` in this repository also contains `scanner:`
(`minimum_average_score`, `top_hits`) and `report:` (`prefix`)
sections. These are currently not read by the code — use the
`--minimum-score`, `--top-hits`, and `--prefix` CLI flags instead,
which are the only way to control those settings.

## Scores and statistics

Every hit is reported with two independent scores plus significance
statistics:

- **Average/Total score** — the tool's primary composite similarity
  score (BLOSUM + physicochemical property similarity + exact match,
  conservation-weighted), bounded per position in [0, 1]. This is
  what hits are ranked and filtered by.
- **LLR score** — the window's log-likelihood ratio in bits:
  `Σ_j log2(p(a,j)/q(a))`, i.e. how much more likely the window is
  under the motif's frequency model than under the background
  distribution. Positive = more motif-like than random. This is
  deliberately kept as a *separate* column and not folded into the
  composite score: the composite score credits biochemically similar
  but unobserved residues, whereas the LLR only credits residues
  actually frequent in the alignment. Comparing the two columns is
  informative (high similarity + low LLR flags biochemically
  equivalent variants never seen in the training alignment).
- **P-value** — how often a random window would score this high
  under the tool's own composite scorer. Under the default
  `background` null model this is computed **exactly**, by
  convolving the per-position score distributions (the approach FIMO
  uses) rather than by sampling, so there is no resolution floor and
  tail probabilities of any magnitude are reported. The `shuffled`
  model is sampled instead: `p = (1 + #{null ≥ observed}) / (N + 1)`,
  with a fixed seed for reproducibility.
- **E-value** — `p × windows_scored`: the number of hits this good
  expected by chance across the whole scan.
- **Bonferroni_P** — `min(1, p × windows_scored)`, controlling the
  family-wise error rate (the probability of even one false
  positive). Strict, and valid regardless of how the tests are
  correlated — which matters here, since overlapping windows are
  highly correlated. Note it is numerically the clipped E-value
  (see caveat below).
- **Q-value** — Benjamini-Hochberg FDR-adjusted p-value:
  `q(i) = min_{k ≥ i} (p(k) × n / k)`. Less strict than Bonferroni
  and usually the right choice for a discovery scan: `q ≤ 0.05`
  means roughly 5% of the hits you accept are expected to be false.

Both corrections use **n = the total number of windows scored**, not
the number of rows reported. Filtering with `--minimum-score` or
`--top-hits` hides results but does not undo the tests, so the
corrections stay the same no matter how many rows you choose to
display. `windows_scored` is printed in the summary file.

### Choosing a null model

`--null-model` decides what "by chance" means, and the right choice
depends on what you are scanning.

`background` (default) treats residues as drawn independently from
generic background amino acid frequencies. It asks: *how often would
a window of random protein-like sequence score this high?* Use it
when scanning a real proteome, where the overwhelming majority of
windows genuinely are unrelated to the motif.

Because positions are independent under this model and a window's
score is their sum, the null distribution is obtained **exactly** by
convolving the per-position score distributions, rather than by
sampling. There is no resolution floor: tail probabilities of any
magnitude are reported, and the cost does not grow as they shrink.
`--null-samples` is only an on/off switch here.

`shuffled` picks a random database sequence and draws the window's
residues from it without replacement — equivalent to shuffling that
sequence and taking a window. It preserves your database's own
composition, and asks: *how often would this score arise from the
same residues in scrambled order?* Its positions are dependent, so
the convolution does not apply and this model is sampled —
`--null-samples` sets the sample count, and the floor at
`1/(N + 1)` applies.

Use `shuffled` for curated or designed sets — benchmarks, variant
panels, motif-like negative controls. On such a set the background
model calls essentially everything significant, because even the
designed negatives are far more motif-like than random sequence.

That said, if your goal is to measure how well a score separates
known positives from known negatives, p-values are the wrong
instrument entirely — no null model fixes that. Rank the proteins by
score and compute ROC-AUC / average precision against your labels
instead; `scripts/evaluate_benchmark.py` does this (see
"Evaluating a benchmark" below).

Two honest caveats:

1. `Bonferroni_P` is by definition `min(1, E-value)`, so it carries
   no numerical information beyond the E-value — the two differ only
   in interpretation (expected count of chance hits versus an
   FWER-controlled p-value) and in the clipping at 1.
2. Under the `shuffled` model the smallest attainable p-value is
   `1/(--null-samples + 1)`, so both corrections saturate on large
   scans and p-values sitting exactly at that floor should be read
   as upper bounds rather than point estimates. The `background`
   model has no such floor, being exact.

### Statistics in multi-motif mode

`--motifs-dir` reports, for each protein and each motif, that
motif's **best** window. The maximum of many windows is
systematically larger than a single draw, so the p-value is
corrected for it:

```
p_max = 1 − (1 − p_single)^k      (k = windows that motif had in that protein)
```

Because one maximum is taken per protein per motif, the unit of
multiple testing here is the protein, not the window: E-values
multiply by the number of proteins, and the Benjamini-Hochberg
correction runs over proteins, separately for each motif. The
columns appear as `<motif> - P_Value`, `<motif> - E_Value` and
`<motif> - Q_Value`.

The correction assumes the k windows are independent. They overlap
by one residue and are therefore positively correlated, so it
over-corrects — p-values come out larger than they strictly should.
That is the safe direction, but state it when reporting.

## Output files

Each scan produces, in the output directory:

- `<prefix>_results.csv` — one row per hit
- `<prefix>_results.json` — full results, including per-position scores
- `<prefix>_summary.txt` — scan summary (proteins scanned, sequences skipped, windows scored, hits, best score, elapsed time)
- `<prefix>_position_details.csv` — per-position score breakdown for every hit
- `<prefix>_top_hits.txt` — human-readable top hits report
- `<prefix>_skipped.txt` — sequences that could not be scored at all (non-standard amino acids, or shorter than the motif), and why. This is different from sequences filtered out by `--minimum-score`, which did get scored.

When using `--motifs-dir`, instead of the CSV/JSON/text reports above
you get `<prefix>_multi_motif_results.xlsx` comparing every motif
(see "Scan a database against multiple motifs at once" above) plus
`<prefix>_multi_motif_skipped.txt` listing any sequence that couldn't
be scored against every motif.

### Checking for unprocessable sequences ahead of time

`scripts/list_unprocessable_sequences.py` is a small standalone
script (not part of the CLI) that lists which sequences in a
database would be skipped, without running a full scan:

```bash
python scripts/list_unprocessable_sequences.py --database proteins.fasta --alignment motif.fasta
```

### Evaluating a benchmark

`scripts/evaluate_benchmark.py` (also standalone, no extra
dependencies) turns a window-level results file into protein-level
ranking metrics — the right way to ask "does this score separate
true positives from negatives?".

It collapses each protein to its best window, labels proteins from
`POS...`/`NEG...` ID prefixes (or an explicit `--labels` table), and
reports tie-aware ROC-AUC, average precision (AUPRC) and recall@k
with bootstrap confidence intervals:

```bash
python scripts/evaluate_benchmark.py --results results/motif_scan_results.csv
```

Give it two score columns to compare them with a **paired**
bootstrap — useful for testing whether the composite score actually
beats a plain log-odds score on your data:

```bash
python scripts/evaluate_benchmark.py \
    --results results/motif_scan_results.csv \
    --score-columns Average_Score LLR_Score
```

Because both columns are evaluated on the same proteins in the same
resamples, the reported confidence interval on their difference is
valid; if it spans zero, the difference is not established.

Collapsing to the best window per protein matters: without it, long
proteins contribute more rows than short ones and every metric is
distorted. Average precision is the more informative headline number
when positives are rare, since ROC-AUC stays flatteringly high when
easy negatives dominate.

## Running tests

```bash
pytest tests/
```

## License

MIT
