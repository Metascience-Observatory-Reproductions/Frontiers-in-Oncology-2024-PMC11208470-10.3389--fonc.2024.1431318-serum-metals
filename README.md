# Reproducing data in "Development of a diagnostic algorithm to ascertain malignant pleural effusion utilizing clinical indicators and serum metal concentrations" with a random number generator

**Summary**
- **1,278 cells** of the supplementary workbook's serum metal sheets are reproduced exactly by R's `set.seed(123)` followed by `rnorm()`: benign (BPE) and malignant (MPE) columns for calcium and copper, and the BPE columns for magnesium and zinc.
- One recipe covers every sheet: each metal restarts the seed at 123, draws 211 BPE values, then 211 MPE values with a different mean and SD. The last six MPE rows of the calcium and copper sheets repeat six earlier MPE values.
- The paper presents these values as serum measurements from 211 benign and 217 malignant patients and reports them in Figure 6 and its abstract. It does not say they were simulated.
- The magnesium MPE and zinc MPE columns (217 cells each) are **not** reproduced.
- The same workbook's clinical sheets agree with the paper's Table 2 in all 18 variables, so the metal sheets differ from the rest of the workbook.

## Paper

Ji J., Shi T., Yan L., Wang K., Jiang K., Jiang Y., Pan S., Yu Y., Li C. "Development of a diagnostic algorithm to ascertain malignant pleural effusion utilizing clinical indicators and serum metal concentrations." *Frontiers in Oncology* 2024; 14: 1431318.
[doi:10.3389/fonc.2024.1431318](https://doi.org/10.3389/fonc.2024.1431318) · [Europe PMC](https://europepmc.org/article/PMC/PMC11208470).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`DataSheet_1.xlsx` has two clinical sheets (428 patients) and four metal sheets: "Serum Calcium (mg dL)", "Serum Magnesium (mEq L)", "Serum Copper (μg dL)" and "Serum Zn (µmol L)". Each metal sheet has a `BPE` column (211 values) and an `MPE` column (217 values). `serum_metals.csv` transcribes them, one row per sheet row; `clinical_data.csv` merges the two clinical sheets by ID.

What the paper says about them:
- Methods 2.1: "This retrospective cohort study included patients diagnosed with PE at the Affiliated Huaian No. 1 People’s Hospital of Nanjing Medical University between July 2020 and May 2022." Section 3.1 and Table 1 give 211 benign and 217 malignant patients.
- Methods 2.5: "Concentrations of serum calcium, magnesium, copper, and zinc were determined using enzyme-linked immunoassay kits".
- Results 3.5: "We collected serum samples from patients presenting with MPE and BPE, and subsequently measured differences in the levels of calcium, copper, magnesium, and zinc." Figure 6 shows the four metals as BPE vs MPE bars.
- Abstract: "serum calcium and copper levels were significantly higher, while serum zinc levels were significantly lower in MPE patients compared to benign pleural effusion (BPE) patients."
- Data availability: "The original contributions presented in the study are included in the article/Supplementary Material."
- Methods 2.6: "Statistical analyses were conducted using R software (v3.6.3)".

The paper does not say the metal values were simulated.

## Finding

```r
# for each metal, the seed is restarted
set.seed(123)
bpe <- rnorm(211, 11.4, 0.88)        # calcium, benign: draws 1-211
mpe <- rnorm(211, 12.5, 1.81)        # calcium, malignant: draws 212-422
mpe <- c(mpe, mpe[107:112])          # 217 rows: the last six repeat six earlier rows
# copper: rnorm(211, 150, 14) and rnorm(211, 160, 28), repeated rows mpe[70:75]
# magnesium BPE: round(rnorm(211, 2.2, 0.58), 6); zinc BPE: signif(rnorm(211, 12, 2.1), 7)
```

- **Distributions.** Calcium BPE 11.4 ± 0.88 and MPE 12.5 ± 1.81 mg/dL; copper 150 ± 14 and 160 ± 28 μg/dL; magnesium BPE 2.2 ± 0.58 mEq/L; zinc BPE 12 ± 2.1 µmol/L. The sheets' sample means and SDs sit close to these parameters (observation 3).
- **Stream positions.** Every metal's BPE column is draws 0-210 and its MPE column draws 211-421 of the same seed-123 stream, so the four BPE columns are one standard-normal sequence on four scales.
- **Repeated rows.** MPE rows 212-217 of the calcium sheet (sheet rows 213-218) equal sheet rows 108-113, which are draws 317-322. In the copper sheet they equal sheet rows 71-76 (draws 280-285). No BPE value repeats.
- **Digits kept.** Calcium and copper keep up to 15 significant digits; magnesium BPE keeps 6 decimals; zinc BPE keeps 7 significant digits. A few cells carry float noise past the 15th digit.
- **Derived columns.** None: every column is a direct scaling of the draws.

`python replay.py` (NumPy only) regenerates every cell and exits non-zero on any mismatch. `Rscript replay.R` does the same with R's own `rnorm`. Output:

    1278 of 1278 claimed cells reproduced: calcium and copper (BPE and MPE, up to 15 significant digits), magnesium BPE (6 decimals) and zinc BPE (7 significant digits).

## Published vs generated values

Generated values are shown at the digits the sheet keeps. `compare.csv` has all 1,278 pairs, the exact generated values and the differences. Rows 212 and 213 are the last BPE row and the first of the six repeated MPE rows.

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Calcium BPE</th><th colspan="2">Calcium MPE</th><th colspan="2">Copper BPE</th><th colspan="2">Copper MPE</th><th colspan="2">Magnesium BPE</th><th colspan="2">Zn BPE</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>10.9067814310341</td><td>10.9067814310341</td><td>12.9410742475744</td><td>12.9410742475744</td><td>142.153340948269</td><td>142.153340948269</td><td>166.823248028775</td><td>166.823248028775</td><td>1.874924</td><td>1.874924</td><td>10.823</td><td>10.823</td></tr>
<tr><td>3</td><td>11.1974438092547</td><td>11.1974438092547</td><td>14.730781340058499</td><td>14.7307813400585</td><td>146.7775151472341</td><td>146.777515147234</td><td>194.509324597589</td><td>194.509324597589</td><td>2.066497</td><td>2.066497</td><td>11.51663</td><td>11.51663</td></tr>
<tr><td>212</td><td>11.5049358080563</td><td>11.5049358080563</td><td>13.0184281995282</td><td>13.0184281995282</td><td>151.6694333099862</td><td>151.669433309986</td><td>168.019883749607</td><td>168.019883749607</td><td>2.269162</td><td>2.269162</td><td>12.25041</td><td>12.25041</td></tr>
<tr><td>213</td><td></td><td></td><td>10.2218459832111</td><td>10.2218459832111</td><td></td><td></td><td>113.3106972676014</td><td>113.310697267601</td><td></td><td></td><td></td><td></td></tr>
<tr><td>218</td><td></td><td></td><td>10.0768185401047</td><td>10.0768185401047</td><td></td><td></td><td>163.75308207031702</td><td>163.753082070317</td><td></td><td></td><td></td><td></td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **The BPE columns are one sequence.** The four BPE columns correlate at r = 1.000000000 pairwise (the magnesium and zinc columns after their rounding), and so do the first 211 rows of the calcium and copper MPE columns. The sheets carry no patient identifiers, so whether row *i* is the same patient on every sheet is not stated; if it is, four different analytes would be perfectly correlated.
2. **Repeated rows.** Calcium and copper MPE each hold exactly six repeated values (above). The magnesium and zinc MPE columns also hold 217 values of which 211 are distinct, and six adjacent equal pairs each.
3. **Summaries match the recipe, and Figure 6.** Sheet means ± SD: calcium BPE 11.41 ± 0.83, MPE 12.54 ± 1.80; copper 150.10 ± 13.25 and 160.32 ± 27.49; magnesium 2.20 ± 0.55 and 2.14 ± 0.37; zinc 12.02 ± 1.99 and 10.05 ± 1.36. Welch t-tests give p = 1.8e-15 (calcium), 1.4e-06 (copper), 0.14 (magnesium) and 5.1e-28 (zinc), the same direction and significance as Figure 6's `***` and `ns`. Bar heights read by eye (11.4 / 12.5, 150 / 160, 2.2 / 2.1, 12 / 10) agree with the sheet means.
4. **Digit patterns.** Magnesium BPE: 6 decimals in 211 of 211 cells. Zinc BPE and zinc MPE: at most 7 significant digits, as R prints by default. Calcium, copper and magnesium MPE: 13 to 15 significant digits.
5. **Only the metal sheets are generated.** The clinical sheets reproduce Table 2 exactly: all 18 variables' benign/malignant counts, and the 17 printed χ² values (with continuity correction) and the pTP Fisher p. The laboratory sheet's `Na+`, `Cu2+` and `Ca2+` columns are empty in all 428 rows. The metals are not among the seven predictors of the nomogram; they appear only in Figure 6 and the abstract.
6. **Ascending runs.** The magnesium MPE column consists of 3 ascending runs (lengths 13, 59, 145) and the zinc MPE column of 5 (8, 23, 54, 119, 13). Calcium MPE falls at 105 of 216 steps and copper MPE at 104, as unsorted draws would.

## Not explained

- **Magnesium MPE and zinc MPE (434 cells).** The `rngdetect` deep screen (`screen/`) finds no ordered, sorted, trend or paired match for either column against its 32,038 indexed streams. Because each column holds 211 distinct values plus six repeats and is built of ascending runs, the 211 sorted distinct values were also compared with sorted windows of 211 consecutive normals: over the seed-123 stream's first 20,000 draws (`checks.py`, check 8) and over every indexed R seed's first 1,200 draws (`screen/sorted_window_search_output.txt`). The best correlations are 0.9958 and 0.9924; an exact match would be 1.0000. Zinc MPE has the same 7-digit precision as zinc BPE, which suggests a similar origin, but its generator, seed and ordering are not identified. Their means (2.14, 10.05) and SDs (0.37, 1.36) are close to the Figure 6 bars.
- **Why six rows repeat,** and why one seed serves every metal.
- **Copper assay kit.** The sheets list kits BC0720, BC2795 and QYS-239485, as Methods 2.5 does, and BC5640 for copper, which the article does not mention.

## Open checks

- Whether Figure 6 is plotted from these exact values (bar heights agree by eye only).
- Methods 2.5 describes K2 EDTA tubes and "plasma", while the Results and Figure 6 call the samples serum.
- Whether the authors hold original assay readings for the 428 patients.
- No earlier version (preprint, thesis) was found in a web search.

## Technical notes

- `rngdetect` calls this `r_mt:normal:even`, seed 123, stream positions 0-210 (BPE) and 211-421 (MPE).
- R's `set.seed(123)` scrambles the seed with 50 steps of `s = 69069 s + 1`, fills the 624-word Mersenne-Twister state, then each normal by inversion takes two 32-bit uniforms: `u = floor(2^27 u1) + u2`, normal = `qnorm(u / 2^27)`. `rstream.py` implements this in NumPy and is bit-identical to R 4.3.3 on the first 1,000 draws (`python replay.py` and `Rscript replay.R` agree on all cells).
- Tolerance: a cell is reproduced when it equals the generated value within half a unit of the last digit it keeps, plus a few ulps for float noise.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-10).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | DataSheet_1.xlsx [Serum Calcium (mg dL)], column 'BPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(211, 11.4, 0.88)` | 0–210 | 211 of 211 |
| F1B2 | DataSheet_1.xlsx [Serum Calcium (mg dL)], column 'MPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(422, 12.5, 1.81)` | 211–421 | 211 of 211 |
| F2B1 | DataSheet_1.xlsx [Serum Copper (μg dL)], column 'BPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(211, 150, 14)` | 0–210 | 211 of 211 |
| F2B2 | DataSheet_1.xlsx [Serum Copper (μg dL)], column 'MPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(422, 160, 28)` | 211–421 | 211 of 211 |
| F3B1 | DataSheet_1.xlsx [Serum Magnesium (mEq L)], column 'BPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(211, 2.2, 0.58)` | 0–210 | 211 of 211 |
| F4B1 | DataSheet_1.xlsx [Serum Zn (µmol L)], column 'BPE' | — (R's generator) | R: `set.seed(123)`, then `rnorm(211, 12, 2.1)` | 0–210 | 211 of 211 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the values, the recipe, checks, what is not explained |
| `serum_metals.csv` | the four metal sheets of `DataSheet_1.xlsx`, transcribed (sheet row, BPE and MPE columns) |
| `clinical_data.csv` | the two clinical sheets, merged by ID |
| `replay.py` | regenerates the values with NumPy and compares every cell; exits non-zero on any mismatch |
| `rstream.py` | R's `set.seed` / `rnorm` stream in plain NumPy, used by `replay.py` and `checks.py` |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks: summaries, correlations, repeated rows, digit patterns, Table 2, sorted-window search |
| `compare.csv` | published, generated (exact) and diff for each reproduced column, plus its stream position (`_draw`) |
| `screen/` | `rngdetect` screen output for the two unreproduced columns and the all-seeds sorted-window search |
| `sources/` | the article XML and PDF and `DataSheet_1.xlsx`, for local reference; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding statement). "The author(s) declare that no financial support was received for the research, authorship, and/or publication of this article."
