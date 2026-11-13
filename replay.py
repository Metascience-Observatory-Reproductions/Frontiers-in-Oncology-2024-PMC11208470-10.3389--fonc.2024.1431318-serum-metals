"""Regenerate the serum metal-ion values of PMC11208470 from R's set.seed(123).

Paper: "Development of a diagnostic algorithm to ascertain malignant pleural effusion utilizing
clinical indicators and serum metal concentrations", Frontiers in Oncology 2024, 14:1431318.
https://doi.org/10.3389/fonc.2024.1431318

The supplementary workbook DataSheet_1.xlsx has four sheets of serum metal values, each with a
column for benign (BPE, 211 rows) and malignant (MPE, 217 rows) pleural effusion; they are
transcribed in serum_metals.csv. This script regenerates, with R's default random stream
(rstream.py, plain NumPy; the same recipe in base R is replay.R):

    set.seed(123)                      # restarted for each metal
    bpe <- rnorm(211, mean_bpe, sd_bpe)
    mpe <- rnorm(211, mean_mpe, sd_mpe)
    mpe <- c(mpe, mpe[k:(k + 5)])      # the last six MPE rows repeat six earlier MPE values
                                       # (k = 107 for calcium, 70 for copper, 1-based)

with (mean, sd) = (11.4, 0.88) and (12.5, 1.81) for calcium, (150, 14) and (160, 28) for copper;
magnesium BPE is rnorm(211, 2.2, 0.58) kept to 6 decimals, and zinc BPE is rnorm(211, 12, 2.1) kept to 7
significant digits (R's default print precision); calcium and copper keep up to 15 significant digits. The magnesium MPE and zinc MPE columns are NOT reproduced; they are listed
in the summary and described in the README.

Run:  python replay.py      (needs numpy; exits non-zero if any claimed cell fails to reproduce)
Writes compare.csv: for every reproduced column <col>_published, <col>_generated (the generator's
exact output, before any rounding) and <col>_diff (published - generated).
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

import rstream

HERE = Path(__file__).resolve().parent

# --- the generating recipe ---------------------------------------------------------------------
N_BPE, N_MPE_DRAWN, N_MPE = 211, 211, 217
rs = rstream.set_seed(123)
z = rstream.rnorm_std(rs, N_BPE + N_MPE_DRAWN)   # R: set.seed(123); rnorm(422). One stream per metal.
# (every metal restarts at set.seed(123), so the same 422 standard normals scale to every metal)

# (sheet, short name, (mean, sd) of BPE, (mean, sd) of MPE or None, digits the sheet keeps: ('sig', n) significant or ('dp', n) decimals)
MPE_REPEAT_START = {"Calcium": 106, "Copper": 69}   # 0-based index within the MPE block; six rows repeat
SHEETS = [
    ("Serum Calcium (mg dL)", "Calcium", (11.4, 0.88), (12.5, 1.81), ("sig", 15)),
    ("Serum Magnesium (mEq L)", "Magnesium", (2.2, 0.58), None, ("dp", 6)),
    ("Serum Copper (μg dL)", "Copper", (150, 14), (160, 28), ("sig", 15)),
    ("Serum Zn (µmol L)", "Zinc", (12, 2.1), None, ("sig", 7)),
]

gen = {}     # column header -> (digits kept, [(sheet_row, generated value, stream position)])
for sheet, short, (m1, s1), mpe, sig in SHEETS:
    gen[f"{sheet} BPE"] = (sig, [(2 + i, float(m1 + s1 * z[i]), i) for i in range(N_BPE)])
    if mpe is not None:
        m2, s2 = mpe
        k = MPE_REPEAT_START[short]
        idx = list(range(N_BPE, N_BPE + N_MPE_DRAWN)) + list(range(N_BPE + k, N_BPE + k + 6))
        gen[f"{sheet} MPE"] = (sig, [(2 + i, float(m2 + s2 * z[p]), p) for i, p in enumerate(idx)])

# --- compare with the published values ---------------------------------------------------------
rows = list(csv.DictReader(open(HERE / "serum_metals.csv", encoding="utf-8")))
NOT_REPRODUCED = ["Serum Magnesium (mEq L) MPE", "Serum Zn (µmol L) MPE"]


out = {r["sheet_row"]: {"sheet_row": r["sheet_row"]} for r in rows}
tally = {}
for col, (sig, items) in gen.items():
    ok = n = 0
    for sheet_row, g, pos in items:
        text = rows[sheet_row - 2][col]
        pub = float(text)
        # A cell is reproduced when it is the generated value rounded to the digits it keeps: within half a
        # unit of the last kept digit, plus a few ulps for float noise. Kept digits: magnesium BPE 6
        # decimals; zinc BPE 7 significant digits (R's default print precision); calcium and copper up
        # to 15 significant digits, capped by the decimals the cell shows (some cells drop trailing
        # digits, and some hold float noise past the 15th).
        kind, n_kept = sig
        exp10 = math.floor(math.log10(abs(pub)))
        if kind == "dp":
            dec = n_kept
        else:
            dec = n_kept - 1 - exp10
            if n_kept == 15:
                dec = min(dec, len(text.split(".")[1]) if "." in text else 0)
        tol = 0.5 * 10.0 ** -dec + 4 * float(np.spacing(abs(pub)))
        hit = abs(pub - g) <= tol
        ok += hit
        n += 1
        d = pub - g
        o = out[str(sheet_row)]
        o[f"{col}_published"] = text
        o[f"{col}_generated"] = repr(g)
        o[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
        o[f"{col}_draw"] = pos
    tally[col] = (ok, n)

header = ["sheet_row"] + [f"{c}_{s}" for c in gen for s in ("published", "generated", "diff", "draw")]
with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, header, restval="")
    w.writeheader()
    for r in rows:
        w.writerow(out[r["sheet_row"]])

for col, (ok, n) in tally.items():
    print(f"{col}: {ok} of {n} cells reproduced")
for col in NOT_REPRODUCED:
    n = sum(1 for r in rows if r[col] != "")
    print(f"{col}: not reproduced ({n} published cells, not claimed)")
ok = sum(v[0] for v in tally.values())
n = sum(v[1] for v in tally.values())
print(f"\n{ok} of {n} claimed cells reproduced: calcium and copper (BPE and MPE, up to 15 significant digits), "
      f"magnesium BPE (6 decimals) and zinc BPE (7 significant digits).")
sys.exit(0 if ok == n else 1)
