"""Consistency checks on DataSheet_1.xlsx of PMC11208470 that need no random-number generator,
plus one search that does (check 8, which uses rstream.py).

Run:  python checks.py      (needs numpy and scipy; reads serum_metals.csv and clinical_data.csv)
"""

import csv
import glob
import json
from pathlib import Path

import numpy as np
from scipy import stats

import rstream

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "serum_metals.csv", encoding="utf-8")))
col = {k: np.array([float(r[k]) for r in rows if r[k] != ""]) for k in rows[0] if k != "sheet_row"}
txt = {k: [r[k] for r in rows if r[k] != ""] for k in rows[0] if k != "sheet_row"}
METALS = ["Calcium", "Magnesium", "Copper", "Zn"]
name = {m: next(k for k in col if k.startswith(f"Serum {m}") and k.endswith("BPE")).rsplit(" ", 1)[0] for m in METALS}


def hdr(i, t):
    print(f"\n{i}. {t}")


hdr(1, "Sample sizes and summaries per sheet (published Figure 6 shows mean and error bars)")
for m in METALS:
    b, p = col[f"{name[m]} BPE"], col[f"{name[m]} MPE"]
    t, pv = stats.ttest_ind(b, p, equal_var=False)
    print(f"  {name[m]:26s} BPE n={len(b)} {b.mean():8.3f} +/- {b.std(ddof=1):6.3f}   "
          f"MPE n={len(p)} {p.mean():8.3f} +/- {p.std(ddof=1):6.3f}   Welch t={t:6.2f} p={pv:.2g}")
print("  Paper, 3.5 and Figure 6: calcium and copper higher and zinc lower in MPE (***P < 0.001); magnesium ns.")

hdr(2, "The four BPE columns are exact linear functions of one another")
names = [f"{name[m]} BPE" for m in METALS]
print("  Pearson r between BPE columns (211 rows each, rows paired by position):")
for i in range(4):
    for j in range(i + 1, 4):
        print(f"    {names[i]:28s} vs {names[j]:28s} r = {np.corrcoef(col[names[i]], col[names[j]])[0, 1]:.9f}")
a, b = col[f"{name['Calcium']} MPE"][:211], col[f"{name['Copper']} MPE"][:211]
print(f"  Calcium MPE vs copper MPE (first 211 rows): r = {np.corrcoef(a, b)[0, 1]:.9f}")
print(f"  Calcium BPE vs calcium MPE (211 rows): r = {np.corrcoef(col[names[0]], col[names[0][:-3] + 'MPE'][:211])[0, 1]:.4f}")

hdr(3, "The last six MPE rows of the calcium and copper sheets repeat earlier MPE rows")
for m in ("Calcium", "Copper"):
    v = col[f"{name[m]} MPE"]
    t = txt[f"{name[m]} MPE"]
    for s in range(0, 211):
        if all(abs(v[211 + k] - v[s + k]) < 1e-9 for k in range(6)):
            print(f"  {name[m]}: sheet rows 213-218 equal sheet rows {s + 2}-{s + 7}  (values {t[211]}, ... {t[216]})")
            break
    n_dup = len(v) - len(set(np.round(v, 9)))
    print(f"    repeated values in the whole MPE column: {n_dup}; in the BPE column: "
          f"{len(col[f'{name[m]} BPE']) - len(set(np.round(col[f'{name[m]} BPE'], 9)))}")

hdr(4, "Digits kept per column (significant digits shown; digits past the 15th are float noise)")


def sig_digits(x):
    d = x.lstrip("-").replace(".", "").lstrip("0").rstrip("0") if "." in x else x.lstrip("-").lstrip("0").rstrip("0")
    return min(len(d), 15)


for k, t in txt.items():
    sd = [sig_digits(x) for x in t]
    dec = [len(x.split(".")[1]) for x in t]
    print(f"  {k:28s} significant digits: max {max(sd):2d}, median {int(np.median(sd)):2d}; "
          f"max decimals {max(dec):2d}; first values {', '.join(t[:3])}")
print("  Magnesium BPE keeps 6 decimals (211 of 211 equal the generated value to 6 decimals); zinc BPE and "
      "zinc MPE keep at most 7 significant digits, as R prints by default; the calcium and copper columns "
      "and magnesium MPE keep 13 to 15 significant digits.")

hdr(5, "Magnesium MPE and zinc MPE are built from ascending runs")
for k in (f"{name['Magnesium']} MPE", f"{name['Zn']} MPE"):
    v = col[k]
    cut = [0] + [i + 1 for i in np.where(np.diff(v) < 0)[0]] + [len(v)]
    runs = [int(e - s) for s, e in zip(cut[:-1], cut[1:])]
    sorted_all = bool(np.all(np.diff(v) >= 0))
    adj_equal = int(np.sum(np.diff(v) == 0))
    print(f"  {k}: {len(v)} values, ascending runs of length {runs}, adjacent equal pairs {adj_equal}, "
          f"whole column ascending: {sorted_all}")
for m in ("Calcium", "Copper"):
    v = col[f"{name[m]} MPE"]
    print(f"  For comparison, {name[m]} MPE falls at {int(np.sum(np.diff(v) < 0))} of {len(v) - 1} steps "
          f"(independent draws fall about half the time).")
mg, zn = col[f"{name['Magnesium']} MPE"], col[f"{name['Zn']} MPE"]
print(f"  Magnesium MPE vs zinc MPE (217 rows, paired by position): r = {np.corrcoef(mg, zn)[0, 1]:.3f}")

hdr(6, "No patient identifiers link the metal values to patients")
cl = list(csv.DictReader(open(HERE / "clinical_data.csv", encoding="utf-8")))
empty = {k: sum(1 for r in cl if r[k] == "") for k in ("Na+", "Cu2+", "Ca2+")}
print(f"  Metal sheets: columns are only BPE and MPE (211 and 217 rows). Laboratory sheet columns 'Na+', 'Cu2+', "
      f"'Ca2+': empty in {empty} of {len(cl)} rows.")

hdr(7, "Table 2 (clinical indicators) against the clinical sheets: these agree")
TABLE2 = {  # variable (sheet column): (chi-square printed in Table 2, [(benign, malignant) per category])
    "Gender": (8.504, [(60, 92), (151, 125)]), "Age": (1.278, [(64, 78), (147, 139)]),
    "Smoking_history": (0.032, [(151, 158), (60, 59)]), "hypertension": (2.311, [(153, 172), (58, 45)]),
    "diabetes": (0.183, [(190, 199), (21, 18)]), "Dyspnoea": (43.073, [(109, 45), (102, 172)]),
    "Chest_pain": (4.644, [(130, 156), (81, 61)]), "General_syndrome": (13.237, [(95, 60), (116, 157)]),
    "Fever": (59.079, [(91, 173), (120, 44)]), "XRAY": (137.186, [(158, 39), (53, 178)]),
    "sHB": (19.835, [(131, 87), (80, 130)]), "sALB": (12.013, [(180, 154), (31, 63)]),
    "sCEA": (122.466, [(188, 80), (23, 137)]), "sNSE": (26.106, [(146, 96), (65, 121)]),
    "sSCC": (0.544, [(194, 194), (17, 23)]), "pCEA": (152.112, [(200, 82), (11, 135)]),
    "pLDH": (27.530, [(115, 63), (96, 154)]), "pTP": (None, [(4, 5), (207, 212)]),   # Table 2: Fisher, p = 1
}
agree = tot = 0
XRAY = next(k for k in cl[0] if k.startswith("X") and "ray" in k)   # the header holds a non-ASCII hyphen
for var, (chi_printed, cats) in TABLE2.items():
    key = XRAY if var == "XRAY" else var
    ct = {}
    for r in cl:
        ct[(r[key], r["diagnosis"])] = ct.get((r[key], r["diagnosis"]), 0) + 1
    levels = sorted({k[0] for k in ct})
    mine = sorted((ct.get((lv, "0"), 0), ct.get((lv, "1"), 0)) for lv in levels)
    ok = mine == sorted(cats)
    if chi_printed is None:
        p_fisher = stats.fisher_exact(np.array(cats).T)[1]
        agree += ok
        tot += 1
        print(f"  {var:36s} counts agree: {ok};  Fisher exact p recomputed {p_fisher:.3f} vs printed 1")
        continue
    chi = stats.chi2_contingency(np.array(cats).T, correction=True)[0]
    agree += ok
    tot += 1
    print(f"  {('X-ray/CT' if var == 'XRAY' else var)[:36]:36s} counts agree: {ok};  chi-square (Yates) recomputed {chi:8.3f} vs printed {chi_printed:8.3f}")
print(f"  {agree} of {tot} variables: the sheet counts equal Table 2's benign/malignant counts.")
benign = sum(1 for r in cl if r["diagnosis"] == "0")
print(f"  Diagnosis column: {benign} benign, {len(cl) - benign} malignant (Table 1: 211 and 217).")

hdr(8, "Search for the magnesium MPE and zinc MPE values in the seed-123 stream")
z = rstream.rnorm_std(rstream.set_seed(123), 20000)
for k in (f"{name['Magnesium']} MPE", f"{name['Zn']} MPE"):
    u = np.unique(col[k])          # 211 distinct values; the other 6 cells repeat earlier ones
    w = np.lib.stride_tricks.sliding_window_view(z, len(u)).copy()
    w.sort(axis=1)
    wc = w - w.mean(1, keepdims=True)
    sc = u - u.mean()
    r = (wc @ sc) / np.sqrt((wc ** 2).sum(1) * (sc ** 2).sum())
    j = int(np.argmax(r))
    print(f"  {k}: {len(col[k])} values, {len(u)} distinct. Best correlation between the sorted distinct values and "
          f"a sorted window of {len(u)} of the first 20,000 draws: {r[j]:.4f} (window start {j}); a match would be 1.0000")
print("  (Sorted normal samples correlate about 0.99 with each other whatever their source, so 0.99 is "
      "not evidence of a match.)")
print("  The same test over every indexed R seed (1,104 seeds, first 1,200 draws): screen/sorted_window_search_output.txt "
      "(best 0.9958 for magnesium, 0.9924 for zinc).")
for f in sorted(glob.glob(str(HERE / "screen" / "*.json"))):
    j = json.load(open(f))
    print(f"  screen/{Path(f).name}: rngdetect {j['provenance']['rngdetect_version']} deep screen of the full column "
          f"(ordered, sorted, trend, paired matchers) over {j['provenance']['index']['n_streams']} streams: "
          f"{len(j['hits'])} hits")
