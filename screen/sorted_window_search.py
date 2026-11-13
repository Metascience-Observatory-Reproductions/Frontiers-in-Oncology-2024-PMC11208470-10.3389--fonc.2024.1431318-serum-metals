"""Search every indexed R seed for the magnesium MPE and zinc MPE values (the two columns the replay does not
reproduce). Run from the rngdetect repository (it uses its R generator wrapper), not part of the replay.

Both columns hold 211 distinct values; the other 6 cells repeat earlier ones, as in the calcium and copper MPE
columns, and each column is made of ascending runs. So the test is order-free: the 211 sorted distinct values
against every sorted window of 211 consecutive standard normals (R: set.seed(seed); rnorm) in the first 1,200
draws of each of the 1,104 indexed seeds below 2^31. If the column were a + b * (a window of draws) for any a, b,
the correlation of the two sorted vectors would be 1.0000.

usage: cd <rngdetect repo> && python <this file> <path to serum_metals.csv>
"""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from rngdetect.generators import r_mt                      # noqa: E402
from rngdetect.generators.seeds import default_seeds       # noqa: E402

rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8")))
U = {c: np.unique([float(r[c]) for r in rows if r[c] != ""])
     for c in ("Serum Magnesium (mEq L) MPE", "Serum Zn (µmol L) MPE")}
seeds = [s for s in default_seeds() if s < 2 ** 31]
L, N = 211, 1200
best = {c: [] for c in U}
for i in range(0, len(seeds), 100):
    ss = seeds[i:i + 100]
    Z = r_mt.generate_many("normal", "even", ss, N)
    for si, s in enumerate(ss):
        W = np.lib.stride_tricks.sliding_window_view(Z[si], L).copy()
        W.sort(axis=1)
        Wc = W - W.mean(1, keepdims=True)
        nrm = np.sqrt((Wc ** 2).sum(1))
        for c, u in U.items():
            sc = u - u.mean()
            r = (Wc @ sc) / (nrm * np.sqrt((sc ** 2).sum()))
            j = int(np.argmax(r))
            best[c].append((float(r[j]), s, j))
print(f"{len(seeds)} seeds, windows of {L} in the first {N} draws; distinct values per column: "
      + ", ".join(f"{c}: {len(u)}" for c, u in U.items()))
for c in U:
    print(c, "top 3 (correlation, seed, window start):", sorted(best[c])[-3:])
print("an exact match would have correlation 1.0000")
