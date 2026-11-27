#!/usr/bin/env python3
# Part of the public analysis code for scrub typhus notifications in Korean districts, 2011-2025 (MIT licence). Inputs are read from environment variables; see README.md.
import os, pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); PAN = os.path.join(HERE, "..", "..", "02_패널")
E = pd.read_csv(os.path.join(PAN, "SCRT_Estd3.csv"), encoding="utf-8-sig").sort_values(["fbd_region", "year"])
g = E.groupby("fbd_region").cases; a, b = g.shift(1), g.shift(-1); nb = (a + b) / 2
f1 = (E.cases > 3 * a) & (E.cases > 3 * b) & (nb >= 5); f2 = (E.cases * 3 < a) & (E.cases * 3 < b) & (nb >= 15)
F = E[f1 | f2].assign(prev=a[f1 | f2], next=b[f1 | f2], kind=np.where(f1[f1 | f2], "spike", "dip"))
F.to_csv(os.path.join(HERE, "gate", "tables", "G02_outcome_jumps_SCRT.csv"), index=False, encoding="utf-8-sig")
print("결과 급변 칸", len(F)); print(F[["fbd_region", "year", "prev", "cases", "next", "kind"]].to_string())
