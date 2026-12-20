"""Regenerate the Age and RT-qPCR Ct columns of Supporting Information Tables S1 and S2
from the Mersenne Twister seeded with 5489 (MATLAB's default stream; NumPy's legacy
RandomState(5489) gives the same doubles), and compare every cell with the published text.

Writes compare.csv. Exits non-zero if any compared cell differs.
"""
import csv
import sys

import numpy as np

S1_FILE = "table_s1.csv"
S2_FILE = "table_s2.csv"
COLS = ["Age", "RT-qPCR Ct (orf1ab gene)", "RT-qPCR Ct (N gene)"]

# One stream, seeded once, drawn in order.
rs = np.random.RandomState(5489)
u = rs.random_sample(1110)          # draws 0-1109

# Stream positions (0-based) of the first draw of each 141-draw column.
S1_ORF1AB, S1_N, S1_AGE = 141, 282, 423
S2_AGE, S2_ORF1AB, S2_N = 564, 828, 969

# Table S1 rows 1-82 use positions 0-44, 92-106 and 119-140 within each S1 column.
S1_ROWS = list(range(0, 45)) + list(range(92, 107)) + list(range(119, 141))
# Table S2 rows 1-47 use positions 0-46 within each S2 column.
S2_ROWS = list(range(0, 47))


def age(x):
    """Integer 19-78: printed = floor(19 + 60 u)."""
    raw = 19 + 60 * x
    return raw, str(int(np.floor(raw)))


def ct(x, span):
    """Ct with two decimals: printed = (1500 + floor(span u)) / 100, trailing zeros dropped."""
    raw = (1500 + span * x) / 100
    k = 1500 + int(np.floor(span * x))
    text = f"{k // 100}.{k % 100:02d}".rstrip("0").rstrip(".")
    return raw, text


TABLES = [
    ("S1", S1_FILE, S1_ROWS, {"Age": (S1_AGE, age),
                              "RT-qPCR Ct (orf1ab gene)": (S1_ORF1AB, lambda x: ct(x, 1701)),
                              "RT-qPCR Ct (N gene)": (S1_N, lambda x: ct(x, 1701))}),
    ("S2", S2_FILE, S2_ROWS, {"Age": (S2_AGE, age),
                              "RT-qPCR Ct (orf1ab gene)": (S2_ORF1AB, lambda x: ct(x, 1601)),
                              "RT-qPCR Ct (N gene)": (S2_N, lambda x: ct(x, 1601))}),
]

out_rows = []
n_ok = n_all = 0
per = {}
for tname, fname, rows_idx, spec in TABLES:
    with open(fname, newline="") as f:
        table = list(csv.DictReader(f))
    assert len(table) == len(rows_idx)
    for r, idx in zip(table, rows_idx):
        rec = {"table": tname, "No": r["No"]}
        for col in COLS:
            base, fn = spec[col]
            pos = base + idx
            raw, text = fn(u[pos])
            pub = r[col]
            d = float(pub) - raw
            rec[f"{col}_stream_position"] = pos
            rec[f"{col}_published"] = pub
            rec[f"{col}_generated"] = repr(float(raw))
            rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
            ok = text == pub
            n_all += 1
            n_ok += ok
            key = (tname, col)
            per.setdefault(key, [0, 0])
            per[key][0] += ok
            per[key][1] += 1
            if not ok:
                print(f"MISMATCH Table {tname} No {r['No']} {col}: published {pub}, generated {text}")
        out_rows.append(rec)

with open("compare.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
    w.writeheader()
    w.writerows(out_rows)

for (tname, col), (a, b) in per.items():
    print(f"Table {tname} {col}: {a} of {b} cells reproduced")
print(f"{n_ok} of {n_all} published Age and Ct cells reproduced by MT19937 seed 5489 (MATLAB rng('default')).")
sys.exit(0 if n_ok == n_all else 1)
