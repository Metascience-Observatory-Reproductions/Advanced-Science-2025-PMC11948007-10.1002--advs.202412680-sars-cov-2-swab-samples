"""Consistency checks on Supporting Information Tables S1 and S2 (transcribed in
table_s1.csv and table_s2.csv). Observation 5 uses the seed-5489 stream; the rest need
no generator."""
import csv

import numpy as np

with open("table_s1.csv", newline="") as f:
    s1 = list(csv.DictReader(f))
with open("table_s2.csv", newline="") as f:
    s2 = list(csv.DictReader(f))
ORF, NG = "RT-qPCR Ct (orf1ab gene)", "RT-qPCR Ct (N gene)"

# 1. Sample counts against the main text.
d614g = sum("D614G" in r["Variants"] for r in s1)
n501y = sum("N501Y" in r["Variants"] for r in s1)
groups = {}
for r in s1:
    groups.setdefault(r["Variants"], []).append(int(r["No"]))
print("1. Sample counts. Table S1 rows:", len(s1), "| rows with D614G:", d614g,
      "| rows with N501Y:", n501y, "| Table S2 rows:", len(s2))
print("   Main text: 'D614G variants n = 60, N501Y variants n = 67, WT samples n = 47'; "
      "abstract: 'n = 82'.")
for v, nos in groups.items():
    print(f"   Table S1 {v}: rows {min(nos)}-{max(nos)} ({len(nos)} rows)")

# 2. Ranges, and the paper's 'Ct values below 35'.
for name, t in [("S1", s1), ("S2", s2)]:
    age = np.array([float(r["Age"]) for r in t])
    o = np.array([float(r[ORF]) for r in t])
    n = np.array([float(r[NG]) for r in t])
    print(f"2. Table {name}: Age {age.min():.0f}-{age.max():.0f}; Ct orf1ab {o.min():.2f}-{o.max():.2f}; "
          f"Ct N {n.min():.2f}-{n.max():.2f}; all Ct < 35: {bool((o < 35).all() and (n < 35).all())}")

# 3. Correlation between the two Ct values of the same sample.
for name, t in [("S1", s1), ("S2", s2)]:
    o = np.array([float(r[ORF]) for r in t])
    n = np.array([float(r[NG]) for r in t])
    print(f"3. Table {name}: Pearson r between Ct (orf1ab) and Ct (N) of the same sample = "
          f"{np.corrcoef(o, n)[0, 1]:.3f} (n = {len(t)})")

# 4. Printing: Ct cells shown with fewer than two decimals.
short = [(name, r["No"], c, r[c]) for name, t in [("S1", s1), ("S2", s2)] for r in t
         for c in (ORF, NG) if len(r[c].split(".")[1] if "." in r[c] else "") < 2]
print(f"4. Ct cells printed with fewer than two decimals (trailing zeros dropped): {len(short)} of "
      f"{2 * (len(s1) + len(s2))}, e.g. " + ", ".join(f"Table {a} No {b} {c.split('(')[1][:-1]} = {d}"
                                                for a, b, c, d in short[:4]))

# 5. Gender / Sex: does any threshold on the same stream separate M from F?
u = np.random.RandomState(5489).random_sample(6000)
S1_ROWS = np.array(list(range(0, 45)) + list(range(92, 107)) + list(range(119, 141)))
g1 = np.array([r["Gender"] == "M" for r in s1])
g2 = np.array([r["Sex"] == "M" for r in s2])
for label, g, idx in [("Table S1 Gender, S1 row pattern", g1, S1_ROWS),
                      ("Table S1 Gender, consecutive draws", g1, np.arange(82)),
                      ("Table S2 Sex, consecutive draws", g2, np.arange(47))]:
    hits = []
    for b in range(0, 6000 - 141):
        x = u[b + idx]
        if x[g].max() < x[~g].min() or x[~g].max() < x[g].min():
            hits.append(b)
    print(f"5. {label}: start positions 0-{6000 - 142} where a threshold separates M from F: "
          f"{hits if hits else 'none'}")
print(f"   Counts: Table S1 {g1.sum()} M / {(~g1).sum()} F; Table S2 {g2.sum()} M / {(~g2).sum()} F")

# 6. Where Table S1 skips draws: the gaps fall at the variant-group boundaries.
pos = [141 + i for i in S1_ROWS]
jumps = [(int(s1[k]["No"]), pos[k - 1], pos[k]) for k in range(1, len(pos)) if pos[k] != pos[k - 1] + 1]
for no, a, b in jumps:
    print(f"6. Table S1 Ct (orf1ab): row {no - 1} is draw {a}, row {no} is draw {b} "
          f"({b - a - 1} draws skipped); row {no - 1} is {s1[no - 2]['Variants']}, row {no} is {s1[no - 1]['Variants']}")

# 7. Rounding rule for the Ct columns: rounding a + b u to two decimals versus truncating.
specs = [("S1", s1, 141, 282, 1701), ("S2", s2, 828, 969, 1601)]
for name, t, b_orf, b_n, span in specs:
    idx = S1_ROWS if name == "S1" else np.arange(47)
    for col, base in ((ORF, b_orf), (NG, b_n)):
        pub = np.array([float(r[col]) for r in t])
        x = u[base + idx]
        rounded = np.round(15 + (span - 1) / 100 * x, 2)
        trunc = (1500 + np.floor(span * x)) / 100
        print(f"7. Table {name} {col}: round(15 + {(span - 1) / 100:g}u, 2) differs in "
              f"{int((np.abs(rounded - pub) > 1e-9).sum())} of {len(t)} cells; "
              f"(1500 + floor({span}u))/100 differs in {int((np.abs(trunc - pub) > 1e-9).sum())}")
