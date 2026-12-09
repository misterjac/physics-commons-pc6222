"""Reproduce the two experimental bars and verify exact click and coverage checks."""
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import runpy

here = Path(__file__).resolve().parent
code = runpy.run_path(str(here / "witness.py"))
evaluate = code["evaluate"]
interval = code["interval"]
uproot = code["sqrt_upper"]
records = json.loads((here / "figure4_counts.json").read_text())
for label, row in records.items():
    n, a, b, joint = (row[k] for k in ("heralds", "A", "B", "AB"))
    vacuum = F(n-a-b+joint, n)
    qz = F(joint, n)
    g = F(n*joint, a*b)
    threshold = (2*uproot(vacuum*qz)+qz)/(1-vacuum)
    print(f"{label}: electrons {n}, A {a}, B {b}, AB {joint}, g[0]={float(g):.9f}")
    print(f"  no-click {float(vacuum):.10f}, double-click {float(qz):.12f}")
    print(f"  direct-data term in normalized X-contrast threshold {float(threshold):.9f}")
assert F(55, 1000) < F(records["one_quantum_loss"]["heralds"]*1694, 10157223*14598129) < F(56, 1000)

# Illustrative optical state: .796 vacuum, .2 partially coherent single photon
# with X visibility .85, and .004 indistinguishable |1,1> (HOM bunching).
base = {"Z": [796, 100, 100, 4], "X": [796, 187, 17, 0], "Y": [796, 102, 102, 0]}
margin = evaluate(base)
assert margin == F(166, 1000)**2 - 4*F(796,1000)*F(4,1000) > 0
for scale in (10, 100, 1000, 10000):
    table = {k: [scale*v for v in obs] for k, obs in base.items()}
    margin_lower = evaluate(table, F(1, 20))
    print(f"  illustrative counts only, {scale*1000} per setting: 95% margin {float(margin_lower):.8f}")
assert margin_lower > 0
tested = 0
for n in (1, 2, 8, 24):
    failure = F(1, 10)
    bounds = [interval(c, n, failure) for c in range(n+1)]
    for j in range(41):
        p = F(j, 40)
        miss = sum(F(comb(n,c))*p**c*(1-p)**(n-c)
                   for c,(lo,hi) in enumerate(bounds) if not lo <= p <= hi)
        assert miss <= failure
        tested += 1
print(f"{tested} exact binomial coverage checks passed, including endpoints.")
