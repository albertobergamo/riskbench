"""gen_m7_quantile.py -- expected values for riskbench M7 item A6 (historical VaR at near-integer n * p).
Expected values use exact rational arithmetic: k = max(1, ceil(n * p_decimal)), the type-1 order statistic in decimal
arithmetic, VaR = -x_(k), ES = -mean(r <= x_(k)). Cases are chosen where the double n * round(1 - level, 12) lies just
above an integer, so a ceiling taken on the double picks x_(k + 1); numpy's inverted_cdf is recorded to show this.
Synthetic data only. Run: python gen_m7_quantile.py <out.json>"""
import sys, json, math, hashlib
from fractions import Fraction
from pathlib import Path
import numpy as np
OUT = Path(sys.argv[1])
rng = np.random.default_rng(7726)

def exact_k(n, level_str):
    return max(1, math.ceil(n * (1 - Fraction(level_str))))

points = []
for level_str, n in [("0.93", 100), ("0.93", 200), ("0.915", 600), ("0.916", 750),   # double n*p above an integer
                     ("0.99", 500), ("0.95", 100), ("0.9", 250),                       # integer n*p, double exact
                     ("0.975", 40), ("0.99", 250)]:                                    # non-integer n*p
    lev = float(level_str); p = round(1 - lev, 12)
    r = rng.standard_t(4, n) * 0.01
    xs = np.sort(r); k = exact_k(n, level_str)
    k_double = max(1, math.ceil(n * p))
    k_numpy = int(np.searchsorted(xs, np.quantile(r, p, method="inverted_cdf")) + 1)
    q = xs[k - 1]
    points.append({"level": lev, "level_str": level_str, "n": n, "returns": r.tolist(),
                   "k": k, "k_double_ceiling": k_double, "k_numpy": k_numpy,
                   "var": float(-q), "es": float(-np.mean(r[r <= q]))})
edge = [c for c in points if c["k_double_ceiling"] != c["k"]]
assert len(edge) == 4 and all(c["k_numpy"] == c["k"] + 1 for c in edge), [(c["level_str"], c["n"], c["k"], c["k_numpy"]) for c in points]
assert all(c["k_numpy"] == c["k"] for c in points if c not in edge)
assert len(set(np.round(np.array(points[0]["returns"]), 15))) == points[0]["n"]   # no ties in the edge vectors

# rolling historical forecast, one asset, weight 1 (exact sums), window 100 at level 0.93
T, window, level_str = 160, 100, "0.93"
R = rng.standard_t(4, T) * 0.01
fc = {"index": [], "realised": [], "var": [], "exception": []}
for t0 in range(window, T):
    hist = np.sort(R[t0 - window:t0]); v = -hist[exact_k(window, level_str) - 1]
    fc["index"].append(t0 + 1); fc["realised"].append(float(R[t0])); fc["var"].append(float(v))
    fc["exception"].append(bool(R[t0] < -v))
diff = sum(1 for t0 in range(window, T)
           if np.sort(R[t0 - window:t0])[exact_k(window, level_str) - 1] != np.quantile(R[t0 - window:t0], round(1 - 0.93, 12), method="inverted_cdf"))
assert diff == T - window, diff   # every forecast of the double-ceiling rule differs from the exact rule

out = {"generator": "tools/fixtures/gen_m7_quantile.py", "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "points": points, "forecast": {"returns": R.tolist(), "window": window, "level": 0.93, **fc}}
OUT.write_text(json.dumps(out))
for c in points:
    print(f"level {c['level_str']:6s} n={c['n']:4d} k={c['k']:4d} k_double={c['k_double_ceiling']:4d} k_numpy={c['k_numpy']:4d} var={c['var']:.6f}")
print("forecast steps:", len(fc["var"]), "all differ from the double-ceiling rule:", diff == T - window)
