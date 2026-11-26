"""pretest_m5.py -- mutant pretest for riskbench M5. Each numeric mutant of the planned R code is applied to the reference;
it is DETECTED when at least one value the R fixture test compares moves beyond that test's tolerance (mean_var, qloss
1e-10 relative; LR and p values 1e-9 relative, absolute below 1; counts, flags, zones, names exact).
Run: python pretest_m5.py <report.json>"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import report_ref as RR
FX = json.loads(Path(sys.argv[1]).read_text())
REL10 = ("mean_var", "qloss"); REL9 = ("expected", "rate", "kupiec_lr", "kupiec_p_exact", "lr_ind", "lr_cc", "basel_plus_factor")
EXACT = ("model", "type", "method", "lambda", "ridge", "n", "exceptions", "cesr_exceptions", "cesr_breach", "basel_zone")

def row(R, W, win, lev, name, spec, mut):
    typ = spec.get("type", "parametric"); method = spec.get("method") if typ == "parametric" else None
    lam = spec.get("lambda", 0.94); ridge = spec.get("ridge", 0.0); lev_used = lev
    if mut == "level_not_passed": lev_used = 0.99
    if mut == "lambda_ignored": lam = 0.94
    if mut == "ridge_ignored": ridge = 0.0
    if mut == "historical_as_sample" and typ == "historical": typ, method = "parametric", "sample"
    Wu = W[0] if (mut == "matrix_first_row" and W.ndim == 2) else W
    f = RR.forecast(R, Wu, win, typ, method, lev_used, lam, ridge)
    b = RR.backtest_det(f["exception"], lev_used)
    r, v, I = np.array(f["realised"]), np.array(f["var"]), np.array(f["exception"], float)
    alpha = lev_used if mut == "alpha_is_level" else 1 - lev_used
    u = r - v if mut == "u_sign" else r + v
    if mut == "indicator_nonstrict": I = (r <= -v).astype(float)
    out = {"model": name, "type": typ, "method": method, "lambda": lam if method == "ewma" else None,
           "ridge": ridge if typ == "parametric" else None, "n": b["n"], "exceptions": b["x"], "expected": b["expected"],
           "rate": b["rate"], "mean_var": float(np.median(v) if mut == "mean_var_median" else np.mean(v)),
           "qloss": float(np.mean((alpha - I) * u)), "kupiec_lr": b["kupiec_lr"], "kupiec_p_exact": b["kupiec_p_exact"],
           "lr_ind": b["lr_ind"], "lr_cc": b["lr_cc"], "cesr_exceptions": b["cesr_exceptions"], "cesr_breach": b["cesr_breach"],
           "basel_zone": b["basel_zone"], "basel_plus_factor": b["basel_plus_factor"]}
    if b["cesr_exceptions"] is not None and mut in ("cesr_from_total", "basel_from_total"):
        z = RR.basel(b["x"])
        if mut == "cesr_from_total": out.update(cesr_exceptions=b["x"], cesr_breach=b["x"] > 4)
        else: out.update(basel_zone=z[0], basel_plus_factor=z[1])
    return out

def run(mut):
    worst, hit = 0.0, []
    for cname, cs in FX["cases"].items():
        R = np.array(cs["returns"]); W = np.array(cs["weights"])
        specs = {m: ({"type": "historical"} if m == "historical" else {"method": m}) for m in cs["models"]} \
            if cs["models_form"] == "character" else cs["models"]
        items = list(specs.items())
        if mut == "rows_sorted": items = sorted(items)
        rows = [row(R, W, cs["window"], cs["level"], n, s, mut) for n, s in items]
        exp = cs["summary"]
        for i, rw in enumerate(rows):
            for k in EXACT:
                if rw[k] != exp[k][i]: hit.append(f"{cname}/{exp['model'][i]}/{k}"); worst = max(worst, 1.0)
            for k, tol in [(k, 1e-10) for k in REL10] + [(k, 1e-9) for k in REL9]:
                a, e = rw[k], exp[k][i]
                if (a is None) != (e is None): hit.append(f"{cname}/{k}/NA"); continue
                if a is None: continue
                d = abs(a - e) / max(1.0 if k in REL9 else 1e-300, abs(e))
                worst = max(worst, d)
                if d > tol: hit.append(f"{cname}/{exp['model'][i]}/{k}")
    return worst, hit

MUTANTS = ["none", "alpha_is_level", "u_sign", "mean_var_median", "level_not_passed", "lambda_ignored", "ridge_ignored",
           "rows_sorted", "cesr_from_total", "basel_from_total", "matrix_first_row", "historical_as_sample", "indicator_nonstrict"]
for m in MUTANTS:
    w, h = run(m)
    status = ("BASELINE OK" if not h else "BASELINE FAIL") if m == "none" else \
             ("EQUIVALENT (expected: ties give u = 0)" if m == "indicator_nonstrict" and not h else ("DETECTED" if h else "UNDETECTED"))
    print(f"{m:22s} {status:40s} max_dev={w:.2e} n_hits={len(h)} first={h[:2]}")
