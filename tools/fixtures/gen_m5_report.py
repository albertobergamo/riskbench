"""gen_m5_report.py -- expected values for riskbench M5 (validation_report).
Reference: report_ref.py (self-contained, written from DESIGN.md). Before any M5 value is written the reference is checked
against the committed M1, M2 and M3 fixtures, scikit-learn's ledoit_wolf, an independent max-form pinball loss, and the
M3 200,000-draw Monte Carlo references. Monte Carlo references for M5 use 200,000 sequences per model.
Synthetic data only. Run: python gen_m5_report.py <riskbench root> <out.json>"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, scipy, sklearn
from sklearn.covariance import ledoit_wolf
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import report_ref as RR
ROOT = Path(sys.argv[1]); OUT = Path(sys.argv[2]); FX = ROOT / "tests" / "testthat" / "fixtures"
N_REF, SEED_REF, CHUNK = 200_000, 20261126, 25_000
rel = lambda a, b: float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))) / max(1e-300, np.max(np.abs(np.asarray(b, float)))))

# ---------- 1. oracle checks of the reference ----------
oc = {}
def upd(k, v): oc[k] = max(oc.get(k, 0.0), float(v))
m1 = json.loads((FX / "cov_models.json").read_text())
for c in m1["cases"].values():
    R = np.array(c["returns"])
    upd("m1_sample", rel(RR.cov_model(R, "sample"), c["sample"]))
    upd("m1_ewma", max(rel(RR.cov_model(R, "ewma", 0.94), c["ewma_0.94"]), rel(RR.cov_model(R, "ewma", 0.97), c["ewma_0.97"]),
                       rel(RR.cov_model(R, "ewma", 0.94, 1e-6), c["ewma_0.94_ridge1e-6"])))
    S, d = RR.cov_lw_identity(R); sk, skd = ledoit_wolf(R)
    upd("m1_lw_identity", max(rel(S, c["lw_identity"]), abs(d - c["lw_identity_delta"])))
    upd("sklearn_lw_identity", max(rel(S, sk), abs(d - skd)))
    S, d = RR.cov_lw_cc(R); upd("m1_lw_cc", max(rel(S, c["lw_cc"]), abs(d - c["lw_cc_delta"])))
    upd("m1_rmt_clip", rel(RR.cov_model(R, "rmt_clip"), c["rmt_clip"]))
m2 = json.loads((FX / "var_models.json").read_text())
R2 = np.array(m2["forecast_returns"]); W2 = np.array(m2["forecast_weights_matrix"])
for c in m2["forecast"]:
    W = np.full(6, 1 / 6) if c["weights"] == "constant" else W2[:R2.shape[0] - c["window"]]
    f = RR.forecast(R2, W, c["window"], c["type"], c["method"], c["level"], c.get("lambda", 0.94), c.get("ridge", 0.0))
    upd("m2_forecast", max(rel(f["var"], c["var"]), rel(f["realised"], c["realised"])))
    assert f["exception"] == c["exception"] and f["index"] == c["index"]
m3 = json.loads((FX / "backtests.json").read_text())
for nm, c in m3["cases"].items():
    b = RR.backtest_det(c["exceptions"], c["level"])
    for k in ("kupiec_lr", "kupiec_p_exact", "lr_ind", "lr_cc"):
        upd("m3_" + k, abs(b[k] - c[k]) / max(1.0, abs(c[k])))
    assert (b["x"], b["n00"], b["n01"], b["n10"], b["n11"]) == (c["x"], c["n00"], c["n01"], c["n10"], c["n11"])
    assert (b["cesr_exceptions"], b["cesr_breach"], b["basel_zone"], b["basel_plus_factor"]) == \
           (c["cesr_exceptions_last250"], c["cesr_breach"], c["basel_zone"], c["basel_plus_factor"]), nm
assert max(oc.values()) < 1e-10, oc

def mc_ref(I, level, rng):
    """Same definition as DESIGN.md M3: n_sim Bernoulli(p) for LR_cc, then Bernoulli(x/n) for LR_ind; +1 rule."""
    I = np.asarray(I, bool); n = len(I); x = int(I.sum()); p = 1 - level; b = RR.backtest_det(I, level)
    def counts(prob, m):
        S = rng.random((m, n)) < prob; a, c = S[:, :-1], S[:, 1:]
        return S.sum(1), np.sum(~a & ~c, 1), np.sum(~a & c, 1), np.sum(a & ~c, 1), np.sum(a & c, 1)
    ge_cc = ge_ind = 0
    for _ in range(N_REF // CHUNK):
        xs, n00, n01, n10, n11 = counts(p, CHUNK)
        ge_cc += int(np.sum(RR.lr_uc(xs, n, p) + RR.lr_ind(n00, n01, n10, n11) >= b["lr_cc"] - 1e-12))
    if 0 < x < n:
        for _ in range(N_REF // CHUNK):
            _, n00, n01, n10, n11 = counts(x / n, CHUNK)
            ge_ind += int(np.sum(RR.lr_ind(n00, n01, n10, n11) >= b["lr_ind"] - 1e-12))
        p_ind = (1 + ge_ind) / (N_REF + 1)
    else:
        p_ind = None
    return (1 + ge_cc) / (N_REF + 1), p_ind

# MC code checked against the M3 references (independent seed): within 4 SE of both 200,000-draw estimates
rng_chk = np.random.default_rng(99)
for nm in ("iid_3pct_n250", "markov_n500", "iid_5pct_n97_level95", "n249"):
    c = m3["cases"][nm]; pc, pi = mc_ref(c["exceptions"], c["level"], rng_chk)
    se = lambda r: np.sqrt(2 * r * (1 - r) / N_REF)
    assert abs(pc - c["p_cc_mc_ref"]) <= 4 * se(c["p_cc_mc_ref"]) + 2 / N_REF, (nm, pc, c["p_cc_mc_ref"])
    assert abs(pi - c["p_ind_mc_ref"]) <= 4 * se(c["p_ind_mc_ref"]) + 2 / N_REF, (nm, pi, c["p_ind_mc_ref"])
    oc["m3_mc_" + nm] = [pc, c["p_cc_mc_ref"], pi, c["p_ind_mc_ref"]]

# qloss against the independent max-form on random data with exact ties
rng_q = np.random.default_rng(5)
r = np.round(rng_q.normal(0, 0.01, 400), 3); v = np.round(np.abs(rng_q.normal(0.015, 0.005, 400)), 3)
for lev in (0.9, 0.95, 0.99):
    upd("qloss_vs_maxform", abs(RR.qloss(r, v, r < -v, lev) - RR.qloss_oracle(r, v, lev)) / RR.qloss_oracle(r, v, lev))
assert oc["qloss_vs_maxform"] < 1e-13

# ---------- 2. data (synthetic) ----------
def t_returns(rng, T, N, df, rho, sd_path, drift=0.0002):
    C = np.linalg.cholesky((1 - rho) * np.eye(N) + rho)
    e = rng.standard_t(df, (T, N)) / np.sqrt(df / (df - 2))
    return (e @ C.T) * sd_path[:, None] + drift

rngA = np.random.default_rng(526)
# volatility ramps from 0.8% to 1.6% over rows 301-400 (an abrupt doubling made every model breach; this design was the
# first, in a fixed candidate order, to pass the guards below)
sdA = np.r_[np.full(300, 0.008), np.linspace(0.008, 0.016, 100), np.full(200, 0.016)]
RA = t_returns(rngA, 600, 5, 6, 0.4, sdA)
wA = np.array([0.30, 0.25, 0.20, 0.15, 0.10])
rngB = np.random.default_rng(527)
RB = t_returns(rngB, 400, 4, 5, 0.3, np.full(400, 0.01) * np.r_[np.ones(200), np.linspace(1, 1.8, 200)])
WB = rngB.dirichlet(np.ones(4), 400 - 125)
cases = {
    "A_regime_99": {"returns": RA, "weights": wA, "window": 250, "level": 0.99, "models_form": "character",
                    "models": ["sample", "ewma", "lw_identity", "lw_cc", "rmt_clip", "historical"]},
    "B_matrix_95": {"returns": RB, "weights": WB, "window": 125, "level": 0.95, "models_form": "list",
                    "models": {"ewma97": {"method": "ewma", "lambda": 0.97},
                               "lwcc_ridge": {"type": "parametric", "method": "lw_cc", "ridge": 1e-6},
                               "hist": {"type": "historical"},
                               "sample": {"method": "sample"}}},
    "C_short_99": {"returns": RA, "weights": wA, "window": 390, "level": 0.99, "models_form": "character",
                   "models": ["ewma", "lw_identity", "historical"]},
}

out = {"generator": "tools/fixtures/gen_m5_report.py",
       "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "sha256_reference": hashlib.sha256((HERE / "report_ref.py").read_bytes()).hexdigest(),
       "versions": {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__, "sklearn": sklearn.__version__},
       "n_ref": N_REF, "oracle_checks": oc, "cases": {}}
mc_rng = np.random.default_rng(SEED_REF)
COLS = ["model", "type", "method", "lambda", "ridge", "n", "exceptions", "expected", "rate", "mean_var", "qloss",
        "kupiec_lr", "kupiec_p_exact", "lr_ind", "lr_cc", "cesr_exceptions", "cesr_breach", "basel_zone", "basel_plus_factor"]
guards = {}
for cname, cs in cases.items():
    R, W, win, lev = cs["returns"], cs["weights"], cs["window"], cs["level"]
    specs = {m: ({"type": "historical"} if m == "historical" else {"method": m}) for m in cs["models"]} \
        if cs["models_form"] == "character" else cs["models"]
    rows, fcs, mcs = [], {}, {}
    for name, spec in specs.items():
        row, f = RR.report_row(R, W, win, lev, name, spec)
        assert abs(row["qloss"] - RR.qloss_oracle(f["realised"], f["var"], lev)) <= 1e-13 * row["qloss"]
        margin = float(np.min(np.abs(np.array(f["realised"]) + np.array(f["var"]))))
        assert margin > 1e-9, (cname, name, margin)                       # no near-ties between R and Python
        if spec.get("type") == "historical":
            npk = win * round(1 - lev, 12); assert abs(npk - round(npk)) > 1e-6, (cname, npk)   # type-1 quantile fuzz-safe
        guards[f"{cname}/{name}"] = {"min_abs_realised_plus_var": margin,
                                     "exceptions_before_last250": int(sum(f["exception"][:-250])) if len(f["exception"]) >= 250 else None}
        rows.append(row); fcs[name] = f
        pc, pi = mc_ref(f["exception"], lev, mc_rng); mcs[name] = {"p_cc_mc_ref": pc, "p_ind_mc_ref": pi}
    out["cases"][cname] = {"returns": R.tolist(), "weights": W.tolist(), "window": win, "level": lev,
                           "models_form": cs["models_form"], "models": cs["models"],
                           "summary": {k: [r[k] for r in rows] for k in COLS}, "forecasts": fcs, "mc_ref": mcs}

# design guards fixed before generation: case A must separate models on CESR, have a pre-window exception
# (so a cesr-from-total mutant is visible) and give different qloss winners than exception counts would suggest
A = out["cases"]["A_regime_99"]["summary"]
assert any(A["cesr_breach"]) and not all(A["cesr_breach"]), A["cesr_breach"]
assert any(g["exceptions_before_last250"] for k, g in guards.items() if k.startswith("A_")), guards
assert len(set(A["basel_zone"])) >= 2, A["basel_zone"]
out["guards"] = guards
OUT.write_text(json.dumps(out))
for cname, c in out["cases"].items():
    s = c["summary"]
    print(cname)
    for i, m in enumerate(s["model"]):
        print(f"  {m:11s} x={s['exceptions'][i]:3d}/{s['expected'][i]:6.2f} pK={s['kupiec_p_exact'][i]:.4f} LRcc={s['lr_cc'][i]:7.3f} "
              f"pcc_ref={c['mc_ref'][m]['p_cc_mc_ref']:.4f} cesr={s['cesr_exceptions'][i]} {s['basel_zone'][i]} "
              f"meanVaR={s['mean_var'][i]:.5f} qloss={s['qloss'][i]:.6e}")
print("oracle max:", max(v for v in oc.values() if isinstance(v, float)))
