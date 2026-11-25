"""gen_m1_cov.py -- expected values for riskbench M1 (covariance models).
Reference implementations: cov_estimators.py and ref_covCor.py from the Tesi_Trading repository (locked, validated in the
pre-registered H2 study), cross-checked against independent oracles: scikit-learn ledoit_wolf (identity target) and the
authors' covCor (constant-correlation target). Synthetic data only. Run with numpy 2.4.2 / scipy 1.17.1 / scikit-learn 1.9.1."""
import sys, json, hashlib
from pathlib import Path
import numpy as np
TESI = Path(sys.argv[1]); OUT = Path(sys.argv[2])
sys.path.insert(0, str(TESI / "python_scripts")); sys.path.insert(0, str(TESI / "checks"))
import cov_estimators as CE
from ref_covCor import covCor
from sklearn.covariance import ledoit_wolf

def factor_returns(rng, T, N, k=3, df=None, rho_scale=1.0):
    B = rng.normal(0, 0.6 * rho_scale, (N, k)); f = rng.normal(0, 0.02, (T, k))
    e = rng.standard_t(df, (T, N)) * 0.01 / np.sqrt(df / (df - 2)) if df else rng.normal(0, 0.01, (T, N))
    return f @ B.T + e + rng.normal(0.001, 0.0005, N)

def rmt_edge_probe(rng, T, N):
    """Constructed so that one correlation eigenvalue lies between the edges (1+sqrt(N/T))^2 and (1+sqrt(N/(T-1)))^2."""
    f = rng.normal(0, 1, (T, 2)); B = rng.normal(0, rng.uniform(0.2, 0.6), (N, 2)); return (f @ B.T + rng.normal(0, 1, (T, N))) * 0.01

CASES = {"T26_N32_normal": (1, 26, 32, None, 1.0), "T52_N32_t5": (2, 52, 32, 5, 1.0), "T104_N32_normal": (3, 104, 32, None, 1.0),
         "T250_N10_t4": (4, 250, 10, 4, 1.0), "T60_N12_highcorr": (5, 60, 12, None, 4.0), "T10_N2": (6, 10, 2, None, 1.0)}

def lw_identity(R):
    """Ledoit-Wolf (2004a) towards a scaled identity on the 1/T sample covariance, as in ucitsfolio::cov_estimate."""
    x = R - R.mean(0); T, p = x.shape; s = x.T @ x / T; m = np.trace(s) / p
    d2 = np.sum((s - m * np.eye(p)) ** 2) / p
    b2bar = sum(np.sum((np.outer(xt, xt) - s) ** 2) for xt in x) / T ** 2 / p
    b2 = min(b2bar, d2); delta = b2 / d2
    return delta * m * np.eye(p) + (1 - delta) * s, delta

out = {"generator": "tools/fixtures/gen_m1_cov.py", "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "versions": {"numpy": np.__version__}, "cases": {}}
worst = {}
CASES["T40_N20_rmt_edge_probe"] = (116, 40, 20, "probe", None)
for name, (seed, T, N, df, rs) in CASES.items():
    R = rmt_edge_probe(np.random.default_rng(seed), T, N) if df == "probe" else factor_returns(np.random.default_rng(seed), T, N, df=df, rho_scale=rs)
    lwi, di = lw_identity(R); sk, sk_shrink = ledoit_wolf(R)
    lwc, dc = CE.lw_cc(R, return_delta=True); import pandas as pd; ref = np.asarray(covCor(pd.DataFrame(R)))
    worst[name] = {"lw_identity_vs_sklearn": float(np.max(np.abs(lwi - sk)) / np.max(np.abs(sk))),
                   "lw_identity_delta_vs_sklearn": abs(di - sk_shrink),
                   "lw_cc_vs_covCor": float(np.max(np.abs(lwc - ref)) / np.max(np.abs(ref)))}
    out["cases"][name] = {
        "returns": R.tolist(),
        "sample": CE.sample_ridge(R, ridge=0.0).tolist(), "sample_ridge1e-6": CE.sample_ridge(R).tolist(),
        "ewma_0.94": CE.ewma_ridge(R, ridge=0.0).tolist(), "ewma_0.94_ridge1e-6": CE.ewma_ridge(R).tolist(),
        "ewma_0.97": CE.ewma_ridge(R, lam=0.97, ridge=0.0).tolist(),
        "lw_identity": lwi.tolist(), "lw_identity_delta": float(di),
        "lw_cc": lwc.tolist(), "lw_cc_delta": float(dc),
        "rmt_clip": CE.rmt_clip(R).tolist()}
ev = np.linalg.eigvalsh(np.corrcoef(np.array(out["cases"]["T40_N20_rmt_edge_probe"]["returns"]), rowvar=False))
e1, e2 = (1 + np.sqrt(20 / 40)) ** 2, (1 + np.sqrt(20 / 39)) ** 2
assert np.any((ev > e1) & (ev < e2)), "probe case lost its eigenvalue between the edges"
out["oracle_checks"] = worst
OUT.write_text(json.dumps(out))
print(json.dumps(worst, indent=1))
