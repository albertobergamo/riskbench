"""gen_m2_var.py -- expected values for riskbench M2 (VaR, ES, rolling forecasts).
Parametric VaR/ES use scipy.stats.norm; historical VaR/ES use numpy's inverted-CDF quantile (= R type 1); rolling
forecasts use the covariance references of M1 (cov_estimators.py, validated in the pre-registered study) with an explicit
loop. Synthetic data only. Run: python gen_m2_var.py <Tesi_Trading> <out.json>"""
import sys, json, hashlib
from pathlib import Path
import numpy as np
from scipy.stats import norm
TESI = Path(sys.argv[1]); OUT = Path(sys.argv[2])
sys.path.insert(0, str(TESI / "python_scripts"))
import cov_estimators as CE

def lw_identity(R):
    x = R - R.mean(0); T, p = x.shape; s = x.T @ x / T; m = np.trace(s) / p
    d2 = np.sum((s - m * np.eye(p)) ** 2) / p
    if d2 == 0: return s
    b2bar = sum(np.sum((np.outer(xt, xt) - s) ** 2) for xt in x) / T ** 2 / p
    d = min(b2bar, d2) / d2; return d * m * np.eye(p) + (1 - d) * s

def cov(R, method, lam=0.94, ridge=0.0):
    f = {"sample": lambda R: CE.sample_ridge(R, ridge=0.0), "ewma": lambda R: CE.ewma_ridge(R, lam=lam, ridge=0.0),
         "lw_identity": lw_identity, "lw_cc": CE.lw_cc, "rmt_clip": CE.rmt_clip}[method]
    return f(R) + ridge * np.eye(R.shape[1])

def var_par(S, w, level, h=1.0, mu=None):
    m = 0.0 if mu is None else float(w @ mu); s = np.sqrt(w @ S @ w)
    return norm.ppf(level) * s * np.sqrt(h) - h * m

def es_par(S, w, level, h=1.0, mu=None):
    m = 0.0 if mu is None else float(w @ mu); s = np.sqrt(w @ S @ w)
    return s * np.sqrt(h) * norm.pdf(norm.ppf(level)) / (1 - level) - h * m

def var_hist(r, level):
    return -float(np.quantile(r, round(1 - level, 12), method="inverted_cdf"))

def es_hist(r, level):
    q = -var_hist(r, level); return -float(np.mean(r[r <= q]))

def forecast(R, W, window, method, level, typ, lam=0.94, ridge=0.0):
    T = len(R); out = {"index": [], "realised": [], "var": [], "exception": []}
    for k in range(T - window):
        t = window + k; w = W[k] if W.ndim == 2 else W; hist = R[t - window:t]
        v = var_par(cov(hist, method, lam, ridge), w, level) if typ == "parametric" else var_hist(hist @ w, level)
        r = float(R[t] @ w); out["index"].append(t + 1); out["realised"].append(r); out["var"].append(float(v))
        out["exception"].append(bool(r < -v))
    return out

rng = np.random.default_rng(2026)
res = {"generator": "tools/fixtures/gen_m2_var.py", "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
# 1. point VaR / ES, parametric
par = []
for i in range(6):
    N = [2, 5, 10, 32, 3, 8][i]; A = rng.normal(0, 0.01, (60, N)); S = np.cov(A, rowvar=False)
    w = rng.dirichlet(np.ones(N)); mu = rng.normal(0.0005, 0.0005, N) if i % 2 else None
    for level in (0.95, 0.975, 0.99):
        for h in (1, 10, 20):
            par.append({"sigma": S.tolist(), "weights": w.tolist(), "mu": None if mu is None else mu.tolist(), "level": level,
                        "horizon": h, "var": var_par(S, w, level, h, mu), "es": es_par(S, w, level, h, mu)})
res["parametric"] = par
# 2. point VaR / ES, historical (includes ties and tiny samples)
hist = []
vectors = [rng.normal(0, 0.01, 250), rng.standard_t(3, 500) * 0.01, np.round(rng.normal(0, 0.01, 120), 3),
           np.array([-0.05, -0.02, -0.02, -0.02, 0.01, 0.03]), np.array([0.01]), -(np.arange(1, 101)) / 100]
for r in vectors:
    for level in (0.9, 0.95, 0.975, 0.99):
        hist.append({"returns": r.tolist(), "level": level, "var": var_hist(r, level), "es": es_hist(r, level)})
res["historical"] = hist
# 3. rolling forecasts
R = rng.standard_t(5, (150, 6)) * 0.01 @ np.linalg.cholesky(0.5 * np.eye(6) + 0.5).T + 0.0003
Wm = rng.dirichlet(np.ones(6), 150)
fc = []
for window in (26, 52):
    for method in ("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip"):
        for level in (0.95, 0.99):
            fc.append({"window": window, "method": method, "level": level, "type": "parametric", "weights": "constant",
                       **forecast(R, np.full(6, 1 / 6), window, method, level, "parametric")})
    fc.append({"window": window, "method": "ewma", "level": 0.99, "type": "parametric", "weights": "matrix",
               **forecast(R, Wm[:150 - window], window, "ewma", 0.99, "parametric")})
    fc.append({"window": window, "method": "lw_cc", "level": 0.99, "type": "parametric", "weights": "constant", "ridge": 1e-6,
               **forecast(R, np.full(6, 1 / 6), window, "lw_cc", 0.99, "parametric", ridge=1e-6)})
    fc.append({"window": window, "method": "ewma", "level": 0.99, "type": "parametric", "weights": "constant", "lambda": 0.97,
               **forecast(R, np.full(6, 1 / 6), window, "ewma", 0.99, "parametric", lam=0.97)})
    for level in (0.95, 0.99):
        fc.append({"window": window, "method": None, "level": level, "type": "historical", "weights": "constant",
                   **forecast(R, np.full(6, 1 / 6), window, None, level, "historical")})
    fc.append({"window": window, "method": None, "level": 0.99, "type": "historical", "weights": "matrix",
               **forecast(R, Wm[:150 - window], window, None, 0.99, "historical")})
res["forecast_returns"] = R.tolist(); res["forecast_weights_matrix"] = Wm.tolist(); res["forecast"] = fc
OUT.write_text(json.dumps(res)); print("parametric", len(par), "historical", len(hist), "forecast", len(fc))
