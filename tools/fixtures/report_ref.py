"""report_ref.py -- self-contained Python reference for riskbench M5 (validation_report).
Written from DESIGN.md sections M1-M3 and M5 without importing Tesi_Trading; validated in gen_m5_report.py against the
M1, M2 and M3 fixtures (which come from the pre-registered study's references) and against scikit-learn's ledoit_wolf."""
import numpy as np
from scipy import stats

METHODS = ("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip")


# ---------- M1 covariance models ----------
def cov_sample(x):
    return np.cov(x, rowvar=False, ddof=1)


def cov_ewma(x, lam):
    T = x.shape[0]
    w = (1 - lam) * lam ** (T - np.arange(1, T + 1))
    w = w / w.sum()
    mu = w @ x
    xc = x - mu
    return (w[:, None] * xc).T @ xc


def cov_lw_identity(x):
    T, p = x.shape
    x = x - x.mean(0)
    s = x.T @ x / T
    m = np.trace(s) / p
    d2 = np.sum((s - m * np.eye(p)) ** 2) / p
    if d2 == 0:
        return s, 0.0
    b2bar = sum(np.sum((np.outer(xt, xt) - s) ** 2) for xt in x) / T ** 2 / p
    delta = min(b2bar, d2) / d2
    return delta * m * np.eye(p) + (1 - delta) * s, delta


def cov_lw_cc(x):
    """Ledoit-Wolf (2004b) constant-correlation shrinkage, authors' covCor with demeaning (n = T - 1)."""
    T, p = x.shape
    x = x - x.mean(0)
    n = T - 1
    s = x.T @ x / n
    v = np.diag(s)
    sv = np.sqrt(v)
    rbar = (np.sum(s / np.outer(sv, sv)) - p) / (p * (p - 1))
    F = rbar * np.outer(sv, sv)
    np.fill_diagonal(F, v)
    y = x ** 2
    phi_mat = y.T @ y / n - 2 * (x.T @ x) * s / n + s ** 2
    phi = phi_mat.sum()
    theta = (x ** 3).T @ x / n - v[:, None] * s
    np.fill_diagonal(theta, 0.0)
    rho = np.trace(phi_mat) + rbar * np.sum(np.outer(1 / sv, sv) * theta)
    gamma = np.sum((s - F) ** 2)
    delta = 1.0 if gamma == 0 else max(0.0, min(1.0, (phi - rho) / gamma / n))
    return delta * F + (1 - delta) * s, delta


def cov_rmt_clip(x):
    T, p = x.shape
    sd = x.std(0, ddof=1)
    vals, vecs = np.linalg.eigh(np.corrcoef(x, rowvar=False))
    edge = (1 + np.sqrt(p / T)) ** 2
    low = vals <= edge
    if low.any():
        vals = vals.copy()
        vals[low] = vals[low].mean()
    c = (vecs * vals) @ vecs.T
    d = np.sqrt(np.diag(c))
    c = c / np.outer(d, d)
    return c * np.outer(sd, sd)


def cov_model(x, method, lam=0.94, ridge=0.0):
    if method == "sample":
        S = cov_sample(x)
    elif method == "ewma":
        S = cov_ewma(x, lam)
    elif method == "lw_identity":
        S = cov_lw_identity(x)[0]
    elif method == "lw_cc":
        S = cov_lw_cc(x)[0]
    elif method == "rmt_clip":
        S = cov_rmt_clip(x)
    else:
        raise ValueError(method)
    S = S + ridge * np.eye(x.shape[1])
    return (S + S.T) / 2


# ---------- M2 VaR and rolling forecasts ----------
def var_par(S, w, level, h=1.0, mu=None):
    m = 0.0 if mu is None else float(w @ mu)
    return stats.norm.ppf(level) * np.sqrt(max(float(w @ S @ w), 0.0)) * np.sqrt(h) - h * m


def es_par(S, w, level, h=1.0, mu=None):
    m = 0.0 if mu is None else float(w @ mu)
    s = np.sqrt(max(float(w @ S @ w), 0.0))
    return s * np.sqrt(h) * stats.norm.pdf(stats.norm.ppf(level)) / (1 - level) - h * m


def var_hist(r, level):
    return -float(np.quantile(r, round(1 - level, 12), method="inverted_cdf"))


def es_hist(r, level):
    q = -var_hist(r, level)
    return -float(np.mean(r[r <= q]))


def forecast(R, W, window, typ, method, level, lam=0.94, ridge=0.0):
    """Returns 1-based index t, realised, var, exception (strict), exactly as DESIGN.md M2."""
    T = R.shape[0]
    K = T - window
    idx, real, var, exc = [], [], [], []
    for k in range(K):
        t0 = window + k                      # 0-based row of the forecast target
        w = W[k] if W.ndim == 2 else W
        hist = R[t0 - window:t0]
        if typ == "parametric":
            v = var_par(cov_model(hist, method, lam, ridge), w, level)
        else:
            v = var_hist(hist @ w, level)
        r = float(np.sum(R[t0] * w))
        idx.append(t0 + 1); real.append(r); var.append(float(v)); exc.append(bool(r < -v))
    return {"index": idx, "realised": real, "var": var, "exception": exc}


# ---------- M3 backtests (deterministic parts) ----------
def xlogy(a, b):
    a = np.asarray(a, float); b = np.broadcast_to(np.asarray(b, float), a.shape)
    out = np.zeros_like(a)
    nz = a != 0
    out[nz] = a[nz] * np.log(b[nz])
    return out


def lr_uc(x, n, p):
    x = np.asarray(x, float)
    return -2 * (xlogy(n - x, 1 - p) + xlogy(x, p) - xlogy(n - x, 1 - x / n) - xlogy(x, x / n))


def lr_ind(n00, n01, n10, n11):
    n00, n01, n10, n11 = (np.asarray(v, float) for v in (n00, n01, n10, n11))
    d0, d1 = n00 + n01, n10 + n11
    p01 = np.where(d0 > 0, n01 / np.maximum(d0, 1), 0.0)
    p11 = np.where(d1 > 0, n11 / np.maximum(d1, 1), 0.0)
    pi = (n01 + n11) / (d0 + d1)
    l0 = xlogy(n00 + n10, 1 - pi) + xlogy(n01 + n11, pi)
    l1 = xlogy(n00, 1 - p01) + xlogy(n01, p01) + xlogy(n10, 1 - p11) + xlogy(n11, p11)
    out = -2 * (l0 - l1)
    return np.where((n01 + n11 == 0) | (n00 + n10 == 0), 0.0, out)


def basel(c):
    if c <= 4:
        return "green", 0.0
    if c >= 10:
        return "red", 1.0
    return "yellow", {5: 0.40, 6: 0.50, 7: 0.65, 8: 0.75, 9: 0.85}[c]


def backtest_det(I, level):
    I = np.asarray(I, bool); n = len(I); x = int(I.sum()); p = 1 - level
    lu = float(lr_uc(x, n, p)); ks = np.arange(n + 1)
    p_exact = float(stats.binom.pmf(ks, n, p)[lr_uc(ks, n, p) >= lu - 1e-12].sum())
    a, b = I[:-1], I[1:]
    n00 = int(np.sum(~a & ~b)); n01 = int(np.sum(~a & b)); n10 = int(np.sum(a & ~b)); n11 = int(np.sum(a & b))
    li = float(lr_ind(n00, n01, n10, n11))
    out = {"n": n, "x": x, "rate": x / n, "expected": n * p, "kupiec_lr": lu,
           "kupiec_p_asymptotic": float(stats.chi2.sf(lu, 1)), "kupiec_p_exact": p_exact,
           "n00": n00, "n01": n01, "n10": n10, "n11": n11, "lr_ind": li, "lr_cc": lu + li,
           "p_ind_asymptotic": float(stats.chi2.sf(li, 1)), "p_cc_asymptotic": float(stats.chi2.sf(lu + li, 2))}
    if abs(level - 0.99) < 1e-12 and n >= 250:
        last = int(I[-250:].sum()); z = basel(last)
        out.update(cesr_exceptions=last, cesr_breach=last > 4, basel_zone=z[0], basel_plus_factor=z[1])
    else:
        out.update(cesr_exceptions=None, cesr_breach=None, basel_zone=None, basel_plus_factor=None)
    return out


# ---------- M5 ----------
def qloss(realised, var, exception, level):
    """Mean quantile (pinball) loss of the forecast quantile q = -VaR at alpha = 1 - level (DESIGN.md M5)."""
    r = np.asarray(realised); v = np.asarray(var); I = np.asarray(exception, float)
    return float(np.mean(((1 - level) - I) * (r + v)))


def qloss_oracle(realised, var, level):
    """Independent form: pinball loss max(alpha (r - q), (alpha - 1)(r - q)), q = -VaR."""
    a = 1 - level; u = np.asarray(realised) + np.asarray(var)
    return float(np.mean(np.maximum(a * u, (a - 1) * u)))


def report_row(R, W, window, level, name, spec):
    typ = spec.get("type", "parametric")
    method = spec.get("method") if typ == "parametric" else None
    lam = spec.get("lambda", 0.94); ridge = spec.get("ridge", 0.0)
    f = forecast(R, W, window, typ, method, level, lam, ridge)
    bt = backtest_det(f["exception"], level)
    row = {"model": name, "type": typ, "method": method,
           "lambda": (lam if method == "ewma" else None), "ridge": (ridge if typ == "parametric" else None),
           "n": bt["n"], "exceptions": bt["x"], "expected": bt["expected"], "rate": bt["rate"],
           "mean_var": float(np.mean(f["var"])), "qloss": qloss(f["realised"], f["var"], f["exception"], level),
           "kupiec_lr": bt["kupiec_lr"], "kupiec_p_exact": bt["kupiec_p_exact"],
           "lr_ind": bt["lr_ind"], "lr_cc": bt["lr_cc"],
           "cesr_exceptions": bt["cesr_exceptions"], "cesr_breach": bt["cesr_breach"],
           "basel_zone": bt["basel_zone"], "basel_plus_factor": bt["basel_plus_factor"]}
    return row, f
