"""gen_m3_backtest.py -- expected values for riskbench M3 (VaR backtests).
Kupiec LR from h2_riskmodel.kupiec and Christoffersen LR from explore.christoffersen_lr (Tesi_Trading, validated in the
pre-registered study and its exploratory analysis). Exact Kupiec p-value by enumeration of the binomial. Monte Carlo
reference p-values for LR_ind and LR_cc from 200,000 simulated sequences (vectorised, checked against the scalar LR).
Basel zones from BCBS (1996), CESR flag from CESR/10-788. Run: python gen_m3_backtest.py <Tesi_Trading> <out.json>"""
import sys, json, hashlib
from pathlib import Path
import numpy as np
from scipy import stats
TESI = Path(sys.argv[1]); OUT = Path(sys.argv[2])
sys.path.insert(0, str(TESI / "python_scripts")); sys.path.insert(0, str(TESI / "results/replication/exploratory"))
import h2_riskmodel as H
import explore as EX
N_REF, SEED_REF = 200_000, 20261125

def lr_uc_vec(x, n, p):
    ph = x / n
    ll0 = (n - x) * np.log(1 - p) + x * np.log(p)
    with np.errstate(divide="ignore", invalid="ignore"):
        ll1 = np.where(ph < 1, (n - x) * np.log(np.where(ph < 1, 1 - ph, 1.0)), 0.0) + np.where(x > 0, x * np.log(np.where(x > 0, ph, 1.0)), 0.0)
    return -2 * (ll0 - ll1)

def xlogy(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(a > 0, a * np.log(np.where(a > 0, b, 1.0)), 0.0)

def lr_ind_vec(I):
    a, b = I[:, :-1], I[:, 1:]; T = I.shape[1]
    n00 = np.sum((a == 0) & (b == 0), 1); n01 = np.sum((a == 0) & (b == 1), 1)
    n10 = np.sum((a == 1) & (b == 0), 1); n11 = np.sum((a == 1) & (b == 1), 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p01 = np.where(n00 + n01 > 0, n01 / np.maximum(n00 + n01, 1), 0.0); p11 = np.where(n10 + n11 > 0, n11 / np.maximum(n10 + n11, 1), 0.0)
    pi = (n01 + n11) / (T - 1)
    l0 = xlogy(n00 + n10, 1 - pi) + xlogy(n01 + n11, pi)
    l1 = xlogy(n00, 1 - p01) + xlogy(n01, p01) + xlogy(n10, 1 - p11) + xlogy(n11, p11)
    out = -2 * (l0 - l1)
    return np.where((n01 + n11 == 0) | (n00 + n10 == 0), 0.0, out)

def p_exact_uc(x, n, p):
    lr_obs = lr_uc_vec(np.array(x, float), n, p); ks = np.arange(n + 1)
    return float(stats.binom.pmf(ks, n, p)[lr_uc_vec(ks.astype(float), n, p) >= lr_obs - 1e-12].sum())

def mc_ref(I, p, rng):
    n = len(I); x = int(I.sum()); o = EX.christoffersen_lr(I, p)
    S = (rng.random((N_REF, n)) < p).astype(int)
    lr_cc_s = lr_uc_vec(S.sum(1).astype(float), n, p) + lr_ind_vec(S)
    p_cc = (1 + np.sum(lr_cc_s >= o["lr_cc"] - 1e-12)) / (N_REF + 1)
    if 0 < x < n:
        S2 = (rng.random((N_REF, n)) < x / n).astype(int)
        p_ind = (1 + np.sum(lr_ind_vec(S2) >= o["lr_ind"] - 1e-12)) / (N_REF + 1)
    else:
        p_ind = None
    # vectorised LR must equal the validated scalar LR on a sample of rows
    for j in range(200):
        s = EX.christoffersen_lr(S[j], p); assert abs(s["lr_cc"] - lr_cc_s[j]) < 1e-9, (s, lr_cc_s[j])
    return float(p_cc), (None if p_ind is None else float(p_ind))

def basel(c):
    if c <= 4: return "green", 0.0
    if c >= 10: return "red", 1.0
    return "yellow", {5: 0.40, 6: 0.50, 7: 0.65, 8: 0.75, 9: 0.85}[c]

def markov(rng, n, p01, p11):
    I = np.zeros(n, int); s = 0
    for t in range(n):
        s = int(rng.random() < (p11 if s else p01)); I[t] = s
    return I

rng = np.random.default_rng(7)
def exact_count(n, k, seed):  # exactly k exceptions among the last 250 of n, positions random
    r = np.random.default_rng(seed); I = np.zeros(n, int); I[n - 250 + r.choice(250, k, replace=False)] = 1; return I
cases = {"iid_1pct_n250": ((rng.random(250) < 0.01).astype(int), 0.99), "iid_3pct_n250": ((rng.random(250) < 0.03).astype(int), 0.99),
         "iid_5pct_n97_level95": ((rng.random(97) < 0.05).astype(int), 0.95), "markov_n500": (markov(rng, 500, 0.008, 0.3), 0.99),
         "zeros_n250": (np.zeros(250, int), 0.99), "ones_n20_level95": (np.ones(20, int), 0.95),
         "single_first_n100_level95": (np.r_[1, np.zeros(99, int)], 0.95), "single_last_n100_level95": (np.r_[np.zeros(99, int), 1], 0.95),
         "n300_hits_early": (np.r_[(np.arange(50) % 7 == 0).astype(int), np.zeros(248, int), 1, 0], 0.99),
         "n249": ((rng.random(249) < 0.02).astype(int), 0.99),
         "last250_exactly4": (exact_count(250, 4, 1), 0.99), "last250_exactly5": (exact_count(250, 5, 2), 0.99),
         "last250_exactly9": (exact_count(260, 9, 3), 0.99), "last250_exactly10": (exact_count(250, 10, 4), 0.99),
         "clustered_extreme_n250": (np.r_[np.zeros(120, int), np.ones(10, int), np.zeros(120, int)], 0.99),
         "iid_5pct_n260_level95": ((np.random.default_rng(8).random(260) < 0.05).astype(int), 0.95)}
out = {"generator": "tools/fixtures/gen_m3_backtest.py", "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "n_ref": N_REF, "cases": {}}
mc_rng = np.random.default_rng(SEED_REF)
for name, (I, level) in cases.items():
    p = 1 - level; n = len(I); x = int(I.sum()); k = H.kupiec(I, p); c = EX.christoffersen_lr(I, p)
    assert abs(k["lr"] - c["lr_uc"]) < 1e-12
    p_cc, p_ind = mc_ref(I, p, mc_rng)
    applicable = abs(level - 0.99) < 1e-12 and n >= 250
    last = int(I[-250:].sum()) if applicable else None
    z = basel(last) if applicable else (None, None)
    out["cases"][name] = {"exceptions": I.astype(bool).tolist(), "level": level, "n": n, "x": x, "rate": x / n, "expected": n * p,
        "kupiec_lr": k["lr"], "kupiec_p_asymptotic": k["p"], "kupiec_p_exact": p_exact_uc(x, n, p),
        "n00": c["n00"], "n01": c["n01"], "n10": c["n10"], "n11": c["n11"], "lr_ind": c["lr_ind"], "lr_cc": c["lr_cc"],
        "p_ind_asymptotic": float(stats.chi2.sf(c["lr_ind"], 1)), "p_cc_asymptotic": float(stats.chi2.sf(c["lr_cc"], 2)),
        "p_ind_mc_ref": p_ind, "p_cc_mc_ref": p_cc, "cesr_exceptions_last250": last, "cesr_breach": (last > 4) if applicable else None,
        "basel_zone": z[0], "basel_plus_factor": z[1]}
OUT.write_text(json.dumps(out))
for nm, c in out["cases"].items():
    print(f"{nm:28s} n={c['n']:3d} x={c['x']:3d} LRuc={c['kupiec_lr']:8.3f} pex={c['kupiec_p_exact']:.4f} LRind={c['lr_ind']:7.3f} pind={c['p_ind_mc_ref']} pcc={c['p_cc_mc_ref']:.5f} last250={c['cesr_exceptions_last250']} {c['basel_zone']}")
