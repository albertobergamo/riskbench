"""gen_m4_ucits.py -- expected values for riskbench M4 (exact UCITS 5/10/40 minimum-variance portfolio).
Reference: tools/fixtures/ucits_ref.py (issuer-level branch-and-bound). Validation recorded at original generation
(instances and scripts not in the repo; see AUDIT C7): against
(a) the asset-level branch-and-bound of the Tesi_Trading study (one asset per issuer), (b) brute force over every
admissible set of large issuers (16-18 issuers, with and without per-asset caps), (c) SCIP on the same support.
Synthetic covariances only. Run: python gen_m4_ucits.py <out.json>
Environment of the current fixture (3 December 2026): Python 3.13.2, numpy 2.5.5, quadprog 0.1.14.
Root cause of the wrong tight_16issuers_0 in the earlier fixture: ucits_ref.py dropped a node whenever quadprog
raised on it (_qp returned None, _node returned None, the loop treated the node as infeasible), and on exactly tight
budgets quadprog rejects feasible relaxations ("constraints are inconsistent"), so the optimal child was lost -- the
same defect as riskbench's ucits_gmv() (AUDIT O7). Fix: _node retries once with the inequalities widened to 1e-10."""
import sys, json, hashlib
from pathlib import Path
import numpy as np, quadprog
sys.path.insert(0, str(Path(__file__).resolve().parent)); import ucits_ref as U
OUT = Path(sys.argv[1]); rng = np.random.default_rng(404)

def cov_factor(n, T=40, k=3, ridge=1e-6):
    B = rng.normal(0, 1, (n, k)); f = rng.normal(0, 0.02, (T, k)); vol = rng.uniform(0.004, 0.04, n)
    X = f @ B.T * 0.5 + rng.normal(0, 1, (T, n)) * vol
    return np.cov(X, rowvar=False) + ridge * np.eye(n)

def capped_gmv(S, iss, up, max_):
    labels = list(dict.fromkeys(iss)); n = len(iss); A = np.array([[1.0 if iss[i] == g else 0 for i in range(n)] for g in labels])
    Ss = S / np.mean(np.diag(S)); C = [np.ones(n)]; b = [1.0]
    for i in range(n):
        e = np.zeros(n); e[i] = 1; C.append(e); b.append(0); e = np.zeros(n); e[i] = -1; C.append(e); b.append(-up[i])
    for g in range(len(labels)): C.append(-A[g]); b.append(-max_)
    x = quadprog.solve_qp(2 * Ss, np.zeros(n), np.array(C).T, np.array(b), meq=1)[0]; return x, A

def case(S, iss, up, single=0.05, max_=0.10, aggregate=0.40):
    iss = [f"I{g}" for g in iss]; d = {"sigma": S.tolist(), "issuers": iss, "upper": list(map(float, up)), "single": single, "max": max_,
                                      "aggregate": aggregate}
    try:
        w, info = U.ucits_gmv(S, iss, up, single, max_, aggregate)
    except ValueError:
        d["infeasible"] = True; return d
    x, A = capped_gmv(S, iss, up, max_); ex = A @ x
    d.update({"infeasible": False, "weights": w.tolist(), "objective": float(w @ S @ w),
              "exposures": dict(zip(info["issuers"], map(float, info["exposures"]))),
              "binding": bool(ex[ex > single + 1e-9].sum() > aggregate + 1e-9)})
    return d

cases = {}
for k in range(4):
    up = np.ones(32); up[-2:] = 0.05; cases[f"singleton_n32_{k}"] = case(cov_factor(32), list(range(32)), up)
for k in range(3):
    iss = [1, 1, 1, 2, 2] + list(range(3, 18)); cases[f"grouped_n20_17issuers_{k}"] = case(cov_factor(20), iss, np.ones(20))
for k in range(2):
    iss = list(range(16)) + list(rng.integers(0, 16, 4)); cases[f"tight_16issuers_{k}"] = case(cov_factor(20), iss, np.ones(20))
for k in range(2):
    iss = list(range(20)) + list(rng.integers(0, 20, 4)); up = np.ones(24); up[rng.choice(24, 4, replace=False)] = 0.03
    cases[f"asset_caps_{k}"] = case(cov_factor(24), iss, up)
D = np.diag(rng.uniform(0.9, 1.1, 30)); N_ = rng.normal(size=(30, 30)) * 0.02
cases["nonbinding_n30"] = case((D + N_ @ N_.T) * 1e-3, list(range(30)), np.ones(30))
cases["custom_thresholds_n30"] = case(cov_factor(30), list(range(30)), np.ones(30), single=0.04, max_=0.08, aggregate=0.35)
cases["infeasible_15issuers"] = case(cov_factor(18), list(range(15)) + [0, 1, 2], np.ones(18))
assert not cases["nonbinding_n30"]["binding"] and cases["infeasible_15issuers"]["infeasible"]
# compliance checks on given weights (exposure exactly at 5% is NOT above 5%)
comp = []
for w, iss in [(np.r_[np.full(4, 0.10), np.full(12, 0.05)], list(range(16))),
               (np.r_[np.full(5, 0.10), np.full(10, 0.05)], list(range(15))),
               (np.r_[0.11, np.full(17, 0.89 / 17)], list(range(18))),
               (np.r_[0.06, 0.06, np.full(22, 0.88 / 22)], [0, 0] + list(range(1, 23)))]:
    labels = list(dict.fromkeys(iss)); e = np.array([w[[i for i in range(len(iss)) if iss[i] == g]].sum() for g in labels])
    comp.append({"weights": w.tolist(), "issuers": [f"I{g}" for g in iss], "exposures": dict(zip([f"I{g}" for g in labels], map(float, e))),
                 "large_share": float(e[e > 0.05 + 1e-9].sum()), "max_exposure": float(e.max()),
                 "compliant": bool(e.max() <= 0.10 + 1e-9 and e[e > 0.05 + 1e-9].sum() <= 0.40 + 1e-9)})
out = {"generator": "tools/fixtures/gen_m4_ucits.py", "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "sha256_reference": hashlib.sha256((Path(__file__).resolve().parent / "ucits_ref.py").read_bytes()).hexdigest(),
       "cases": cases, "compliance": comp}
OUT.write_text(json.dumps(out))
for k, c in cases.items(): print(f"{k:24s} infeasible={c['infeasible']} binding={c.get('binding')} obj={c.get('objective')}")
for c in comp: print("compliance", c["compliant"], round(c["large_share"], 6), round(c["max_exposure"], 6))
