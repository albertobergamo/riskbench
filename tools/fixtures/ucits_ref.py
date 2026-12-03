"""ucits_ref.py -- reference: exact minimum-variance portfolio under the UCITS 5/10/40 rule at ISSUER level.
min w'Sw s.t. sum w = 1, 0 <= w_i <= upper_i, issuer exposure e_g = sum_{i in g} w_i <= max_, and the sum of the
exposures above `single` is at most `aggregate`. Best-first branch-and-bound over which issuers may exceed `single`;
node relaxations are convex QPs solved exactly by quadprog on S scaled to unit mean variance (free issuers enter the
aggregate constraint through s_g >= e_g - single, a valid relaxation); the final weights solve the exact QP on the
support found. With one asset per issuer it reduces to the branch-and-bound validated in the Tesi_Trading study."""
import heapq
import numpy as np
import quadprog

EPS_S = 1e-10; TOL = 1e-9; MAX_NODES = 200000
SLACK = 1e-11   # node relaxations only (100x below TOL): quadprog declares exactly-tight feasible sets (e.g. 16 issuers) inconsistent without it

def _qp(S, C, b, meq, n, n_s):
    G = np.zeros((n + n_s, n + n_s)); G[:n, :n] = 2 * S; G[n:, n:] = EPS_S * np.eye(n_s)
    try:
        x = quadprog.solve_qp(G, np.zeros(n + n_s), np.array(C).T, np.array(b), meq=meq)[0]
    except ValueError:
        return None
    return x[:n]

def _node(S, upper, A, state, single, max_, aggregate):
    """A: G x n issuer incidence. state[g]: 0 small, 1 big, -1 free."""
    Gn, n = A.shape; ub_g = np.where(state == 0, single, max_) + SLACK
    if np.minimum(upper + SLACK, A.T @ ub_g).sum() < 1 - 1e-12 or ub_g.sum() < 1 - 1e-12:
        return None
    m = n + Gn; C = []; b = []
    C.append(np.r_[np.ones(n), np.zeros(Gn)]); b.append(1.0)
    for i in range(n):
        e = np.zeros(m); e[i] = 1; C.append(e); b.append(0.0)
        e = np.zeros(m); e[i] = -1; C.append(e); b.append(-(upper[i] + SLACK))
    for g in range(Gn):
        e = np.zeros(m); e[:n] = -A[g]; C.append(e); b.append(-ub_g[g])           # e_g <= ub_g (+ SLACK)
        e = np.zeros(m); e[n + g] = 1; C.append(e); b.append(0.0)                 # s_g >= 0
        if state[g] == -1:
            e = np.zeros(m); e[n + g] = 1; e[:n] = -A[g]; C.append(e); b.append(-single)   # s_g >= e_g - single
        else:
            e = np.zeros(m); e[n + g] = -1; C.append(e); b.append(0.0)           # s_g <= 0
    e = np.zeros(m); e[:n] = -(A[state == 1].sum(0) if np.any(state == 1) else 0); e[n:] = -(state == -1).astype(float)
    C.append(e); b.append(-(aggregate + SLACK))
    w = _qp(S, C, b, 1, n, Gn)
    if w is None:   # retry once widened to 1e-10: a failed solve is not proof of infeasibility (riskbench AUDIT O7)
        b = [bi - (1e-10 - SLACK) if ci @ ci > 0 and bi < 0 else bi for ci, bi in zip(C, b)]
        w = _qp(S, C, b, 1, n, Gn)
    return None if w is None else (w, float(w @ S @ w))

def big_share(e, single):
    return float(e[e > single + TOL].sum())

def _polish(S, upper, A, B, single, max_, aggregate, w_inc):
    Gn, n = A.shape; ub_g = np.where(B, max_, single); C = [np.ones(n)]; b = [1.0]
    for i in range(n):
        e = np.zeros(n); e[i] = 1; C.append(e); b.append(0.0); e = np.zeros(n); e[i] = -1; C.append(e); b.append(-upper[i])
    for g in range(Gn):
        C.append(-A[g].astype(float)); b.append(-ub_g[g])
    if B.any():
        C.append(-A[B].sum(0).astype(float)); b.append(-aggregate)
    try:
        return quadprog.solve_qp(2 * S, np.zeros(n), np.array(C).T, np.array(b), meq=1)[0]   # exact on the support
    except ValueError:
        return w_inc                                                                      # violation <= SLACK

def ucits_gmv(sigma, issuers=None, upper=1.0, single=0.05, max_=0.10, aggregate=0.40):
    S0 = np.asarray(sigma, float); n = len(S0)
    issuers = list(range(n)) if issuers is None else list(issuers)
    labels = list(dict.fromkeys(issuers)); A = np.array([[1.0 if issuers[i] == g else 0.0 for i in range(n)] for g in labels])
    upper = np.broadcast_to(np.asarray(upper, float), (n,)).copy()
    S = S0 / float(np.mean(np.diag(S0))); Gn = len(labels)
    cap_g = np.minimum(A @ upper, max_)
    root = np.where(cap_g <= single + 1e-15, 0, -1)
    r = _node(S, upper, A, root, single, max_, aggregate)
    if r is None:
        raise ValueError("infeasible")
    best_w, best_f = None, np.inf; heap = [(r[1], 0, root, r[0])]; cnt = 0; nodes = 0
    while heap:
        f, _, st, w = heapq.heappop(heap); nodes += 1
        if nodes > MAX_NODES: raise RuntimeError("too many nodes")
        if f >= best_f - 1e-13 * max(1.0, abs(best_f)): continue
        e = A @ w
        if big_share(e, single) <= aggregate + TOL and e.max() <= max_ + TOL:
            best_w, best_f = w, f; continue
        above = [g for g in range(Gn) if st[g] == -1 and e[g] > single + TOL]
        if not above:
            raise RuntimeError("numerical failure: infeasible relaxation point with no free issuer to branch on")
        g = max(above, key=lambda j: e[j])
        for v in (1, 0):
            ch = st.copy(); ch[g] = v; rr = _node(S, upper, A, ch, single, max_, aggregate)
            if rr is not None and rr[1] < best_f:
                cnt += 1; heapq.heappush(heap, (rr[1], cnt, ch, rr[0]))
    if best_w is None:
        raise ValueError("infeasible")
    B = (A @ best_w) > single + TOL
    w = _polish(S, upper, A, B, single, max_, aggregate, best_w)
    w = np.clip(w, 0, upper); w = w / w.sum()
    return w, {"nodes": nodes, "issuers": labels, "exposures": A @ w}
