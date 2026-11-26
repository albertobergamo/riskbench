"""gen_case_study.py -- reference results of the riskbench S1 case study (DESIGN.md section 7).
Reads inst/extdata/french_{us30,eu25}_daily.csv.gz and computes, with report_ref.py (validated against the M1-M3
fixtures) and ucits_ref.py (validated at M4), every number the article publishes: for each fund (equal weights and
the yearly UCITS 5/10/40 minimum-variance variant) and each of the six default models, the deterministic backtest
summary, the fixed views (episodes, calendar years, rolling CESR count, quantile-loss ranking) and the realised
volatility. Monte Carlo p-values are not reproduced here (the package's Monte Carlo is validated at M3, M5 and M7).
Run from the repository root: python tools/fixtures/gen_case_study.py <out.json>"""
import csv, gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import report_ref as RR
import ucits_ref as UR

ROOT = Path(".")
OUT = Path(sys.argv[1])
MODELS = ["sample", "ewma", "lw_identity", "lw_cc", "rmt_clip", "historical"]
LEVEL, WINDOW = 0.99, 250
EPISODES = {"gfc": ("2008-09-01", "2009-06-30"), "covid": ("2020-02-17", "2020-06-30"), "inflation_2022": ("2022-01-01", "2022-12-31")}
YEARS = list(range(2007, 2026))


def load(key):
    with gzip.open(ROOT / "inst" / "extdata" / f"french_{key}_daily.csv.gz", "rt") as fh:
        rows = list(csv.reader(fh))
    return rows[0][1:], [r[0] for r in rows[1:]], np.array([[float(v) for v in r[1:]] for r in rows[1:]])


def spec(m):
    return {"type": "historical"} if m == "historical" else {"method": m}


def views(dates_f, f, level):
    exc = np.array(f["exception"]); d = np.array(dates_f)
    ep = {}
    for k, (a, b) in EPISODES.items():
        msk = (d >= a) & (d <= b)
        ep[k] = {"n": int(msk.sum()), "exceptions": int(exc[msk].sum()), "expected": float(msk.sum() * (1 - level))}
    yr = {}
    for y in YEARS:
        msk = np.array([s[:4] == str(y) for s in d])
        c = int(exc[msk].sum()); z = RR.basel(c)
        yr[str(y)] = {"n": int(msk.sum()), "exceptions": c, "zone": z[0]}
    roll = np.convolve(exc.astype(int), np.ones(250, int), mode="valid")       # count over forecasts k-249..k
    rd = d[249:]
    breach = roll > 4
    return ep, yr, {"days": int(len(roll)), "share_above_4": float(breach.mean()), "max": int(roll.max()),
                    "max_date": str(rd[int(np.argmax(roll))]), "first_above_4": (str(rd[int(np.argmax(breach))]) if breach.any() else None),
                    "last_value": int(roll[-1])}


def run(R, dates, W, i0):
    sub = R[i0 - WINDOW:]; dates_f = dates[i0:]
    out, minmargin = {}, np.inf
    for m in MODELS:
        row, f = RR.report_row(sub, W, WINDOW, LEVEL, m, spec(m))
        assert len(f["var"]) == len(dates_f)
        margin = float(np.min(np.abs(np.array(f["realised"]) + np.array(f["var"])))); minmargin = min(minmargin, margin)
        ep, yr, roll = views(dates_f, f, LEVEL)
        v = np.array(f["var"])
        out[m] = {"summary": row, "episodes": ep, "years": yr, "rolling": roll,
                  "var_checksum": {"sum": float(v.sum()), "first": float(v[0]), "last": float(v[-1])},
                  "exception_dates": [dates_f[k] for k, e in enumerate(f["exception"]) if e]}
        realised = np.array(f["realised"])
    ranking = sorted(MODELS, key=lambda m: out[m]["summary"]["qloss"])
    vol = {str(y): float(np.std(realised[[s[:4] == str(y) for s in dates_f]], ddof=1) * np.sqrt(252)) for y in YEARS}
    vol["full"] = float(np.std(realised, ddof=1) * np.sqrt(252))
    return {"models": out, "qloss_ranking": ranking, "realised_vol": vol, "first_forecast": dates_f[0],
            "last_forecast": dates_f[-1], "n_forecasts": len(dates_f), "min_abs_realised_plus_var": minmargin}


def gmv_weights(R, dates, i0):
    rows, info = [], {}
    starts = {y: next(k for k, s in enumerate(dates) if s[:4] == str(y)) for y in YEARS}
    for y in YEARS:
        iy = starts[y]; S = RR.cov_model(R[iy - WINDOW:iy], "lw_cc")
        w, meta = UR.ucits_gmv(S)
        e = meta["exposures"]
        info[str(y)] = {"first_day": dates[iy], "weights": w.tolist(), "nodes": meta["nodes"],
                        "large_share": float(e[e > 0.05 + 1e-9].sum()), "max_exposure": float(e.max()),
                        "n_held": int((w > 1e-8).sum())}
    W = np.vstack([np.array(info[str(int(s[:4]))]["weights"]) for s in dates[i0:]])
    return W, info


res = {"generator": "tools/fixtures/gen_case_study.py",
       "sha256_generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "sha256_reference": {n: hashlib.sha256((HERE / n).read_bytes()).hexdigest() for n in ("report_ref.py", "ucits_ref.py")},
       "settings": {"level": LEVEL, "window": WINDOW, "models": MODELS, "episodes": EPISODES}, "funds": {}}
for key in ("us30", "eu25"):
    names, dates, R = load(key)
    i0 = next(k for k, s in enumerate(dates) if s[:4] == "2007")
    N = R.shape[1]
    ew = run(R, dates, np.full(N, 1 / N), i0)
    W, winfo = gmv_weights(R, dates, i0)
    gmv = run(R, dates, W, i0)
    res["funds"][key] = {"assets": names, "n_assets": N, "rows": len(dates), "first_forecast_row": i0 + 1,
                         "ew": ew, "gmv": gmv, "gmv_weights": winfo,
                         "data_sha256": hashlib.sha256((ROOT / "inst" / "extdata" / f"french_{key}_daily.csv.gz").read_bytes()).hexdigest()}
OUT.write_text(json.dumps(res))
print("written", OUT)
