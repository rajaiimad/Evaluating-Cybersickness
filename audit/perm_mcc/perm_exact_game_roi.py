"""Read-only diagnostic of the fold-MCC randomization null (no repository file is written).
Two exact permutation nulls of the long recordings only (the seven shorter recordings keep their own telemetry, so no
trajectory is duplicated): G = within game (ROI may change, as in step 59), GR = within game x region of interest (ROI
never changes). Same features, folds, rule and learners as step 59. K replicates each, seeds [2033, rep] / [2034, rep].
Question: does the ROI mismatch, rather than label information, push the null below the clock?

Usage (from the repository root): OUTDIR=<folder> K=40 python audit/perm_mcc/perm_exact_game_roi.py
The run of 24 October 2026 (K = 40, 71 minutes) is saved as outputs/tables/AUDIT_PERM_EXACT40.csv (every replicate)
and outputs/tables/T_audit_perm_exact40.csv (summary), with its log in audit/perm_mcc/perm_exact_game_roi.txt."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, pathlib, importlib.util
import numpy as np, pandas as pd
from joblib import Parallel, delayed

ROOT = pathlib.Path.cwd(); sys.argv = ["x"]
s = importlib.util.spec_from_file_location("a71", ROOT / "pipeline" / "71_audit_perm_mcc.py"); M = importlib.util.module_from_spec(s); s.loader.exec_module(M)
C59 = M.C59; P = C59.PRIMARY
ROI = [P.index(c) for c in P if c.startswith("RegionOfInterest_")]
roi_of = {r: int(np.argmax(C59.XF[ix[0], ROI])) for r, ix in C59.RECS.items()}
K = int(os.environ.get("K", 40)); OUT = pathlib.Path(os.environ["OUTDIR"])


def strata(by_roi):
    out = []
    for game in sorted(C59.STRATA):
        long_ = C59.STRATA[game][0]
        keys = sorted({roi_of[r] for r in long_}) if by_roi else [None]
        for k in keys: out.append([r for r in long_ if by_roi is False or roi_of[r] == k])
    return out


def permuted(mech, rep):
    rng = np.random.default_rng([{"G": 2033, "GR": 2034}[mech], rep]); Xp = C59.XF.copy()
    for st in strata(mech == "GR"):
        src = dict(zip(st, rng.permutation(st)))
        for r in st:
            ix = C59.RECS[r]; blk = C59.XF[C59.RECS[src[r]]]
            if len(blk) < len(ix): blk = np.vstack([blk, np.repeat(blk[-1:], len(ix) - len(blk), axis=0)])
            Xp[ix] = blk[:len(ix)]
    Xp[:, C59.KEEP] = C59.XF[:, C59.KEEP]
    return Xp


def one(mech, unit, rep):
    Xa = permuted(mech, rep); base = [n for n in C59.UNITS[unit] if n != "RF+GB"]
    p = {n: np.empty(len(Xa)) for n in base}
    for tr, te in C59.C16.FOLDS:
        for n, v in C59.fit_proba(Xa, tr, te, base).items(): p[n][te] = v
    if unit == "trees": p["RF+GB"] = (p["RF"] + p["GB"]) / 2
    return [dict(mech=mech, learner=n, rep=rep, dmcc=M.dmcc_of(p[n])) for n in C59.UNITS[unit]]


if __name__ == "__main__":
    for mech in ("G", "GR"):
        st = strata(mech == "GR"); print(mech, "strata sizes", [len(x) for x in st], flush=True)
    jobs = [(m, u, r) for r in range(K) for m in ("G", "GR") for u in ("trees", "LR")]
    T0 = time.time(); res = Parallel(n_jobs=15)(delayed(one)(*j) for j in jobs)
    R = pd.DataFrame([x for rows in res for x in rows]); R.to_csv(OUT / "perm_diag_reps.csv", index=False)
    A = pd.read_csv(ROOT / "outputs" / "tables" / "AUDIT_PERM_MCC_donor.csv"); obs = A[A.rep == -1].set_index("learner").dmcc
    don = A[(A.rep >= 0) & (A.rep < 200)].groupby("learner").dmcc
    rows = []
    for l in ["RF", "GB", "RF+GB", "LR"]:
        row = dict(learner=l, observed=obs[l], donor_mean=don.mean()[l], donor_max=don.max()[l])
        for m in ("G", "GR"):
            g = R[(R.mech == m) & (R.learner == l)].dmcc
            row.update({f"{m}_mean": g.mean(), f"{m}_max": g.max(), f"{m}_k": int((g >= obs[l]).sum()), f"{m}_p": (1 + (g >= obs[l]).sum()) / (1 + len(g))})
        rows.append(row)
    S = pd.DataFrame(rows); S.to_csv(OUT / "perm_diag_summary.csv", index=False)
    print(S.round(3).to_string(index=False)); print(f"{time.time() - T0:.0f}s, K={K}")
