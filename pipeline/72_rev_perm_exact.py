"""Step 72 (revision). Fold-MCC randomization test with an exact constrained permutation, 200 replicates, five detectors.

Why: the published null (step 59) reassigns telemetry within a game, across region-of-interest (ROI) conditions, and
gives each of the seven shorter recordings the first windows of a long donor, so it is not an exact permutation and it
duplicates trajectories. A 40-replicate diagnostic (audit/perm_mcc/perm_exact_game_roi.py) found the same outcome
without these approximations but omitted the MLP and had a p floor of 1/41. This step runs the exact scheme as a
complete test family.

Specified before running (28 October 2026):
  null       within each game x ROI stratum, the long recordings (>= 302 windows) are permuted among themselves; the
             seven shorter recordings keep their own telemetry; a stratum with one long recording (game 96.0, ROI 1)
             can only map to itself and is therefore fixed. Strata sizes: game 96.0: ROI 0: 7, ROI 1: 1, ROI 2: 3;
             game 111.8: ROI 0: 3, ROI 2: 14. A 302-window donor given to a 303-window recipient repeats its last row.
             Elapsed time, the condition indicators and the field of view stay the recipient's (as in step 59).
  H0         given elapsed time, game and ROI, the telemetry trajectories of the long recordings are exchangeable,
             i.e. unrelated to the labels; recordings are treated as exchangeable units (possible dependence between
             recordings of one person is not modelled)
  statistic  dmcc = fold-mean MCC minus the clock over the 16 two-class groups, LOGO refits, rule w = 61, tau = 0.5
             (identical to steps 59 and 71); one sided, upper tail
  budget     B = 200 replicates per detector (rep 0..199), no stopping; observed = identity (rep -1), refitted
  p-value    (1 + k)/(1 + B), k = #{null >= observed} (ties count as reaching it); BH over the five detectors
  seeds      numpy default_rng([2034, rep]), the seeds of the 40-replicate diagnostic, so reps 0..39 must reproduce it
Detectors: RF, GB and RF+GB (mean of the RF and GB probabilities of the same replicate), LR, MLP, with the settings of
the primary analysis (C59.fit_proba, C59.MAKE).

Usage: python pipeline/72_rev_perm_exact.py [summary]      (B and CSP_JOBS from the environment)
Outputs: outputs/tables/AUDIT_PERM_EXACT200.csv (one row per replicate and learner),
         outputs/tables/T_audit_perm_exact200.csv (summary)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, pathlib, importlib.util
from joblib import Parallel, delayed

HERE = pathlib.Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("a71", HERE / "71_audit_perm_mcc.py"); M = importlib.util.module_from_spec(_s)
_s.loader.exec_module(M)
C59 = M.C59; C16 = C59.C16
from csp.inference import *       # noqa: F401,F403

B = int(os.environ.get("B", 200))
P_ = C59.PRIMARY; ROI = [P_.index(c) for c in P_ if c.startswith("RegionOfInterest_")]
ROI_OF = {r: int(np.argmax(C59.XF[ix[0], ROI])) for r, ix in C59.RECS.items()}
STRATA = [[r for r in C59.STRATA[g][0] if ROI_OF[r] == k] for g in sorted(C59.STRATA)
          for k in sorted({ROI_OF[r] for r in C59.STRATA[g][0]})]
assert sorted(len(s) for s in STRATA) == [1, 3, 3, 7, 14], [len(s) for s in STRATA]
assert sum(len(s) for s in STRATA) == 28 and sum(len(C59.STRATA[g][1]) for g in C59.STRATA) == 7


def permuted(rep):
    if rep < 0: return C59.XF
    rng = np.random.default_rng([2034, rep]); Xp = C59.XF.copy()
    for st in STRATA:
        src = dict(zip(st, rng.permutation(st)))
        for r in st:
            ix = C59.RECS[r]; blk = C59.XF[C59.RECS[src[r]]]
            if len(blk) < len(ix): blk = np.vstack([blk, np.repeat(blk[-1:], len(ix) - len(blk), axis=0)])
            Xp[ix] = blk[:len(ix)]
    Xp[:, C59.KEEP] = C59.XF[:, C59.KEEP]
    return Xp


def one(unit, rep):
    Xa = permuted(rep); base = [n for n in C59.UNITS[unit] if n != "RF+GB"]
    p = {n: np.empty(len(Xa)) for n in base}
    for tr, te in C16.FOLDS:
        for n, v in C59.fit_proba(Xa, tr, te, base).items(): p[n][te] = v
    if unit == "trees": p["RF+GB"] = (p["RF"] + p["GB"]) / 2
    return [dict(learner=n, rep=rep, dmcc=M.dmcc_of(p[n])) for n in C59.UNITS[unit]]


def summarise(R):
    rows = []
    for l in ["RF", "GB", "RF+GB", "LR", "MLP"]:
        g = R[R.learner == l]; obs = g[g.rep == -1].dmcc.iloc[0]; nul = g[(g.rep >= 0) & (g.rep < B)].sort_values("rep").dmcc.values
        assert len(nul) == B and g[(g.rep >= 0) & (g.rep < B)].rep.nunique() == B, (l, len(nul))
        k = int((nul >= obs).sum())
        rows.append(dict(learner=l, B=B, observed=obs, null_mean=nul.mean(), null_sd=nul.std(ddof=1),
                         null_q95=np.quantile(nul, 0.95), null_max=nul.max(), exceed=k, p=(1 + k) / (1 + B)))
    S = pd.DataFrame(rows); S["p_bh"] = C59.bh(S.p.values)
    return S


if __name__ == "__main__":
    out = TABLES / "AUDIT_PERM_EXACT200.csv"
    if not (len(sys.argv) > 1 and sys.argv[1] == "summary"):
        done = set(map(tuple, pd.read_csv(out)[["learner", "rep"]].values)) if out.exists() else set()
        todo = [(u, r) for r in range(-1, B) for u in C59.UNITS if (C59.UNITS[u][0], r) not in done]
        todo.sort(key=lambda g: (g[1], {"MLP": 0, "trees": 1, "LR": 2}[g[0]]))
        nj = int(os.environ.get("CSP_JOBS", "15")); T0 = time.time(); print(len(todo), "tasks; strata", [len(s) for s in STRATA], flush=True)
        buf = []
        for k, rows in enumerate(Parallel(n_jobs=nj, return_as="generator_unordered")(delayed(one)(*g) for g in todo)):
            buf += rows
            if len(buf) >= 30 or k + 1 == len(todo):
                R = pd.read_csv(out) if out.exists() else pd.DataFrame()
                pd.concat([R, pd.DataFrame(buf)], ignore_index=True).to_csv(out, index=False); buf = []
                print(k + 1, "/", len(todo), f"{time.time() - T0:.0f}s", flush=True)
    S = summarise(pd.read_csv(out)); S.to_csv(TABLES / "T_audit_perm_exact200.csv", index=False); print(S.round(4).to_string())
