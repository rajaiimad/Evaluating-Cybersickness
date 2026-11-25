"""Step 76 (revision 2). Fold-MCC randomization test at the recording level (LORO), for the 76-feature detectors and
for the position-free (55-feature) detectors.

Specified before running (25 November 2026):
  null       within each game x region-of-interest stratum the long recordings (>= 302 windows) are permuted among
             themselves (each receives the whole telemetry block of its source; a 302-window block given to a 303-window
             recording repeats its last row); the seven shorter recordings keep their own telemetry; elapsed time, the
             condition indicators and the field of view stay the recording's own (as in steps 59, 71 and 72)
  H0         given elapsed time, game and region of interest, the telemetry trajectories of the long recordings are
             exchangeable, i.e. unrelated to the labels; recordings are the exchangeable units (one per person, strongly
             supported, not proven: audit/unit)
  statistic  mean over the 26 two-class recordings of detector MCC minus clock MCC, primary rule (w = 61, tau = 0.5),
             LORO refits in every replicate; the clock uses elapsed time only and is not affected by the permutation
  budget     B = 200 replicates (rep 0..199), no stopping; observed = identity (rep -1), refitted by the same code
  p-value    (1 + k)/(1 + B), k = #{null >= observed}; Benjamini-Hochberg over the five detectors within each variant
  variants   "full": the 76 primary features; "nopos": the 55 features without the 21 computed from player position
  seeds      numpy default_rng([2036, rep]) (both variants use the same permutation of a replicate)

Usage: python pipeline/76_rec_perm.py [summary]   (B and CSP_JOBS from the environment)
Outputs: outputs/tables/AUDIT_REC_PERM.csv (one row per variant, learner and replicate), T_rec_perm.csv (summary)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from joblib import Parallel, delayed
from csp.design import *          # noqa: F401,F403
from csp.inference import *       # noqa: F401,F403
from csp.data import counts, rates

B = int(os.environ.get("B", 200)); OUT = TABLES / "AUDIT_REC_PERM.csv"
FEATS = {"full": PRIMARY, "nopos": [c for c in PRIMARY if not c.startswith("PlayerPosition")]}
assert len(FEATS["nopos"]) == 55
COND = [c for c in PRIMARY if c.startswith(("StaticFrame_", "CameraAutoMovement_", "RegionOfInterest_"))]
FOV = [c for c in PRIMARY if c.startswith("CameraFieldOfView_mean")]
FIXED = ["elapsed_in_session"] + COND + FOV; assert len(FIXED) == 11
RECS = {s: np.where(sess == s)[0] for s in np.unique(sess)}
GAME = d.CameraFieldOfView.round(1).values
ROI = X[[c for c in PRIMARY if c.startswith("RegionOfInterest_")]].values.argmax(1)
LONG = [s for s, ix in RECS.items() if len(ix) >= 302]
STRATA = {}
for s in LONG: STRATA.setdefault((GAME[RECS[s][0]], ROI[RECS[s][0]]), []).append(s)
STRATA = [STRATA[k] for k in sorted(STRATA)]
assert sorted(len(v) for v in STRATA) == [1, 3, 3, 7, 14] and len(RECS) - len(LONG) == 7
TWO = [s for s, ix in RECS.items() if 0 < y[ix].sum() < len(ix)]; assert len(TWO) == 26
UNITS = {"trees": ("RF", "GB", "RF+GB"), "LR": ("LR",), "MLP": ("MLP",)}


def model(n, tr):
    if n == "RF": return rf().set_params(n_jobs=1)
    if n == "GB": return gb()
    if n == "LR": return lr()
    return GroupEarlyStopMLP(sess[tr])                     # validation recordings, as in step 74


def permuted(variant, rep):
    F = FEATS[variant]; Xv = X[F].values.astype(float)
    if rep < 0: return Xv
    rng = np.random.default_rng([2036, rep]); Xp = Xv.copy()
    for st in STRATA:
        src = dict(zip(st, rng.permutation(st)))
        for r in st:
            ix = RECS[r]; blk = Xv[RECS[src[r]]]
            if len(blk) < len(ix): blk = np.vstack([blk, np.repeat(blk[-1:], len(ix) - len(blk), axis=0)])
            Xp[ix] = blk[:len(ix)]
    keep = [F.index(c) for c in FIXED]; Xp[:, keep] = Xv[:, keep]
    return Xp


CLOCK = None


def clock_mcc():
    Xt = X[["elapsed_in_session"]].values.astype(float); p = np.empty(len(y))
    for r, te in RECS.items():
        tr = np.where(sess != r)[0]; sc = RobustScaler().fit(Xt[tr])
        p[te] = lr().fit(sc.transform(Xt[tr]), y[tr]).predict_proba(sc.transform(Xt[te]))[:, 1]
    return rec_mcc(p)


def rec_mcc(p):
    pred = (trailing(p, sess, W) >= TAU).astype(int)
    return pd.Series({r: rates(*counts(y[RECS[r]], pred[RECS[r]]))["mcc"] for r in TWO})


def one(variant, unit, rep, ck):
    Xa = permuted(variant, rep); base = [n for n in UNITS[unit] if n != "RF+GB"]; p = {n: np.empty(len(y)) for n in base}
    for r, te in RECS.items():
        tr = np.where(sess != r)[0]; sc = RobustScaler().fit(Xa[tr]); Xtr, Xte = sc.transform(Xa[tr]), sc.transform(Xa[te])
        for n in base: p[n][te] = model(n, tr).fit(Xtr, y[tr]).predict_proba(Xte)[:, 1]
    if unit == "trees": p["RF+GB"] = (p["RF"] + p["GB"]) / 2
    return [dict(variant=variant, learner=n, rep=rep, dmcc=float((rec_mcc(p[n]) - ck).mean())) for n in UNITS[unit]]


def summarise(R):
    R = R.drop_duplicates(["variant", "learner", "rep"]); rows = []
    for v in FEATS:
        part = []
        for l in ["RF", "GB", "RF+GB", "LR", "MLP"]:
            g = R[(R.variant == v) & (R.learner == l)]; obs = g[g.rep == -1].dmcc.iloc[0]; nul = g[(g.rep >= 0) & (g.rep < B)].dmcc.values
            assert len(nul) == B, (v, l, len(nul)); k = int((nul >= obs).sum())
            part.append(dict(variant=v, learner=l, B=B, observed=obs, null_mean=nul.mean(), null_sd=nul.std(ddof=1),
                             null_max=nul.max(), exceed=k, p=(1 + k) / (1 + B)))
        P = pd.DataFrame(part); P["p_bh"] = bh(P.p.values); rows.append(P)
    return pd.concat(rows, ignore_index=True)


if __name__ == "__main__":
    if not (len(sys.argv) > 1 and sys.argv[1] == "summary"):
        ck = clock_mcc(); done = set(map(tuple, pd.read_csv(OUT)[["variant", "learner", "rep"]].values)) if OUT.exists() else set()
        todo = [(v, u, r) for r in range(-1, B) for v in FEATS for u in UNITS if (v, UNITS[u][0], r) not in done]
        todo.sort(key=lambda g: (g[2], {"MLP": 0, "trees": 1, "LR": 2}[g[1]]))
        nj = int(os.environ.get("CSP_JOBS", "15")); T0 = time.time(); print(len(todo), "tasks", flush=True); buf = []
        for k, rows in enumerate(Parallel(n_jobs=nj, return_as="generator_unordered")(delayed(one)(*g, ck) for g in todo)):
            buf += rows
            if len(buf) >= 30 or k + 1 == len(todo):
                R = pd.read_csv(OUT) if OUT.exists() else pd.DataFrame()
                pd.concat([R, pd.DataFrame(buf)], ignore_index=True).drop_duplicates(["variant", "learner", "rep"]).to_csv(OUT, index=False)
                buf = []; print(k + 1, "/", len(todo), f"{time.time() - T0:.0f}s", flush=True)
    S = summarise(pd.read_csv(OUT)); S.to_csv(TABLES / "T_rec_perm.csv", index=False); print(S.round(4).to_string())
