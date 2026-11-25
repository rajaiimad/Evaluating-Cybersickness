"""Step 78 (revision 2). Positive and negative synthetic controls at the recording level (LORO and LPRO).

The design of step 16 with the recording as the unit: the control detector is the clock's own learner, class-balanced
logistic regression on [elapsed time, z], fitted under LORO (35 folds) and under leave pair of recordings out (559
pairs); the bootstrap draws recordings.
  state  z_t = delta * y_t + e_t, e_t independent N(0, 1) per window
  trait  z_r = delta * 1[recording r ever reaches severity >= 1] + e_r, one N(0, 1) draw per recording
Per replicate: fold MCC against the clock over the 26 two-class recordings (paired t-test, detected if p < 0.05 with a
positive difference); time-matched AUC minus elapsed time under LPRO and pooled LORO scoring with 95% recording-bootstrap
intervals (detected if the lower limit exceeds zero, below if the upper limit is below zero), and under LPRO against
the null threshold (97.5th percentile of the delta = 0 replicates of the same signal).
Grid: state 0, 0.05, 0.1, 0.2; trait 0, 1, 1.5, 3; 200 replicates at delta = 0 and 100 otherwise; seeds
default_rng([2037, kind, delta * 1000, rep]).

Usage: python pipeline/78_rec_controls.py [summary]   (CSP_JOBS workers)
Outputs: outputs/tables/CTRL_REC.csv (one row per replicate), T_rec_controls.csv (summary)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, itertools, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from joblib import Parallel, delayed
from sklearn.preprocessing import RobustScaler
from sklearn.linear_model import LogisticRegression
from csp.design import d, y, sess, t_el
from csp.inference import *       # noqa: F401,F403
from csp.data import counts, rates

OUT = TABLES / "CTRL_REC.csv"
GRID = {"state": [0.0, 0.05, 0.1, 0.2], "trait": [0.0, 1.0, 1.5, 3.0]}
REPS = lambda delta: 200 if delta == 0 else 100
RECS = {s: np.where(sess == s)[0] for s in np.unique(sess)}
EVER = pd.Series(y).groupby(sess).transform("max").values
REC_IDX = np.searchsorted(np.unique(sess), sess)
HASPOS = {s for s, ix in RECS.items() if y[ix].any()}
PAIRS = [(r, s) for r, s in itertools.combinations(sorted(RECS), 2) if r in HASPOS or s in HASPOS]; assert len(PAIRS) == 559
TWO = [s for s, ix in RECS.items() if 0 < y[ix].sum() < len(ix)]; assert len(TWO) == 26
tv = t_el.astype(float)
AT = ATime(y, tv, sess); ONES = np.ones(len(AT.ug)); MB = boot_multiplicities(AT.ug, 1000, 0)
CREF = AT.tables(tv); REF = AT.value(CREF, ONES); REF_B = np.array([AT.value(CREF, m) for m in MB])


def lr_(): return LogisticRegression(class_weight="balanced", max_iter=1000)


def fitp(Xa, tr, te):
    sc = RobustScaler().fit(Xa[tr]); return lr_().fit(sc.transform(Xa[tr]), y[tr]).predict_proba(sc.transform(Xa[te]))[:, 1]


def rec_mcc(p):
    pred = (trailing(p, sess, W) >= TAU).astype(int)
    return np.array([rates(*counts(y[RECS[r]], pred[RECS[r]]))["mcc"] for r in TWO])


CLOCK = None


def loro(Xa):
    p = np.empty(len(y))
    for r, te in RECS.items(): p[te] = fitp(Xa, np.where(sess != r)[0], te)
    return p


def lpro(Xa):
    out = {}
    for r, s in PAIRS:
        te = np.where((sess == r) | (sess == s))[0]; tr = np.where((sess != r) & (sess != s))[0]
        v = np.full(len(y), np.nan); v[te] = trailing(fitp(Xa, tr, te), sess[te], W); out[(r, s)] = v
    return out


def one(kind, delta, rep, ck_mcc):
    rng = np.random.default_rng([2037, {"state": 1, "trait": 2}[kind], int(round(delta * 1000)), rep])
    z = delta * y + rng.standard_normal(len(y)) if kind == "state" else delta * EVER + rng.standard_normal(len(RECS))[REC_IDX]
    Xa = np.column_stack([tv, z]); p = loro(Xa); s = trailing(p, sess, W)
    dm = rec_mcc(p) - ck_mcc; tt = sps.ttest_rel(dm + ck_mcc, ck_mcc)
    Cl = AT.tables_lpo(s, lpro(Xa)); Cp = AT.tables(s)
    dl = np.array([AT.value(Cl, m) for m in MB]) - REF_B; dp = np.array([AT.value(Cp, m) for m in MB]) - REF_B
    return dict(kind=kind, delta=delta, rep=rep, dmcc=dm.mean(), mcc_det=bool(tt.pvalue < 0.05 and dm.mean() > 0),
                dl=AT.value(Cl, ONES) - REF, dl_lo=np.percentile(dl, 2.5), dl_hi=np.percentile(dl, 97.5),
                dp=AT.value(Cp, ONES) - REF, dp_lo=np.percentile(dp, 2.5), dp_hi=np.percentile(dp, 97.5))


def summarise(R):
    R = R.drop_duplicates(["kind", "delta", "rep"]).copy()
    thr = {k: np.percentile(R[(R.kind == k) & (R.delta == 0)].dl, 97.5) for k in GRID}
    R["cal"] = [r.dl > thr[r.kind] for r in R.itertuples()]
    S = R.groupby(["kind", "delta"]).agg(reps=("rep", "size"), mean_dmcc=("dmcc", "mean"), mcc_det=("mcc_det", "mean"),
                                         mean_dl=("dl", "mean"), lpro_det=("dl_lo", lambda v: (v > 0).mean()),
                                         lpro_below=("dl_hi", lambda v: (v < 0).mean()), lpro_det_null=("cal", "mean"),
                                         mean_dp=("dp", "mean"), pooled_det=("dp_lo", lambda v: (v > 0).mean()),
                                         pooled_below=("dp_hi", lambda v: (v < 0).mean())).reset_index()
    S["null_threshold"] = S.kind.map(thr); return S


if __name__ == "__main__":
    if not (len(sys.argv) > 1 and sys.argv[1] == "summary"):
        Xt = tv[:, None]; ck = rec_mcc(loro(Xt))
        done = set(map(tuple, pd.read_csv(OUT)[["kind", "delta", "rep"]].values)) if OUT.exists() else set()
        todo = [(k, dl, r) for k, ds in GRID.items() for dl in ds for r in range(REPS(dl)) if (k, dl, r) not in done]
        nj = int(os.environ.get("CSP_JOBS", "15")); T0 = time.time(); print(len(todo), "replicates", flush=True); buf = []
        for i, row in enumerate(Parallel(n_jobs=nj, return_as="generator_unordered")(delayed(one)(*g, ck) for g in todo)):
            buf.append(row)
            if len(buf) >= 30 or i + 1 == len(todo):
                R = pd.read_csv(OUT) if OUT.exists() else pd.DataFrame()
                pd.concat([R, pd.DataFrame(buf)], ignore_index=True).drop_duplicates(["kind", "delta", "rep"]).to_csv(OUT, index=False)
                buf = []; print(i + 1, "/", len(todo), f"{time.time() - T0:.0f}s", flush=True)
    S = summarise(pd.read_csv(OUT)); S.to_csv(TABLES / "T_rec_controls.csv", index=False); print(S.round(3).to_string())
