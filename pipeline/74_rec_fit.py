"""Step 74 (revision 2). Recording-level designs: the recording as the unit of independence.

Why: the 35 recordings match the 35 users of the original study (Porcino et al., ICEC 2021, doi
10.1007/978-3-030-89394-1_9) by count (35), gender (9 women, 26 men) and game (15 race, 20 flight; race 7 women, 8 men),
with no overlap in time and no duplicated telemetry between recordings (audit/unit/unit_check*.py). One recording per
person is therefore strongly supported, though not proven (no identifier is released).

Fits, all in the current environment (scikit-learn of `python -c "import sklearn"`), same features, scaling,
hyperparameters and seeds as the primary analysis; the MLP chooses its epochs on validation recordings:
  loro      leave one recording out, 35 folds: RF, GB, RF+GB, LR, MLP (76 features), the clock, RF and GB on elapsed time
  restart   leave one unit out with the three identical-profile short restarts merged with their follow-up recording
            (14+15, 20+21, 0+11; 32 units): same models
  lpro      leave pair of recordings out: for every pair of recordings of which at least one has a positive window
            (595 - 36 = 559 pairs), every model is fitted on the other 33 recordings and scores both
  tp        the stimulus reference: RF and GB on elapsed time and the 21 position features, LORO and LPRO

Usage: python pipeline/74_rec_fit.py [loro|restart|lpro|tp|time N]   (CSP_JOBS workers, default 15)
Outputs: outputs/predictions/P_rec_loro.csv, P_rec_restart.csv, outputs/predictions/lpro/pair_<r>_<s>.csv"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, itertools, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from joblib import Parallel, delayed
from csp.design import *          # noqa: F401,F403
from csp.paths import PRED

TIME = ["elapsed_in_session"]
FITS = [("RF", PRIMARY, "rf"), ("GB", PRIMARY, "gb"), ("LR", PRIMARY, "lr"), ("MLP", PRIMARY, "mlp"),
        ("Clock", TIME, "lr"), ("RF time only", TIME, "rf"), ("GB time only", TIME, "gb")]
REC = sess.copy()
RESTART = sess.copy()
for a, b in ((14, 15), (20, 21), (0, 11)):        # identical-profile short restarts (audit/unit/unit_check.py)
    assert pid[sess == a][0] == pid[sess == b][0] and (sess == a).sum() < 120
    RESTART[RESTART == a] = b
assert len(np.unique(REC)) == 35 and len(np.unique(RESTART)) == 32
HASPOS = set(np.unique(REC[y == 1]))
PAIRS = [(r, s) for r, s in itertools.combinations(np.unique(REC), 2) if r in HASPOS or s in HASPOS]
assert len(HASPOS) == 26 and len(PAIRS) == 559
LPRO = PRED / "lpro"
POS = [c for c in PRIMARY if c.startswith("PlayerPosition")]; assert len(POS) == 21
FITS_TP = [("RF time+position", TIME + POS, "rf"), ("GB time+position", TIME + POS, "gb")]   # stimulus reference (tp mode)


def model(kind, groups):
    if kind == "rf": return rf().set_params(n_jobs=1)        # n_jobs does not change a seeded forest
    if kind == "gb": return gb()
    if kind == "lr": return lr()
    return GroupEarlyStopMLP(groups)


def fit_predict(tr, te, units, fits=None):
    probs = {}; fits = FITS if fits is None else fits
    for name, feats, kind in fits:
        Xa = X[feats].values.astype(float); sc = RobustScaler().fit(Xa[tr])
        m = model(kind, units[tr]); m.fit(sc.transform(Xa[tr]), y[tr]); probs[name] = m.predict_proba(sc.transform(Xa[te]))[:, 1]
    if "RF" in probs: probs["RF+GB"] = (probs["RF"] + probs["GB"]) / 2
    else: probs["RF+GB time+position"] = (probs["RF time+position"] + probs["GB time+position"]) / 2
    return probs


def frame(tag, te, probs, **extra):
    return pd.concat([pd.DataFrame(dict(config=tag, model=n, participant=pid[te], session=sess[te], y=y[te], sev=sev[te],
                                        t=t_el[te], proba=p, **extra)) for n, p in probs.items()], ignore_index=True)


def one_fold(tag, units, u):
    te = np.where(units == u)[0]; tr = np.where(units != u)[0]
    assert not set(sess[tr]) & set(sess[te])
    return frame(tag, te, fit_predict(tr, te, units), fold=int(u))


def one_pair(r, s, tp=False):
    f = (PRED / "lpro_tp" if tp else LPRO) / f"pair_{r}_{s}.csv"
    if f.exists(): return
    te = np.where((REC == r) | (REC == s))[0]; tr = np.where((REC != r) & (REC != s))[0]
    assert not {r, s} & set(REC[tr])
    frame("lpro", te, fit_predict(tr, te, REC, FITS_TP if tp else None), pair_r=int(r), pair_s=int(s)).to_csv(f, index=False)


def one_fold_tp(u):
    te = np.where(REC == u)[0]; tr = np.where(REC != u)[0]
    return frame("rec_loro_tp", te, fit_predict(tr, te, REC, FITS_TP), fold=int(u))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "loro"; nj = int(os.environ.get("CSP_JOBS", "15")); T0 = time.time()
    if what == "time":                              # runtime estimate of the pair models, serial
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 2
        for r, s in PAIRS[:n]:
            t0 = time.time(); te = np.where((REC == r) | (REC == s))[0]; tr = np.where((REC != r) & (REC != s))[0]
            fit_predict(tr, te, REC); print((r, s), f"{time.time() - t0:.1f}s", flush=True)
    elif what in ("loro", "restart"):
        units = REC if what == "loro" else RESTART; f = PRED / f"P_rec_{what}.csv"
        if f.exists(): print("skip", f); sys.exit()
        parts = Parallel(n_jobs=nj)(delayed(one_fold)(f"rec_{what}", units, u) for u in np.unique(units))
        pd.concat(parts, ignore_index=True).to_csv(f, index=False); print(what, f"{time.time() - T0:.0f}s")
    elif what == "tp":                               # time+position references: LORO and LPRO
        f = PRED / "P_rec_loro_tp.csv"
        if not f.exists():
            pd.concat(Parallel(n_jobs=nj)(delayed(one_fold_tp)(u) for u in np.unique(REC)), ignore_index=True).to_csv(f, index=False)
        (PRED / "lpro_tp").mkdir(parents=True, exist_ok=True)
        Parallel(n_jobs=nj)(delayed(one_pair)(r, s, True) for r, s in PAIRS); print("tp", f"{time.time() - T0:.0f}s")
    elif what == "lpro":
        LPRO.mkdir(parents=True, exist_ok=True); todo = [p for p in PAIRS if not (LPRO / f"pair_{p[0]}_{p[1]}.csv").exists()]
        print(len(todo), "pairs to fit", flush=True)
        for k, _ in enumerate(Parallel(n_jobs=nj, return_as="generator_unordered")(delayed(one_pair)(r, s) for r, s in todo)):
            if (k + 1) % 20 == 0 or k + 1 == len(todo): print(k + 1, "/", len(todo), f"{time.time() - T0:.0f}s", flush=True)
