"""Step 83 (added after the primary analysis, fits; specified in a written plan before it was run). Time + scenario references at the recording level.

Could the detectors' results come from knowing the scenario (which game, which experimental condition) rather than
from sensing the user? Two references that use no sensing of how the player moves:
  SCEN     elapsed time, the 7 condition indicators and the camera field of view (one feature; it identifies the game):
           the "time and scenario" features of step 53 (9 features)
  SCENPOS  SCEN and the 21 player-position features of step 74 (30 features): time, game, condition and place on the
           course, but no speed, acceleration or rotation
Learners RF, GB and LR with the hyperparameters of the panel (RF+GB is the mean of RF and GB); the MLP is not refitted
(as in step 53). Designs LORO (35 folds) and LPRO (the 559 recording pairs of step 74), same scaling, hyperparameters
and seeds as step 74.

Usage: python pipeline/83_rec_scenario.py   (CSP_JOBS workers, default 15)
Outputs: outputs/predictions/P_rec_loro_scen.csv, outputs/predictions/lpro_scen/pair_<r>_<s>.csv"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, pathlib, importlib.util
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from joblib import Parallel, delayed
from csp import design
from csp.paths import PRED
import numpy as np, pandas as pd
from sklearn.preprocessing import RobustScaler

spec = importlib.util.spec_from_file_location("s74", ROOT / "pipeline" / "74_rec_fit.py"); s74 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s74)
REC = s74.REC
SCEN = ["elapsed_in_session"] + list(design.cond) + ["CameraFieldOfView_mean30"]
SCENPOS = SCEN + s74.POS
assert len(SCEN) == 9 and len(SCENPOS) == 30 and all(c in design.X.columns for c in SCENPOS)
FITS = [(f"{n} {tag}", feats, k) for tag, feats in (("scen", SCEN), ("scenpos", SCENPOS))
        for n, k in (("RF", "rf"), ("GB", "gb"), ("LR", "lr"))]
OUT = PRED / "lpro_scen"


def fit_predict(tr, te):
    probs = {}
    for name, feats, kind in FITS:
        Xa = design.X[feats].values.astype(float); sc = RobustScaler().fit(Xa[tr])
        m = s74.model(kind, REC[tr]); m.fit(sc.transform(Xa[tr]), design.y[tr]); probs[name] = m.predict_proba(sc.transform(Xa[te]))[:, 1]
    for tag in ("scen", "scenpos"):
        probs[f"RF+GB {tag}"] = (probs[f"RF {tag}"] + probs[f"GB {tag}"]) / 2
    return probs


def one_fold(u):
    te = np.where(REC == u)[0]; tr = np.where(REC != u)[0]; assert not set(REC[tr]) & set(REC[te])
    return s74.frame("rec_loro_scen", te, fit_predict(tr, te), fold=int(u))


def one_pair(r, s):
    f = OUT / f"pair_{r}_{s}.csv"
    if f.exists(): return
    te = np.where((REC == r) | (REC == s))[0]; tr = np.where((REC != r) & (REC != s))[0]; assert not {r, s} & set(REC[tr])
    s74.frame("lpro_scen", te, fit_predict(tr, te), pair_r=int(r), pair_s=int(s)).to_csv(f, index=False)


if __name__ == "__main__":
    T0 = time.time(); nj = int(os.environ.get("CSP_JOBS", "15")); f = PRED / "P_rec_loro_scen.csv"
    if not f.exists():
        pd.concat(Parallel(n_jobs=nj)(delayed(one_fold)(u) for u in np.unique(REC)), ignore_index=True).to_csv(f, index=False)
        print("LORO", f"{time.time() - T0:.0f}s", flush=True)
    OUT.mkdir(parents=True, exist_ok=True); todo = [p for p in s74.PAIRS if not (OUT / f"pair_{p[0]}_{p[1]}.csv").exists()]
    print(len(todo), "pairs to fit", flush=True)
    for k, _ in enumerate(Parallel(n_jobs=nj, return_as="generator_unordered")(delayed(one_pair)(r, s) for r, s in todo)):
        if (k + 1) % 50 == 0 or k + 1 == len(todo): print(k + 1, "/", len(todo), f"{time.time() - T0:.0f}s", flush=True)
    assert len(list(OUT.glob("pair_*.csv"))) == 559
    print(f"done in {time.time() - T0:.0f}s")
