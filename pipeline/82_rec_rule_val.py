"""Step 82 (added after the primary analysis; specified in a written plan before it was run). The operating rule chosen on validation data inside every LORO fold.

The primary rule (w = 61, tau = 0.5) was fixed on this dataset and not validated in the person-level design, and the MLP
(no class weights) sits at a different operating point at tau = 0.5. Here every model, the clock included, gets its own
rule, chosen without the held-out participant:

  1. In each of the 35 LORO folds, the 6 validation recordings are those the MLP already uses in that fold
     (GroupShuffleSplit(test_size = 0.15), seeds 42, 43, ..., first split with both classes on both sides; the code
     asserts that the split equals the one GroupEarlyStopMLP draws).
  2. RF, GB, LR, MLP and the clock are refitted on the other 28 training recordings (features, scaling,
     hyperparameters and seeds of step 74; RF+GB is the mean of RF and GB) and score the 6 validation recordings.
  3. The rule maximising the pooled MCC over the validation windows is chosen from w in {1, 15, 31, 61, 121, 201} and
     tau in {0.3, 0.4, 0.5, 0.6, 0.7} (variant "w and tau") or from tau alone at w = 61 (variant "tau"); ties go to the
     rule closest to the primary one, key (MCC, -|tau - 0.5|, -|w - 61|), as in step 63.
  4. The chosen rule is applied to the held-out recording with the existing LORO predictions (P_rec_loro.csv, models
     trained on all 34 training recordings).

Statistics: fold MCC over the 26 two-class recordings, each detector minus the clock (each with its own rule), with
the paired comparison of step 75 (t interval, t-test, Nadeau-Bengio corrected t-test, Wilcoxon, Benjamini-Hochberg over
the five detectors within each variant). The machinery is checked by reproducing Table 3 / T_rec_primary at the
primary rule.

Usage: python pipeline/82_rec_rule_val.py   (CSP_JOBS workers, default 15)
Outputs: outputs/predictions/P_rec_val.csv; outputs/tables/T_rec_rule_val.csv, T_rec_rule_val_choices.csv,
         T_rec_rule_val_folds.csv"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, pathlib, importlib.util
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from joblib import Parallel, delayed
from csp import design
from csp.inference import *       # noqa: F401,F403
from csp.paths import PRED
from csp.data import counts, rates


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "pipeline" / file); mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod); return mod


s74 = _load("s74", "74_rec_fit.py"); s75 = _load("s75", "75_rec_stats.py")
REC = s74.REC
FITS5 = [f for f in s74.FITS if f[0] in ("RF", "GB", "LR", "MLP", "Clock")]; assert len(FITS5) == 5
WGRID, TGRID = [1, 15, 31, 61, 121, 201], [0.3, 0.4, 0.5, 0.6, 0.7]
VARIANTS = {"tau": [(W, t) for t in TGRID], "w and tau": [(w, t) for w in WGRID for t in TGRID]}
MODELS = SUP + ["Clock"]


def val_recordings(tr):
    """The validation recordings of the MLP in this fold (same rule and inputs as GroupEarlyStopMLP.fit)."""
    ytr, g, Z = design.y[tr], REC[tr], np.zeros((len(tr), 1))
    for seed in range(42, 142):
        a, b = next(design.GroupShuffleSplit(1, test_size=0.15, random_state=seed).split(Z, ytr, g))
        if 0 < ytr[b].sum() < len(b) and 0 < ytr[a].sum() < len(a):
            return np.unique(g[b])
    raise RuntimeError("no validation split")


class _Stop(Exception):
    pass


def mlp_val_recordings(tr):
    """The split GroupEarlyStopMLP itself draws, captured before any training (for the assertion)."""
    seen, orig = {}, design.GroupShuffleSplit

    class Recorder(orig):
        def split(self, X, y=None, groups=None):
            for a, b in super().split(X, y, groups):
                seen["va"] = b; yield a, b

    m = design.GroupEarlyStopMLP(REC[tr]); m._net = lambda: (_ for _ in ()).throw(_Stop())
    design.GroupShuffleSplit = Recorder
    try:
        m.fit(np.zeros((len(tr), 1)), design.y[tr])
    except _Stop:
        pass
    finally:
        design.GroupShuffleSplit = orig
    return np.unique(REC[tr][seen["va"]])


def one_fold(u):
    tr = np.where(REC != u)[0]
    V = val_recordings(tr); assert np.array_equal(V, mlp_val_recordings(tr)), u
    assert u not in V
    inner = tr[~np.isin(REC[tr], V)]; va = tr[np.isin(REC[tr], V)]
    assert not set(REC[inner]) & set(V) and len(np.unique(REC[inner])) == 34 - len(V)
    return s74.frame("rec_val", va, s74.fit_predict(inner, va, REC, FITS5), fold=int(u))


def mcc_of(yy, pp): return rates(*counts(yy, pp))["mcc"]


if __name__ == "__main__":
    T0 = time.time(); nj = int(os.environ.get("CSP_JOBS", "15")); f = PRED / "P_rec_val.csv"
    if not f.exists():
        parts = Parallel(n_jobs=nj)(delayed(one_fold)(u) for u in np.unique(REC))
        pd.concat(parts, ignore_index=True).to_csv(f, index=False); print("inner fits", f"{time.time() - T0:.0f}s", flush=True)
    V = pd.read_csv(f); L = pd.read_csv(PRED / "P_rec_loro.csv")
    print("validation recordings per fold:", V.groupby("fold").session.nunique().value_counts().to_dict())
    sizes = L[L.model == "Clock"].groupby("session").size()

    # held-out recording of every fold, per model, in time order
    out = {m: {u: g for u, g in L[L.model == m].groupby("session")} for m in MODELS}
    val = {m: {u: g for u, g in V[V.model == m].groupby("fold")} for m in MODELS}
    TWO = [u for u, g in out["Clock"].items() if 0 < g.y.sum() < len(g)]; assert len(TWO) == 26

    def fold_mccs(rule_of):
        F, AL = {}, {}
        for m in MODELS:
            fm, al = {}, []
            for u, g in out[m].items():
                w, t = rule_of(m, u); pp = (trailing(g.proba.values, g.session.values, w) >= t).astype(int); al.append(pp)
                if u in TWO: fm[u] = mcc_of(g.y.values, pp)
            F[m] = pd.Series(fm); AL[m] = np.concatenate(al).mean()
        return pd.DataFrame(F), AL

    # check of the machinery: the primary rule reproduces T_rec_primary
    F0, _ = fold_mccs(lambda m, u: (W, TAU)); T0p = s75.paired(F0, "Clock", sizes); TP = pd.read_csv(TABLES / "T_rec_primary.csv")
    assert np.allclose(T0p.d.values, TP.d.values, atol=1e-12) and np.allclose(T0p.p_w.values, TP.p_w.values, atol=1e-12)
    print("primary rule reproduces T_rec_primary")

    rows, choices, folds = [], [], []
    for variant, grid in VARIANTS.items():
        chosen = {}
        for m in MODELS:
            for u, gv in val[m].items():
                vm = {k: mcc_of(gv.y.values, (trailing(gv.proba.values, gv.session.values, k[0]) >= k[1]).astype(int)) for k in grid}
                wb, tb = max(grid, key=lambda k: (vm[k], -abs(k[1] - TAU), -abs(k[0] - W)))
                chosen[(m, u)] = (wb, tb); choices.append(dict(variant=variant, model=m, fold=int(u), w=wb, tau=tb, val_mcc=vm[(wb, tb)]))
        F, AL = fold_mccs(lambda m, u: chosen[(m, u)])
        T = s75.paired(F, "Clock", sizes); T.insert(0, "variant", variant)
        C = pd.DataFrame([c for c in choices if c["variant"] == variant])
        for m in MODELS:
            c = C[C.model == m]
            extra = dict(alarm=AL[m], w_median=c.w.median(), tau_median=c.tau.median(), primary_rule=int(((c.w == W) & (c.tau == TAU)).sum()),
                         val_mcc_mean=c.val_mcc.mean())
            if m == "Clock":
                rows.append(dict(variant=variant, model="Clock", mcc=F["Clock"].mean(), **extra))
            else:
                r = T[T.model == m].iloc[0].to_dict(); r.update(extra); rows.append(r)
        Fl = F.reset_index().melt(id_vars="index", var_name="model", value_name="mcc").rename(columns={"index": "recording"})
        Fl.insert(0, "variant", variant); folds.append(Fl)
    R = pd.DataFrame(rows); R.to_csv(TABLES / "T_rec_rule_val.csv", index=False)
    pd.DataFrame(choices).to_csv(TABLES / "T_rec_rule_val_choices.csv", index=False)
    pd.concat(folds, ignore_index=True).to_csv(TABLES / "T_rec_rule_val_folds.csv", index=False)
    print(R[["variant", "model", "mcc", "d", "lo", "hi", "p_t", "p_corr", "p_w", "p_bh", "higher", "alarm", "w_median",
             "tau_median", "primary_rule"]].round(3).to_string())
    hit = R[(R.model != "Clock") & (R.p_bh < 0.05) & (R.d > 0)]
    print("DECISION RULE 1 (a detector above the clock, adjusted p < 0.05):", "MET" if len(hit) else "not met")
    print(f"done in {time.time() - T0:.0f}s")
