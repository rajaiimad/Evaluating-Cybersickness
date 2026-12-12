"""Step 84 (added after the primary analysis, statistics of steps 82 and 83; Tables S38 and S39). No model is fitted.

A. The largest detector advantage over the clock compatible with the data: for every detector, the 95% interval of the
   fold-MCC difference from the clock over the 26 two-class recordings, plain (as in Table 4) and Nadeau-Bengio
   corrected, d +/- t(0.975, J-1) s sqrt(1/J + rho), rho = mean n_test/n_train (the correction of the corrected p of
   Table 4). For the primary rule (P_rec_loro.csv) and for the rules chosen on validation data (step 82).
C. Time + scenario references (step 83), mirroring the stimulus reference of step 79:
   C1 reference minus the clock, fold MCC (primary rule): paired t interval, Wilcoxon, BH over the four references of
      each feature set;
   C2 full detector minus the reference of the same learner, fold MCC: the same, BH over the four contrasts;
   C3 reference minus elapsed time, time-matched AUC with LPRO scoring and the 1,000 recording bootstrap resamples of
      step 75 (descriptive);
   C4 full detector minus the reference of the same learner, time-matched AUC (LPRO), difference on the same draws.
   share: (reference - elapsed time) / (full detector - elapsed time), point values, as in Sect. 4.2.

Outputs: outputs/tables/T_rec_bounds.csv, T_rec_scenario.csv"""
import sys, glob, pathlib, importlib.util
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from csp.inference import *       # noqa: F401,F403
from csp.paths import PRED
from csp.data import counts, rates

spec = importlib.util.spec_from_file_location("s75", ROOT / "pipeline" / "75_rec_stats.py"); s75 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s75)
TRAIT_NULL = 0.155          # null threshold of the trait control (step 78, Table 5); read from T_rec_controls below


def mcc_of(yy, pp): return rates(*counts(yy, pp))["mcc"]


if __name__ == "__main__":
    L = pd.read_csv(PRED / "P_rec_loro.csv"); S = pd.read_csv(PRED / "P_rec_loro_scen.csv")
    sizes = L[L.model == "Clock"].groupby("session").size()
    thr = pd.read_csv(TABLES / "T_rec_controls.csv"); thr = float(thr[thr.kind == "trait"].null_threshold.iloc[0])
    assert round(thr, 3) == TRAIT_NULL, thr

    # ---------------- A. bounds
    ck = L[L.model == "Clock"].reset_index(drop=True); yv = ck.y.values; tv = ck.t.values.astype(float); rec = ck.session.values
    RECS = {r: np.where(rec == r)[0] for r in np.unique(rec)}; TWO = [r for r, ix in RECS.items() if 0 < yv[ix].sum() < len(ix)]

    def aligned(D, m):
        g = D[D.model == m]; g = pd.concat([g[g.session == r] for r in ck.session.unique()]).reset_index(drop=True)
        assert (g.y.values == yv).all() and np.allclose(g.t.values, tv); return g

    def fold_mcc(g):
        pred = (trailing(g.proba.values, rec, W) >= TAU).astype(int)
        return pd.Series({r: mcc_of(yv[RECS[r]], pred[RECS[r]]) for r in TWO})

    def bounds(F, rule):
        T = s75.paired(F, "Clock", sizes); out = []
        for r in T.itertuples():
            q = sps.t.ppf(0.975, r.n - 1); hc = q * r.sd * np.sqrt(1 / r.n + r.rho)
            out.append(dict(rule=rule, model=r.model, n=r.n, d=r.d, lo=r.lo, hi=r.hi, lo_corr=r.d - hc, hi_corr=r.d + hc,
                            rho=r.rho, p_bh=r.p_bh))
        return out

    F0 = pd.DataFrame({m: fold_mcc(aligned(L, m)) for m in SUP + ["Clock"]})
    TP = pd.read_csv(TABLES / "T_rec_primary.csv"); B = bounds(F0, "primary (w = 61, tau = 0.5)")
    assert np.allclose([b["d"] for b in B], TP.d.values, atol=1e-12) and np.allclose([b["hi"] for b in B], TP.hi.values, atol=1e-12)
    FV = pd.read_csv(TABLES / "T_rec_rule_val_folds.csv")
    for variant, g in FV.groupby("variant", sort=False):
        Fv = g.pivot(index="recording", columns="model", values="mcc"); B += bounds(Fv, f"chosen on validation data ({variant})")
    TB = pd.DataFrame(B); TB.to_csv(TABLES / "T_rec_bounds.csv", index=False); print(TB.round(3).to_string())
    print("largest corrected upper limit:", TB.groupby("rule").hi_corr.max().round(3).to_dict())

    # ---------------- C. scenario references
    REFS = {tag: {m: f"{m} {tag}" for m in ("RF", "GB", "RF+GB", "LR")} for tag in ("scen", "scenpos")}
    LABEL = {"scen": "time + scenario", "scenpos": "time + scenario + position"}
    MCC = {m: F0[m] for m in SUP + ["Clock"]}
    for tag in REFS:
        for ref in REFS[tag].values(): MCC[ref] = fold_mcc(aligned(S, ref))
    rows = []

    def paired(a, b, family, contrast):
        dl = MCC[a] - MCC[b]; J = len(dl); h = sps.t.ppf(0.975, J - 1) * dl.std(ddof=1) / np.sqrt(J)
        rows.append(dict(family=family, contrast=contrast, measure="fold MCC", value=MCC[a].mean(), ref=MCC[b].mean(),
                         d=dl.mean(), lo=dl.mean() - h, hi=dl.mean() + h, p_w=sps.wilcoxon(MCC[a], MCC[b]).pvalue))
    for tag, M in REFS.items():
        for m, ref in M.items(): paired(ref, "Clock", f"{LABEL[tag]} vs clock", f"{ref} minus clock")
        for m, ref in M.items(): paired(m, ref, f"full vs {LABEL[tag]}", f"{m} minus {ref}")

    AT = ATime(yv, tv, rec); ones = np.ones(len(AT.ug)); MB = boot_multiplicities(AT.ug, 1000, 0)
    Cref = AT.tables(tv); ref_e = AT.value(Cref, ones); ref_b = np.array([AT.value(Cref, m_) for m_ in MB])
    pos_of = {r: np.where(rec == r)[0] for r in AT.ug}

    def lpro_value(folder, D, m):
        PAIR = {}
        for f in sorted(glob.glob(str(PRED / folder / "pair_*.csv"))):
            Pp = pd.read_csv(f); r, s = int(Pp.pair_r.iloc[0]), int(Pp.pair_s.iloc[0]); idx = np.concatenate([pos_of[r], pos_of[s]])
            q = Pp[Pp.model == m]; q = pd.concat([q[q.session == r], q[q.session == s]])
            assert (q.y.values == yv[idx]).all() and np.allclose(q.t.values, tv[idx])
            v = np.full(len(yv), np.nan); v[idx] = trailing(q.proba.values, rec[idx], W); PAIR[(r, s)] = v
        assert len(PAIR) == 559
        C = AT.tables_lpo(trailing(aligned(D, m).proba.values, rec, W), PAIR)
        return AT.value(C, ones), np.array([AT.value(C, m_) for m_ in MB])
    VAL = {m: lpro_value("lpro", L, m) for m in ("RF", "GB", "RF+GB", "LR")}
    TA = pd.read_csv(TABLES / "T_rec_atime.csv").set_index("model")
    for m in VAL: assert abs(VAL[m][0] - TA.loc[m, "tm_lpro"]) < 1e-12, m       # reproduces Tables 4 and S28
    for tag, M in REFS.items():
        for ref in M.values(): VAL[ref] = lpro_value("lpro_scen", S, ref)
        for m, ref in M.items():
            e, b = VAL[ref]; db = b - ref_b
            rows.append(dict(family=f"{LABEL[tag]} vs elapsed time", contrast=f"{ref} minus elapsed time", measure="time-matched AUC (LPRO)",
                             value=e, ref=ref_e, d=e - ref_e, lo=np.percentile(db, 2.5), hi=np.percentile(db, 97.5), p_w=np.nan,
                             share=(e - ref_e) / (VAL[m][0] - ref_e)))
        for m, ref in M.items():
            e1, b1 = VAL[m]; e2, b2 = VAL[ref]; db = b1 - b2
            rows.append(dict(family=f"full vs {LABEL[tag]}", contrast=f"{m} minus {ref}", measure="time-matched AUC (LPRO)",
                             value=e1, ref=e2, d=e1 - e2, lo=np.percentile(db, 2.5), hi=np.percentile(db, 97.5), p_w=np.nan))
    R = pd.DataFrame(rows)
    for (fam, meas), g in R[R.p_w.notna()].groupby(["family", "measure"]): R.loc[g.index, "p_bh"] = bh(g.p_w.values)
    R.to_csv(TABLES / "T_rec_scenario.csv", index=False); print(R.round(3).to_string())

    # ---------------- decision rule 2 of the plan
    full_sp = R[(R.family == "full vs time + scenario + position") & (R.measure == "time-matched AUC (LPRO)")]
    hit_a = full_sp[(full_sp.lo > 0) & (full_sp.d > thr)]
    vs_ck = R[R.family.str.endswith("vs clock")]; hit_b = vs_ck[(vs_ck.p_bh < 0.05) & (vs_ck.d > 0)]
    print("DECISION RULE 2a (full minus time+scenario+position AUC interval > 0 and above", thr, "):", "MET" if len(hit_a) else "not met")
    print("DECISION RULE 2b (a scenario reference above the clock, adjusted p < 0.05):", "MET" if len(hit_b) else "not met")
