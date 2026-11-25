"""Step 75 (revision 2). Statistics of the recording-level designs (step 74); no model is fitted here except the clock
refits that read off its cut point.

1. Primary comparison at the recording level: fold MCC of the primary rule (trailing mean over w = 61 windows,
   tau = 0.5) within each held-out recording that has both classes, LORO, each detector against the clock fitted the
   same way: paired t interval, paired t-test, the Nadeau-Bengio corrected t-test, Wilcoxon signed-rank test,
   Benjamini-Hochberg over the five detectors, minimum detectable difference (80% power, two-sided 5%, central t).
   Sample size for a true difference of 0.10. Corrected variance: s^2 (1/J + rho), rho = mean n_test/n_train over the J
   two-class folds. Projection assumption, stated explicitly: with N units of similar size, n_test/n_train is about
   1/(N - 1) and the share of two-class units stays J/N, so the inflation 1 + J rho stays about constant; the
   projection keeps the observed inflation fixed. (With rho itself held fixed, the corrected standard error cannot
   fall below s sqrt(rho), and the corrected MDD could never reach small differences.)
2. Pooled MCC, alarm rate, false-alarm rate averaged over units, alarm rate on units that never report sickness.
3. Restart-merged units (32): the same paired comparison.
4. Time-matched AUC at the recording level: bins as in the paper, groups = recordings; LPRO scoring (pairs of windows
   from two recordings scored by the model trained without both; pairs within a recording by its LORO model) and
   pooled LORO scoring, each minus elapsed time, 1,000 recording bootstrap resamples (closed form); detectors and the
   negative controls (clock, RF and GB on elapsed time).
5. The clock as a timer: its cut point on elapsed time (probability 0.5 before smoothing) in every fold of LOGO and
   LORO, refitted here with the primary settings.

Outputs: outputs/tables/T_rec_primary.csv, T_rec_power.csv, T_rec_restart.csv, T_rec_atime.csv, T_rec_clock_cut.csv"""
import sys, glob, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from csp.inference import *       # noqa: F401,F403
from csp.paths import PRED
from csp import design
from sklearn.preprocessing import RobustScaler


def paired(F, ref, units_n):
    rows = []
    J = len(F); rho = float(np.mean([units_n[u] / (units_n.sum() - units_n[u]) for u in F.index]))
    for m in SUP:
        dl = F[m] - F[ref]; s = dl.std(ddof=1); se = s / np.sqrt(J); q = sps.t.ppf(0.975, J - 1); h = q * se
        sec = np.sqrt((1 / J + rho)) * s; tc = dl.mean() / sec
        k = sps.t.ppf(0.975, J - 1) + sps.t.ppf(0.80, J - 1)
        rows.append(dict(model=m, mcc=F[m].mean(), mcc_half=q * F[m].std(ddof=1) / np.sqrt(J), ref=F[ref].mean(),
                         ref_half=q * F[ref].std(ddof=1) / np.sqrt(J), d=dl.mean(), lo=dl.mean() - h, hi=dl.mean() + h,
                         p_t=sps.ttest_rel(F[m], F[ref]).pvalue, p_corr=2 * sps.t.sf(abs(tc), J - 1),
                         p_w=sps.wilcoxon(F[m], F[ref]).pvalue if (dl.abs() > 1e-12).any() else 1.0,
                         higher=int((dl > 1e-12).sum()), n=J, sd=s, rho=rho, inflation=1 + J * rho,
                         mdd=k * se, mdd_corr=k * sec))
    T = pd.DataFrame(rows); T["p_bh"] = bh(T.p_w.values); return T


def n_for(sd, infl, delta=0.10):
    for n in range(3, 5000):
        if (sps.t.ppf(0.975, n - 1) + sps.t.ppf(0.80, n - 1)) * sd * np.sqrt(infl / n) <= delta: return n


if __name__ == "__main__":
    L = pd.read_csv(PRED / "P_rec_loro.csv").assign(hard=np.nan)
    main = L[L.model.isin(SUP + ["Clock"])]
    S, PF = summarise(main, unit="session", tm=False); PF = pd.DataFrame(PF)
    sizes = L[L.model == "Clock"].groupby("session").size()
    T = paired(PF, "Clock", sizes)
    A = S.set_index("model")
    for c in ("pooled_mcc", "pooled_alarm", "fa_all"):
        T[c] = T.model.map(A[c]); T[f"clock_{c}"] = A.loc["Clock", c]
    nev = {}                                         # alarm rate on the recordings that never report sickness
    for m, g in main.groupby("model"):
        g = g.reset_index(drop=True); pred = decisions(g); never = g.groupby("session").y.transform("sum").values == 0
        nev[m] = pred[never].mean(); n_never = g[never].session.nunique()
    T["never_rec_alarm"] = T.model.map(nev); T["clock_never_rec_alarm"] = nev["Clock"]; T["never_recordings"] = n_never
    T.to_csv(TABLES / "T_rec_primary.csv", index=False); print(T.round(3).to_string())
    pw = [dict(model=r.model, sd=r.sd, n=r.n, mdd=r.mdd, mdd_corr=r.mdd_corr, inflation=r.inflation,
               n010=n_for(r.sd, 1.0), n010_corr=n_for(r.sd, r.inflation)) for r in T.itertuples()]
    pd.DataFrame(pw).to_csv(TABLES / "T_rec_power.csv", index=False); print(pd.DataFrame(pw).round(3).to_string())

    R = pd.read_csv(PRED / "P_rec_restart.csv").assign(hard=np.nan); R = R[R.model.isin(SUP + ["Clock"])]
    SR, PR = summarise(R, unit="fold", tm=False); PR = pd.DataFrame(PR)
    TR = paired(PR, "Clock", R[R.model == "Clock"].groupby("fold").size())
    TR.to_csv(TABLES / "T_rec_restart.csv", index=False); print(TR[["model", "mcc", "ref", "d", "lo", "hi", "p_w", "p_bh", "n"]].round(3).to_string())

    # ---- time-matched AUC with recordings as units
    ck = L[L.model == "Clock"].reset_index(drop=True)
    yv = ck.y.values; tv = ck.t.values.astype(float); rec = ck.session.values
    AT = ATime(yv, tv, rec); ones = np.ones(len(AT.ug)); MB = boot_multiplicities(AT.ug, 1000, 0)
    Cref = AT.tables(tv); ref = AT.value(Cref, ones); ref_b = np.array([AT.value(Cref, m_) for m_ in MB])
    MODELS = SUP + ["Clock", "RF time only", "GB time only"]
    LORO = {}
    for m, g in L.groupby("model", sort=False):          # align by recording, in the order of ck (checked)
        g = pd.concat([g[g.session == r] for r in ck.session.unique()]).reset_index(drop=True)
        assert (g.y.values == yv).all() and np.allclose(g.t.values, tv); LORO[m] = trailing(g.proba.values, g.session.values, W)
    files = sorted(glob.glob(str(PRED / "lpro" / "pair_*.csv"))); assert len(files) == 559, len(files)
    pos_of = {r: np.where(rec == r)[0] for r in AT.ug}; PAIR = {m: {} for m in MODELS}
    for f in files:
        Pp = pd.read_csv(f); r, s = int(Pp.pair_r.iloc[0]), int(Pp.pair_s.iloc[0]); idx = np.concatenate([pos_of[r], pos_of[s]])
        for m in MODELS:
            q = Pp[Pp.model == m]; q = pd.concat([q[q.session == r], q[q.session == s]])
            assert (q.y.values == yv[idx]).all() and np.allclose(q.t.values, tv[idx])
            v = np.full(len(yv), np.nan); v[idx] = trailing(q.proba.values, rec[idx], W); PAIR[m][(r, s)] = v
    rows = []
    for m in MODELS:
        Cl = AT.tables_lpo(LORO[m], PAIR[m]); Cp = AT.tables(LORO[m])
        el, ep = AT.value(Cl, ones), AT.value(Cp, ones)
        dl = np.array([AT.value(Cl, m_) for m_ in MB]) - ref_b; dp = np.array([AT.value(Cp, m_) for m_ in MB]) - ref_b
        rows.append(dict(model=m, tm_lpro=el, d_lpro=el - ref, d_lpro_lo=np.percentile(dl, 2.5), d_lpro_hi=np.percentile(dl, 97.5),
                         tm_pooled=ep, d_pooled=ep - ref, d_pooled_lo=np.percentile(dp, 2.5), d_pooled_hi=np.percentile(dp, 97.5),
                         tm_ref=ref, tm_ref_lo=np.percentile(ref_b, 2.5), tm_ref_hi=np.percentile(ref_b, 97.5)))
    # share of matched pairs within one recording
    keep = (AT.npos.sum(1) >= 20) & (AT.nneg.sum(1) >= 20)
    within = sum((AT.npos[k] * AT.nneg[k]).sum() for k in np.where(keep)[0]); total = sum(AT.npos[k].sum() * AT.nneg[k].sum() for k in np.where(keep)[0])
    TA = pd.DataFrame(rows); TA["share_within"] = within / total
    TA.to_csv(TABLES / "T_rec_atime.csv", index=False); print(TA.round(3).to_string())

    # ---- clock cut points
    Xt = design.X[["elapsed_in_session"]].values.astype(float); cuts = []
    for name, units in (("LOGO", design.pid), ("LORO", design.sess)):
        for u in np.unique(units):
            tr = units != u; sc = RobustScaler().fit(Xt[tr]); m = design.lr().fit(sc.transform(Xt[tr]), design.y[tr])
            z = -m.intercept_[0] / m.coef_[0, 0]; cuts.append(dict(design=name, unit=int(u), cut_s=float(sc.center_[0] + z * sc.scale_[0]),
                                                                   slope=float(m.coef_[0, 0])))
    C = pd.DataFrame(cuts); C.to_csv(TABLES / "T_rec_clock_cut.csv", index=False)
    print(C.groupby("design").cut_s.describe().round(1).to_string())

    # ---- leakage at the person level (revision 2): the RF of the person-level run, unsmoothed window predictions pooled
    #      over the held-out recordings (threshold 0.5), the participant-held-out bar of Fig. 3. It replaces the earlier
    #      leave-one-recording-out run of step 22 (T_leakage_loro.csv, first environment), which the paper no longer uses.
    from sklearn.metrics import matthews_corrcoef, accuracy_score, roc_auc_score
    g = L[L.model == "RF"]; pr = (g.proba.values >= 0.5).astype(int)
    pd.DataFrame([dict(model="RF", split="leave one recording out, 76 features (person-level run)", acc=accuracy_score(g.y, pr),
                       mcc=matthews_corrcoef(g.y, pr), auc=roc_auc_score(g.y, g.proba))]).to_csv(TABLES / "T_rec_leakage.csv", index=False)
    print(pd.read_csv(TABLES / "T_rec_leakage.csv").round(4).to_string())
