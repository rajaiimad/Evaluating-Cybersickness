"""Step 79 (revision 2). The stimulus reference at the recording level: RF and GB on elapsed time and the 21 player
position features (position along the course), from step 74 (tp mode), against the clock and elapsed time, and the full
76-feature detectors against it.

1. Fold MCC (primary rule) over the 26 two-class recordings, LORO: reference minus clock, and full detector minus the
   time+position reference of the same learner (paired t interval, Wilcoxon, Benjamini-Hochberg within each family).
2. Time-matched AUC, LPRO scoring, with the 1,000 recording-bootstrap resamples of step 75: reference minus elapsed time,
   and full detector minus the reference of the same learner (difference of the two LPRO estimates on the same draws).

Output: outputs/tables/T_rec_stimulus.csv"""
import sys, glob, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from csp.inference import *       # noqa: F401,F403
from csp.paths import PRED
from csp.data import counts, rates

PAIRMAP = {"RF": "RF time+position", "GB": "GB time+position", "RF+GB": "RF+GB time+position"}


def rec_scores(L, models, ck):
    out = {}
    for m in models:
        g = L[L.model == m]; g = pd.concat([g[g.session == r] for r in ck.session.unique()]).reset_index(drop=True)
        assert (g.y.values == ck.y.values).all() and np.allclose(g.t.values, ck.t.values); out[m] = g
    return out


if __name__ == "__main__":
    L = pd.read_csv(PRED / "P_rec_loro.csv"); T = pd.read_csv(PRED / "P_rec_loro_tp.csv")
    ck = L[L.model == "Clock"].reset_index(drop=True); yv = ck.y.values; tv = ck.t.values.astype(float); rec = ck.session.values
    G = {**rec_scores(L, ["RF", "GB", "RF+GB", "Clock"], ck), **rec_scores(T, list(PAIRMAP.values()), ck)}
    RECS = {r: np.where(rec == r)[0] for r in np.unique(rec)}; TWO = [r for r, ix in RECS.items() if 0 < yv[ix].sum() < len(ix)]
    MCC = {}
    for m, g in G.items():
        pred = (trailing(g.proba.values, rec, W) >= TAU).astype(int)
        MCC[m] = pd.Series({r: rates(*counts(yv[RECS[r]], pred[RECS[r]]))["mcc"] for r in TWO})
    rows = []

    def paired(a, b, family, contrast):
        dl = MCC[a] - MCC[b]; J = len(dl); h = sps.t.ppf(0.975, J - 1) * dl.std(ddof=1) / np.sqrt(J)
        rows.append(dict(family=family, contrast=contrast, measure="fold MCC", value=MCC[a].mean(), ref=MCC[b].mean(),
                         d=dl.mean(), lo=dl.mean() - h, hi=dl.mean() + h, p_w=sps.wilcoxon(MCC[a], MCC[b]).pvalue))
    for m, tp in PAIRMAP.items():
        paired(tp, "Clock", "time+position vs clock", f"{tp} minus clock")
    for m, tp in PAIRMAP.items():
        paired(m, tp, "full vs time+position", f"{m} minus {tp}")
    # time-matched AUC
    AT = ATime(yv, tv, rec); ones = np.ones(len(AT.ug)); MB = boot_multiplicities(AT.ug, 1000, 0)
    Cref = AT.tables(tv); ref = AT.value(Cref, ones); ref_b = np.array([AT.value(Cref, m_) for m_ in MB])
    pos_of = {r: np.where(rec == r)[0] for r in AT.ug}

    def lpro_value(folder, m):
        PAIR = {}
        for f in sorted(glob.glob(str(PRED / folder / "pair_*.csv"))):
            Pp = pd.read_csv(f); r, s = int(Pp.pair_r.iloc[0]), int(Pp.pair_s.iloc[0]); idx = np.concatenate([pos_of[r], pos_of[s]])
            q = Pp[Pp.model == m]; q = pd.concat([q[q.session == r], q[q.session == s]])
            assert (q.y.values == yv[idx]).all()
            v = np.full(len(yv), np.nan); v[idx] = trailing(q.proba.values, rec[idx], W); PAIR[(r, s)] = v
        assert len(PAIR) == 559
        C = AT.tables_lpo(trailing(G[m].proba.values, rec, W), PAIR)
        return AT.value(C, ones), np.array([AT.value(C, m_) for m_ in MB])
    VAL = {m: lpro_value("lpro", m) for m in ["RF", "GB", "RF+GB"]}
    VAL.update({tp: lpro_value("lpro_tp", tp) for tp in PAIRMAP.values()})
    for tp in PAIRMAP.values():
        e, b = VAL[tp]; db = b - ref_b
        rows.append(dict(family="time+position vs elapsed time", contrast=f"{tp} minus elapsed time", measure="time-matched AUC (LPRO)",
                         value=e, ref=ref, d=e - ref, lo=np.percentile(db, 2.5), hi=np.percentile(db, 97.5), p_w=np.nan))
    for m, tp in PAIRMAP.items():
        e1, b1 = VAL[m]; e2, b2 = VAL[tp]; db = b1 - b2
        rows.append(dict(family="full vs time+position", contrast=f"{m} minus {tp}", measure="time-matched AUC (LPRO)",
                         value=e1, ref=e2, d=e1 - e2, lo=np.percentile(db, 2.5), hi=np.percentile(db, 97.5), p_w=np.nan))
    R = pd.DataFrame(rows)
    for (fam, meas), g in R[R.p_w.notna()].groupby(["family", "measure"]): R.loc[g.index, "p_bh"] = bh(g.p_w.values)
    R.to_csv(TABLES / "T_rec_stimulus.csv", index=False); print(R.round(3).to_string())
