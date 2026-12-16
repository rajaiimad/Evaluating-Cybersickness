"""Step 85 (added after the primary analysis, from saved predictions; no new fit). Recordings without any alarm.

Fold MCC is computed within each of the 26 two-class recordings. When a model predicts a single class in a recording
(no alarm, or an alarm in every window), the MCC has a zero denominator and is set to 0 (csp.data.rates), so every
model is averaged over the same 26 recordings. This step reports, for the primary rule (w = 61, tau = 0.5, LORO):
  no_alarm      two-class recordings in which the model raised no alarm (MCC = 0 by the convention)
  all_alarm     two-class recordings in which the model raised an alarm in every window (MCC = 0 by the convention)
  mcc_all       fold MCC over the 26 recordings (as in T_rec_primary)
  mcc_alarmed   fold MCC over the n_alarmed recordings in which the model raised some, but not only, alarms
  n_both        recordings in which both the model and the clock raised some, but not only, alarms (paired set)
  d_both        model minus clock fold MCC over the paired set
  higher_both   recordings of the paired set in which the model's MCC exceeds the clock's

Output: outputs/tables/T_rec_noalarm.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from csp.inference import *       # noqa: F401,F403
from csp.paths import PRED, TABLES
from csp.data import counts, rates

MODELS = ["RF", "GB", "RF+GB", "LR", "MLP", "Clock"]


def table(L):
    G = {m: {u: g for u, g in L[L.model == m].groupby("session")} for m in MODELS}
    two = [u for u, g in G["Clock"].items() if 0 < g.y.sum() < len(g)]
    assert len(two) == 26
    R = {}
    for m in MODELS:
        mcc, n_on = [], []
        for u in two:
            g = G[m][u]; a = (trailing(g.proba.values, g.session.values, W) >= TAU).astype(int)
            mcc.append(rates(*counts(g.y.values, a))["mcc"]); n_on.append((a.sum(), len(a)))
        none = np.array([k == 0 for k, n in n_on]); full = np.array([k == n for k, n in n_on])
        R[m] = (np.array(mcc), none, full, ~(none | full))
    rows = []
    for m in MODELS:
        mcc, none, full, mixed = R[m]; both = mixed & R["Clock"][3]; ck = R["Clock"][0]
        rows.append(dict(model=m, recordings=len(two), no_alarm=int(none.sum()), all_alarm=int(full.sum()),
                         mcc_all=mcc.mean(), n_alarmed=int(mixed.sum()), mcc_alarmed=mcc[mixed].mean(),
                         n_both=int(both.sum()), d_both=(mcc[both] - ck[both]).mean(), higher_both=int((mcc[both] > ck[both]).sum())))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    T = table(pd.read_csv(PRED / "P_rec_loro.csv"))
    T.to_csv(TABLES / "T_rec_noalarm.csv", index=False)
    print(T.round(3).to_string(index=False))
