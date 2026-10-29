"""Step 73 (revision). Player position as a possible second clock.

Without the 21 position features the tree ensembles fall below the clock (step 68). Each game uses a fixed course, so
position may encode progress along the course and the stimulus at that point rather than the user's state. This step
fits two position references with the learners and hyperparameters of the panel:
  POS        the 21 position features alone
  TIME+POS   elapsed time and the 21 position features
RF and GB (RF+GB is their mean), LOGO over the 22 reconstructed groups, the scaling and seeds of the primary analysis,
and the primary rule (w = 61, tau = 0.5). Fold MCC over the 16 two-class groups.

Specified before running (29 October 2026):
  1. each reference minus the clock (paired t interval, Wilcoxon test, Benjamini-Hochberg over the six references);
  2. each full detector (76 features, refitted in this environment by step 53, P_scen_logo) minus the TIME+POS
     reference of the same learner (paired t interval, Wilcoxon, Benjamini-Hochberg over the three contrasts).
  Reading: if the full detectors do not exceed TIME+POS (point estimate at or below zero), their margin over the clock
  is consistent with what elapsed time and position along the course provide, with no evidence of further telemetry
  information; if they exceed it, telemetry beyond position adds something at this rule. Neither reading is tested for
  significance as a claim, given 16 groups; both are reported as estimates with intervals.
The time-matched comparison (216 LPGO models per learner) is not run.

Outputs: outputs/predictions/P_rev_pos.csv, P_rev_timepos.csv; outputs/tables/T_rev_position.csv"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from csp import design
from csp.paths import PRED
from csp.inference import *       # noqa: F401,F403

POS = [c for c in design.PRIMARY if c.startswith("PlayerPosition")]
assert len(POS) == 21 and "elapsed_in_session" in design.PRIMARY
PANEL = {"RF": design.rf, "GB": design.gb, "RF+GB": None}
TREES = ["RF", "GB", "RF+GB"]


def paired(x, ref):
    dl = (x - ref).dropna(); h = sps.t.ppf(0.975, len(dl) - 1) * dl.std(ddof=1) / np.sqrt(len(dl))
    return dict(mcc=x.loc[dl.index].mean(), ref=ref.loc[dl.index].mean(), d=dl.mean(), lo=dl.mean() - h, hi=dl.mean() + h,
                p_w=sps.wilcoxon(dl).pvalue if (dl.abs() > 1e-12).any() else 1.0, higher=int((dl > 1e-12).sum()), n=len(dl))


if __name__ == "__main__":
    design.run("rev_pos", design.pid, POS, PANEL)
    design.run("rev_timepos", design.pid, ["elapsed_in_session"] + POS, PANEL)
    P = [load("rev_pos").assign(model=lambda d: "Position " + d.model),
         load("rev_timepos").assign(model=lambda d: "Time+position " + d.model),
         load("primary_clock"),
         pd.read_csv(PRED / "rev" / "P_scen_logo.csv").query("model in @TREES").assign(model=lambda d: "Full " + d.model)]
    S, PF = summarise(pd.concat([p.assign(hard=np.nan) for p in P], ignore_index=True), tm=False)
    rows = []
    for kind in ("Position", "Time+position"):
        for m in TREES:
            rows.append(dict(contrast=f"{kind} {m} minus clock", family="vs clock", **paired(PF[f"{kind} {m}"], PF["Clock"])))
    for m in TREES:
        rows.append(dict(contrast=f"Full {m} minus time+position {m}", family="full vs time+position",
                         **paired(PF[f"Full {m}"], PF[f"Time+position {m}"])))
    T = pd.DataFrame(rows)
    for f_, g in T.groupby("family"): T.loc[g.index, "p_w_bh"] = bh(g.p_w.values)
    A = S.set_index("model")[["mcc", "alarm", "pooled_mcc"]]
    T["alarm"] = [A.loc[r.contrast.split(" minus ")[0].replace("Position", "Position").strip(), "alarm"]
                  if r.contrast.split(" minus ")[0] in A.index else np.nan for r in T.itertuples()]
    T.to_csv(TABLES / "T_rev_position.csv", index=False)
    print(A.round(3).to_string()); print(T.round(3).to_string())
