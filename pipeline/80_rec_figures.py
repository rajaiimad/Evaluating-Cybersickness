"""Step 80 (revision 2). Figures of the person-level (recording) design, from the outputs of steps 69 (UNIT=rec), 74,
75, 78 and 79. Every plotted value is read from these outputs.

  fig1_protocol_rec.png  simple version of Fig. 1 (evaluation protocol; the published figure is a drawn schematic)
  fig3_primary_rec.png   Fig. 4  primary comparison: (a) fold MCC over the two-class recordings with the per-recording
                                 values, (b) time-matched AUC (LPRO and pooled LORO scoring, time+position references),
                                 (c) held-out onset log-likelihood against the time-only hazard (T_rec_primary, P_rec_loro,
                                 T_rec_atime, T_rec_stimulus, T_rec_hazard)
  fig6_controls_rec.png  Fig. 5  controls at the recording level (T_rec_atime, T_rec_controls)

Usage: python pipeline/80_rec_figures.py"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
import numpy as np, pandas as pd
from csp.paths import TABLES, PRED, FIGS as OUT
from csp.data import counts, rates

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "axes.edgecolor": "#52514e",
                     "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e"})
COL = {"RF": "#2a78d6", "GB": "#eb6834", "RF+GB": "#1baf7a", "LR": "#eda100", "MLP": "#e87ba4", "Clock": "#52514e"}
DET = ["RF", "GB", "RF+GB", "LR", "MLP"]; ORDER = DET + ["Clock"]; GRID = dict(color="#d9d8d4", lw=0.5)
DF = pd.read_csv(TABLES / "T_dataset_facts.csv").set_index("name").value
PRIM = pd.read_csv(TABLES / "T_rec_primary.csv").set_index("model")
AT = pd.read_csv(TABLES / "T_rec_atime.csv").set_index("model")
ST = pd.read_csv(TABLES / "T_rec_stimulus.csv"); HZ = pd.read_csv(TABLES / "T_rec_hazard.csv")
CT = pd.read_csv(TABLES / "T_rec_controls.csv")


def tag(ax, s, x=-0.14):
    ax.text(x, 1.04, s, transform=ax.transAxes, fontsize=9, fontweight="bold")


def rec_mcc(g):
    s_ = g.groupby("session").proba.transform(lambda x: x.rolling(61, min_periods=1).mean()); pr = (s_ >= 0.5).astype(int)
    out = {}
    for r, gg in g.assign(pr=pr).groupby("session"):
        yy = gg.y.values
        if 0 < yy.sum() < len(yy): out[r] = rates(*counts(yy, gg.pr.values))["mcc"]
    return pd.Series(out)


# ---------------- Fig. 1: protocol ----------------
n_rec, n_two = int(DF["recordings"]), int(PRIM["n"].iloc[0])
stages = [
    ("Public VR gameplay dataset", f"{int(DF['windows']):,} windows, {n_rec} recordings, four severity levels", "#f2f2f2", "#7f7f7f"),
    ("Recordings as participants", "one recording per person: strongly supported, not proven", "#e3ecf7", "#2a78d6"),
    ("Participant-disjoint evaluation", f"leave-one-recording-out: {n_rec} folds, {n_two} with both classes", "#e3ecf7", "#2a78d6"),
    ("Past-only features, unit variables excluded", f"{int(DF['features_primary'])} features; participant descriptor indicators left out", "#e3ecf7", "#2a78d6"),
    ("Training-only preprocessing", "robust scaling fitted on training recordings; no oversampling", "#e3ecf7", "#2a78d6"),
    ("Five detectors and an elapsed-time clock", "RF, GB, RF+GB, LR, MLP; the clock is the reference", "#eeecf6", "#4a3aa7"),
    ("One fixed operating rule", "trailing mean over w = 61 windows, threshold τ = 0.5, for all", "#eeecf6", "#4a3aa7"),
    ("Comparison with elapsed time", "fold MCC vs the clock; time-matched AUC (LPRO); hazard of onset", "#e6f3ea", "#008300"),
    ("References for the stimulus", "elapsed time and player position along the course", "#e6f3ea", "#008300"),
    ("Controls and sensitivity", "synthetic signals, time-only models, randomization; LOGO", "#fcebe4", "#eb6834"),
]
fig, ax = plt.subplots(figsize=(4.6, 6.2)); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
n = len(stages); top = 9.6; step = 9.2 / (n - 1); h = 0.74; ys = []
for i, (t1, t2, fc, ec) in enumerate(stages):
    y = top - i * step; ys.append(y)
    ax.add_patch(FancyBboxPatch((0.8, y - h / 2), 9.1, h, boxstyle="round,pad=0.02,rounding_size=0.12", lw=0.9,
                                edgecolor=ec, facecolor=fc))
    ax.text(5.35, y + 0.13, t1, ha="center", va="center", fontsize=7.6, fontweight="bold", color="#0b0b0b")
    ax.text(5.35, y - 0.18, t2, ha="center", va="center", fontsize=6.1, color="#333333")
for i in range(n - 1):
    ax.add_patch(FancyArrowPatch((5.35, ys[i] - h / 2), (5.35, ys[i + 1] + h / 2), arrowstyle="-|>",
                                 mutation_scale=7, lw=0.8, color="#555555"))
ax.plot([0.45, 0.45], [ys[1] + h / 2, ys[4] - h / 2], color="#2a78d6", lw=0.9)
ax.text(0.2, (ys[1] + ys[4]) / 2, "leakage control", rotation=90, ha="center", va="center", fontsize=7,
        color="#2a78d6", style="italic")
fig.savefig(OUT / "fig1_protocol_rec.png", bbox_inches="tight", pad_inches=0.02); plt.close(fig)

# ---------------- Fig. 4: primary comparison at the person level ----------------
L = pd.read_csv(PRED / "P_rec_loro.csv"); FM = {m: rec_mcc(L[L.model == m]) for m in ORDER}
for m in DET: assert abs(FM[m].mean() - PRIM.loc[m, "mcc"]) < 1e-9, m
assert abs(FM["Clock"].mean() - PRIM["ref"].iloc[0]) < 1e-9
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7)); x = np.arange(len(ORDER)); rng = np.random.default_rng(1)
a = ax[0]; v = [PRIM.loc[m, "mcc"] for m in DET] + [PRIM["ref"].iloc[0]]
hw = [PRIM.loc[m, "mcc_half"] for m in DET] + [PRIM["ref_half"].iloc[0]]
a.bar(x, v, color=[COL[m] for m in ORDER], width=0.66, edgecolor="white", linewidth=0.8)
for i, m in enumerate(ORDER):
    a.scatter(i + rng.uniform(-0.2, 0.2, len(FM[m])), FM[m].values, s=4, color="#0b0b0b", zorder=3, lw=0)
a.errorbar(x, v, yerr=hw, fmt="none", ecolor="#0b0b0b", elinewidth=0.8, capsize=2, zorder=4)
a.axhline(v[-1], color=COL["Clock"], ls=":", lw=0.9); a.set_ylabel(f"MCC, {n_two} two-class recordings"); tag(a, "(a)")
a.set_xticks(x); a.set_xticklabels(ORDER, rotation=40, ha="right", fontsize=7)
a = ax[1]; ref = AT.tm_ref.iloc[0]; TP = {"RF": "RF time+position", "GB": "GB time+position", "RF+GB": "RF+GB time+position"}
for i, m in enumerate(DET):
    r = AT.loc[m]
    a.errorbar(i - 0.14, r.tm_lpro, yerr=[[r.d_lpro - r.d_lpro_lo], [r.d_lpro_hi - r.d_lpro]], fmt="o", ms=5,
               color=COL[m], mec="#0b0b0b", mew=0.4, elinewidth=0.9, capsize=2)
    a.plot(i + 0.05, r.tm_pooled, "o", ms=5, mfc="white", color=COL[m], mew=1.0)
    if m in TP:
        s = ST[(ST.measure != "fold MCC") & (ST.contrast == f"{TP[m]} minus elapsed time")].iloc[0]
        a.errorbar(i + 0.22, s.value, yerr=[[s.d - s.lo], [s.hi - s.d]], fmt="^", ms=4.5, mfc="white", color="#0b0b0b",
                   elinewidth=0.8, capsize=1.5)
a.errorbar(5, ref, yerr=[[ref - AT.tm_ref_lo.iloc[0]], [AT.tm_ref_hi.iloc[0] - ref]], fmt="s", ms=5, color=COL["Clock"],
           elinewidth=0.9, capsize=2)
a.axhline(ref, color=COL["Clock"], ls=":", lw=0.9); a.axhline(0.5, color="#b0aea8", ls="--", lw=0.7)
a.set_xticks(range(6)); a.set_xticklabels(DET + ["elapsed\ntime"], rotation=40, ha="right", fontsize=7)
a.set_ylabel("Time-matched AUC, $A_{time}$"); a.set_ylim(0.4, 0.93); tag(a, "(b)")
a.legend(handles=[Line2D([], [], marker="o", ls="", color="#52514e", ms=5, label="LPRO"),
                  Line2D([], [], marker="o", ls="", mfc="white", color="#52514e", ms=5, label="pooled LORO"),
                  Line2D([], [], marker="^", ls="", mfc="white", color="#0b0b0b", ms=4.5, label="time + position")],
         fontsize=6.0, frameon=False, loc="upper right")
a = ax[2]; hz = HZ[HZ.lo.notna()].reset_index(drop=True)
for i, r in hz.iterrows():
    a.errorbar(i, r.d, yerr=[[r.d - r.lo], [r.hi - r.d]], fmt="o", ms=5, color="#2a78d6", elinewidth=0.9, capsize=2)
a.axhline(0, color="#52514e", lw=0.8); a.set_xlim(-0.6, len(hz) - 0.4); a.set_xticks(range(len(hz)))
a.set_xticklabels(["LR, time +\n76 features", "GB,\n76 features"], fontsize=7)
a.set_ylabel("Onset log-likelihood per window,\nminus time-only hazard"); tag(a, "(c)", -0.3)
for a in ax:
    a.grid(axis="y", **GRID); a.set_axisbelow(True)
fig.tight_layout(w_pad=1.4); fig.savefig(OUT / "fig3_primary_rec.png", bbox_inches="tight", pad_inches=0.03); plt.close(fig)

# ---------------- Fig. 5: controls at the recording level ----------------
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [0.9, 1.0, 1.0]})
a = ax[0]; NEG = ["Clock", "RF time only", "GB time only"]
for i, m in enumerate(NEG):
    r = AT.loc[m]
    a.errorbar(i - 0.12, r.d_pooled, yerr=[[r.d_pooled - r.d_pooled_lo], [r.d_pooled_hi - r.d_pooled]], fmt="o", ms=5,
               mfc="white", color="#52514e", mew=1.0, elinewidth=0.9, capsize=2)
    a.errorbar(i + 0.12, r.d_lpro, yerr=[[r.d_lpro - r.d_lpro_lo], [r.d_lpro_hi - r.d_lpro]], fmt="o", ms=5,
               color="#2a78d6", elinewidth=0.9, capsize=2)
a.axhline(0, color="#52514e", lw=0.8); a.set_xticks(range(3))
a.set_xticklabels(["Clock\n(LR, time)", "RF,\ntime-only", "GB,\ntime-only"], fontsize=6.6); a.set_xlim(-0.5, 2.5)
a.set_ylabel("$A_{time}$ minus elapsed time"); a.grid(axis="y", **GRID); a.set_axisbelow(True)
a.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", color="#52514e", ms=5, label="pooled LORO"),
                  Line2D([], [], marker="o", ls="", color="#2a78d6", ms=5, label="LPRO")],
         fontsize=6.3, frameon=False, loc="lower right"); tag(a, "(a)", -0.25)
TESTS = [("mcc_det", "MCC, paired $t$ test", "#eb6834", "^", "-"), ("pooled_det", "$A_{time}$, pooled LORO", "#8a8984", "o", "--"),
         ("lpro_det", "$A_{time}$, LPRO", "#2a78d6", "o", "-"), ("lpro_det_null", "$A_{time}$, LPRO, null threshold", "#2a78d6", "o", ":")]
for a, kind, lab in [(ax[1], "state", "(b)"), (ax[2], "trait", "(c)")]:
    c = CT[CT.kind == kind].sort_values("delta")
    for k, name, col, mk, ls in TESTS:
        a.plot(c.delta, c[k], marker=mk, ms=3.5, lw=1.2, color=col, ls=ls, label=name,
               mfc="white" if k in ("pooled_det", "lpro_det_null") else col)
    a.axhline(0.025, color="#b0aea8", ls=":", lw=0.8); a.axhline(0.8, color="#b0aea8", ls="--", lw=0.7)
    a.set_ylim(-0.02, 1.02); a.set_xlabel(f"Signal strength δ ({kind} signal)")
    a.set_ylabel("Share of replicates detected"); a.grid(**GRID); a.set_axisbelow(True); tag(a, lab, -0.2)
ax[2].legend(*ax[1].get_legend_handles_labels(), fontsize=6.0, frameon=False, loc="upper left")
fig.tight_layout(w_pad=1.3); fig.savefig(OUT / "fig6_controls_rec.png", bbox_inches="tight", pad_inches=0.03); plt.close(fig)
print("person-level figures written")
