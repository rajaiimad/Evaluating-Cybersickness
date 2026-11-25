"""numbers_changed.csv: the headline numbers of manuscript v24 (descriptor-group primary design) next to their v25
counterparts (person-level primary design), both read from the code outputs, with the reason for each change.
Usage (from src-J3): python cybersickness-safety/audit/v25/numbers_changed.py revision_R1/IEEE_Access_v25"""
import sys, pathlib
import pandas as pd

T = pathlib.Path(__file__).resolve().parents[2] / "outputs" / "tables"; OUT = pathlib.Path(sys.argv[1])
r = lambda n, i=None: pd.read_csv(T / f"{n}.csv").set_index(i) if i else pd.read_csv(T / f"{n}.csv")
f3 = lambda x: f"{x:.3f}"; sg = lambda x: ("+" if x >= 0 else "−") + f"{abs(x):.3f}"
rng = lambda s, f=f3: f"{f(s.min())} to {f(s.max())}"
G, P = r("T_primary_stats", "model"), r("T_rec_primary", "model"); LG, A = r("T_lpgo_atime", "model"), r("T_rec_atime", "model")
GW, PW = r("T_rev_power", "model"), r("T_rec_power", "model"); GH, H = r("T_rev_hazard"), r("T_rec_hazard")
FX, RP = r("T_audit_perm_mcc_fixed200", "learner"), r("T_rec_perm"); PS = r("T_rev_perm_strat"); GP = r("T_primary", "model")
import re, docx
_ab = docx.Document(str(OUT.parent / "IEEE_Access_v24" / "Cybersickness_IEEE_Access_v24.docx")).paragraphs[8].text
V24_ABS = len(re.findall(r"\d+(?:\.\d+)?", _ab.split("-", 1)[1]))
D5 = ["RF", "GB", "RF+GB", "LR", "MLP"]; TO = ["Clock", "RF time only", "GB time only"]
rows = [
    ("Primary held-out unit", "reconstructed group (22; 16 two-class)", "recording = participant (35; 26 two-class)",
     "T_dataset_facts", "T_rec_primary.n", "unit change (Section IV-B): creators' thesis and per-user table"),
    ("Clock fold-mean MCC", f3(G.clock_mcc.iloc[0]), f3(P.ref.iloc[0]), "T_primary_stats.clock_mcc", "T_rec_primary.ref", "unit change"),
    ("Detector fold-mean MCC", rng(G.mcc), rng(P.mcc), "T_primary_stats.mcc", "T_rec_primary.mcc", "unit change"),
    ("Detector minus clock (fold MCC)", rng(G.dmcc, sg), rng(P.d, sg), "T_primary_stats.dmcc", "T_rec_primary.d",
     "unit change; tree ensembles move from above to below the clock"),
    ("BH-adjusted Wilcoxon p", f3(G.p_bh5.min()), f3(P.p_bh.min()), "T_primary_stats.p_bh5", "T_rec_primary.p_bh", "unit change"),
    ("Units needed for a 0.10 difference (corrected)", f"{GW.n010_nb.min()} to {GW.n010_nb.max()} groups",
     f"{PW.n010_corr.min()} to {PW.n010_corr.max()} participants", "T_rev_power.n010_nb", "T_rec_power.n010_corr", "unit change"),
    ("Time-matched AUC of elapsed time", f3(LG.tm_ref.iloc[0]), f3(A.tm_ref.iloc[0]), "T_lpgo_atime.tm_ref", "T_rec_atime.tm_ref",
     "bootstrap unit changes; point estimate identical"),
    ("Detector minus elapsed time, pair scoring", rng(LG.loc[D5, "d_lpo"], sg), rng(A.loc[D5, "d_lpro"], sg), "T_lpgo_atime.d_lpo",
     "T_rec_atime.d_lpro", "LPGO replaced by LPRO; RF interval now excludes zero (reported, read against the trait null threshold)"),
    ("Pooling bias for time-only models", rng(LG.loc[TO, "tm_lpo"] - LG.loc[TO, "tm_pooled"]), rng(A.loc[TO, "tm_lpro"] - A.loc[TO, "tm_pooled"]),
     "T_lpgo_atime", "T_rec_atime", "unit change"),
    ("Hazard: change in held-out log-likelihood per window", rng(GH[GH.lo.notna()].d, sg), rng(H[H.lo.notna()].d, sg), "T_rev_hazard.d",
     "T_rec_hazard.d", "promoted to a main analysis; intervals now exclude zero (telemetry worse)"),
    ("Fold-MCC randomization, BH p of the tree ensembles", f"{FX.loc[['RF', 'GB', 'RF+GB'], 'p_bh'].max():.3f} (donor null)",
     f"{RP[(RP.variant == 'full') & RP.learner.isin(['RF', 'GB', 'RF+GB'])].p_bh.min():.4f} to "
     f"{RP[(RP.variant == 'full') & RP.learner.isin(['RF', 'GB', 'RF+GB'])].p_bh.max():.3f} (76 features); "
     f"{RP[RP.variant == 'nopos'].p_bh.min():.3f} minimum without position", "T_audit_perm_mcc_fixed200.p_bh", "T_rec_perm.p_bh",
     "person-level constrained permutation; result removed from the abstract (does not hold without position)"),
    ("Time-matched randomization test, minimum BH p", f3(PS.p_perm_bh.min()), "not rerun at person level (descriptor-group result kept, Section V-E)",
     "T_rev_perm_strat.p_perm_bh", "", "kept as sensitivity"),
    ("Pooled alarm rate, clock", f3(GP.loc["Clock", "pooled_alarm"]), f3(P.clock_pooled_alarm.iloc[0]), "T_primary.pooled_alarm",
     "T_rec_primary.clock_pooled_alarm", "unit change"),
    ("Abstract numbers", f"{V24_ABS} numbers", "4 numbers: 35, 2.5, 0.31, 0.99", "v24 abstract", "v25_numbers.csv (abstract)",
     "abstract rewritten (Problem 2d)"),
]
pd.DataFrame(rows, columns=["quantity", "v24", "v25", "source_v24", "source_v25", "reason"]).to_csv(OUT / "numbers_changed.csv", index=False)
print(pd.DataFrame(rows).iloc[:, :3].to_string())
