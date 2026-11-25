"""Independent verification of manuscript v25 and its Supporting Information.

Part 1 (provenance): every number the v25 builder logged (v25_numbers.csv) is printed in the documents, and every
numeral of the abstract is one of the logged values.
Part 2 (independent recomputation): the person-level results are recomputed from the window-level predictions and the
replicate files with code that does not call the step 75 to 79 functions (sklearn's matthews_corrcoef, scipy's tests,
a separate Benjamini-Hochberg, csp.metrics.time_matched_auc for the pooled time-matched AUC, which is the resampling
estimator and not the closed form of csp.inference.ATime), and the printed values are compared with them.

Usage (from cybersickness-safety):  python audit/v25/verify_v25.py <folder with the v25 .docx files and v25_numbers.csv>"""
import re, sys, pathlib
import numpy as np, pandas as pd, docx
from scipy import stats
from sklearn.metrics import matthews_corrcoef

ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from csp.metrics import time_matched_auc, W, TAU     # noqa: E402
OUT = pathlib.Path(sys.argv[1]); PRED = ROOT / "outputs" / "predictions"; TAB = ROOT / "outputs" / "tables"
FAIL = []


def check(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else f"   {detail}")); (None if ok else FAIL.append(name))


def doc_text(p):
    D = docx.Document(str(p)); parts = [q.text for q in D.paragraphs]
    for t in D.tables:
        for r in t.rows:
            for c in r.cells: parts.append(c.text)
    return "\n".join(parts)


TAG = sys.argv[2] if len(sys.argv) > 2 else "v25"
MS = doc_text(OUT / f"Cybersickness_IEEE_Access_{TAG}.docx"); SI = doc_text(OUT / f"Cybersickness_IEEE_Access_{TAG}_Supplementary.docx")
BOTH = MS + "\n" + SI
f3 = lambda x: f"{x:.3f}"; sg = lambda x: ("+" if x >= 0 else "−") + f"{abs(x):.3f}"

# ------------------------------------------------------------------ part 1: provenance
print("== 1. provenance of printed numbers")
U = pd.read_csv(OUT / f"{TAG}_numbers.csv")
miss = [r for r in U.itertuples() if r.key != "cell" and str(r.printed) not in BOTH]
check(f"{len(U)} logged numbers are printed", not miss, [(r.key, r.printed) for r in miss[:5]])
nosrc = U[U.source.isna() | (U.source.astype(str).str.strip() == "")]
check("every logged number has a source", nosrc.empty, nosrc.head().to_dict("records"))
ab = re.search(r"ABSTRACT\s*-\s*(.*)", MS).group(1)
nums = re.findall(r"\d+(?:\.\d+)?", ab)
check(f"abstract: {len(ab.split())} words (<= 250), {len(nums)} numbers (<= 6)", len(ab.split()) <= 250 and len(nums) <= 6, nums)
abs_logged = set(U[U["where"] == "abstract"].printed.astype(str))
check("every abstract numeral is a logged value", all(any(n in v for v in abs_logged) for n in nums), (nums, abs_logged))
for bad in ["E-DDQN", "companion manuscript", "reinforcement learning detector", "Beyond the Curated", "one person may appear"]:
    check(f"absent: {bad!r}", bad.lower() not in BOTH.lower())

# Tables S35 to S37 (descriptor-group tables of the previous main text) equal the frozen printed copies that step 40
# verifies against the code (reference/paper_tables/Table_II..IV)
import csv as _csv
from docx.oxml.ns import qn as _qn
_SI = docx.Document(str(OUT / f"Cybersickness_IEEE_Access_{TAG}_Supplementary.docx")); _cap = None; _T = {}
for el in _SI.element.body.iterchildren():
    if el.tag == _qn("w:p"):
        t = "".join(x.text or "" for x in el.iter(_qn("w:t"))).strip()
        if t.startswith("TABLE S"): _cap = t
    elif el.tag == _qn("w:tbl") and _cap in ("TABLE S35", "TABLE S36", "TABLE S37"):
        _T[_cap] = [[" ".join("".join(n.text or "" for n in q.iter() if n.tag in (_qn("w:t"), _qn("m:t"))) for q in tc.iter(_qn("w:p"))).strip()
                     for tc in tr.iter(_qn("w:tc"))] for tr in el.iter(_qn("w:tr"))]
REF = ROOT / "reference" / "paper_tables"
for cap, name, nh in (("TABLE S35", "Table_II", 2), ("TABLE S36", "Table_III", 1), ("TABLE S37", "Table_IV", 2)):
    ref = list(_csv.reader(open(REF / f"{name}.csv", encoding="utf-8")))
    check(f"{cap} equals the step-40-verified printed table {name}", cap in _T and _T[cap][nh:] == ref,
          (len(_T.get(cap, [])), len(ref)))

# no refit of a descriptor-group detector is printed: the full-detector rows of Tables S12 and S16 carry the values of
# the descriptor-group fits (T_primary_stats, T_lpgo_atime), and Tables S9 and S20 carry no refit column
_rows = {}
for el in _SI.element.body.iterchildren():
    if el.tag == _qn("w:p"):
        t = "".join(x.text or "" for x in el.iter(_qn("w:t"))).strip()
        if t.startswith("TABLE S"): _cap = t
    elif el.tag == _qn("w:tbl"):
        _rows[_cap] = [[" ".join("".join(n.text or "" for n in q.iter() if n.tag == _qn("w:t")) for q in tc.iter(_qn("w:p"))).strip()
                        for tc in tr.iter(_qn("w:tc"))] for tr in el.iter(_qn("w:tr"))]
_G = pd.read_csv(TAB / "T_primary_stats.csv").set_index("model"); _LG = pd.read_csv(TAB / "T_lpgo_atime.csv").set_index("model")
for m in ["RF", "GB", "RF+GB", "LR"]:
    r = [x for x in _rows["TABLE S12"] if x[0] == m][0]
    check(f"Table S12 {m}: fold MCC, ΔMCC and ΔAtime are the descriptor-group values",
          r[1] == f3(_G.loc[m, "mcc"]) and r[2] == sg(_G.loc[m, "dmcc"]) and r[4].split()[0] == sg(_LG.loc[m, "d_lpo"]), r[:5])
for m in ["RF", "GB", "RF+GB"]:
    r = [x for x in _rows["TABLE S16"] if x[0].startswith("Full detector minus") and x[1] == m][0]
    check(f"Table S16 full {m}: fold MCC is the descriptor-group value", r[2] == f3(_G.loc[m, "mcc"]), r[:4])
for cap in ("TABLE S9", "TABLE S20"):
    check(f"{cap} has no refit column", not any("refit" in h.lower() for h in _rows[cap][0]), _rows[cap][0])

# ------------------------------------------------------------------ part 2: recomputation from predictions
print("== 2. independent recomputation (person level)")
L = pd.read_csv(PRED / "P_rec_loro.csv")


def smooth(g):
    return g.groupby("session").proba.transform(lambda x: x.rolling(W, min_periods=1).mean()).values


def per_rec(g):
    g = g.assign(pr=(smooth(g) >= TAU).astype(int)); out = {}
    for r, q in g.groupby("session"):
        if 0 < q.y.sum() < len(q): out[r] = matthews_corrcoef(q.y, q.pr)
    return pd.Series(out), g


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); a = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1): prev = min(prev, p[o[i]] * n / (i + 1)); a[o[i]] = prev
    return a


R, G = {}, {}
for m in ["RF", "GB", "RF+GB", "LR", "MLP", "Clock"]: R[m], G[m] = per_rec(L[L.model == m].reset_index(drop=True))
ck = R["Clock"]; dets = ["RF", "GB", "RF+GB", "LR", "MLP"]
check(f"two-class recordings = {len(ck)}", f"{len(ck)} two-class" in MS or f"{len(ck)} two-class recordings" in MS)
check(f"clock fold-mean MCC {f3(ck.mean())} printed", f3(ck.mean()) in MS)
sizes = L[L.model == "Clock"].groupby("session").size()
rho = np.mean([sizes[r] / (sizes.sum() - sizes[r]) for r in ck.index]); J = len(ck)
pw = []
for m in dets:
    d = R[m] - ck
    check(f"{m}: MCC {f3(R[m].mean())}, Δ {sg(d.mean())} printed", f3(R[m].mean()) in MS and sg(d.mean()) in MS)
    s2 = d.var(ddof=1); tc = d.mean() / np.sqrt(s2 * (1 / J + rho)); pc = 2 * stats.t.sf(abs(tc), J - 1)
    pt = stats.ttest_rel(R[m], ck).pvalue
    check(f"{m}: t-test p {f3(pt)} and corrected p {f3(pc)} in Table IV", f3(pt) in MS and f3(pc) in MS)
    pw.append(stats.wilcoxon(R[m], ck).pvalue)
    g = G[m]; gc = G["Clock"]
    pm = matthews_corrcoef(g.y, g.pr); al = g.pr.mean()
    fa = g[g.y == 0].groupby("session").pr.mean().mean()
    never = g.groupby("session").y.transform("sum") == 0
    check(f"{m}: pooled MCC {f3(pm)}, alarm {f3(al)}, false-alarm {f3(fa)}, never-sick alarm {f3(g[never].pr.mean())}",
          all(f3(v) in MS for v in [pm, al, fa, g[never].pr.mean()]))
check("BH-adjusted Wilcoxon p printed", all(f3(v) in MS for v in bh(pw)), [f3(v) for v in bh(pw)])

y = L[L.model == "Clock"].y.values; t = L[L.model == "Clock"].t.values.astype(float); rec = L[L.model == "Clock"].session.values
ref = time_matched_auc(y, t, t, rec, B=1)["est"]
check(f"elapsed-time A_time {f3(ref)} printed", f3(ref) in MS)
for m in dets + ["Clock"]:
    g = L[L.model == m].reset_index(drop=True); assert (g.y.values == y).all()
    v = time_matched_auc(y, smooth(g), t, rec, B=1)["est"]
    check(f"{m}: pooled LORO A_time {f3(v)} (Δ {sg(v - ref)}) printed", sg(v - ref) in BOTH or f3(v) in BOTH)

CC = pd.read_csv(TAB / "T_rec_clock_cut.csv"); lc = CC[CC.design == "LORO"].cut_s
check(f"clock cut median {lc.median():.0f} s and {lc.median() / 60:.1f} minutes printed", f"{lc.median():.0f} s" in MS and f"{lc.median() / 60:.1f} minutes" in MS)

A = pd.read_csv(TAB / "AUDIT_REC_PERM.csv")
for var in ["full", "nopos"]:
    a = A[A.variant == var]; ps = []
    for m in dets:
        q = a[a.learner == m]; obs = q[q.rep == -1].dmcc.iloc[0]; null = q[q.rep >= 0].dmcc
        assert len(null) == 200 and not q.rep.duplicated().any()
        ps.append((1 + (null >= obs - 1e-12).sum()) / (1 + len(null)))
    adj = bh(ps); fmt = [f"{x:.4f}" if x < 0.05 else f3(x) for x in adj]
    check(f"randomization ({var}): BH p {fmt} printed", all(f in MS for f in fmt))

C = pd.read_csv(TAB / "CTRL_REC.csv")
for kind in ["state", "trait"]:
    thr = np.percentile(C[(C.kind == kind) & (C.delta == 0)].dl, 97.5)
    check(f"controls: {kind} null threshold {f3(thr)} printed", f3(thr) in MS)
    for dl, g in C[C.kind == kind].groupby("delta"):
        det = (g.dl > thr).mean(); boot = (g.dl_lo > 0).mean()
        s = lambda x: f"{100 * x:.1f}".rstrip("0").rstrip(".") + "%"
        check(f"controls: {kind} δ={dl:g}: LPRO detected {s(boot)}, null threshold {s(det)}", s(boot) in BOTH and s(det) in BOTH)

print(f"\n{len(FAIL)} CHECK(S) FAILED" if FAIL else "\nALL CHECKS PASSED"); sys.exit(1 if FAIL else 0)
