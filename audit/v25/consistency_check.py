"""Rule 2 check: every quantity is reported with one value in the manuscript and the Supporting Information.

Two parts, over both documents:

A. Tables. Every numeric cell becomes a quantity key (design, row group, row label, metric). The design comes from the
   column header or the table title (person-level LORO/LPRO, restart-merged, descriptor-group LOGO/LPGO); the metric is
   the column header mapped to a canonical name (ΔMCC, fold MCC, pooled MCC, pooled alarm rate, false-alarm rate,
   never-sick alarm rate, A_time, ΔA_time with LPRO, LPGO or pooled scoring, p values). Keys seen in more than one cell
   must carry the same point estimate (the first number of the cell).
B. Text. Every sentence of both documents is scanned. A sentence that refers to the person-level design (LORO,
   leave-one-recording-out, LPRO, participant held out, person-level) may quote a 3-decimal value only if that value is a
   value of the person-level outputs (T_rec_*.csv, the person-level leakage row) or, when the sentence also names the
   descriptor-group design, of the descriptor-group outputs. Values that exist only in the superseded leave-one-recording-
   out run (T_loro.csv, the LORO family of T_secondary_tests.csv, the LORO rows of T_rev_tm_units.csv) are conflicts
   wherever they appear in such a sentence.
Every number in both documents is extracted (part C) and counted, so the report states how many were examined.

Usage (from src-J3): python cybersickness-safety/audit/v25/consistency_check.py <folder> <tag>"""
import re, sys, pathlib, itertools
from collections import defaultdict
import numpy as np, pandas as pd, docx
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

FOLD, TAG = pathlib.Path(sys.argv[1]), sys.argv[2]
TAB = pathlib.Path(__file__).resolve().parents[2] / "outputs" / "tables"
MODELS = ["RF+GB", "RF", "GB", "LR", "MLP", "Clock"]
NUM = re.compile(r"[−-]?\d+(?:,\d{3})*(?:\.\d+)?%?")
norm = lambda v: v.replace("−", "-").replace("+", "").replace(",", "")


def blocks(path):
    """(document, kind, title, element) in body order; kind is 'p' or 't'; a table's title is the caption above it."""
    D = docx.Document(str(path)); last = []; out = []
    for el in D.element.body.iterchildren():
        if el.tag == qn("w:p"):
            t = Paragraph(el, D).text.strip()
            if t: last = (last + [t])[-2:]
            out.append(("p", t, None))
        elif el.tag == qn("w:tbl"):
            out.append(("t", " | ".join(last), Table(el, D)))
    return out


def design_of(text, default):
    t = text.lower()
    if "restart" in t: return "RESTART"
    if any(k in t for k in ("lpgo", "groups (", "logo", "descriptor-group")): return "LOGO"
    if any(k in t for k in ("lpro", "loro", "recordings (", "participant", "person-level", "recording-level")): return "LORO"
    return default


def metric_of(h):
    t = h.lower().replace("_{time}", "_time").replace("a_time", "atime").replace("atime", "atime ")
    if any(k in t for k in ("null", "det", "mean δ", "mean Δ", "below", "reps", "detected", "worse", "p,", "wilcoxon")): return "raw:" + t.strip()
    if "randomization-code" in t: return "dmcc_randomization_code_refit"
    if "randomization" in t: return "perm_bh"
    if "δmcc" in t or "Δmcc" in h.lower(): return "dmcc"
    if "δ" in t and "lpro" in t: return "datime_lpro"
    if "δ" in t and "lpgo" in t: return "datime_lpgo"
    if "δ" in t and "pooled" in t: return "datime_pooled"
    if "pooled mcc" in t: return "pooled_mcc"
    if "pooled alarm" in t: return "pooled_alarm"
    if "false-alarm" in t or "false alarm" in t: return "fa"
    if "never-sick" in t or "no sickness" in t: return "never_alarm"
    if "atime" in t and "lpro" in t: return "atime_lpro"
    if "atime" in t and "pooled" in t: return "atime_pooled"
    if t.startswith("mcc") or "fold mcc" in t: return "mcc"
    if "t-test p" in t: return "p_t"
    if "corrected p" in t: return "p_corr"
    if t.strip() == "bh p": return "p_bh"
    return "raw:" + re.sub(r"\s+", " ", h.strip().lower())


CELLS = defaultdict(list); ALLNUM = 0; SENT = []; ROWS = []
IDENT = re.compile(r"^(δ|w|τ|threshold|signal|kind|features|learner|variant|setting|design|contrast|family|subset|bins?|unit|"
                   r"model or contrast|model or signal|setting|reps|replicates|events)$")
for doc, path in (("MS", FOLD / f"Cybersickness_IEEE_Access_{TAG}.docx"), ("SI", FOLD / f"Cybersickness_IEEE_Access_{TAG}_Supplementary.docx")):
    for kind, title, T in blocks(path):
        if kind == "p":
            ALLNUM += len(NUM.findall(title))
            SENT += [(doc, s) for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])", title) if s]
            continue
        rows = [[c.text.strip() for c in r.cells] for r in T.rows]
        if len(rows) < 2 or len(rows[0]) < 2: continue
        tl = title.lower()
        base = "LORO" if (doc == "MS" and any(k in tl for k in ("table iii", "table iv", "table v |", "holding out one participant"))) \
            or (doc == "SI" and re.search(r"table s(2[7-9]|3[0-4])\b", tl)) else design_of(title, "LOGO")
        nh = 1                                                    # header rows: until the first row with a number
        while nh < len(rows) - 1 and not any(NUM.search(c) for c in rows[nh][1:]): nh += 1
        head = [" ".join(dict.fromkeys(x for x in col if x)) for col in zip(*rows[:nh])]; group = ""
        topic = next((k for k in ("onset", "severity", "episode", "secondary", "randomization", "null replicates", "hazard") if k in tl), "main")
        for r in rows[nh:]:
            ALLNUM += sum(len(NUM.findall(c)) for c in r)
            ROWS.append((doc, title, group if (r[0] in MODELS or not r[0]) else r[0], " | ".join(r)))
            first, second = r[0], (r[1] if len(r) > 1 else "")
            if first and first not in MODELS and not first.startswith("Clock") and second in MODELS: group, label, start = first, second, 2
            elif not first and second in MODELS: label, start = second, 2
            else: label, start = first, 1
            label = "Clock" if label.startswith("Clock") else label
            ident = tuple(f"{h}={c}" for h, c in zip(head, r) if IDENT.match(h.strip().lower()))
            refit = "_refit" if ("refit" in tl) else ""
            for h, c in zip(head[start:], r[start:]):
                m = NUM.search(c)
                if not m or not label or IDENT.match(h.strip().lower()): continue
                d = design_of(h, base) if any(k in h.lower() for k in ("lpro", "lpgo", "restart", "recordings (", "groups (")) else base
                met = metric_of(h) + ("_refit" if "refit" in h.lower() else refit)
                if met.startswith(("p_", "perm")): met += "@" + topic
                CELLS[(d, group, label, ident, met)].append((norm(m.group(0)), f"{doc} {title[:60]!r} [{label} / {h[:30]}]"))

# ------------------------------------------------------------------ A. table conflicts
conflicts = []
multi = {k: v for k, v in CELLS.items() if len(v) > 1 and not k[-1].startswith("raw:")}
for k, v in multi.items():
    vals = {x for x, _ in v}
    if len(vals) > 1: conflicts.append(("table", k, v))

# ------------------------------------------------------------------ B. text: person-level sentences
def vals_of(files, cols=None, rows=None):
    out = set()
    for f in files:
        t = pd.read_csv(TAB / f)
        if rows is not None: t = t[rows(t)]
        for c in t.select_dtypes("number").columns:
            for x in t[c].dropna(): out |= {f"{x:.3f}", f"{abs(x):.3f}"}
    return out


rec_files = [f.name for f in TAB.glob("T_rec_*.csv")] + ["T_leakage.csv"]
REC = vals_of(rec_files)
LOG = pd.read_csv(FOLD / f"{TAG}_numbers.csv")                # values the builder wrote, each with its source output
REC |= {norm(x).lstrip("-") for v in LOG.printed.astype(str) for x in re.findall(r"[−-]?\d+\.\d{3}\b", v)}
LOGO = vals_of([f.name for f in TAB.glob("T_*.csv") if not f.name.startswith("T_rec_") and f.name not in ("T_loro.csv", "T_leakage_loro.csv")])
OLD = vals_of(["T_loro.csv", "T_leakage_loro.csv"]) | vals_of(["T_secondary_tests.csv"], rows=lambda t: t.family == "Leave one recording out") \
      | vals_of(["T_rev_tm_units.csv"], rows=lambda t: t.design == "loro")
OLD_ONLY = OLD - REC
PERSON = re.compile(r"LORO|LPRO|leave-one-recording-out|one participant at a time|person-level|participant as the held-out|held-out participant", re.I)
GROUPW = re.compile(r"LOGO|LPGO|descriptor-group|reconstructed group|\bgroups?\b", re.I)
checked = 0
# table rows labelled with the person-level design must carry values of the person-level run
for doc, title, grp, row in ROWS:
    lab = f"{title} {grp} {row.split(' | ')[0]}"
    if not PERSON.search(lab) or re.search(r"LOGO|LPGO|descriptor-group", lab): continue
    for x in re.findall(r"[−-]?\d+\.\d{3}\b", row):
        x = norm(x).lstrip("-"); checked += 1
        if x not in REC: conflicts.append(("table row of the person-level design, value not in its outputs", x, f"{doc} {title[:50]} | {row[:110]}"))
for doc, s in SENT:
    if not PERSON.search(s): continue
    nums = [norm(x).lstrip("-") for x in re.findall(r"[−-]?\d+\.\d{3}\b", s)]
    allowed = REC | (LOGO if GROUPW.search(s) else set())
    for x in nums:
        checked += 1
        if x in OLD_ONLY and x not in allowed: conflicts.append(("text, superseded LORO value", x, s[:160]))
        elif x not in allowed: conflicts.append(("text, value not in the outputs of the named design", x, s[:160]))

print(f"numbers extracted from both documents: {ALLNUM}")
print(f"table quantity keys: {len(CELLS)}; keys reported in more than one cell: {len(multi)}")
print(f"person-level sentences: {sum(1 for d, s in SENT if PERSON.search(s))}; 3-decimal values checked in them: {checked}")
print(f"superseded-run values (T_loro, LORO family of T_secondary_tests, LORO rows of T_rev_tm_units) not shared with the person-level run: {len(OLD_ONLY)}")
for kind, k, v in conflicts:
    print("CONFLICT", kind, k, v if isinstance(v, str) else v[:4])
print(f"\n{len(conflicts)} CONFLICT(S)")
sys.exit(1 if conflicts else 0)
