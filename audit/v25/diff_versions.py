"""Text diff of two versions of the manuscript and SI, and the list of every number that changed.

Each document is read as a sequence of units (paragraphs; table rows as 'cell | cell | ...'). Units are aligned with
difflib; in every changed pair the number tokens are aligned again, so each changed number is listed with its old and
new value (removed or added numbers have an empty side). The source of a new value is looked up in the builder's log
(<new tag>_numbers.csv); refreshed SI table rows name their paper table.

Usage (from src-J3): python cybersickness-safety/audit/v25/diff_versions.py <old folder> <old tag> <new folder> <new tag>"""
import csv, difflib, re, sys, pathlib
import docx
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

OF, OT, NF, NT = pathlib.Path(sys.argv[1]), sys.argv[2], pathlib.Path(sys.argv[3]), sys.argv[4]
NUM = re.compile(r"[−+-]?\d+(?:,\d{3})*(?:\.\d+)?%?")


def units(path):
    D = docx.Document(str(path)); out = []; cap = ""
    for el in D.element.body.iterchildren():
        if el.tag == qn("w:p"):
            t = Paragraph(el, D).text.strip()
            if t: out.append(("p", t, t)); cap = t if t.startswith(("TABLE", "Fig.")) else cap
        elif el.tag == qn("w:tbl"):
            for r in Table(el, D).rows:
                cells = []
                for c in r.cells:
                    if not cells or c._tc is not cells[-1][0]: cells.append((c._tc, c.text.strip()))
                out.append(("r", " | ".join(x for _, x in cells), cap))
    return out


LOG = list(csv.DictReader(open(NF / f"{NT}_numbers.csv", encoding="utf-8")))


def source(v, where):
    hits = [r for r in LOG if v in r["printed"]]
    if not hits: return ""
    best = [r for r in hits if r["where"].lower() in where.lower()] or hits
    return f'{best[0]["source"]} ({best[0]["key"]})'


md = [f"# Text diff {OT} → {NT}\n", "Units are paragraphs and table rows. `-` old, `+` new.\n"]
rows = []
for kind in ("", "_Supplementary"):
    doc = "manuscript" if not kind else "SI"
    A = units(OF / f"Cybersickness_IEEE_Access_{OT}{kind}.docx"); B = units(NF / f"Cybersickness_IEEE_Access_{NT}{kind}.docx")
    sm = difflib.SequenceMatcher(None, [u[1] for u in A], [u[1] for u in B], autojunk=False)
    md.append(f"\n## {doc}\n")
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op == "equal": continue
        md.append(f"\n### {op} at {doc} unit {i1} (new {j1})\n")
        md += [f"- {A[i][1]}" for i in range(i1, i2)] + [f"+ {B[j][1]}" for j in range(j1, j2)]
        oldn = [(x, A[i][2]) for i in range(i1, i2) for x in NUM.findall(A[i][1])]
        newn = [(x, B[j][2]) for j in range(j1, j2) for x in NUM.findall(B[j][1])]
        s2 = difflib.SequenceMatcher(None, [x for x, _ in oldn], [x for x, _ in newn], autojunk=False)
        for o, a1, a2, b1, b2 in s2.get_opcodes():
            if o == "equal": continue
            olds, news = oldn[a1:a2], newn[b1:b2]
            for k in range(max(len(olds), len(news))):
                ov = olds[k][0] if k < len(olds) else ""; nv = news[k][0] if k < len(news) else ""
                ctx = (news[k][1] if k < len(news) else olds[k][1])[:110]
                where = (B[j1][1] if j1 < len(B) and j2 > j1 else A[i1][1])[:110]
                src = source(nv, ctx) if nv else ""
                if not src and nv and B[j1][0] == "r": src = f"outputs/paper_tables (refreshed SI table; {ctx[:40]})"
                rows.append(dict(document=doc, location=where, caption_or_paragraph=ctx, old_value=ov, new_value=nv, source=src))
(NF / f"diff_{OT}_{NT}.md").write_text("\n".join(md), encoding="utf-8")
with open(NF / "numbers_changed.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(rows), "number changes;", sum(1 for r in rows if r["old_value"] and r["new_value"]), "replaced,",
      sum(1 for r in rows if not r["new_value"]), "removed,", sum(1 for r in rows if not r["old_value"]), "added;",
      sum(1 for r in rows if r["new_value"] and not r["source"]), "new values without a source")
