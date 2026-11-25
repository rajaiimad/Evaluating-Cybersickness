import sys, io, zipfile, xml.etree.ElementTree as ET, pandas as pd
R = sys.argv[1]; z = zipfile.ZipFile(f"{R}/data/raw/RAW_DATABASE.zip"); names = set(z.namelist())
rec = pd.read_csv("unit_check_recordings.csv", index_col=0)
def vrsq(folder):
    n = f"RAW_DATABASE/{folder}/VRSQ_FILE.xml"
    if n not in names: return None
    import re
    txt = z.read(n).decode("utf-8", "replace")
    return [sum(int(v) for v in re.findall(r">(\d+)<", blk)) for blk in re.split(r"<Session \d+=\"\">", txt)[1:]]
def prof(folder):
    root = ET.parse(io.BytesIO(z.read(f"RAW_DATABASE/{folder}/FILE.xml"))).getroot(); e = root.find("Data")
    return {c.tag: c.text for c in e if c.tag.startswith("User")}
rec["vrsq"] = [vrsq(f) for f in rec.folder]
print("merged recordings without a VRSQ file:", list(rec[rec.vrsq.isna()].index))
for a, b in [(14, 15), (20, 21), (0, 11), (30, 31), (4, 5), (16, 17), (2, 3), (5, 6), (21, 23), (23, 24), (27, 28)]:
    pa, pb = prof(rec.loc[a, "folder"]), prof(rec.loc[b, "folder"])
    diff = {k: (pa[k], pb.get(k)) for k in pa if pa[k] != pb.get(k)}
    print(f"rec {a:2d} ({int(rec.loc[a,'n'])} w) -> rec {b:2d} ({int(rec.loc[b,'n'])} w): VRSQ pre/post {rec.loc[a,'vrsq']} -> {rec.loc[b,'vrsq']}; profile differences {diff or 'none'}")
print("all raw sessions without VRSQ:", [n.split('/')[1] for n in names if n.endswith('FILE.xml') and not n.endswith('VRSQ_FILE.xml') and n.replace('FILE.xml','VRSQ_FILE.xml') not in names])
