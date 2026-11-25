import sys, io, re, zipfile, itertools, xml.etree.ElementTree as ET, pandas as pd
R = sys.argv[1]; z = zipfile.ZipFile(f"{R}/data/raw/RAW_DATABASE.zip")
rows = []
for n in z.namelist():
    m = re.match(r"RAW_DATABASE/(DATA_EXPORT_(\w+?)_(\d+)_(\d+)_(\d+)_(\d+)_(\d+)_(\d+))/FILE.xml$", n)
    if not m: continue
    ts = [float(e.get("TimeStamp").replace(",", ".")) for e in ET.parse(io.BytesIO(z.read(n))).getroot().findall("Data")]
    y, mo, da, h, mi, s = map(int, m.groups()[2:]); st = pd.Timestamp(y, mo, da, h, mi, s)
    rows.append(dict(folder=m.group(1), game=m.group(2), start=st, end=st + pd.Timedelta(seconds=max(ts)), n=len(ts)))
A = pd.DataFrame(rows).sort_values("start")
merged = set(pd.read_csv("unit_check_recordings.csv").folder)
A["merged"] = A.folder.isin(merged)
ov = [(a.folder, b.folder, a.merged, b.merged) for (_, a), (_, b) in itertools.combinations(A.iterrows(), 2) if a.start < b.end and b.start < a.end]
print("raw sessions:", len(A), "| days:", A.start.dt.date.value_counts().sort_index().to_dict())
print("overlapping pairs among all 74 raw sessions:", len(ov)); [print("  ", o) for o in ov]
