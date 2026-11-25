"""Step 1a: is each of the 35 recordings one person? Reads dataset.csv, both archives and T_archive_sessions.csv only."""
import sys, io, re, zipfile, itertools, xml.etree.ElementTree as ET
import numpy as np, pandas as pd

R = sys.argv[1]; RAW = f"{R}/data/raw"
d = pd.read_csv(f"{RAW}/dataset.csv")
DEMO = ["UserGenere", "UserAge", "UserExperience", "UserFlicker", "UserGlassesUse", "UserVisionProblems", "UserEyeDominance"]
d["rec"] = (d.TimeStamp.diff() < 0).cumsum(); d["grp"] = d.groupby(DEMO, sort=False).ngroup()
rec = d.groupby("rec").agg(grp=("grp", "first"), gender=("UserGenere", "first"), fov=("CameraFieldOfView", "first"),
                           n=("rec", "size"), dur=("TimeStamp", "max"))
rec["game"] = np.where(rec.fov < 100, "Race", "Flight")
print("== counts from dataset.csv")
print(pd.crosstab(rec.gender, rec.game, margins=True))

# raw archive: parse every session
z = zipfile.ZipFile(f"{RAW}/RAW_DATABASE.zip")
num = lambda s: pd.to_numeric(pd.Series(s).astype(str).str.replace(",", "."), errors="coerce").values
raw = {}
for n in z.namelist():
    m = re.match(r"RAW_DATABASE/(DATA_EXPORT_(\w+?)_(\d+)_(\d+)_(\d+)_(\d+)_(\d+)_(\d+))/FILE.xml$", n)
    if not m: continue
    root = ET.parse(io.BytesIO(z.read(n))).getroot(); rows = [{c.tag: c.text for c in e} for e in root.findall("Data")]
    D = pd.DataFrame(rows); y, mo, da, h, mi, s = map(int, m.groups()[2:])
    raw[m.group(1)] = dict(game=m.group(2), start=pd.Timestamp(y, mo, da, h, mi, s), D=D,
                           vrsq=f"{m.group(1)}/VRSQ_FILE.xml" in [x.split('RAW_DATABASE/')[-1] for x in z.namelist()])
print("\nraw sessions:", len(raw))

# link merged recordings to raw sessions by the first 20 CameraRotationY values and length
sig = lambda v, k: (k, tuple(np.round(np.asarray(v, float)[:20], 4)))
rawsig = {sig(num(v["D"].CameraRotationY), len(v["D"])): f for f, v in raw.items()}
link = {}
for r, g in d.groupby("rec"):
    k = sig(g.CameraRotationY.values, len(g)); assert k in rawsig, r; link[r] = rawsig[k]
rec["folder"] = pd.Series(link); rec["start"] = [raw[f]["start"] for f in rec.folder]
rec["end"] = rec.start + pd.to_timedelta(rec.dur, unit="s")
rec["raw_gender"] = [raw[f]["D"].UserGenere.iloc[0] for f in rec.folder]
rec["posture"] = [raw[f]["D"].get("UserPosture", pd.Series([None])).iloc[0] for f in rec.folder]
rec["symptoms"] = [raw[f]["D"].get("UserSymptoms", pd.Series([None])).iloc[0] for f in rec.folder]
assert rec.folder.nunique() == 35
print("\n== raw-archive check of the 35 linked sessions: game x gender")
print(pd.crosstab(rec.raw_gender, [raw[f]["game"] for f in rec.folder], margins=True))
print("descriptors constant within every raw session:",
      all(raw[f]["D"][[c for c in raw[f]["D"].columns if c.startswith("User")]].nunique().max() == 1 for f in rec.folder))

# selected archive: 35 folders
zs = zipfile.ZipFile(f"{RAW}/DATABASE_SELECTED_DATA.zip")
sel = [n for n in zs.namelist() if n.endswith("FILE.xml")]
print("selected archive sessions:", len(sel))

# time overlap between recordings (start + duration)
rs = rec.sort_values("start")
ov = []
for (a, x), (b, y) in itertools.combinations(rs.iterrows(), 2):
    if x.start < y.end and y.start < x.end:
        ov.append((a, b, x.grp, y.grp, x.game, y.game, str(x.start), str(x.end.round("s")), str(y.start), str(y.end.round("s"))))
print(f"\n== pairs of merged recordings overlapping in time: {len(ov)}")
for o in ov: print("  rec", o[0], "grp", o[2], o[4], o[6], "-", o[7], "| rec", o[1], "grp", o[3], o[5], o[8], "-", o[9])

# timeline per day with gaps (start of next minus end of previous)
print("\n== timeline of the 35 merged recordings (start, end, game, group, gender, duration s)")
for day, g in rs.groupby(rs.start.dt.date):
    print(" ", day)
    prev = None
    for r, x in g.iterrows():
        gap = "" if prev is None else f" gap {((x.start - prev).total_seconds() / 60):+.1f} min"
        print(f"    rec {r:2d} grp {x.grp:2d} {x.game:6s} {x.gender} {x.start.time()}-{x.end.time().replace(microsecond=0)} {x.dur:5.0f}s{gap}")
        prev = x.end

# multi-recording groups
print("\n== groups with several recordings")
for gid, g in rs.groupby("grp"):
    if len(g) > 1:
        print(f"  grp {gid}: recs {list(g.index)} games {list(g.game)} starts {[str(s)[5:16] for s in g.start]} posture {set(g.posture)} symptoms {set(g.symptoms)}")

# duplicated telemetry segments across recordings (k consecutive identical rows)
cols = ["CameraRotationX", "CameraRotationY", "CameraRotationZ", "PlayerPositionX", "PlayerPositionY", "PlayerPositionZ", "PlayerSpeed"]
K = 10; seen = {}; dup = set()
for r, g in d.groupby("rec"):
    v = np.round(g[cols].values.astype(float), 5)
    for i in range(len(v) - K + 1):
        h = v[i:i + K].tobytes()
        if h in seen and seen[h] != r: dup.add(tuple(sorted((seen[h], r))))
        seen.setdefault(h, r)
print(f"\n== recording pairs sharing any {K} consecutive identical telemetry rows: {len(dup)} {sorted(dup)[:10]}")
# near-identical starting trajectories (same game)
print("\n== short recordings (< 250 windows) and what follows them")
for r, x in rs.iterrows():
    if x.n < 250:
        nxt = rs[rs.start > x.start].head(1)
        nx = nxt.iloc[0] if len(nxt) else None
        print(f"  rec {r} grp {x.grp} {x.game} {x.n} windows, {x.start.time()}-{x.end.time().replace(microsecond=0)}"
              + ("" if nx is None else f" | next rec {nxt.index[0]} grp {nx.grp} {nx.game} starts {nx.start.time()} (+{(nx.start - x.end).total_seconds() / 60:.1f} min after end), descriptors {'same' if nx.grp == x.grp else 'different'}"))
rec.drop(columns=[]).to_csv("unit_check_recordings.csv")
