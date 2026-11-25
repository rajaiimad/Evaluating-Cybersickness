"""Session-by-session match of the 35 recordings with Table 4 of Porcino et al., Entertainment Computing 41 (2022) 100473
(transcribed from the published PDF; user, gender, instances, VRSQ total). Recordings are taken in order of start time
within each game and paired with the users in order of their numbers."""
import sys, io, re, zipfile
import pandas as pd

R = sys.argv[1]
T4 = {"Race": [(21, "M", 300, 0), (22, "M", 104, 0), (23, "M", 300, 67.5), (24, "M", 300, 10.83), (25, "M", 300, 80),
               (26, "M", 300, 61.6), (27, "M", 300, 30), (28, "F", 24, 0), (29, "F", 300, 0), (30, "F", 287, 49.9),
               (31, "F", 250, 42.5), (32, "F", 300, 0), (33, "M", 300, 0), (34, "F", 300, 0), (35, "F", 300, 0)],
      "Flight": [(1, "M", 103, 10.83), (2, "M", 300, 0), (3, "F", 300, 0), (4, "M", 300, 7.5), (5, "M", 102, 10.83),
                 (6, "M", 300, 0), (7, "M", 300, 0), (8, "M", 300, 3.3), (9, "F", 300, 4.16), (10, "M", 300, 0),
                 (11, "M", 300, 0), (12, "M", 300, 10.83), (13, "M", 52, 3.33), (14, "M", 300, 0), (15, "M", 300, 0),
                 (16, "M", 300, 0), (17, "M", 300, 10.83), (18, "M", 300, 0), (19, "M", 300, 0), (20, "M", 300, 0)]}
rec = pd.read_csv("unit_check_recordings.csv", index_col=0, parse_dates=["start"])
z = zipfile.ZipFile(f"{R}/data/raw/RAW_DATABASE.zip"); names = set(z.namelist())


def vrsq_change(folder):
    n = f"RAW_DATABASE/{folder}/VRSQ_FILE.xml"
    if n not in names: return None
    blocks = re.split(r'<Session \d+="">', z.read(n).decode("utf-8", "replace"))[1:]
    s = [sum(int(v) for v in re.findall(r">(\d+)<", b)) for b in blocks]
    return s[-1] - s[0] if len(s) >= 2 else None


rows = []
for game, users in T4.items():
    g = rec[rec.game == game].sort_values("start")
    assert len(g) == len(users)
    for (r, x), (u, sex, inst, vq) in zip(g.iterrows(), users):
        vc = vrsq_change(x.folder)
        rows.append(dict(game=game, user=u, recording=r, start=str(x.start), sex_table=sex, sex_data="F" if x.gender == 0 else "M",
                         instances=inst, windows=int(x.n), vrsq_table=vq, vrsq_file_change=vc))
M = pd.DataFrame(rows)
M["sex_match"] = M.sex_table == M.sex_data
M["len_match_3"] = (M.instances - M.windows).abs() <= 3
M["vrsq_zero_match"] = [(None if pd.isna(v) else bool((t == 0) == (v == 0))) for t, v in zip(M.vrsq_table, M.vrsq_file_change)]
for gm, g in M.groupby("game"): print(gm, "VRSQ zero/non-zero agrees:", int(g.vrsq_zero_match.eq(True).sum()), "of", int(g.vrsq_zero_match.notna().sum()))
M.to_csv("unit_check_table4_match.csv", index=False)
print(M.to_string())
print("\nsex matches:", int(M.sex_match.sum()), "/ 35 | length within 3 windows:", int(M.len_match_3.sum()), "/ 35",
      "| VRSQ zero/non-zero agrees:", int(M.vrsq_zero_match.eq(True).sum()), "of", int(M.vrsq_zero_match.notna().sum()),
      "with a questionnaire file")
