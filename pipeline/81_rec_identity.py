"""Step 81 (revision 2). Summary of the evidence that each recording is a different participant, as one table of
named values for the manuscript (Sect. 3.1; Note S1 and Table S27 of Online Resource 1).

Data side (computed here): recordings, gender and game counts, age bands, overlap in time among the 35 recordings
(start and end from audit/unit/unit_check_recordings.csv, built from the folder timestamps of the raw archive by
audit/unit/unit_check.py), and the session-by-session match with the creators' per-user table
(audit/unit/unit_check_table4_match.csv, from audit/unit/unit_check4.py).
Publication side (transcribed, cited): the counts reported by the creators. They are constants of this script, each
with its source, and are written to the table with that source.

Output: outputs/tables/T_rec_identity.csv (name, value, source)"""
import sys, pathlib, itertools; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from csp.design import *          # noqa: F401,F403
from csp.paths import TABLES

ROOT = pathlib.Path(__file__).resolve().parents[1]; AU = ROOT / "audit" / "unit"
PUB = [  # (name, value, source)
    ("pub_valid_all_protocols", 37, "Porcino et al., Entertainment Computing 41 (2022) 100473: 37 valid participants over six protocols"),
    ("pub_participants", 35, "Porcino D.Sc. thesis, UFF 2021, Sec. 4.1 (protocol 5); Porcino et al., ICEC 2021"),
    ("pub_women", 9, "Porcino D.Sc. thesis, Sec. 4.1; ICEC 2021"),
    ("pub_men", 26, "Porcino D.Sc. thesis, Sec. 4.1; ICEC 2021"),
    ("pub_flight", 20, "Porcino D.Sc. thesis, Sec. 4.1"),
    ("pub_race", 15, "Porcino D.Sc. thesis, Sec. 4.1"),
    ("pub_age_18_36", 28, "Porcino et al., Entertainment Computing 41 (2022) 100473, Table 2 (protocol 5)"),
    ("pub_age_37_50", 4, "Entertainment Computing 2022, Table 2"),
    ("pub_age_over_50", 3, "Entertainment Computing 2022, Table 2"),
]
rows = [dict(name=n, value=v, source=s) for n, v, s in PUB]
add = lambda n, v, s: rows.append(dict(name=n, value=v, source=s))

per = d.groupby("session").agg(gender=("UserGenere", "first"), age=("UserAge", "first"), fov=("CameraFieldOfView", "first"))
assert (d.groupby("session")[["UserGenere", "UserAge"]].nunique() == 1).all().all()
add("recordings", len(per), "dataset.csv, runs between timestamp resets")
add("data_women", int((per.gender == 0).sum()), "dataset.csv UserGenere")
add("data_men", int((per.gender == 1).sum()), "dataset.csv UserGenere")
add("data_flight", int((per.fov.round(3) == 111.755).sum()), "dataset.csv CameraFieldOfView (111.755 = flight)")
add("data_race", int((per.fov.round(3) == 96.016).sum()), "dataset.csv CameraFieldOfView (96.016 = race)")
ages = per.age.value_counts().sort_values(ascending=False)   # the band codes are not documented; ordered by size
assert len(ages) == 3, ages
for k, (code, n) in enumerate(ages.items()):
    add(f"data_age_band_{k + 1}", int(n), f"dataset.csv UserAge code {code} (bands ordered by size; codes undocumented)")

R = pd.read_csv(AU / "unit_check_recordings.csv", parse_dates=["start", "end"])
assert len(R) == len(per)
ov = sum(1 for (_, a), (_, b) in itertools.combinations(R.iterrows(), 2) if a.start < b.end and b.start < a.end)
add("recording_pairs", len(R) * (len(R) - 1) // 2, "unit_check_recordings.csv")
add("overlapping_pairs", ov, "unit_check_recordings.csv (start, end)")

M = pd.read_csv(AU / "unit_check_table4_match.csv")
add("t4_sex_match", int(M.sex_match.sum()), "unit_check_table4_match.csv")
add("t4_len_match", int(M.len_match_3.sum()), "unit_check_table4_match.csv (within 3 windows)")
for g in ("Race", "Flight"):
    m = M[M.game == g]
    add(f"t4_vrsq_agree_{g.lower()}", int(m.vrsq_zero_match.eq(True).sum()), "unit_check_table4_match.csv")
    add(f"t4_vrsq_files_{g.lower()}", int(m.vrsq_zero_match.notna().sum()), "unit_check_table4_match.csv")
T = pd.DataFrame(rows); T.to_csv(TABLES / "T_rec_identity.csv", index=False); print(T.to_string())
