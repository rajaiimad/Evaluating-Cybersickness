"""Step 77 (revision 2). Event-locked check: does play change around a logged discomfort report?

Participants reported discomfort aloud as a number during play (Porcino et al., ICEC 2021), and the level was logged in
the telemetry stream. If saying the number, or the experimenter's logging, changed play, telemetry would shift at the
logged change, and a recording's own telemetry would fit its labels for a reason unrelated to sickness.

For every logged change of DiscomfortLevel within a recording (events), the change of each signal from the 5 windows
before the event to the 5 windows from the event on (after minus before) is computed. Signals: player speed, the
absolute acceleration, the camera rotation magnitude |rotX| + |rotY| + |rotZ|, and the step length of the player
position. The mean over events is compared with the same statistic at the event times circularly shifted within each
recording (1,000 shifts, at least 30 windows from any event): two-sided p = share of shifted statistics at least as far
from the shifted mean as the observed one. Events closer than 5 windows to a recording edge are skipped. Descriptive.

Output: outputs/tables/T_rec_event_locked.csv"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from csp.design import d, sess
from csp.paths import TABLES

K = 5
SIG = {"speed": d.PlayerSpeed.values.astype(float), "abs_acceleration": d.PlayerAcceleration.abs().values.astype(float),
       "rotation": (d.CameraRotationX.abs() + d.CameraRotationY.abs() + d.CameraRotationZ.abs()).values.astype(float)}
pos = d[["PlayerPositionX", "PlayerPositionY", "PlayerPositionZ"]].values.astype(float)
step = np.r_[0, np.linalg.norm(np.diff(pos, axis=0), axis=1)]; step[np.r_[True, sess[1:] != sess[:-1]]] = 0
SIG["position_step"] = step
lev = d.DiscomfortLevel.values


def events_of(ix):
    l = lev[ix]; e = np.where(np.diff(l) != 0)[0] + 1
    return [i for i in e if K <= i <= len(ix) - K]


def stat(sig, ev):
    return np.mean([sig[ix][i:i + K].mean() - sig[ix][i - K:i].mean() for ix, i in ev]) if ev else np.nan


if __name__ == "__main__":
    recs = {s: np.where(sess == s)[0] for s in np.unique(sess)}
    EV = [(ix, i) for ix in recs.values() for i in events_of(ix)]
    ALL = {s: int((np.diff(lev[ix]) != 0).sum()) for s, ix in recs.items()}                 # every logged change of level
    rng = np.random.default_rng(0); rows = []
    shifts = []
    for _ in range(1000):
        sh = []
        for ix in recs.values():
            ev = events_of(ix)
            if not ev: continue
            n = len(ix); off = rng.integers(30, n - 30) if n > 60 else 0
            sh += [(ix, int((i + off - K) % (n - 2 * K) + K)) for i in ev]
        shifts.append(sh)
    for name, sig in SIG.items():
        obs = stat(sig, EV); null = np.array([stat(sig, sh) for sh in shifts])
        p = float((np.abs(null - null.mean()) >= abs(obs - null.mean())).mean())
        rows.append(dict(signal=name, events=len(EV), recordings=sum(1 for ix in recs.values() if events_of(ix)),
                         changes_all=sum(ALL.values()), recordings_with_changes=sum(1 for v in ALL.values() if v > 0),
                         observed=obs, null_mean=null.mean(), null_sd=null.std(ddof=1), p=p, signal_sd=sig.std()))
    T = pd.DataFrame(rows); T.to_csv(TABLES / "T_rec_event_locked.csv", index=False); print(T.round(4).to_string())
