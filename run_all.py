"""Runs the whole analysis in order, from the raw data to every result table and figure, and stops at the first failure.

  python run_all.py                 every step (downloads the data, fits every model, writes outputs/)
  python run_all.py --from 74       start at a given step
  python run_all.py --only 75       run the steps whose file name starts with 75

Outputs go to outputs/ (or to the folder in the environment variable CSP_OUTPUTS). Every step skips a model fit whose
prediction file or replicate row already exists, so an interrupted run can be restarted with the same command.
A complete run takes two to three days on 16 CPUs; see README.md for the time of each long step."""
import argparse, os, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = ROOT / "audit" / "unit"
# (script relative to the repository root, arguments, extra environment, working directory)
STEPS = [("pipeline/00_get_data.py", []), ("pipeline/01_dataset_facts.py", []), ("pipeline/02_archive_linkage.py", []),
         # is each recording one participant? (read-only checks of the raw archive; used by step 81)
         ("audit/unit/unit_check.py", ["../.."], {}, UNIT), ("audit/unit/unit_check2.py", ["../.."], {}, UNIT),
         ("audit/unit/unit_check3.py", ["../.."], {}, UNIT), ("audit/unit/unit_check4.py", ["../.."], {}, UNIT),
         ("pipeline/10_fit_initial99.py", []), ("pipeline/11_fit_designs.py", []), ("pipeline/12_fit_seeds.py", []),
         ("pipeline/13_fit_nested.py", []), ("pipeline/14_fit_loro99.py", []), ("pipeline/15_fit_lpgo.py", []),
         ("pipeline/16_controls.py", ["lr"]),
         ("pipeline/20_tables.py", []), ("pipeline/21_tables_extra.py", []), ("pipeline/22_loro_diagnostic.py", []),
         ("pipeline/23_constants.py", []), ("pipeline/24_primary_statistics.py", []), ("pipeline/25_lpgo_statistics.py", []),
         ("pipeline/26_secondary_tests.py", []),
         ("pipeline/51_rev_power.py", []), ("pipeline/52_rev_tm_parts.py", []), ("pipeline/53_rev_fit_scenario.py", []),
         ("pipeline/54_rev_scenario_stats.py", []), ("pipeline/55_rev_controls.py", []), ("pipeline/56_rev_severity.py", []),
         ("pipeline/58_rev_perm_null.py", []), ("pipeline/59_rev_perm_strat.py", []), ("pipeline/60_rev_onset_dose.py", []),
         ("pipeline/61_rev_influence.py", []), ("pipeline/62_rev_tau_grid.py", []), ("pipeline/63_rev_recording_tau.py", []),
         ("pipeline/64_rev_raw_unused.py", []), ("pipeline/65_rev_controls_full.py", []), ("pipeline/66_rev_spline_clock.py", []),
         ("pipeline/67_rev_proper_scores.py", []), ("pipeline/68_rev_october.py", []), ("pipeline/69_rev_hazard.py", []),
         ("pipeline/69_rev_hazard.py", [], {"UNIT": "rec"}), ("pipeline/70_rev_perm_level.py", []),
         ("pipeline/71_audit_perm_mcc.py", []), ("pipeline/72_rev_perm_exact.py", []), ("pipeline/73_rev_position.py", []),
         ("audit/perm_mcc/verify_fixed200.py", []),
         ("pipeline/74_rec_fit.py", ["loro"]), ("pipeline/74_rec_fit.py", ["restart"]), ("pipeline/74_rec_fit.py", ["lpro"]),
         ("pipeline/74_rec_fit.py", ["tp"]), ("pipeline/75_rec_stats.py", []), ("pipeline/76_rec_perm.py", []),
         ("pipeline/77_rec_event_locked.py", []), ("pipeline/78_rec_controls.py", []), ("pipeline/79_rec_stimulus.py", []),
         ("pipeline/81_rec_identity.py", []),
         # analyses added after the primary analysis: rule chosen on validation recordings, time + scenario references, bounds
         ("pipeline/82_rec_rule_val.py", []), ("pipeline/83_rec_scenario.py", []), ("pipeline/84_rec_review_stats.py", []),
         ("pipeline/85_rec_noalarm.py", []),
         ("pipeline/80_rec_figures.py", []), ("pipeline/30_figures.py", [])]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--from", dest="start", default=None); ap.add_argument("--only", default=None)
a = ap.parse_args()
steps = STEPS
if a.only: steps = [s for s in steps if s[0].startswith("pipeline/" + a.only)]
elif a.start:   # from the first step with that number on, in run order (checks in audit/ included)
    first = next(i for i, s in enumerate(steps) if s[0].startswith("pipeline/" + a.start))
    steps = steps[first:]
# Thread count of the reported run: 2. The logistic regression on the 76 features (lbfgs) reaches a slightly different
# optimum with another number of BLAS threads, so every step is pinned to this value. Set CSP_THREADS to change it.
THREADS = os.environ.get("CSP_THREADS", "2")
T0 = time.time()
for step in steps:
    name, extra = step[0], step[1]; env = dict(os.environ); env.update(step[2] if len(step) > 2 else {})
    cwd = step[3] if len(step) > 3 else ROOT
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[k] = THREADS
    print(f"\n######## {name} {' '.join(extra)}", flush=True); t0 = time.time()
    r = subprocess.run([sys.executable, str(ROOT / name)] + extra, cwd=cwd, env=env)
    print(f"######## {name} finished in {time.time() - t0:.0f} s (exit {r.returncode})", flush=True)
    if r.returncode != 0:
        sys.exit(f"stopped: {name} failed")
print(f"\nall steps done in {(time.time() - T0) / 60:.1f} min")
