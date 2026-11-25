"""Runs the pipeline in order and stops at the first failure.

  python run_all.py            fast path (about 10 minutes): every table, paper table and figure is recomputed from the
                               shipped window level predictions and replicate files in outputs/, then verified (step 40)
  python run_all.py --full     full reproduction from the raw data: download, every model fit, the 216 LPGO and the
                               559 LPRO pair models, the control and randomization replicates, then all tables,
                               figures and the verification. The revision-2 steps (person-level design, steps 74 to
                               81) add about 20 hours on 15 CPUs, most of it the randomization test of step 76. Use a fresh output directory so that the shipped outputs
                               stay available for comparison:
                                   CSP_OUTPUTS=/tmp/csp_refit python run_all.py --full
  python run_all.py --from 20  start at a given step (fast path); --only 30 runs a single step

Every step skips a model fit whose prediction file already exists, so an interrupted --full run can be restarted
with the same command."""
import argparse, os, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P = ROOT / "pipeline"
FAST = [("01_dataset_facts.py", []), ("02_archive_linkage.py", []),
        ("12_fit_seeds.py", []), ("13_fit_nested.py", []), ("16_controls.py", ["summary"]),
        ("20_tables.py", []), ("21_tables_extra.py", []), ("22_loro_diagnostic.py", []), ("23_constants.py", []),
        ("24_primary_statistics.py", []), ("25_lpgo_statistics.py", []), ("26_secondary_tests.py", []),
        ("51_rev_power.py", []), ("52_rev_tm_parts.py", []), ("54_rev_scenario_stats.py", []),
        ("55_rev_controls.py", ["summary"]), ("56_rev_severity.py", []), ("58_rev_perm_null.py", ["summary"]),
        ("59_rev_perm_strat.py", ["summary"]), ("60_rev_onset_dose.py", []), ("61_rev_influence.py", []), ("62_rev_tau_grid.py", []), ("63_rev_recording_tau.py", []),
        ("65_rev_controls_full.py", ["summary"]), ("66_rev_spline_clock.py", []), ("67_rev_proper_scores.py", []),
        ("68_rev_october.py", []), ("70_rev_perm_level.py", ["summary"]), ("71_audit_perm_mcc.py", ["summary"]),
        ("../audit/perm_mcc/verify_fixed200.py", ["--no-refit"]),
        ("75_rec_stats.py", []), ("76_rec_perm.py", ["summary"]), ("77_rec_event_locked.py", []),
        ("78_rec_controls.py", ["summary"]), ("79_rec_stimulus.py", []), ("81_rec_identity.py", []), ("80_rec_figures.py", []),
        ("30_figures.py", []), ("31_paper_tables.py", []), ("40_verify.py", [])]
FULL = [("00_get_data.py", []), ("01_dataset_facts.py", []), ("02_archive_linkage.py", []),
        ("10_fit_initial99.py", []), ("11_fit_designs.py", []), ("12_fit_seeds.py", []), ("13_fit_nested.py", []),
        ("14_fit_loro99.py", []), ("15_fit_lpgo.py", []), ("16_controls.py", ["lr"]),
        ("20_tables.py", []), ("21_tables_extra.py", []), ("22_loro_diagnostic.py", []), ("23_constants.py", []),
        ("24_primary_statistics.py", []), ("25_lpgo_statistics.py", []), ("26_secondary_tests.py", []),
        ("51_rev_power.py", []), ("52_rev_tm_parts.py", []), ("53_rev_fit_scenario.py", []),
        ("54_rev_scenario_stats.py", []), ("55_rev_controls.py", []), ("56_rev_severity.py", []),
        ("58_rev_perm_null.py", []), ("59_rev_perm_strat.py", []), ("60_rev_onset_dose.py", []), ("61_rev_influence.py", []), ("62_rev_tau_grid.py", []), ("63_rev_recording_tau.py", []),
        ("64_rev_raw_unused.py", []), ("65_rev_controls_full.py", []), ("66_rev_spline_clock.py", []), ("67_rev_proper_scores.py", []),
        ("68_rev_october.py", []), ("69_rev_hazard.py", []), ("69_rev_hazard.py", [], {"UNIT": "rec"}), ("70_rev_perm_level.py", []),
        ("71_audit_perm_mcc.py", []), ("72_rev_perm_exact.py", []), ("73_rev_position.py", []), ("../audit/perm_mcc/verify_fixed200.py", []),
        ("74_rec_fit.py", ["loro"]), ("74_rec_fit.py", ["restart"]), ("74_rec_fit.py", ["lpro"]), ("74_rec_fit.py", ["tp"]),
        ("75_rec_stats.py", []), ("76_rec_perm.py", []), ("77_rec_event_locked.py", []), ("78_rec_controls.py", []),
        ("79_rec_stimulus.py", []), ("81_rec_identity.py", []), ("80_rec_figures.py", []),
        ("30_figures.py", []), ("31_paper_tables.py", []), ("40_verify.py", [])]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--full", action="store_true"); ap.add_argument("--from", dest="start", default=None)
ap.add_argument("--only", default=None); ap.add_argument("--tol", default=None, help="tolerance passed to step 40")
a = ap.parse_args()
steps = FULL if a.full else FAST
if a.only: steps = [s for s in steps if s[0].startswith(a.only)]
elif a.start: steps = [s for s in steps if not s[0].startswith("..") and s[0][:2] >= a.start]
if not (ROOT / "data" / "raw" / "dataset.csv").exists() and not a.full:
    sys.exit("data/raw/dataset.csv is missing: run  python pipeline/00_get_data.py  first")
# Thread count of the reported run: 2 (a 2 CPU machine, library defaults). The logistic regression on the 76 features
# (lbfgs) reaches a slightly different optimum with another number of BLAS threads (docs/AUDIT.md, section 3), so every
# step is pinned to the reported value. Set CSP_THREADS to change it (results may then differ in the LR predictions).
THREADS = os.environ.get("CSP_THREADS", "2")
T0 = time.time()
for step in steps:
    name, extra = step[0], step[1]; env = dict(os.environ); env.update(step[2] if len(step) > 2 else {})
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[k] = THREADS
    if name.startswith("40_") and a.tol:
        extra = extra + ["--tol", a.tol]
    print(f"\n######## {name} {' '.join(extra)}", flush=True); t0 = time.time()
    r = subprocess.run([sys.executable, str(P / name)] + extra, cwd=ROOT, env=env)
    print(f"######## {name} finished in {time.time() - t0:.0f} s (exit {r.returncode})", flush=True)
    if r.returncode != 0:
        sys.exit(f"stopped: {name} failed")
print(f"\nall steps done in {(time.time() - T0) / 60:.1f} min")
