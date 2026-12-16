# Evaluating Telemetry-Based Cybersickness Detectors Against Elapsed Time: A Person-Level Protocol With Controls

Analysis code for the paper above, by R. Darabee, M. Muniandy, W. K. Cheng and O. Shindi.

The code takes the public UFFCSData gameplay dataset, fits the detectors and the elapsed-time clock, and computes every
result table and figure of the paper. This repository holds code only. The first step downloads the data, and running
the code writes all results to `outputs/`.

## 1. What the code does

1. Downloads the dataset and checks its SHA-256 checksums (step 00).
2. Recovers the 35 recordings and the 22 descriptor groups from the data file, which has no participant identifier
   (`src/csp/data.py`). Each recording is treated as one participant; `audit/unit/` holds the checks of this.
3. Builds the 76 window features (`src/csp/design.py`).
4. Fits five detectors (RF, GB, RF+GB, LR, MLP) and the clock, a model on elapsed time only. These are fitted under
   the following designs:
   - leaving one recording (participant) out (LORO, 35 folds; the primary design);
   - leaving a pair of recordings out (LPRO, 559 pair models; the scoring of the time-matched AUC);
   - the restart-merged design (32 units; sensitivity);
   - leaving one reconstructed descriptor group out (LOGO, 22 folds) or a pair of groups out (LPGO, 216 pair models;
     sensitivity);
   - random window splitting (RF only), to show the leakage.
5. Scores the held-out predictions with the endpoints of the paper (`src/csp/metrics.py`, `metrics_extra.py`,
   `inference.py`):
   - fold MCC at a fixed operating rule;
   - the time-matched AUC, which measures discrimination within bins of elapsed time;
   - onset timing, severity errors and false alarms.
6. Runs the positive and negative controls with synthetic signals of known strength.
7. Runs the randomization tests, which refit the detectors on telemetry reassigned between recordings. The labels, the
   elapsed time and the experimental condition of every recording stay unchanged.
8. Writes the result tables (`outputs/tables/*.csv`) and the figures (`outputs/figures/`).

## 2. Repository layout

```
run_all.py             runs every step in order
pipeline/              numbered steps; the docstring of each file states its inputs, method and outputs
src/csp/               shared library: data loading, features, metrics, statistics, paths
audit/unit/            checks that each recording is one participant (reads the raw archive; used by step 81)
audit/perm_mcc/        checks of the randomization test of fold MCC (fixed budget of 200 replicates, stopping rule)
audit/eq_check.py      recomputes the equations of the paper with explicit loops and compares them with the library
audit/rerun_sample.py  reruns a sample of control and randomization replicates and compares them with a finished run
data/raw/README.md     source and checksums of the dataset (step 00 downloads the files)
requirements.txt, requirements-revision.txt, environment.yml    software environments (section 3)
```

## 3. Installation

You need Python 3.11 or newer and a CPU. No GPU is needed, and there is no compiled code.

```bash
git clone https://github.com/rajaiimad/Evaluating-Cybersickness.git
cd Evaluating-Cybersickness
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements-revision.txt
```

The results were produced in two environments:

| | Environment 1 | Environment 2 |
|---|---|---|
| File | `requirements.txt` | `requirements-revision.txt` |
| Python | 3.11.15 | 3.13.0 |
| scikit-learn / numpy / pandas / scipy | 1.8.0 / 2.4.4 / 3.0.2 / 1.17.1 | 1.6.0 / 2.2.1 / 2.2.3 / 1.15.0 |
| Steps | 00 to 26 (descriptor-group fits); 53, the dose part of 60, and 73 | 50 to 84, except those three |

All person-level analyses of the paper (steps 74 to 84) ran entirely in environment 2. Statistics computed from saved
predictions are the same in both environments. If you refit the random forest or the logistic regression in the other
environment, the predicted probabilities can change slightly. `pipeline/50_env_check.py` (not part of `run_all.py`)
refits the LOGO models of RF, GB, LR and the clock and reports the largest difference from the predictions in
`outputs/predictions` (`T_rev_env_check.csv`). It stops with an assertion error after writing that table if a difference
exceeds 1e-6. Run in a recreated environment 1 against the predictions of the reported run, it gave 2e-16 for RF, GB and
the clock and 0.024 for LR, whose solution depends on the BLAS library of the machine; this is the check reported in
Note S2 of Online Resource 1.

To reproduce the reported values exactly, run each step with the environment of its column. `--only` takes a prefix of
the step number: for example, `python run_all.py --only 1` runs steps 10 to 16, and `python run_all.py --from 74` runs
step 74 and every step after it in `run_all.py`.

On Windows, clone the repository into a short path. Paths longer than 260 characters fail.

## 4. Running

```bash
python run_all.py                  # every step, from download to figures
python run_all.py --from 74        # start at a given step and run the rest in order
python run_all.py --only 75        # run one step
```

Three environment variables control a run:

| Variable | What it sets |
|---|---|
| `CSP_OUTPUTS` | the output folder; the default is `outputs/` |
| `CSP_JOBS` | the number of worker processes in the parallel steps |
| `CSP_THREADS` | the number of BLAS threads; the default is 2, as in the reported run, because the logistic regression depends slightly on it |

Every fitting step skips a fit whose prediction file or replicate row already exists, so an interrupted run resumes
where it stopped.

**Running time.** A complete run takes two to three days. The long steps:

| Step | What it fits | Time |
|---|---|---|
| 10 to 16 | detectors and clock under LOGO, LORO and random split; 216 LPGO pair models; controls | about 3.5 h on 2 CPUs |
| 55 | controls with the detectors' own learners (1,100 replicates) | about 4 h on 16 CPUs |
| 58 | coarse randomization test, 40 replicates per learner | about 5 h on 16 CPUs |
| 59 | within-game randomization test, up to 200 replicates per detector | 15 to 30 h on 16 CPUs |
| 74 | LORO, restart-merged, 559 LPRO pair models, time and position references | about 40 min on 16 CPUs |
| 69 (`UNIT=rec`) | discrete-time hazard of the first report | about 1 h on 16 CPUs |
| 76 | randomization test of fold MCC, 200 replicates per detector | about 11 h on 16 CPUs |
| 78 | controls at the recording level (1,000 replicates) | about 10 min on 16 CPUs |
| 82 | rule chosen on validation recordings inside every LORO fold (35 × 5 inner fits) | about 2 min on 16 CPUs |
| 83 | time + scenario references, LORO and 559 LPRO pair models (6 models each) | about 20 min on 16 CPUs |

## 5. Where each result of the paper comes from

All files are in `outputs/tables` unless stated otherwise. Table, figure and section numbers are those of the paper;
numbers with an S are in Online Resource 1 (the supplementary file).

| Paper item | Content | Steps | Output |
|---|---|---|---|
| Table 1 | Dataset composition and units | 01, 75 | `T_dataset_facts.csv`, `T_rec_primary.csv` |
| Table 2 | Classification of the analyses (counts of recordings and windows) | 01, 75 | `T_dataset_facts.csv`, `T_rec_*.csv` |
| Table 3 | Primary comparison, LORO | 74, 75 | `T_rec_primary.csv`, `T_rec_atime.csv` |
| Table 4 | Paired comparison with the clock and with elapsed time; randomization test | 75, 76 | `T_rec_primary.csv`, `T_rec_atime.csv`, `T_rec_perm.csv` |
| Table 5 | Positive and negative controls, LORO | 78 | `T_rec_controls.csv` (replicates: `CTRL_REC.csv`) |
| Table 6 | Detector minus reference under the three designs | 74, 75, 24, 25 | `T_rec_primary.csv`, `T_rec_restart.csv`, `T_primary_stats.csv`, `T_rec_atime.csv`, `T_lpgo_atime.csv` |
| Table 7 | Reporting checklist | text only | |
| Fig. 1 | Evaluation protocol | drawn schematic; step 80 writes a simple version | `outputs/figures/fig1_protocol_rec.png` |
| Fig. 2 | Scheme of the time-matched AUC with pair scoring | drawn schematic; its numbers come from step 75 | `T_rec_atime.csv` |
| Fig. 3 | Random window splitting against participant- and group-disjoint evaluation | 11, 20, 75, 30 | `T_leakage.csv`, `T_rec_leakage.csv`, `outputs/figures/fig2_leakage.png` |
| Fig. 4 | Primary comparison and onset hazard | 69 (`UNIT=rec`), 75, 79, 80 | `outputs/figures/fig3_primary_rec.png` |
| Fig. 5 | Controls | 75, 78, 80 | `outputs/figures/fig6_controls_rec.png` |
| Sect. 3.1 | Each recording is one participant | `audit/unit/`, 81 | `T_rec_identity.csv` |
| Sect. 4.1 | Rule chosen on validation recordings; largest advantage compatible with the data | 82, 84 | `T_rec_rule_val.csv`, `T_rec_bounds.csv` |
| Sect. 4.2 | Stimulus reference (elapsed time and player position) | 74 (`tp`), 79 | `T_rec_stimulus.csv` |
| Sect. 4.2 | Time + scenario references (game and condition, without and with position) | 83, 84 | `T_rec_scenario.csv` |
| Sect. 4.3 | Onset of the first report | 69 (`UNIT=rec`), 77 | `T_rec_hazard.csv`, `T_rec_event_locked.csv` |
| Primary comparison; note of Table S41 | Recordings without any alarm (MCC = 0 by convention); detector minus clock where both raised alarms | 85 | `T_rec_noalarm.csv` |

The tables of Online Resource 1 come from the same steps. The docstring of each step names the tables it
writes.

| Supplementary content | Steps |
|---|---|
| Person-level details: identity, restarts, stimulus reference, hazard, event-locked onset, controls, randomization (Tables S27 to S34) | 69 (`UNIT=rec`), 74 to 81 |
| Rule chosen on validation recordings and bounds (Table S38); time + scenario references (Table S39) | 82 to 84 |
| Descriptor-group (LOGO and LPGO) results (among them Tables S35 to S37) | 10 to 26 |
| Power, parts of the time-matched AUC, scenario, severity, onset and dose, influence, thresholds, scoring per recording | 51 to 63 |
| Raw unused sessions, full controls, spline clock, proper scores, October sessions, hazard, level and exactness of the randomization test, position references | 64 to 73 |

## 6. Seeds

| Component | Seed |
|---|---|
| Detectors | 42 (1 and 2 for the seed analysis) |
| Bootstrap and random split | 0 |
| Controls of step 16 | `[2026, signal, round(1000 δ), replicate]` |
| Step 55 | `[2027, …]` |
| Step 58 | `[2028, replicate]` |
| Step 59 | `[2029, replicate]` |

The other steps state their seeds in their docstrings.

## 7. Licence and citation

The code is under the MIT licence (`LICENSE`). The dataset is UFFCSData (Porcino et al.,
https://github.com/tmp1986/UFFCSData), under AGPL-3.0; step 00 downloads it together with its licence. If you use the
code, please cite the paper (`CITATION.cff`).
