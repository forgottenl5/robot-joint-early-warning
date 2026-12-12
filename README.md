# Robot Joint Early-Warning Benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25072537.svg)](https://doi.org/10.5281/zenodo.25072537) [![Hugging Face dataset](https://img.shields.io/badge/%F0%9F%A4%97%20dataset-robot--joint--early--warning-yellow)](https://huggingface.co/datasets/forgottenl5/robot-joint-early-warning)

**How early does a detector warn of robot joint failure, and how often does it cry wolf?**

Public robot fault datasets are usually scored by one number: how well a detector separates healthy from faulty data (AUROC). This benchmark scores what an operator lives with:

| Metric | Meaning |
|---|---|
| **Alarm time** | When the detector first raises an alarm that holds for 3 readings in a row, relative to a reference event. Earlier is better, as long as it is not a false alarm. |
| **False-alarm rate** | Share of readings above the detector's threshold during a long stretch of healthy operation that it did not train on. |
| AUROC | Healthy-versus-faulty separation, kept for comparison with earlier work. |

Every detector uses the same rule: its threshold is the 99th percentile of its own scores over a healthy calibration stretch, and it sees nothing after that stretch while learning.

On real data the two views disagree. On ME-AD, the detector with a **perfect AUROC of 1.00 raises false alarms on 17% of healthy cycles**. On Sheffield, **every detector's first alarm was set off by an everyday event** (a cold restart, a non-running recording or a dead sensor) rather than the leak itself.

## Datasets

Both are public and are downloaded by the scripts; this repository contains no raw data.

| | ME-AD | Sheffield AMRC accelerated wear test |
|---|---|---|
| Robot | Mitsubishi RV-7FM, joint 3 | KUKA KR16 L6, joint 3 |
| Fault | Lubricant escaping through an introduced defect (grease) | Natural oil leak, then oil drained, then controlled crashes |
| Signals used | Joint position, speed and motor torque at ~281 Hz; cycle time | Motor current, vibration (25.6 kHz), temperature |
| Span | ~2,000 cycles on each of 8 fixed pick-and-place paths | 13 months, one fingerprint routine every ~1.25–2.5 h |
| Reference event | End of run (fault evident) | Leak label (19 Jan 2023) and drain (20 Apr 2023) |
| Source | [doi:10.5281/zenodo.20817530](https://doi.org/10.5281/zenodo.20817530), CC BY-SA 4.0 | [University of Sheffield ORDA, record 27368490](https://orda.shef.ac.uk/articles/dataset/High-Frequency_Sensor_Signals_from_a_One-Year_Long_Accelerated_Wear_Test_of_a_KUKA_KR16_Industrial_Robotic_Arm/27368490), CC BY 4.0; [Moore & Sawyer 2024](https://doi.org/10.1109/CASE59546.2024.10711629) |

## Results

### ME-AD (8 paths; alarm time in cycles before the end of the run)

Calibration: cycles 20–499. False alarms: cycle 500 to 200 cycles before the end.

| Detector | Alarm time, median (range) | False alarms | AUROC (ME-AD's own split) |
|---|---|---|---|
| **Drift-robust distance, all features** | **69 (66–76)** | 0.8% | 1.00 |
| Cycle time alone | **69 (66–76)** | 0.1% | 0.98 |
| Coulomb friction rise | 56 (40–59) | 0% | 0.97 |
| Simulator-trained (jointsim v1, median of 5 seeds) | 54 (40–58) | 0% | 0.98 |
| Distance from healthy, all features | 625 (69–982), mostly false | **17%** | **1.00** |
| Coulomb friction change, either direction | 729 (40–1,021), mostly false | 17% | 0.97 |

### Sheffield (joint 3; all running recordings)

Calibration: first 40 days. False alarms: day 40 to the first cool-down (9 Jan 2023). Alarms between 9 and 19 January are reported as uncertain: the leak label coincides with a cool-down, so the leak may have started earlier.

| Detector | First alarm | What set it off | False alarms | AUROC |
|---|---|---|---|---|
| Low-speed motor current | 19 Jan | Cold restart after a cool-down (uncertain window) | 0% | 0.93 |
| Full-speed motor current | 12 Jan | Uncertain window, 2 days after a restart | 0% | 0.77 |
| Joint temperature rise | 12 Jan | Uncertain window, 2 days after a restart | 0% | 0.91 |
| Vibration level | 3 Feb | Accelerometer reading near zero while the motor ran: a sensor dropout | 0% | 1.00 |
| Vibration spikiness | 3 Feb | Same sensor dropout | 0% | 0.99 |
| Distance from healthy, all features | 19 Jan | Cold restart (uncertain window) | 0% | 0.99 |
| Drift-robust distance | 19 Jan | Cold restart (uncertain window) | 0% | 0.77 |

No detector gave a clean, unambiguous detection of the leak. Scoring only warm readings (joint above 39.5 °C, as the dataset README suggests) does not change that: see `results/benchmark_sheffield.csv`.

### Graded fault injection on ME-AD (24 tests per size; delay in cycles after onset, median)

| Final fault size | Physics matched filter | Coulomb (rise) | Healthy distance |
|---|---|---|---|
| 5% | 13/24 caught, 50 | 4/24, 117 | 6/24, 359 |
| 10% | 19/24, 40 | 4/24, 90 | 9/24, 172 |
| 20% | 22/24, 23 | 24/24, 76 | 22/24, 75 |

False alarms on healthy cycles 500–799: physics 0.8%, Coulomb 0%, healthy distance 0.2%; no physics alarm before any onset. Full table: `results/injection_mead_summary.csv`; per test: `results/injection_mead_results.csv`.

## Findings

1. **Healthy-versus-faulty separation hides false alarms.** Friction drifts 15–20% over a run with no fault. A detector that measures distance from early healthy data separates the test sets perfectly yet fires on 17% of healthy cycles. On ME-AD, subtracting a rolling baseline keeps the early warning and cuts false alarms to under 1%; on Sheffield it did not help.
2. **The robot slows down before friction rises.** On ME-AD, cycles run ~0.4% longer from ~70 cycles before the end; the friction rise starts ~55 cycles before the end. The cause is not recorded in the dataset.
3. **Lubricant loss is a threshold event, not gradual wear.** Joint 3 friction stays flat for ~97% of the ME-AD run, then rises ~60 percentage points within the last ~55 cycles. Smooth wear-growth laws fail to predict it.
4. **Grease and oil fail in opposite directions at high speed.** Losing grease (ME-AD) raises friction at all speeds. Draining an oil bath (Sheffield) lowers full-speed motor current (1.5 → 1.3 A) and joint temperature (39 °C above the enclosure when healthy, 22 °C once drained, 15 °C after the crashes), because oil churning losses disappear. A detector that only looks for rising friction or heat would miss the oil case.
5. **Real data is full of nuisance events.** Cold restarts, non-running recordings and sensor dropouts triggered every Sheffield detector first. A benchmark has to include them, not filter them out.
6. **Single runs mislead.** One simulator setting moved from 0.77 to 0.92 median AUROC between two runs with only the random draws changed. Results here for anything random are over 5 seeds.
7. **Knowing what a fault looks like beats watching for any change.** Known friction faults were added to real healthy ME-AD cycles (real fault shape, sizes 1–20% of baseline Coulomb friction, growing over 100 cycles; 8 paths × 3 onsets). A detector that looks only along the direction physics predicts for lubricant loss (friction scaled up at all speeds, fitted on each path's first 20 cycles) caught 19 of 24 faults of final size 10%, against 4 for the Coulomb feature and 9 for the healthy distance. It typically alarmed at 2.5–4.6% of baseline friction, at 0.8% false alarms and with no alarm before any fault. On the two path layouts where the physics shape matches the real fault poorly (similarity 0.50–0.56), it missed most faults. Cycle time cannot be tested this way, since injected torque does not change cycle duration. **On ME-AD's real failures the physics detector does not win:** it warns a median 55 cycles before the end, against 69 for cycle time and 56 for the Coulomb feature, because the real fault jumps within ~55 cycles and the slowdown comes first (`results/physics_filter_real_mead.csv`). Its advantage is for faults that grow slowly from small.
8. **Temperature compensation from oil physics did not remove Sheffield's cold-restart alarms.** Using the viscosity of the gear oil KUKA specifies (Castrol Optigear Synthetic RO 150) predicts cold-start current to within ~12%, but healthy current varies by only 1–2%, so cold restarts still stand out. The calibration stretch holds one cold reading: healthy cold behaviour cannot be learned from this dataset.

![Joint 3 friction change across the ME-AD run, the final 120 cycles, and the slowdown that precedes it](figures/mead_friction_onset.png)

ME-AD, 8 Family 1 paths. (a) Change in Coulomb friction versus each path's first 20 cycles, across the whole run. (b) The final 120 cycles: joint 3 (red) rises from ~55 cycles before the end; joint 2 (grey) is the control. (c) Extra samples per cycle: cycles slow from ~70 cycles before the end.

![Joint 3 heat-up after cold restarts, and its temperature across the Sheffield test by oil state](figures/thermal_heatup.png)

Sheffield. (a) Joint 3 temperature above the enclosure after cold restarts, with first-order fits: with oil, steady rise ~41 °C and time constant ~27 min (5 restarts); oil drained, ~22 °C and ~47 min (1 restart). (b) Every extracted warm recording (rise above 10 °C) against date, by the dataset's phase labels.

## The simulator (jointsim)

`src/jointsim.py` is a physics-grounded degradation simulator for one joint: friction in speed, load, temperature and wear (Bittencourt & Axelsson 2014), a first-order thermal model fitted to Sheffield, and a lubricant-loss threshold model shaped on ME-AD. Every constant is traced to a paper or a fit; the rest are labelled as assumptions. Details: `docs/model-spec.md`.

**Status, stated plainly:** a detector trained only on simulated cycles (v1: base friction fitted on each robot's own healthy cycles, unidentifiable wear shape randomized) matches simple detectors on ME-AD but does not beat them. Version 0, which borrowed a friction shape from a different gearbox through a guessed gear ratio, raised false alarms on some paths in every one of 5 runs. ME-AD's fault is large enough that almost any detector catches it. On smaller injected faults the simulator's physics does earn a place: it tells the detector which direction a lubricant fault moves the features (finding 7).

## Running it

Python 3.9+ with `pip install -r requirements.txt`. From `src/`:

```
python run_benchmark_mead.py [cache_folder]        # ~2.3 GB download, ~5 min
python run_benchmark_sheffield.py [cache_folder]   # reads ~160 GB over the network, ~30 min; resumable
python sim2real_mead.py [cache_folder]             # simulator-trained detectors against ME-AD
python inject_mead.py [cache_folder]               # graded fault injection into real healthy ME-AD cycles
python viscosity_compensation_sheffield.py [cache_folder]   # negative result: oil-viscosity temperature compensation
```

Both datasets are read with HTTP range requests, so only the needed parts are downloaded. To add a detector, write a function that takes a unit (see `benchmark.py`) and returns one score per reading.

## Data validity rules

- **ME-AD:** cycles more than 20 samples off their path's usual length (1–4 per path) are dropped; the rest are resampled to that length so samples line up along the path.
- **Sheffield:** recordings taken while joint 3 is not running the test (current below 0.5 A at full speed or 0.2 A at 10%) are dropped: 9 of the 1,924 readable recordings. Recording duration is fixed by the capture window, so it carries no timing information here. Cool-downs are kept: they are real operation.

## Repository

```
src/        jointsim.py, benchmark.py, run_benchmark_*.py, sim2real_mead.py, inject_mead.py,
            viscosity_compensation_sheffield.py
results/    benchmark and simulator results (CSV)
figures/    the two figures above
docs/       model-spec.md, calibration-map.md, literature-review.md
```

## Licence and attribution

Code: MIT (see `LICENSE`). Results, figures and documents: CC BY 4.0.

The results are statistics computed from these datasets; no data is redistributed. Please also credit the datasets:
- ME-AD, Mitsubishi Electric Research Laboratories, [doi:10.5281/zenodo.20817530](https://doi.org/10.5281/zenodo.20817530), CC BY-SA 4.0.
- J. Moore and D. Sawyer, "Equipment Health Monitoring for Industrial Robotic Arms," IEEE CASE 2024, [doi:10.1109/CASE59546.2024.10711629](https://doi.org/10.1109/CASE59546.2024.10711629); dataset at the University of Sheffield ORDA, CC BY 4.0.

## Cite

forgottenl5 (2026). *Robot Joint Early-Warning Benchmark.* Zenodo. https://doi.org/10.5281/zenodo.25072537

That DOI always resolves to the latest version; v1.0.0 specifically is https://doi.org/10.5281/zenodo.25072538.

The extracted feature tables and benchmark results are also on Hugging Face (https://huggingface.co/datasets/forgottenl5/robot-joint-early-warning) and Kaggle (https://www.kaggle.com/datasets/forgottenl5/robot-joint-early-warning-benchmark).
