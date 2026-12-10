# Calibration Map: Real Data Anchors for the Degradation Simulator

Which signals in the two public progressive-degradation datasets can calibrate or validate which parts of the simulator.

## Sheffield AMRC accelerated wear test (KUKA KR16 L6)

Source: [Moore and Sawyer 2024](https://doi.org/10.1109/CASE59546.2024.10711629), dataset on the University of Sheffield ORDA repository (record 27368490; README.txt and a fingerprint-routine video ship with it).

**Instrumentation (external retrofit; controller internals not captured):**
| Sensor | Placement | Rate |
|---|---|---|
| Tri-axial accelerometers (MMF KS903B.100) | Joint 2 (control) and joint 3 (test) link-arm mounting plates | 25,600 Hz (10,240 Hz for first 228 instances) |
| Current clamps (LEM AT 10 B10) | One motor phase cable each on joints 2 and 3; joint 6 clamp as capture trigger | 1,000 Hz |
| RTDs | Joint 2, joint 3, cell wall (ambient) | 1 Hz |

**Protocol:** joint 3 cycled across 284° (−130° to 154°) at 100% speed/acceleration around the clock; every 1,000 repetitions a fingerprint routine ran joints 3 and 2 at 10%, 50% and 100% speed in fixed 80 s capture windows. 3,621 recordings, each split into six motions (696 features in the paper's analysis).

**Degradation stages and labels:** None (1,456), Oil leaking (1,598, from ~week 14, left unrepaired), Oil partially drained (57; all 108 ml drained, 55 ml returned), No oil (34), After crash (226; controlled crashes stepping 5–25% of max speed, 107–535 mm/s at end effector, after which grinding/clicking appeared). From ~week 12 the joint was deliberately thermally cycled; analysis excluded routines below 39.5 °C mean joint temperature to remove cool-down effects.

**Baselines reported:** bagged-tree regression predicted elapsed test time to RMSE 30.74 h on the gradual-wear portion; classifiers reached ~100% on stage labels; an LSTM autoencoder trained on healthy data flagged post-oil-leak data at 98.52% accuracy using 9 features.

**Calibrates in the simulator:** lubricant-degradation model (Arrhenius + contamination term) against current and temperature trends across the oil-leak → partial-drain → no-oil stages; vibration signature of a crash/impact event; the temperature confound (fingerprint data spans warm-up states). Limitations: external sensors only (no joint torque or encoder streams), one joint, lubricant-path degradation only.

## ME-AD (Mitsubishi Electric RV-7FM-D1-S15)

Source: [ME-AD on Zenodo](https://doi.org/10.5281/zenodo.20817530), 10.8 GB zip; associated paper "Anomaly Detection in Industrial Robotics: A Novel Dataset and Benchmark Method" (Giacomuzzo et al. 2026, venue not yet listed). License CC-BY-SA 4.0: derivatives must carry the same license — fine for open research, constrains proprietary repackaging.

**Signals:** per cycle, 6 joint positions (rad), 6 velocities (rad/s), 6 accelerations (rad/s²), 6 torques (Nm) at ~280 Hz — controller-level, the same signal class a dynamics simulator outputs.

**Protocol:** ~17,000 pick-and-place cycles in 7 task groups across 3 motion families; gearbox lubricant removed from joint 3's actuator, producing gradual real wear over the cycles (an actual progressive hardware fault, not an injected anomaly). Ships with 7 anomaly-detection tasks with training/healthy/faulty splits; no per-cycle ground-truth wear measure.

**Calibrates in the simulator:** the friction–wear growth curve — joint 3 torque residual versus cycle count is a direct target for the extended friction model's wear term; cross-joint coupling (how a joint-3 fault shows in other joints' torques); task-dependence of fault visibility across the 3 motion families.

## Design implications

1. Output the simulator at controller level (positions, velocities, torques, currents, temperatures per joint) so ME-AD, voraus-AD and FactoryNet's S-E-F-C schema are directly comparable; add high-rate vibration as an optional channel to compare against Sheffield's accelerometers.
2. Both real degradation datasets are lubricant-path faults on joint 3. The lubricant-degradation and friction-wear models can be genuinely calibrated; pitting, tooth wear and crack models have no public run-to-failure anchor and must stand on published physics with assumptions stated.
3. Include a thermal state per joint and emit temperature: Sheffield had to exclude sub-39.5 °C data to avoid the confound, and detectors should be scored on exactly that case.
4. Adjacent smaller benchmarks to cite and compare against, not build on: RoAD ([Mascolini et al. 2023](https://doi.org/10.1109/IECON51785.2023.10311726)) (not read in full) and IndRAD (not read in full).

Source notes: the Sheffield paper's specifications above came from an automated summary of its accepted-manuscript PDF, so verify exact numbers against the paper before reuse; the paper gives the run as 26–28 weeks while the dataset page says 13 months. ME-AD's per-task splits are described in its README.md inside the dataset archive.
