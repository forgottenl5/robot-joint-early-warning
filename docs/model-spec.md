# Model Specification: Joint Friction, Temperature, Load and Wear

The core of the degradation simulator: a joint friction model whose every constant comes from published identification on real robot hardware, plus the list of what is still missing.

## 1. Core equation (RV-gearbox joint, wear-extended)

Source: Bittencourt and Axelsson 2014 (Paper B), as reprinted in Bittencourt's 2014 Linköping dissertation; the nominal load/temperature structure is from Bittencourt et al. 2010 ([IROS 2010](https://doi.org/10.1109/iros.2010.5650358)). Hardware: ABB IRB 6620, joint 2, rotary-vector (RV) gearbox.

τ_f(v, τ_ℓ, ξ, ϖ) = τ_f0(v, τ_ℓ, ξ) + Δτ_wear(v, ϖ)

Nominal part:

τ_f0 = (f_c,0 + f_c,ℓ·τ_ℓ)
     + f_s,ℓ·τ_ℓ · exp(−(|v| / v_s,ℓ)^α)
     + (f_s,0 + f_s,ξ·ξ) · exp(−(|v| / (v_s,0 + v_s,ξ·ξ))^α)
     + (f_v,0 + f_v,ξ·exp(−ξ/ξ_Vo)) · |v|

Wear part:

Δτ_wear = f_s,ϖ·ϖ · exp(−(|v| / (v_s,ϖ·ϖ))^α) + f_v,ϖ·ϖ·|v|

Symbols: v = motor-side joint speed (rad/s); τ_ℓ = absolute manipulation load torque; ξ = joint lubricant temperature (°C); ϖ = dimensionless wear level. All torques are normalized to the joint's maximum manipulation torque at low speed (dimensionless). Wear enters the Stribeck (mixed-lubrication) term and the viscous slope; it does not change the Coulomb offset.

### Parameter table (Paper B, Tables 1–2)

| Parameter | Value | Role |
|---|---|---|
| f_c,0 | 3.11e-2 | Coulomb base |
| f_c,ℓ | 2.34e-2 | Coulomb load slope |
| f_s,0 | −2.50e-2 | Standstill base |
| f_s,ℓ | 1.26e-1 | Standstill load slope |
| f_s,ξ | 1.60e-3 per °C | Standstill temperature slope |
| f_v,0 | 1.30e-4 | Viscous base |
| f_v,ξ | 1.32e-3 | Viscous temperature amplitude |
| ξ_Vo | 20.71 °C | Viscosity-temperature constant |
| v_s,0 | −24.81 rad/s | Stribeck speed base |
| v_s,ℓ | 9.22 rad/s | Stribeck speed, load term |
| v_s,ξ | 0.98 rad/s per °C | Stribeck speed temperature slope |
| α | 1.36 | Stribeck exponent (fixed) |
| f_s,ϖ | 9.02e-4 ± 0.19e-4 | Wear, Stribeck amplitude per unit wear |
| f_v,ϖ | −5.15e-7 ± 1.00e-7 | Wear, viscous slope per unit wear |
| v_s,ϖ | 2.19 ± 0.15 rad/s | Wear, Stribeck speed per unit wear (authors' assumption) |

Wear scale: the test robot ran under high load for months to years until a safety stop; the authors index wear k = 0–100 (100 = failure) and fix the critical level ϖ = 35 at k ≈ 97, where the wear profile at 28 rad/s is ~35% of its value at failure. Validation noise used in their simulations: σ = 5.70e-3 (normalized).

### Numerical check (run on the reconstructed equations)

With load τ_ℓ = 0.3, the model returns (normalized friction):

| Condition | 5 rad/s | 28 | 50 | 100 | 200 |
|---|---|---|---|---|---|
| 35 °C, healthy | 0.0849 | 0.0494 | 0.0568 | 0.0755 | 0.1128 |
| 35 °C, ϖ = 35 | 0.1156 | 0.0734 | 0.0739 | 0.0812 | 0.1100 |
| 50 °C, healthy | 0.1127 | 0.0617 | 0.0543 | 0.0630 | 0.0877 |
| 50 °C, ϖ = 35 | 0.1435 | 0.0857 | 0.0714 | 0.0687 | 0.0849 |
| 80 °C, healthy | 0.1624 | 0.1111 | 0.0875 | 0.0639 | 0.0699 |
| 80 °C, ϖ = 35 | 0.1931 | 0.1350 | 0.1046 | 0.0696 | 0.0671 |

At 28 rad/s, a 35→80 °C swing changes friction by 0.062, critical wear by 0.024 and a load swing of 0–0.7 by 0.017: temperature moves friction ~2.6× more than critical wear, matching the paper's central finding. Wear shows mainly at low-to-mid speed and vanishes at high speed, which is why the detection speed matters.

**Validity limits found in the check:** the temperature Stribeck speed goes negative below 25.3 °C and the temperature standstill term below 15.6 °C. The identification data spanned roughly 35–81 °C. The simulator must clamp or refuse temperatures below ~30 °C for this parameter set: a cold start needs a different model (see gaps).

## 2. Harmonic drive alternative (cobot joints)

Source: [Iskandar and Wolf 2019](https://doi.org/10.1109/icra.2019.8794406) (ICRA), Harmonic Drive CSD-25 on a test bed, 32–50 °C (held ±0.1 °C), 0–3 rad/s output side, load up to ~11 Nm.

Static model: τ = sign(v)·[F_c + (F_s − F_c)·exp(−|v/v_s|^δ_s)] + F_v·sign(v)·|v|^δ_v, with δ_s = 2 and each of F_c, F_v, v_s, δ_v a quadratic in temperature (plus a linear load term). Temperature coefficients (Table I; scale factors in brackets as printed, units not stated):

| | c0 | c1 | c2 |
|---|---|---|---|
| F_c [×1e-2] | −35.83 | 10.28 | −0.06 |
| F_v [×1e-1] | 29.58 | −1.15 | 0.01 |
| v_s [×1e-1] | −53.10 | 5.49 | −0.07 |
| δ_v [×1e-2] | 90.49 | −3.77 | 0.07 |
| F_s | 4.48 | — | — |

Load coefficients are not tabulated, and there is no wear term. The paper shows how to embed the static curve in LuGre or Generalized Maxwell-Slip dynamic models (bristle stiffness σ0, micro-damping σ1), which is what a time-domain simulator needs.

**Use:** this is the harmonic-drive friction baseline for a UR-type cobot joint. The wear term would be borrowed from the RV-gear Paper B in form only (assumption, stated), then scaled by calibration against real data.

## 3. Joint thermal model (fitted to real data)

Form: first-order, C·dξ/dt = W_friction − K·(ξ − ξ_ambient), the same form used by Simoni et al. 2017 and Bagge Carlson et al. 2015. Solved for a step in duty: ξ(t) − ξ_amb = ΔT_ss − (ΔT_ss − ΔT_0)·exp(−t/τ), with τ = C/K and ΔT_ss = W/K.

Data: Sheffield AMRC accelerated wear test, KUKA KR16 L6, joint 3 cycled at 100% speed and acceleration with maximum payload ([Moore and Sawyer 2024](https://doi.org/10.1109/CASE59546.2024.10711629); dataset CC BY 4.0). Joint 3 RTD minus enclosure RTD, averaged per recording, from 1,736 recordings; the six restarts that began within 5 °C of ambient and then ran normally were fitted by least squares.

| Condition | Restarts | Steady rise ΔT_ss over enclosure | Time constant τ | Fit RMSE |
|---|---|---|---|---|
| With oil (Jan–Mar 2023) | 5 | 39.4–42.7 °C (mean 40.8) | 25–29 min (mean 27) | 0.13–0.50 °C |
| Oil drained (26 Apr 2023) | 1 | 21.7 °C | 47 min (± 0.5) | 0.09 °C |

Caveats on these values:
- **With oil, τ rests on one point per curve.** Recordings were ~74 min apart, so each with-oil heat-up has a single recording inside the rise; τ ≈ 27 min means ≥ 93% of the rise happens within the first 1.25 h. A two-time-constant fit (a fast gearbox term plus a slow creep of 2–3 °C over ~5 h) was not identifiable from this sampling. The oil-drained τ is well determined (recordings 38 min apart, three inside the rise).
- **The sensor is a surface RTD on the joint housing**, not the lubricant temperature that Bittencourt's ξ refers to. Lubricant runs hotter than the housing at steady state, so housing ΔT_ss understates oil temperature. Treat the mapping from housing to lubricant temperature as an open assumption.
- **ΔT_ss is for this duty only** (joint 3 at 100% speed, continuous). For other duty cycles, scale ΔT_ss with mean friction power (W ∝ friction torque × speed), which follows from the linear heat-loss assumption of the first-order form.

Findings in the same data that the simulator should reproduce:
- **Oil loss lowers temperature and high-speed motor current.** Median joint 3 rise by README phase (warm recordings only): healthy 39.1 °C, oil leaking 41.3 °C, partly drained 30.0 °C, oil drained 21.9 °C, after the crashes 14.8 °C. Joint 3 RMS current at 100% speed fell from ~1.5 A to ~1.3 A. At full speed, removing lubricant removes viscous churning losses, so the dry gearbox runs cooler and draws less current even while it wears. A detector keyed only to rising friction or temperature would miss this fault.
- **Cold lubricant raises current.** The first recording after each cold restart shows joint 3 RMS current of 2.0–2.7 A against the warm ~1.5 A, falling as the joint warms. This is the temperature–friction effect of Section 1 in independent data.

## 4. Degradation over time: lubricant loss (fitted to real data)

Data: ME-AD ([Zenodo](https://doi.org/10.5281/zenodo.20817530), CC BY-SA 4.0), Mitsubishi RV-7FM, joint 3 with a defect that lets its lubricant escape. Used: the 8 Family 1 operations (fixed pick-and-place paths at 50% and 100% speed), about 2,000 cycles each, about 15,700 cycles in all. Joint 2 is the control.

Method: Family 1 repeats one path per operation (joint 3 position within 0.0002 rad of the baseline path, 99th percentile). Every cycle within 20 samples of the operation's usual length (all but 1–4 files per operation) was resampled to that length and compared sample by sample with the median of the operation's first 20 cycles. The torque difference, over samples moving faster than 0.05 rad/s, was regressed on sign(speed), speed and a constant; the sign(speed) coefficient is the change in Coulomb friction, reported as % of the baseline's Coulomb term. (A direct regression on the controller's model torque was rejected: it explained only 13–37% of joint 3's torque variance.)

Correction (9 Dec 2026): an earlier version of this section kept only cycles of exactly the usual length. Near the end most cycles are a few samples longer, so that filter dropped most of the final cycles and mis-timed the onset. The numbers below use all cycles and count from each operation's true last cycle.

**Finding: friction shows no gradual wear growth. It is a threshold event, preceded by a slowdown.**

| Cycles before end of run | Joint 3 Coulomb friction change | Joint 2 (control) | Extra samples per cycle (joint 3 operations) |
|---|---|---|---|
| 500–1000 | −20.4% | +2.9% | 0.1 |
| 100–500 | −19 to −22% | −10 to −12% (−9.6 at 300–500) | ~0 |
| 75–100 | −20.1% | −11.8% | 0.2 |
| 60–75 | −16.0% | — | 4.2 |
| 50–60 | −1.6% | — | 6.1 |
| 40–50 | +4.9% | −16.2% | 4.8 |
| 30–40 | +23.3% | −13.2% | 5.0 |
| 20–30 | +29.2% | −15.3% | 5.7 |
| 10–20 | +42.0% | −7.1% | 4.2 |
| 0–10 | +36.7% | −7.0% | 4.8 |

(Medians across the 8 operations of per-operation medians.)
- For ~97% of the run, joint 3's friction drifts down 14–22% against its first 20 cycles, while joint 2 drifts by +4% to −16%: shared running-in or temperature trends, not wear.
- **Cycles slow down first.** From ~70 cycles before the end, cycles run ~4–6 samples (~0.4%) longer than usual; before that the excess is ~0. The cause is not recorded in the dataset; it is reported as observed.
- **Friction rises second**, from ~55 cycles before the end, reaching +37–42% in the last 20 cycles: about 60 percentage points above the pre-onset level.
- The rise is present at low speed in all 8 operations, matching Paper B's wear term acting mainly in the low-speed Stribeck region; at high speed it is large in the 100%-speed operations and mixed at 50%.
- No smooth law fits: every law tried (linear, power, exponential, logistic) failed to predict the last 25% of the run from the first 75%.
- **Retracted:** the earlier claim that about a fifth of ME-AD's "faulty" test set (last 50 cycles) looks healthy was an artefact of the length filter. With all cycles, friction is already rising throughout the last 50.

**Model for the simulator (lubricant inventory with a threshold):**
- Hidden state: lubricant amount L(n), declining with cycles at a leak rate. While L stays above a critical level, friction is unchanged apart from the shared drift and temperature. Below it, the wear term ϖ ramps up over ~40–55 cycles (in ME-AD's cycle terms). Not yet modelled: the slowdown that precedes the friction rise.
- The leak rate and the critical level are not observable in ME-AD (no lubricant measurement). They are scenario parameters to sweep, not fitted constants; this is stated, not assumed.
- **Lubrication type flips the sign at high speed.** ME-AD's joint is grease-lubricated (the files are named "Remove_grease"): starvation raises friction at all speeds. Sheffield's KUKA joint is oil-bath: draining the oil lowered high-speed current (1.5 → 1.3 A) and temperature, because oil churning loss disappeared. The simulator needs lubrication type as an input.

## 5. Sim-to-real test (ME-AD)

Code: `jointsim.py` (simulator) and `sim2real_mead.py` (this test; downloads only what it needs from Zenodo and reproduces the single-run table it prints). The 5-seed spread below is in `sim2real_seeds.csv`.

Setup: identical friction features (Coulomb and viscous change, and friction change in 4 speed bins) computed on real and simulated cycles. Simulated cycles run on each operation's real joint 3 path. Detectors were trained on simulated cycles only, with the first 20 real cycles of each operation used just for scaling, setting simulated noise and (v1) fitting base friction. No real faulty data was used. Test: real files 20–69 (healthy) against the last 50 (faulty), ME-AD's own split; alarm lead = cycles before the end at the first alarm held for 3 cycles, threshold at the 99th percentile of scores on files 20–499.

Simulator versions:
- **v0:** Paper B's full friction shape (Stribeck speeds included) borrowed from the ABB RV gearbox, mapped to joint speed through an assumed gear ratio; wear level swept 2–50; temperature ±10 °C and a −20% to +8% drift.
- **v1:** base friction fitted per path layout on the first 20 real cycles (50% and 100% speed runs pooled, friction terms constrained ≥ 0). Coulomb fitted at 40.3–45.9 and viscous at 11.2–24.7 (torque units) across the 4 layouts. The Stribeck term is **not identifiable** from these paths (it fits at ~0 for every Stribeck speed from 0.01 to 1 rad/s), so the wear shape it would set is **randomized** instead (low-speed bump of 5–100% of Coulomb with speed scale 0.05–2 rad/s, plus a 0–50% Coulomb rise). Temperature enters through Paper B's viscous temperature factor only.

Results, 5 random seeds per simulator (median, with range across seeds):

| Method | AUROC, median of 8 paths | Worst path AUROC | Alarm lead (cycles before end) | Runs with an alarm >200 cycles early |
|---|---|---|---|---|
| **v1: fitted base + randomized wear** | **0.979 (0.978–0.992)** | 0.68 | 54 | **0 of 5** |
| v1 without temperature/drift variation | 0.983 (0.981–0.987) | 0.93 | 52.5 | 0 of 5 |
| v0: borrowed shape, gear 100 | 0.909 (0.853–0.928) | 0.54 (as low as 0.44) | 59 | **5 of 5** |
| v0: borrowed shape, gear 50 | 0.910 (0.801–0.923) | 0.73 (as low as 0.04) | 42 | 2 of 5 |
| v0: borrowed shape, gear 150 | 0.990 (0.988–0.991) | 0.89 | 54.5 | 0 of 5 |
| Textbook: uniform Coulomb increase | 0.975 (0.972–0.976) | 0.93 | 48 | 0 of 5 |
| No sim: Coulomb change alone | 0.970 | 0.77 | 56 | — |
| No sim: cycle length | 0.983 | 0.95 | **69** | — |
| No sim: distance from first 20 cycles | 0.995 | 0.95 | unusable (73% false alarms mid-run) | — |

What this shows, plainly:
- **Fitting base friction on the robot's own healthy data fixed v0's failure.** v0 at the guessed gear ratio raised false alarms more than 200 cycles early in every one of 5 runs; v1 never did, and its results barely move between seeds.
- **v1 warns ~6 cycles earlier than the textbook simulator (54 vs 48) but is level with simple no-simulation detectors**, and cycle length still warns first (69). On ME-AD, the simulator has not yet shown value beyond what simple detectors give.
- **Adding temperature and drift variation costs one path** (worst AUROC 0.68 vs 0.93 without): the randomized nuisance overlaps with that path's fault signature. Unidentified shape plus broad nuisance can blur the fault.
- **Single runs mislead.** One v0 setting moved from 0.77 to 0.92 median AUROC between two runs with only the random draws changed. Any comparison in a paper or benchmark needs several seeds.
- **ME-AD's fault is too large to separate methods.** A ~60-point friction jump is caught by almost anything. Showing a simulator's value needs earlier, smaller faults, scored on lead time and false alarms rather than healthy-versus-faulty AUROC.
- **Drift matters:** the distance-from-healthy detector separates the test sets best but flags 73% of mid-run cycles, because friction drifts 15–20% with no fault.

## 6. What is still missing, and how to close each gap

| Gap | Why it matters | Plan |
|---|---|---|
| Joint thermal dynamics | The model needs ξ(t) | **Done for one robot (Section 3).** Remaining: the housing-to-lubricant temperature offset, and the with-oil fast time constant at finer resolution |
| Wear growth law | Paper B gives wear's effect, not its rate | **Done for lubricant loss (Section 4)**: a threshold model, not a smooth law. Leak rate and critical level remain scenario parameters |
| Lubricant-loss pathway | Both real datasets degrade by lubricant loss | **Done (Sections 3–4)**, with the grease-versus-oil sign difference at high speed |
| Denormalization to N·m | Paper B torques are normalized | Scale by the target joint's maximum manipulation torque (manufacturer rated torque), an explicit per-robot input |
| Robot rigid-body dynamics | Multi-joint signals need M(q), C, g | Use a robot with public dynamic parameters (UR5 class) for synthetic data; calibration against ME-AD uses joint-local residuals, so the Mitsubishi's own dynamics aren't needed |
| Cold-start friction (<30 °C) | Parameter set invalid there | Use [Gao et al. 2017](https://doi.org/10.1109/iros.2017.8206141)'s harmonic-joint model, identified over 14–40 °C (parameters still to extract), or restrict scenarios to warm operation and say so |
| Pitting, tooth wear, cracks | High-RPN modes in the FMECA | No public run-to-failure anchor; physics-only (Archard, S-N, Paris law) with every constant sourced and flagged as uncalibrated |

## 7. Proposed v0 build order

1. Single joint, Paper B model, temperature as an input; reproduce the table above (done).
2. Add the thermal model; fit it to Sheffield RTD data (done, Section 3).
3. Add lubricant loss; fitted to ME-AD joint 3 friction (done, Section 4: threshold model).
4. Wrap in a duty-cycle generator emitting position, velocity, torque and temperature with ground-truth state (done: `jointsim.run`).
5. Sim-to-real test on ME-AD (done, Section 5).
6. Fit base friction per robot from healthy cycles (done, v1: fixes v0's false alarms; level with simple detectors).
7. Next: model the pre-failure slowdown (the earliest real signal); find or record data with smaller, earlier faults where a simulator can show its value.

Source notes: the equations were reconstructed from automated summaries of PDF text that flagged the layout as partly garbled. The reconstruction is consistent with the paper's reported effect sizes (checked numerically in Section 1); confirm the exact equation layout against the original before relying on it.
