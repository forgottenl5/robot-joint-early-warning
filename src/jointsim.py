"""
jointsim: a physics-grounded degradation simulator for one robot joint.

Every constant below comes from a published identification on real hardware or
from a fit to a public dataset; each is labelled with its source. Constants that
no public data can fix are marked ASSUMPTION and exposed as parameters.

Model pieces
  1. Friction: Bittencourt & Axelsson 2014 (IEEE/ASME TMech, doi:10.1109/TMECH.2013.2293001),
     extended static friction in speed, load, temperature and wear, identified on an
     ABB IRB 6620 joint 2 (RV gearbox). Torques are normalized to the joint's maximum
     manipulation torque at low speed; speed is motor-side rad/s.
  2. Temperature: first-order joint thermal model, C dT/dt = W - K (T - T_amb), as in
     Simoni et al. 2017 (Robotica) and Bagge Carlson et al. 2015 (IROS). Time constant
     and steady rise fitted to the Sheffield AMRC accelerated wear test (KUKA KR16 L6,
     joint 3; Moore & Sawyer 2024, doi:10.1109/CASE59546.2024.10711629).
  3. Lubricant loss: hidden lubricant level with a threshold, fitted in shape to ME-AD
     (Mitsubishi RV-7FM joint 3; doi:10.5281/zenodo.20817530): friction is flat while
     lubricant lasts, then rises over ~30-40 cycles.
"""
from dataclasses import dataclass, field
import numpy as np

# ---------------------------------------------------------------------------
# 1. Friction (Bittencourt & Axelsson 2014, Tables 1-2; values as printed there)
# ---------------------------------------------------------------------------
PAPER_B = dict(
    fc0=3.11e-2, fcl=2.34e-2,                    # Coulomb: base, load slope
    fs0=-2.50e-2, fsl=1.26e-1, fsxi=1.60e-3,     # standstill: base, load slope, temperature slope (per degC)
    fv0=1.30e-4, fvxi=1.32e-3, xiVo=20.71,       # viscous: base, temperature amplitude, viscosity-temperature constant (degC)
    vs0=-24.81, vsl=9.22, vsxi=0.98,             # Stribeck speed: base, load term, temperature slope (rad/s, motor side)
    alpha=1.36,                                  # Stribeck exponent (fixed in the paper)
    fsw=9.02e-4, fvw=-5.15e-7, vsw=2.19,         # wear terms per unit wear level
)
XI_MIN = 30.0   # below ~25 degC the temperature Stribeck speed turns negative; identification data spanned ~35-81 degC


def friction(v_motor, load=0.3, xi=45.0, wear=0.0, p=PAPER_B):
    """Friction torque (normalized), signed with motor speed.

    v_motor : motor-side speed, rad/s (array or scalar)
    load    : absolute manipulation load torque, normalized (0-1)
    xi      : joint lubricant temperature, degC (clamped to XI_MIN, where the fit is valid)
    wear    : dimensionless wear level (Paper B: 35 = critical, near end of life)
    """
    v = np.abs(np.asarray(v_motor, float)); xi = max(float(xi), XI_MIN); a = p["alpha"]
    tau = (p["fc0"] + p["fcl"] * load
           + p["fsl"] * load * np.exp(-(v / p["vsl"]) ** a)
           + (p["fs0"] + p["fsxi"] * xi) * np.exp(-(v / (p["vs0"] + p["vsxi"] * xi)) ** a)
           + (p["fv0"] + p["fvxi"] * np.exp(-xi / p["xiVo"])) * v)
    if wear > 0:
        tau = tau + p["fsw"] * wear * np.exp(-(v / (p["vsw"] * wear)) ** a) + p["fvw"] * wear * v
    return np.sign(v_motor) * tau


def coulomb_reference(load=0.3, p=PAPER_B):
    """Coulomb level used to express changes as % (matches how the real data are reported)."""
    return p["fc0"] + p["fcl"] * load


# ---------------------------------------------------------------------------
# 2. Temperature (fitted to Sheffield AMRC data; see week2-model-spec.md, Section 3)
# ---------------------------------------------------------------------------
@dataclass
class Thermal:
    """First-order joint thermal model.

    tau_min : time constant, minutes. Sheffield, oil-lubricated: 27 (25-29 over 5 restarts;
              rests on one reading per heat-up). Oil drained: 47.
    dT_ss   : steady rise over ambient at the reference duty, degC. Sheffield, oil: 40.8.
              Measured on the joint housing, not in the lubricant (ASSUMPTION: housing = lubricant).
    P_ref   : mean friction power at the reference duty. dT_ss scales with P / P_ref
              (follows from the linear heat loss of the first-order form).
    """
    tau_min: float = 27.0
    dT_ss: float = 40.8
    P_ref: float = 1.0
    T_amb: float = 22.0
    T: float = None

    def __post_init__(self):
        if self.T is None:
            self.T = self.T_amb

    def step(self, P, dt_s):
        target = self.T_amb + self.dT_ss * P / self.P_ref
        self.T = target + (self.T - target) * np.exp(-dt_s / (self.tau_min * 60.0))
        return self.T


# ---------------------------------------------------------------------------
# 3. Lubricant loss with a threshold (shape fitted to ME-AD; see spec Section 4)
# ---------------------------------------------------------------------------
@dataclass
class Lubricant:
    """Hidden lubricant level L in [0, 1].

    leak_per_cycle : ASSUMPTION (not observable in public data): fraction lost per cycle.
    L_crit         : ASSUMPTION: level below which the wear term switches on.
    ramp_cycles    : cycles for wear to rise from 0 to wear_max once below L_crit.
                     ME-AD: the rise takes ~30-40 cycles.
    wear_max       : ASSUMPTION: wear level reached at the end of the ramp
                     (Paper B uses 35 as its critical level).
    """
    leak_per_cycle: float = 5e-4
    L_crit: float = 0.05
    ramp_cycles: int = 35
    wear_max: float = 35.0
    L: float = 1.0
    below: int = 0

    def step(self):
        self.L = max(0.0, self.L - self.leak_per_cycle)
        if self.L < self.L_crit:
            self.below += 1
        return self.wear

    @property
    def wear(self):
        return self.wear_max * min(1.0, self.below / self.ramp_cycles)


# ---------------------------------------------------------------------------
# Run generator
# ---------------------------------------------------------------------------
@dataclass
class Joint:
    gear_ratio: float = 100.0          # ASSUMPTION for the joint being simulated; motor speed = ratio x joint speed
    load: float = 0.3                  # normalized manipulation load
    tau_scale: float = 1.0             # converts normalized torque to the target joint's units (e.g. rated torque, N m)
    noise_rel: float = 0.0             # per-sample torque noise, as a fraction of the Coulomb reference
    drift_rel: tuple = (0.0, 0.0)      # range of a per-run multiplicative friction drift (e.g. running-in), fraction
    params: dict = field(default_factory=lambda: dict(PAPER_B))


def run(q_cycle, dq_cycle, dt, n_cycles, joint=None, thermal=None, lube=None, rigid_torque=None,
        rest_s=0.0, seed=0):
    """Simulate n_cycles repetitions of one joint path.

    q_cycle, dq_cycle : one cycle of joint position (rad) and joint speed (rad/s)
    dt                : sample time, s
    rigid_torque      : optional per-sample rigid-body torque for the cycle, in output units
    rest_s            : idle time between cycles, s (cooling)
    Returns a dict of per-cycle arrays plus ground truth: temperature, lubricant level, wear.
    """
    joint = joint or Joint(); thermal = thermal or Thermal(); lube = lube or Lubricant()
    rng = np.random.default_rng(seed)
    q_cycle = np.asarray(q_cycle, float); dq_cycle = np.asarray(dq_cycle, float)
    v_m = joint.gear_ratio * dq_cycle
    if thermal.P_ref == 1.0:          # default: this path, run back to back, is the reference duty
        thermal.P_ref = np.mean(np.abs(friction(v_m, joint.load, 45.0, 0.0, joint.params) * v_m))
    drift = rng.uniform(*joint.drift_rel)
    cref = coulomb_reference(joint.load, joint.params)
    out = dict(torque=[], temperature=[], lubricant=[], wear=[], drift=drift)
    for _ in range(n_cycles):
        w = lube.step()
        xi = thermal.T
        f = (1.0 + drift) * friction(v_m, joint.load, xi, w, joint.params)
        tau = f + joint.noise_rel * cref * rng.standard_normal(len(f))
        tau = joint.tau_scale * tau + (0.0 if rigid_torque is None else np.asarray(rigid_torque, float))
        P = np.mean(np.abs(f * v_m))
        thermal.step(P, dt * len(v_m))
        if rest_s:
            thermal.step(0.0, rest_s)
        out["torque"].append(tau); out["temperature"].append(xi); out["lubricant"].append(lube.L); out["wear"].append(w)
    for k in ("torque", "temperature", "lubricant", "wear"):
        out[k] = np.asarray(out[k])
    out["q"], out["dq"], out["dt"] = q_cycle, dq_cycle, dt
    return out
