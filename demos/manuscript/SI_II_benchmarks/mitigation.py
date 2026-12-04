"""ZNE estimator: transpile to FakeOsaka, fold ECR gates (ECR is self-inverse, so ECR^(2k+1) = ECR),
run each scale factor with the Aer noise model, correct readout on the measured (ancilla) qubit, extrapolate to zero noise."""
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer.noise import NoiseModel
from qiskit_aer.primitives import EstimatorV2 as AerEstimator
from qiskit_ibm_runtime.fake_provider import FakeOsaka

BE = FakeOsaka(); NOISE = NoiseModel.from_backend(BE)
PROPS = BE.properties()

def fold(circ, lam):
    out = circ.copy_empty_like()
    for inst in circ.data:
        reps = lam if inst.operation.name == "ecr" else 1
        for _ in range(reps): out.append(inst)
    return out

def readout_factor(t, obs):
    # Z-type observable on the physical qubits it acts on: <Z>_meas = (1-p01-p10)<Z> + (p10-p01) per qubit (product approx.)
    lbl = obs.paulis[0].to_label()[::-1]
    a, b = 1.0, 0.0
    qs = [q for q, c in enumerate(lbl) if c == "Z"]
    if len(qs) != 1: return 1.0, 0.0
    q = qs[0]
    p01 = PROPS.qubit_property(q, "prob_meas1_prep0")[0]; p10 = PROPS.qubit_property(q, "prob_meas0_prep1")[0]
    return 1 - p01 - p10, p10 - p01

class ZNEEstimator:
    shots = 1024; seed = 1000; scales = (1, 3, 5); method = "richardson"; ro = True
    def __init__(self, *a, **k): pass
    def run(self, pubs):
        vals = []
        for c, o in pubs:
            t = transpile(c, backend=BE, optimization_level=1, seed_transpiler=7)
            ob = o.apply_layout(t.layout)
            a, b = readout_factor(t, ob) if self.ro else (1.0, 0.0)
            ys = []
            for lam in self.scales:
                ZNEEstimator.seed += 1
                est = AerEstimator(options={"default_precision": 1/np.sqrt(self.shots), "run_options": {"seed": self.seed},
                                            "backend_options": {"noise_model": NOISE}})
                y = float(est.run([(fold(t, lam), ob)]).result()[0].data.evs)
                ys.append((y - b) / a)
            x = np.array(self.scales, float); ys = np.array(ys)
            if self.method == "richardson":
                L = [np.prod([-x[m]/(x[k]-x[m]) for m in range(len(x)) if m != k]) for k in range(len(x))]
                v = float(np.dot(L, ys))
            elif self.method == "linear":
                v = float(np.polyval(np.polyfit(x, ys, 1), 0))
            elif self.method == "none":
                v = float(ys[0])
            vals.append(v)
        class D:
            def __init__(s, v): s.evs = v
        class P:
            def __init__(s, v): s.data = D(v)
        class R:
            def result(s): return [P(v) for v in vals]
        return R()


def _ev(circ, ob, noisy, shots, seed):
    opts = {"default_precision": (1/np.sqrt(shots) if noisy else 0.0), "run_options": {"seed": seed}}
    if noisy: opts["backend_options"] = {"noise_model": NOISE}
    return float(AerEstimator(options=opts).run([(circ, ob)]).result()[0].data.evs)

def cliffordize(t, rng, mode):
    out = t.copy_empty_like()
    for inst in t.data:
        op = inst.operation
        if op.name == "rz":
            ang = float(op.params[0])
            k = np.round(ang / (np.pi/2)) if mode == "round" else rng.integers(4)
            new = inst.replace(operation=type(op)(k*np.pi/2))
            out.append(new)
        else:
            out.append(inst)
    return out

class RescaleEstimator:
    """Noise-estimation-circuit mitigation (cf. Urbanek et al., PRL 127, 270502 (2021)):
    a Clifford copy of each transpiled circuit (all RZ angles replaced by multiples of pi/2, same ECR/SX structure)
    is run noiselessly and with the noise model; the ratio estimates the global damping factor, which divides the
    noisy expectation value of the actual circuit. Readout error is absorbed in the same factor."""
    shots = 1024; seed = 5000; min_ideal = 0.5; tries = 20; cal_shots = None
    def __init__(self, *a, **k): pass
    def run(self, pubs):
        vals = []
        for c, o in pubs:
            t = transpile(c, backend=BE, optimization_level=1, seed_transpiler=7)
            ob = o.apply_layout(t.layout)
            rng = np.random.default_rng(RescaleEstimator.seed)
            cal = None
            for k in range(self.tries):
                cc = cliffordize(t, rng, "round" if k == 0 else "random")
                ideal = _ev(cc, ob, False, 1, 0)
                if abs(ideal) >= self.min_ideal: cal = (cc, ideal); break
            RescaleEstimator.seed += 1
            y = _ev(t, ob, True, self.shots, RescaleEstimator.seed)
            if cal is None:
                vals.append(y); continue
            RescaleEstimator.seed += 1
            yc = _ev(cal[0], ob, True, self.cal_shots or self.shots, RescaleEstimator.seed)
            f = yc / cal[1]
            vals.append(y / f if abs(f) > 0.05 else y)
        class D:
            def __init__(s, v): s.evs = v
        class P:
            def __init__(s, v): s.data = D(v)
        class R:
            def result(s): return [P(v) for v in vals]
        return R()
