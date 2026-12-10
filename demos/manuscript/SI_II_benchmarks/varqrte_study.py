"""VarQRTE study for QFlux Part II (revision): Reviewer 1, Comment 3.

(1) Sensitivity to the truncated-SVD cutoff used to invert A (QFlux default: singular values < 1e-2 discarded),
    with exact (statevector) expectation values so that only the cutoff is varied.
(2) Effect of finite sampling (1024 shots per circuit, noiseless) and of realistic device noise
    (circuits transpiled to FakeOsaka's heavy-hex coupling map and ECR basis, Aer noise model of FakeOsaka).
System and settings as in the SI listing: H = XX + YY + ZZ on two qubits, |01> initial state,
one-layer excitation-preserving ansatz, total time 5.0, time step 0.05.
"""
import json, os, sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.linalg import expm
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel
from qiskit_aer.primitives import EstimatorV2 as AerEstimator
from qiskit_ibm_runtime.fake_provider import FakeOsaka
import qflux.closed_systems.VarQTE as vq

H = SparsePauliOp.from_list([("XX", 1.0), ("YY", 1.0), ("ZZ", 1.0)])
T_TOTAL, DT = 5.0, 0.05
LAYERS = 1


class ExactEstimator:
    def __init__(self, *a, **k): pass
    def run(self, pubs):
        vals = [float(np.real(Statevector(c.remove_final_measurements(inplace=False)).expectation_value(o))) for c, o in pubs]
        class D:
            def __init__(s, v): s.evs = v
        class P:
            def __init__(s, v): s.data = D(v)
        class R:
            def result(s): return [P(v) for v in vals]
        return R()


class SampledEstimator:
    """Aer EstimatorV2 with a fixed shot budget; optional FakeOsaka noise with transpilation to the device."""
    backend = None; noise = None; shots = 1024; seed = 11
    def __init__(self, *a, **k):
        SampledEstimator.seed += 1             # fresh, reproducible seed for every circuit
        # Aer EstimatorV2 ignores run_options["shots"]; the shot budget is set through default_precision = 1/sqrt(shots)
        opts = {"default_precision": 1 / np.sqrt(self.shots), "run_options": {"seed": self.seed}}
        if self.noise is not None:
            opts["backend_options"] = {"noise_model": self.noise}
        self.est = AerEstimator(options=opts)
    def run(self, pubs):
        out = []
        for c, o in pubs:
            if self.backend is not None:
                t = transpile(c, backend=self.backend, optimization_level=1, seed_transpiler=7)
                out.append((t, o.apply_layout(t.layout)))
            else:
                out.append((c.decompose(reps=3), o))
        return self.est.run(out)


def varqrte(cutoff, estimator_cls, ckpt=None):
    vq.Estimator = estimator_cls
    N = H.num_qubits
    b = vq.ExcitationPreservingAnsatz(N, LAYERS)
    p = N * (LAYERS + 1) + (N - 1) * LAYERS
    params = np.zeros(p)
    init = QuantumCircuit(N); init.x(0)
    traj = [params.copy()]
    if ckpt and os.path.exists(ckpt):          # resume after an interruption
        traj = [np.array(x) for x in json.load(open(ckpt))]; params = traj[-1].copy()
    for _ in range(int(round(T_TOTAL / DT)) - (len(traj) - 1)):
        A = np.array(b.Measure_A(init, params, N), dtype=float)
        C = np.array(b.Measure_C(init, params, H, N, evolution_type="real"), dtype=float)
        u, s, vT = np.linalg.svd(A)
        sinv = np.array([1 / x if x >= cutoff else 0.0 for x in s])
        params = params - (vT.T @ np.diag(sinv) @ u.T @ C) * DT
        traj.append(params.copy())
        if ckpt: json.dump([list(map(float, x)) for x in traj], open(ckpt, "w"))
    zs = []
    for th in traj:
        psi = Statevector(b.Construct_Ansatz(init, th, N))
        zs.append([float(np.real(psi.expectation_value(SparsePauliOp(o)))) for o in ("IZ", "ZI")])
    return np.array(zs)  # columns: <Z_q0>, <Z_q1>


def exact_reference():
    Hm = H.to_matrix()
    psi0 = Statevector.from_label("01").data          # qubit 0 in |1> (init.x(0)), little-endian label "01"
    ts = np.arange(int(round(T_TOTAL / DT)) + 1) * DT
    out = []
    for t in ts:
        psi = Statevector(expm(-1j * Hm * t) @ psi0)
        out.append([float(np.real(psi.expectation_value(SparsePauliOp(o)))) for o in ("IZ", "ZI")])
    return ts, np.array(out)


def main(which):
    ts, ref = exact_reference()
    res = {"t": list(map(float, ts)), "exact": ref.tolist()}
    if "cutoff" in which:
        res["cutoff"] = []
        for c in [1e-1, 3e-2, 1e-2, 1e-3, 1e-4, 1e-6, 1e-10]:
            t0 = time.time(); z = varqrte(c, ExactEstimator)
            r = {"cutoff": c, "max_abs_err": float(np.max(np.abs(z - ref))), "final_abs_err": float(np.max(np.abs(z[-1] - ref[-1]))),
                 "z": z.tolist(), "seconds": time.time() - t0}
            print({k: v for k, v in r.items() if k != "z"}, flush=True); res["cutoff"].append(r)
    if "shots" in which:
        SampledEstimator.backend = None; SampledEstimator.noise = None
        res["shots_noiseless"] = []
        for c in [1e-2, 1e-4]:
            z = varqrte(c, SampledEstimator)
            res["shots_noiseless"].append({"cutoff": c, "max_abs_err": float(np.max(np.abs(z - ref))), "z": z.tolist()})
            print("shots", c, res["shots_noiseless"][-1]["max_abs_err"], flush=True)
    if "osaka" in which:
        be = FakeOsaka()
        SampledEstimator.backend = be; SampledEstimator.noise = NoiseModel.from_backend(be)
        t0 = time.time(); z = varqrte(1e-2, SampledEstimator)
        res["fakeosaka"] = {"max_abs_err": float(np.max(np.abs(z - ref))), "z": z.tolist(), "seconds": time.time() - t0}
        print("osaka", res["fakeosaka"]["max_abs_err"], flush=True)
    if "mitigated" in which:
        # Noise-estimation-circuit rescaling (Clifford copy of each transpiled circuit), see mitigation.py
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from mitigation import RescaleEstimator
        shots = int(os.environ.get("VQ_SHOTS", 1024)); cut = float(os.environ.get("VQ_CUTOFF", 1e-2))
        RescaleEstimator.shots = shots
        tag = "" if (shots, cut) == (1024, 1e-2) else f"_{shots}_{cut:g}"
        t0 = time.time(); z = varqrte(cut, RescaleEstimator, ckpt=os.path.join(os.path.dirname(os.path.abspath(__file__)), f"varqrte_mitigated{tag}_ckpt.json"))
        res["fakeosaka_mitigated" + tag] = {"shots": shots, "cutoff": cut, "max_abs_err": float(np.max(np.abs(z - ref))), "z": z.tolist(), "seconds": time.time() - t0}
        print("mitigated", res["fakeosaka_mitigated" + tag]["max_abs_err"], flush=True)
    out = f"varqrte_{'_'.join(which)}" + (f"_{os.environ['VQ_SHOTS']}_{os.environ['VQ_CUTOFF']}" if "VQ_SHOTS" in os.environ else "") + ".json"
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:] or ["cutoff"])
