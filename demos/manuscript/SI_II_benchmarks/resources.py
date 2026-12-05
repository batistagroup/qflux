"""Resource benchmarks for QFlux Part II (revision): Reviewer 1 Comments 1 and 3, Reviewer 2 Comment 3 and Minor 3.

Reports transpiled circuit depth and two-qubit gate counts:
  * "logical": all-to-all connectivity, basis {cx, rz, sx, x}, optimization_level=1
  * "osaka":   routed onto the 127-qubit heavy-hex FakeOsaka backend (basis {ecr, rz, sx, x}), optimization_level=1
for (a) the two-spin Heisenberg circuit of Fig. 7, (b) one Trotter step of the N-spin Heisenberg chain,
(c) one Q-SOFT step with three implementations of the diagonal propagators, and (d) VarQRTE
(ansatz, A-matrix and C-vector Hadamard-test circuits, and circuits/shots per time step).
"""
import json, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.linalg import expm
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import QFTGate, DiagonalGate, PauliEvolutionGate
from qiskit.quantum_info import Operator, SparsePauliOp
from qiskit.synthesis import LieTrotter
from qiskit_ibm_runtime.fake_provider import FakeOsaka

OSAKA = FakeOsaka()
LOGICAL = dict(basis_gates=["cx", "rz", "sx", "x"], optimization_level=1, seed_transpiler=7)


def counts(qc):
    out = {}
    for tag, kw in [("logical", LOGICAL), ("osaka", dict(backend=OSAKA, optimization_level=1, seed_transpiler=7))]:
        t = transpile(qc, **kw)
        ops = t.count_ops()
        out[tag] = {"depth": t.depth(), "twoq": int(ops.get("cx", 0) + ops.get("ecr", 0)),
                    "twoq_depth": t.depth(lambda g: g.operation.num_qubits == 2)}
    return out


# ---------------- (a) two-spin Heisenberg circuit of Fig. 7 (dense propagator appended as an Operator) -------------
def fig7_circuit():
    X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]); I = np.eye(2)
    h0, h1, J, tau = -0.5, 0.5, 1.0, 1.0
    H = 0.5 * (h0 * np.kron(Z, I) + h1 * np.kron(I, Z)) + J / 4 * (np.kron(X, X) + np.kron(Y, Y) + np.kron(Z, Z))
    qc = QuantumCircuit(2, 2)
    qc.append(Operator(expm(-1j * H * tau)), [0, 1])
    qc.measure([0, 1], [0, 1])
    return qc


# ---------------- (b) Heisenberg chain, one first-order Trotter step ------------------------------------------------
def heisenberg(N, J=1.0, h=0.5):
    terms = []
    for n in range(N):
        terms.append(("Z", [n], h))
    for n in range(N - 1):
        for P in "XYZ":
            terms.append((P + P, [n, n + 1], J))
    return SparsePauliOp.from_sparse_list(terms, num_qubits=N)


def trotter_step(N, dt=0.1):
    qc = QuantumCircuit(N)
    qc.append(PauliEvolutionGate(heisenberg(N), time=dt, synthesis=LieTrotter()), range(N))
    return qc


# ---------------- (c) Q-SOFT step ----------------------------------------------------------------------------------
EV2AU = 1 / 27.211386245988; M_P = 1836.15267343; X0 = 1.9592; XMIN, XMAX = -4.0, 4.0; TAU = 30 * 41.341373335 / 3000
A = [0.0, 0.429, -1.126, -0.143, 0.563]


def grid(n):
    N = 2**n; x = XMIN + (XMAX - XMIN) * np.arange(N) / N; dx = x[1] - x[0]
    return x, dx, 2 * np.pi * np.fft.fftfreq(N, d=dx)


def z_polynomial(coeffs_in_bits_affine, n):
    """Exact Pauli-Z expansion of a polynomial in an affine function of the register bits.

    The variable is y = c0 + sum_k c_k b_k with b_k = (1 - Z_k)/2. Returns a SparsePauliOp of Z strings.
    """
    c0, ck, poly = coeffs_in_bits_affine
    # y as SparsePauliOp
    y = SparsePauliOp.from_sparse_list([("", [], c0 + 0.5 * sum(ck))] +
                                       [("Z", [k], -0.5 * ck[k]) for k in range(n)], num_qubits=n)
    out = SparsePauliOp.from_sparse_list([("", [], poly[0])], num_qubits=n)
    yp = SparsePauliOp.from_sparse_list([("", [], 1.0)], num_qubits=n)
    for d in range(1, len(poly)):
        yp = (yp @ y).simplify(atol=1e-14)
        out = (out + poly[d] * yp).simplify(atol=1e-14)
    return out


def V_pauli(n):
    x, dx, _ = grid(n)
    xi_c0, xi_ck = XMIN / X0, [dx * 2**k / X0 for k in range(n)]
    return z_polynomial((xi_c0, xi_ck, [EV2AU * a for a in A]), n)


def T_pauli(n):
    x, dx, p = grid(n)
    dp = p[1]
    ck = [dp * 2**k for k in range(n - 1)] + [-dp * 2**(n - 1)]         # two's complement = FFT ordering
    return z_polynomial((0.0, ck, [0.0, 0.0, 1 / (2 * M_P)]), n)


def check_pauli(n):
    x, dx, p = grid(n)
    V = V_pauli(n).to_matrix(sparse=True).diagonal().real
    T = T_pauli(n).to_matrix(sparse=True).diagonal().real
    Vref = EV2AU * sum(a * (x / X0)**k for k, a in enumerate(A))
    return float(np.max(np.abs(V - Vref))), float(np.max(np.abs(T - p**2 / (2 * M_P))))


def qsoft_step(n, method):
    x, dx, p = grid(n)
    Vref = EV2AU * sum(a * (x / X0)**k for k, a in enumerate(A))
    phV = np.exp(-1j * Vref * TAU / 2); phT = np.exp(-1j * p**2 / (2 * M_P) * TAU)
    qc = QuantumCircuit(n)
    if method == "operator":                    # as in the SI listing: dense Operator, generic unitary synthesis (QSD)
        UV, UT = Operator(np.diag(phV)), Operator(np.diag(phT))
    elif method == "walsh":                     # Qiskit DiagonalGate (uniformly controlled Rz / Walsh synthesis)
        UV, UT = DiagonalGate(list(phV)), DiagonalGate(list(phT))
    elif method == "pauli_poly":                # exact low-weight Z-string expansion (quartic V, quadratic T)
        UV = PauliEvolutionGate(V_pauli(n), time=TAU / 2)
        UT = PauliEvolutionGate(T_pauli(n), time=TAU)
    qc.append(UV, range(n)); qc.append(QFTGate(n), range(n)); qc.append(UT, range(n))
    qc.append(QFTGate(n).inverse(), range(n)); qc.append(UV, range(n))
    return qc


def qft_only(n):
    qc = QuantumCircuit(n); qc.append(QFTGate(n), range(n)); return qc


def verify_qsoft_methods(n):
    ref = Operator(qsoft_step(n, "operator")).data
    out = {}
    for m in ["walsh", "pauli_poly"]:
        U = Operator(qsoft_step(n, m)).data
        ph = np.vdot(U.flatten(), ref.flatten()); ph /= abs(ph)
        out[m] = float(np.max(np.abs(U * ph - ref)))
    return out


# ---------------- (d) VarQRTE measurement overhead -----------------------------------------------------------------
def varqrte_overhead(N):
    import qflux.closed_systems.VarQTE as vq
    rec = []

    class FakeEstimator:
        def __init__(self, *a, **k): pass
        def run(self, pubs):
            rec.extend(c for c, _ in pubs)
            class R:
                def result(self_):
                    class D: evs = 0.0
                    class P: data = D()
                    return [P()]
            return R()

    real = vq.Estimator
    vq.Estimator = FakeEstimator
    try:
        H = SparsePauliOp.from_sparse_list([(P + P, [n, n + 1], 1.0) for n in range(N - 1) for P in "XYZ"], num_qubits=N)
        b = vq.ExcitationPreservingAnsatz(N, 1)
        p = N * 2 + (N - 1)
        params = np.full(p, 0.1)
        init = QuantumCircuit(N); init.x(0)
        b.Measure_A(init, params, N); nA = len(rec)
        b.Measure_C(init, params, H, N, evolution_type="real"); nC = len(rec) - nA
        ans = b.Construct_Ansatz(init, params, N)
        deepest = max(rec, key=lambda c: transpile(c, **LOGICAL).depth())
    finally:
        vq.Estimator = real
    return {"N": N, "n_params": p, "n_pauli_terms": len(H), "circuits_A": nA, "circuits_C": nC,
            "circuits_per_step": nA + nC, "shots_per_step_default": (nA + nC) * 2**10,
            "ansatz": counts(ans), "deepest_hadamard_test": counts(deepest)}


def main():
    res = {"fig7_two_spin": counts(fig7_circuit())}
    res["heisenberg_trotter_step"] = [dict(N=N, **counts(trotter_step(N))) for N in range(2, 9)]
    res["qsoft"] = []
    for n in range(3, 9):
        row = {"n": n, "pauli_check_maxerr": check_pauli(n), "equivalence": verify_qsoft_methods(n) if n <= 7 else None,
               "n_terms_V": len(V_pauli(n)), "n_terms_T": len(T_pauli(n)), "qft": counts(qft_only(n))}
        for m in ["operator", "walsh", "pauli_poly"]:
            row[m] = counts(qsoft_step(n, m))
        print(row, flush=True)
        res["qsoft"].append(row)
    res["varqrte"] = []
    for N in range(2, 7):
        r = varqrte_overhead(N); print(r, flush=True); res["varqrte"].append(r)
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else "resources.json", "w"), indent=1)


if __name__ == "__main__":
    main()
