"""Qubit-to-qumode mapping of Hamiltonians and variational quantum eigensolvers with the ECD+R and SNAP+D ansatzes.

Workflow (Dutta et al., J. Chem. Theory Comput. 2025, 21, 2281):
 1. the (Jordan-Wigner) qubit Hamiltonian H = sum_w c_w P_w is a sum of Pauli words, each a 2^N x 2^N unitary; with L = 2^N the Fock space of one qumode
    is identified with the N-qubit space (Fock state |n> <-> computational basis state);
 2. every Pauli word is *compiled once* into a hybrid circuit (``PauliLibrary``): a single SNAP+D circuit, or a linear combination of ECD+R circuits;
 3. the trial state is prepared from the vacuum by an ECD+R or SNAP+D ansatz, and the energy E = c_0 + sum_w c_w <psi|U_w|psi> is
    minimized classically (``vqe``), each <psi|U_w|psi> being measured with a Hadamard test.
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import minimize
from .ansatz import make_ansatz
from .gradients import energy_and_grad, unitary_loss_and_grad
from .synthesis import synthesize_unitary, SynthesisResult
from . import chemistry


class PauliLibrary:
    """Hybrid circuits for a set of Pauli words (they do not depend on the molecular geometry, only the coefficients do).

    ``results[word]`` is the ``SynthesisResult`` of the SNAP+D (or single-circuit ECD+R) compilation of the word."""

    def __init__(self, words, ansatz='snap-disp', depth=16):
        self.words, self.ansatz, self.depth, self.results = list(words), ansatz, depth, {}
        self.n_qubits = len(self.words[0])
        self.cutoff = 2 ** self.n_qubits

    def compile(self, budget=3000, seed=0, restarts=1, verbose=False, threshold=1e-12):
        """Synthesize every word (exact gradients).  Returns self."""
        for k, w in enumerate(self.words):
            V = chemistry.pauli_matrix(w)
            r = synthesize_unitary(V, self.ansatz, depth=self.depth, budget=budget, seed=seed + k, restarts=restarts, gradient='exact', threshold=threshold)
            self.results[w] = r
            if verbose: print(f'{w}: loss {r.loss:.2e} ({r.n_iter} iterations)')
        return self

    @property
    def losses(self): return {w: r.loss for w, r in self.results.items()}

    def unitary(self, word):
        """The L x L matrix implemented by the compiled circuit of ``word``."""
        return self.results[word].block()

    @property
    def n_parameters(self): return sum(r.n_params for r in self.results.values())


@dataclass
class QumodeHamiltonian:
    """H = constant + sum_w coefficient_w P_w with the Pauli words mapped to a qumode with Fock cutoff 2^N."""
    constant: float
    terms: dict
    library: PauliLibrary = None

    @classmethod
    def from_pauli(cls, pauli, library=None):
        pauli = dict(pauli)
        n = len(next(iter(pauli)))
        const = float(np.real(pauli.pop('I' * n, 0.0)))
        return cls(const, {w: float(np.real(c)) for w, c in pauli.items()}, library)

    @property
    def cutoff(self): return 2 ** len(next(iter(self.terms)))

    def matrix(self, mapped=False):
        """Hermitian matrix of H.  ``mapped=False``: exact Pauli words; ``mapped=True``: the compiled circuits of the library (Eq. 16/35 of the paper)."""
        L = self.cutoff
        H = self.constant * np.eye(L, dtype=complex)
        for w, c in self.terms.items():
            U = self.library.unitary(w) if mapped else chemistry.pauli_matrix(w)
            H = H + c * U
        return (H + H.conj().T) / 2

    @property
    def n_unitaries(self): return len(self.terms)


@dataclass
class VQEResult:
    energy: float
    params: np.ndarray
    history: list
    ansatz: object
    depth: int
    n_iter: int = 0
    extras: dict = field(default_factory=dict)

    @property
    def n_params(self): return len(self.params)

    def state(self):
        """Normalized qumode state prepared by the ansatz (qubit-ground projection)."""
        psi = self.ansatz.ground_block(self.params, self.depth)[:, 0]
        return psi / np.linalg.norm(psi)

    def __repr__(self): return f"VQEResult(energy={self.energy:.10f}, {self.ansatz.name}, depth={self.depth}, params={self.n_params}, iterations={self.n_iter})"


def vqe(hamiltonian, ansatz='snap-disp', depth=4, x0=None, budget=2000, restarts=3, seed=0, exact=None, tol=1e-12, mapped=False):
    """Minimize <psi|H|psi> over the trial states of an ansatz with exact gradients (BFGS).

    ``hamiltonian`` is a ``QumodeHamiltonian`` or a Hermitian L x L matrix; ``exact`` (optional) is the target energy: restarts stop once
    the error is below 1e-8.  With ``x0`` given the first start is x0 (warm start along a potential-energy curve)."""
    H = hamiltonian.matrix(mapped) if isinstance(hamiltonian, QumodeHamiltonian) else np.asarray(hamiltonian, complex)
    L = H.shape[0]
    A = make_ansatz(ansatz, L)
    def fg(x):
        with np.errstate(all='ignore'):                       # line-search trial steps can overflow the matrix exponentials
            f, g = energy_and_grad(A, x, depth, H)
        if not (np.isfinite(f) and np.all(np.isfinite(g))):
            return 1e10, np.zeros_like(x)                     # reject the step: the line search backtracks
        return f, g
    best = None
    for k in range(restarts if x0 is None else restarts + 1):
        if x0 is not None and k == 0: start = np.asarray(x0, float)
        else: start = A.initial_guess(depth, np.random.default_rng(seed + k))
        hist = [fg(start)[0]]
        def cb(xk): hist.append(fg(xk)[0])
        res = minimize(fg, start, jac=True, method='BFGS', callback=cb, options={'maxiter': budget, 'gtol': tol})
        if best is None or res.fun < best[0]: best = (float(res.fun), res.x, hist, res.nit)
        if exact is not None and best[0] - exact < 1e-8: break
    return VQEResult(best[0], best[1], best[2], A, depth, best[3])


def scan_h2(distances, ansatz='snap-disp', depth=4, budget=2000, restarts=3, seed=0, library=None, mapped=False, verbose=False):
    """Potential-energy curve of H2 (STO-3G) with qumode VQE; each point starts from the previous parameters.
    Returns a dict with distances, vqe energies, exact (FCI) and restricted Hartree-Fock (hf) energies, errors and the list of VQEResult objects."""
    out = dict(distances=list(distances), vqe=[], fci=[], hf=[], error=[], results=[])
    x0 = None
    for R in distances:
        d = chemistry.h2_hamiltonian(R)
        H = QumodeHamiltonian.from_pauli(d['pauli'], library)
        r = vqe(H, ansatz, depth, x0=x0, budget=budget, restarts=restarts, seed=seed, exact=d['e_fci'], mapped=mapped)
        x0 = r.params
        out['vqe'].append(r.energy); out['fci'].append(d['e_fci']); out['hf'].append(d['e_hf']); out['error'].append(r.energy - d['e_fci']); out['results'].append(r)
        if verbose: print(f"R = {R:.2f}: E = {r.energy:.8f}, FCI = {d['e_fci']:.8f}, error = {r.energy - d['e_fci']:.2e}")
    for k in ('vqe', 'fci', 'hf', 'error'): out[k] = np.array(out[k])
    return out


def hadamard_test_expectation(psi, U):
    """Re <psi|U|psi>: the quantity measured by the Hadamard test (one ancilla qubit) for a unitary U acting on the qumode state psi."""
    psi = np.asarray(psi, complex)
    return float(np.real(np.vdot(psi, U @ psi)))


def energy_from_library(hamiltonian, psi):
    """E = c_0 + sum_w c_w Re<psi|U_w|psi> from the compiled circuits (one Hadamard test per Pauli word)."""
    return hamiltonian.constant + sum(c * hadamard_test_expectation(psi, hamiltonian.library.unitary(w)) for w, c in hamiltonian.terms.items())


def synthesize_linear_combination(V, terms=15, depth=10, budget=3000, seed=0, verbose=False, ansatz='ecd-rot', x0=None):
    """Approximate a (possibly non-unitary) L x L operator V by sum_j lambda_j U_j (qubit-ground blocks of ``terms`` ECD+R circuits of ``depth`` blocks,
    real coefficients lambda_j) by minimizing (1/L^2) sum |V - sum_j lambda_j U_j|^2 with exact gradients.  Returns a dict with
    the loss, the coefficients and the parameters."""
    V = np.asarray(V, complex); L = V.shape[0]
    A = make_ansatz(ansatz, L); npc = A.n_params(depth)
    rng = np.random.default_rng(seed)
    if x0 is None:
        x0 = np.concatenate([A.initial_guess(depth, rng) for _ in range(terms)] + [rng.normal(0, 0.3, terms)])
    x0 = np.asarray(x0, float)

    def f_and_g(x):
        lam = x[terms * npc:]
        Us, Bs_all = [], []
        for t in range(terms):
            xt = x[t * npc:(t + 1) * npc]
            Bs = [A.block(A.block_params(xt, j)) for j in range(depth)]
            R = [np.eye(A.dim, dtype=complex)]
            for B in Bs: R.append(B @ R[-1])
            Us.append(R[-1][:L, :L]); Bs_all.append((Bs, R))
        G = sum(l * U for l, U in zip(lam, Us))
        Rm = V - G
        f = float(np.sum(np.abs(Rm) ** 2) / L ** 2)
        g = np.zeros_like(x)
        g[terms * npc:] = [-2.0 / L ** 2 * np.real(np.sum(np.conj(Rm) * U)) for U in Us]
        for t in range(terms):
            Bs, R = Bs_all[t]
            W = np.zeros((A.dim, A.dim), dtype=complex); W[:L, :L] = Rm
            Wh = W.conj().T
            T = [None] * depth; acc = np.eye(A.dim, dtype=complex)
            for j in range(depth - 1, -1, -1): T[j] = acc; acc = acc @ Bs[j]
            xt = x[t * npc:(t + 1) * npc]
            for j in range(depth):
                M = lam[t] * (R[j] @ Wh @ T[j])
                g[t * npc + A.block_slice(j).start: t * npc + A.block_slice(j).stop] = -2.0 / L ** 2 * np.real(A.block_trace_grad(A.block_params(xt, j), M))
        return f, g

    hist = [f_and_g(x0)[0]]
    res = minimize(f_and_g, x0, jac=True, method='L-BFGS-B', callback=lambda xk: hist.append(f_and_g(xk)[0]), options={'maxiter': budget, 'maxfun': 3 * budget, 'ftol': 1e-16, 'gtol': 1e-14})
    return dict(loss=float(res.fun), coefficients=res.x[terms * npc:], params=res.x[:terms * npc], x=res.x, history=hist, n_iter=int(res.nit), terms=terms, depth=depth)
