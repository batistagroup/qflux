"""The ``Qumode`` class: a truncated multi-mode bosonic (continuous-variable) system with the tools of the QFlux qumode tutorial."""
from math import factorial
import numpy as np
import scipy.linalg as sla

from . import analysis, chemistry, models, visualization, vqe as _vqe
from ._fock import destroy
from .ansatz import SidebandAnsatz, make_ansatz
from .threelevel import ThreeLevelDevice, ThreeLevelSidebandAnsatz
from .circuit import QumodeCircuit
from .hamiltonian import BosonicHamiltonian
from .synthesis import SynthesisResult, synthesize_state, synthesize_unitary, variational_optimize


class Qumode:
    """A system of ``n_modes`` bosonic modes, each truncated at ``cutoff`` Fock levels (Hilbert-space dimension ``cutoff**n_modes``).

    States are NumPy arrays of shape ``(cutoff,)*n_modes`` (kets) or ``(cutoff,)*2*n_modes`` (density matrices, ket axes first).
    The default convention is ``hbar = 2``, so that the position is ``x = a + a^dagger``.

    The class gathers
      * operators, states and native gates (``circuit``),
      * Hamiltonians, exact evolution and first-order Trotter circuits of the vibronic-coupling, Bose-Hubbard and
        open-system (photon-loss) examples,
      * observables (populations, photon numbers, entanglement, energies, Wigner function),
      * variational optimization (coherent-state fit, Hong-Ou-Mandel) and state preparation / unitary synthesis with the
        ECD+rotation, SNAP+displacement and carrier+sideband ansatzes,
      * plotting helpers.

    Parameters
    ----------
    cutoff : int           Fock cutoff of every mode.
    n_modes : int          Number of modes.
    hbar : float           Convention of the quadratures, x = sqrt(hbar/2)(a + a^dagger).
    pad : int or None      Extra Fock levels used to compute gate matrix elements before truncation (None: 20 for
                           single-mode gates, 8 for beamsplitters; 0: hard truncation).
    """

    def __init__(self, cutoff=10, n_modes=1, hbar=2.0, pad=None):
        self.cutoff, self.n_modes, self.hbar, self.pad = int(cutoff), int(n_modes), float(hbar), pad

    def __repr__(self):
        return f"Qumode(cutoff={self.cutoff}, n_modes={self.n_modes}, hbar={self.hbar})"

    @property
    def dim(self):
        return self.cutoff ** self.n_modes

    # ================================================================== operators
    def _embed(self, op, mode):
        mats = [np.eye(self.cutoff)] * self.n_modes
        mats[mode] = op
        out = mats[0]
        for m in mats[1:]: out = np.kron(out, m)
        return out

    def destroy(self, mode=0): return self._embed(destroy(self.cutoff), mode)
    def create(self, mode=0): return self.destroy(mode).conj().T
    def number(self, mode=0): return self.create(mode) @ self.destroy(mode)

    def quadrature(self, kind='x', mode=0):
        """'x' = sqrt(hbar/2)(a + a^dag), 'p' = -i sqrt(hbar/2)(a - a^dag), 'q' = a + a^dag."""
        a, ad = self.destroy(mode), self.create(mode)
        s = np.sqrt(self.hbar / 2)
        return {'x': s * (a + ad), 'p': -1j * s * (a - ad), 'q': a + ad}[kind]

    # ================================================================== states
    def vacuum(self):
        psi = np.zeros((self.cutoff,) * self.n_modes, dtype=complex)
        psi[(0,) * self.n_modes] = 1.0
        return psi

    def fock(self, *n):
        """Fock state |n_1, ..., n_M> (one integer per mode)."""
        if len(n) == 1 and self.n_modes > 1 and hasattr(n[0], '__len__'): n = tuple(n[0])
        if len(n) != self.n_modes or max(n) >= self.cutoff: raise ValueError("one occupation per mode, below the cutoff, is required")
        psi = np.zeros((self.cutoff,) * self.n_modes, dtype=complex)
        psi[tuple(n)] = 1.0
        return psi

    def coherent(self, alphas):
        """Product of coherent states |alpha_1>...|alpha_M> (one complex amplitude per mode), truncated (not renormalized)."""
        alphas = np.atleast_1d(alphas)
        vecs = [np.array([np.exp(-abs(a) ** 2 / 2) * a ** n / np.sqrt(float(factorial(n))) for n in range(self.cutoff)], complex) for a in alphas]
        psi = vecs[0]
        for v in vecs[1:]: psi = np.multiply.outer(psi, v)
        return psi

    def state(self, amplitudes, normalize=True):
        """A state from Fock amplitudes of the right size."""
        psi = np.asarray(amplitudes, complex).reshape((self.cutoff,) * self.n_modes)
        return psi / np.linalg.norm(psi) if normalize else psi

    def density_matrix(self, state):
        v = np.asarray(state, complex).reshape(-1)
        return np.outer(v, v.conj()).reshape((self.cutoff,) * (2 * self.n_modes))

    # ================================================================== circuits, Hamiltonians, models
    def circuit(self):
        """An empty ``QumodeCircuit`` on this system."""
        return QumodeCircuit(self.n_modes, self.cutoff, self.hbar, self.pad)

    def hamiltonian(self, terms):
        return BosonicHamiltonian(self.n_modes, terms, self.hbar)

    def vibronic_hamiltonian(self, omega1, omega2, lam, kappa1, kappa2):
        return models.vibronic_hamiltonian(omega1, omega2, lam, kappa1, kappa2, self.hbar)

    def bose_hubbard_hamiltonian(self, J, U):
        return models.bose_hubbard_hamiltonian(J, U, self.hbar)

    def vibronic_circuit(self, omega1, omega2, lam, kappa1, kappa2, t, steps):
        """Trotterized exp(-i H t) of the vibronic Hamiltonian with ``steps`` layers of native gates."""
        return models.vibronic_layer(self.cutoff, omega1, omega2, lam, kappa1, kappa2, t / steps, self.hbar, self.pad).repeated(steps)

    def bose_hubbard_circuit(self, J, U, t, steps):
        return models.bose_hubbard_layer(self.cutoff, J, U, t / steps, self.hbar, self.pad).repeated(steps)

    def open_vibronic_circuit(self, omega1, omega2, lam, kappa1, kappa2, loss1, loss2, t, steps):
        """Vibronic Trotter layers with a pure-loss channel (rates ``loss1``, ``loss2``) after each layer; run on density matrices."""
        return models.open_vibronic_layer(self.cutoff, omega1, omega2, lam, kappa1, kappa2, loss1, loss2, t / steps, self.hbar, self.pad).repeated(steps)

    # ================================================================== evolution
    def evolve(self, circuit, state):
        """Run a ``QumodeCircuit`` on a state (ket or density matrix)."""
        return circuit.run(state)

    def trajectory(self, layer, state, n_layers):
        """States after 0, 1, ..., n_layers applications of ``layer`` (a one-layer circuit)."""
        out = [np.asarray(state, complex)]
        for _ in range(n_layers): out.append(layer.run(out[-1]))
        return out

    def evolve_exact(self, hamiltonian, state, t, pad=14):
        """exp(-i H t)|state> by exact diagonalization on a Fock space enlarged by ``pad`` levels per mode, truncated back to
        ``cutoff``.  ``t`` may be a number or a sequence of times (a list of states is returned)."""
        M, L, N = self.n_modes, self.cutoff, self.cutoff + pad
        H = hamiltonian.matrix(N)
        w, V = np.linalg.eigh((H + H.conj().T) / 2)
        big = np.zeros((N,) * M, complex)
        big[(slice(0, L),) * M] = np.asarray(state, complex).reshape((L,) * M)
        coef = V.conj().T @ big.reshape(-1)
        outs = []
        for tt in np.atleast_1d(t):
            full = (V @ (np.exp(-1j * w * tt) * coef)).reshape((N,) * M)
            outs.append(full[(slice(0, L),) * M].copy())
        return outs if np.ndim(t) else outs[0]

    def trotter_convergence(self, model, steps, t, state=None, **params):
        """Errors of the Trotter circuit with respect to exact propagation for several numbers of layers.

        ``model`` is 'vibronic' (params ``omega1, omega2, lam, kappa1, kappa2``) or 'bose-hubbard' (``J, U``).
        Returns {'steps', 'infidelity', 'energy error'}; for a correct first-order circuit the energy error falls like 1/steps."""
        if self.n_modes != 2: raise ValueError("the models need n_modes = 2")
        if model == 'vibronic':
            H = self.vibronic_hamiltonian(**params); build = lambda n: self.vibronic_circuit(t=t, steps=n, **params)
            psi0 = self.vacuum() if state is None else state
        elif model in ('bose-hubbard', 'bose_hubbard'):
            H = self.bose_hubbard_hamiltonian(**params); build = lambda n: self.bose_hubbard_circuit(t=t, steps=n, **params)
            psi0 = self.fock(2, 0) if state is None else state
        else:
            raise ValueError("model must be 'vibronic' or 'bose-hubbard'")
        exact = self.evolve_exact(H, psi0, t)
        Hm = H.matrix(self.cutoff)
        E_exact = analysis.expectation(Hm, exact).real
        inf, err = [], []
        for n in steps:
            psi = build(n).run(psi0)
            inf.append(1 - analysis.fidelity(exact, psi)); err.append(abs(analysis.expectation(Hm, psi).real - E_exact))
        return {'steps': np.asarray(steps), 'infidelity': np.array(inf), 'energy error': np.array(err)}

    # ================================================================== observables
    def probabilities(self, state): return analysis.fock_probabilities(state, self.cutoff, self.n_modes)
    def mean_photon_number(self, state, mode=0): return analysis.mean_photon_number(state, self.cutoff, self.n_modes, mode)
    def reduced_density_matrix(self, state, keep): return analysis.reduced_density_matrix(state, self.cutoff, self.n_modes, keep)
    def schmidt_spectrum(self, state): return analysis.schmidt_spectrum(state, self.cutoff, self.n_modes)
    def entanglement_entropy(self, state): return analysis.entanglement_entropy(state, self.cutoff)
    def fidelity(self, a, b): return analysis.fidelity(a, b)
    def expectation(self, op, state): return analysis.expectation(op, state)

    def wigner(self, state, mode=0, xvec=None):
        """Wigner function of one mode (reduced state for several modes); returns (xvec, W[p, x])."""
        s = np.asarray(state, complex)
        if self.n_modes > 1: s = self.reduced_density_matrix(s, (mode,))
        return analysis.wigner(s, self.cutoff, xvec)

    def vibronic_energy(self, state, omega1, omega2, lam, kappa1, kappa2):
        """Energy of a two-mode state from analytic Fock-basis sums (no matrix is built)."""
        return analysis.vibronic_energy(np.asarray(state).reshape(self.cutoff, self.cutoff), omega1, omega2, lam, kappa1, kappa2)

    def bose_hubbard_energy(self, state, J, U):
        """(hopping energy, on-site energy, total) of a two-mode state."""
        h, o = analysis.bose_hubbard_energy_parts(np.asarray(state).reshape(self.cutoff, self.cutoff), J, U)
        return h, o, h + o

    # ================================================================== variational optimization
    def optimize(self, build_state, cost, x0, **kwargs):
        """Generic variational loop: minimize ``cost(build_state(x))`` (see ``variational_optimize``)."""
        return variational_optimize(build_state, cost, x0, **kwargs)

    def fit_coherent_state(self, alpha, budget=100, seed=None, mode=0):
        """Learn the displacement D(r e^{i phi}) that prepares the coherent state |alpha> from the vacuum (single-mode systems)."""
        if self.n_modes != 1: raise ValueError("fit_coherent_state needs n_modes = 1")
        target = self.coherent(alpha)
        build = lambda x: self.circuit().displace(x[0], x[1], 0).run(self.vacuum())
        x0 = np.random.default_rng(seed).normal(0, 0.001, 2)
        x, hist = self.optimize(build, lambda s: 1 - abs(np.vdot(target, s)) ** 2, x0, budget=budget)
        psi = build(x)
        return {'r': float(x[0]), 'phi': float(x[1]), 'fidelity': float(abs(np.vdot(target, psi)) ** 2), 'history': hist, 'state': psi, 'target': target}

    def maximize_hom(self, budget=100, seed=None):
        """Hong-Ou-Mandel: optimize the beamsplitter (theta, phi) acting on |1,1> to maximize P(|2,0>) + P(|0,2>) (two modes)."""
        if self.n_modes != 2: raise ValueError("maximize_hom needs n_modes = 2")
        build = lambda x: self.circuit().beamsplitter(x[0], x[1]).run(self.fock(1, 1))
        prob = lambda s: abs(s[2, 0]) ** 2 + abs(s[0, 2]) ** 2
        x0 = np.random.default_rng(seed).normal(0, 0.001, 2)
        x, hist = self.optimize(build, lambda s: 1 - prob(s), x0, budget=budget)
        psi = build(x)
        return {'theta': float(x[0]), 'phi': float(x[1]), 'probability': float(prob(psi)), 'history': hist, 'state': psi}

    # ================================================================== state preparation and unitary synthesis
    def synthesize_state(self, target, ansatz='ecd-rot', depth=8, **kwargs):
        """Prepare a target single-mode state from the vacuum with an ansatz ('ecd-rot', 'snap-disp', 'sideband', 'sideband3') of ``depth`` blocks.
        For 'sideband3' pass ``device=ThreeLevelDevice(...)`` to change the calibration."""
        return synthesize_state(target, ansatz, depth, **kwargs)

    def synthesize_unitary(self, target, ansatz='snap-disp', depth=8, **kwargs):
        """Synthesize an L x L target unitary ('ecd-rot', 'snap-disp', 'sideband' (method='adam' for PyTorch training) or the three-level 'sideband3')."""
        return synthesize_unitary(target, ansatz, depth, **kwargs)

    def sideband_ansatz(self, kpi=2 * np.pi):
        """The carrier+sideband ansatz with sideband angle kpi/sqrt(cutoff) (closing angle by default)."""
        return SidebandAnsatz(self.cutoff, kpi)

    def sideband3_ansatz(self, device=None, **kwargs):
        """The three-level (g, e, f) transmon sideband ansatz for this cutoff (= control dimension); see :mod:`qflux.qumode.threelevel`.
        ``device`` is a :class:`ThreeLevelDevice` (default: the nominal calibration, EF pulse sqrt(2) stronger than the GE pulse, dynamical phase of
        |f> kept); ``kwargs`` are the options of :class:`ThreeLevelSidebandAnsatz`: ``delta_range='auto'`` (one-sided detuning window),
        ``delta_max`` (symmetric window), ``theta_bounds``."""
        return ThreeLevelSidebandAnsatz(self.cutoff, device, **kwargs)

    # ---------------------------------------------------------------- target gates
    def cubic_phase_gate(self, gamma):
        """exp(-i gamma x^3) with the truncated position operator (hard truncation, as QuTiP's position()); use hbar = 1 for x = (a+a^dag)/sqrt 2."""
        x = self.quadrature('x')
        return sla.expm(-1j * gamma * x @ x @ x)

    @staticmethod
    def pauli_gate(paulis, angle):
        """exp(i angle P_1 (x) ... (x) P_n) for a string such as 'XZ'; acts on a qumode with cutoff 2**n (qudit encoding of n qubits)."""
        P = {'X': np.array([[0, 1], [1, 0]]), 'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.diag([1, -1]), 'I': np.eye(2)}
        op = np.array([[1.0]])
        for ch in paulis: op = np.kron(op, P[ch])
        return sla.expm(1j * angle * op)

    @staticmethod
    def qft_gate(L):
        j = np.arange(L)
        return np.exp(2j * np.pi * np.outer(j, j) / L) / np.sqrt(L)

    @staticmethod
    def shift_gate(L):
        """Cyclic shift |n> -> |n+1 mod L>."""
        return np.roll(np.eye(L), 1, axis=0)

    # ================================================================== electronic-structure VQE (qubit -> qumode mapping)
    @staticmethod
    def h2_hamiltonian(distance_angstrom):
        """STO-3G H2 four-qubit Hamiltonian (dict: matrix, Pauli decomposition, e_nuc, e_hf, e_fci); see ``chemistry.h2_hamiltonian``."""
        return chemistry.h2_hamiltonian(distance_angstrom)

    def pauli_library(self, words, ansatz='snap-disp', depth=16):
        """A ``PauliLibrary`` for the Pauli words (strings over IXYZ) on a qumode whose cutoff is 2**len(word); call ``.compile()`` to synthesize."""
        lib = _vqe.PauliLibrary(words, ansatz, depth)
        if lib.cutoff != self.cutoff: raise ValueError("the cutoff of the Qumode must be 2**(number of qubits)")
        return lib

    def qumode_hamiltonian(self, pauli, library=None):
        """Map a Pauli decomposition {word: coefficient} to a ``QumodeHamiltonian`` (optionally with a compiled library)."""
        return _vqe.QumodeHamiltonian.from_pauli(pauli, library)

    def vqe(self, hamiltonian, ansatz='snap-disp', depth=4, **kwargs):
        """Variational quantum eigensolver with a qumode trial state (ECD+R or SNAP+D) and exact gradients; see ``vqe.vqe``."""
        return _vqe.vqe(hamiltonian, ansatz, depth, **kwargs)

    @staticmethod
    def scan_h2(distances, ansatz='snap-disp', depth=4, **kwargs):
        """H2 potential-energy curve with qumode VQE (warm-started along the curve). Returns a dict with the VQE energies (``vqe``), the exact FCI and restricted
        Hartree-Fock benchmark energies (``fci``, ``hf``), the errors with respect to FCI (``error``) and the results; see ``vqe.scan_h2``."""
        return _vqe.scan_h2(distances, ansatz, depth, **kwargs)

    # ================================================================== plotting
    def plot_wigner(self, state, mode=0, **kw):
        s = np.asarray(state, complex)
        if self.n_modes > 1: s = self.reduced_density_matrix(s, (mode,))
        return visualization.plot_wigner(s, self.cutoff, **kw)

    def plot_output_state(self, state): return visualization.plot_output_state(state, self.cutoff)
    plot_populations = staticmethod(visualization.plot_populations)
    plot_trotter_convergence = staticmethod(visualization.plot_trotter_convergence)
    plot_synthesis = staticmethod(visualization.plot_synthesis)
    plot_state_comparison = staticmethod(visualization.plot_state_comparison)
    compare_synthesis = staticmethod(visualization.compare_synthesis)
    plot_leakage = staticmethod(visualization.plot_leakage)
    plot_sideband_circuit = staticmethod(visualization.plot_sideband_circuit)
    plot_sideband3_circuit = staticmethod(visualization.plot_sideband3_circuit)
