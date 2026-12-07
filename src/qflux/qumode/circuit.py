"""Gate-level description of qumode circuits and their execution on a NumPy Fock-space simulator."""
from dataclasses import dataclass
import numpy as np
from . import _fock as F


@dataclass(frozen=True)
class Gate:
    """One native gate: ``name`` in {'D','S','R','K','V','BS','LOSS'}, its parameters and the modes it acts on."""
    name: str
    params: tuple
    modes: tuple

    def __repr__(self):
        return f"{self.name}({', '.join(f'{p:.4g}' for p in self.params)}) @ {self.modes}"


class QumodeCircuit:
    """A list of native gates on ``n_modes`` modes truncated at ``cutoff`` Fock levels.

    Gate conventions (Strawberry Fields): D(alpha) = exp(alpha a^dag - alpha^* a); S(z) = exp[(z^* a^2 - z a^dag^2)/2];
    R(phi) = exp(i phi n); K(kappa) = exp(i kappa n^2); BS(theta, phi) = exp[theta(e^{i phi} a1 a2^dag - e^{-i phi} a1^dag a2)];
    V(gamma) = exp(-i gamma x^3) with x = sqrt(hbar/2)(a + a^dag); LOSS(eta) = pure-loss channel with transmissivity eta.
    Circuits containing LOSS gates are non-unitary and must be run on density matrices.
    """

    def __init__(self, n_modes, cutoff, hbar=2.0, pad=None):
        self.n_modes, self.cutoff, self.hbar = n_modes, cutoff, hbar
        self.pad = pad          # None -> 20 levels for single-mode gates, 8 for beamsplitters (Strawberry Fields-like exact elements)
        self.gates = []

    # ------------------------------------------------------------------ construction
    def _add(self, name, params, modes):
        for m in modes:
            if not 0 <= m < self.n_modes:
                raise ValueError(f"mode {m} out of range")
        self.gates.append(Gate(name, tuple(float(p) for p in params), tuple(modes)))
        return self

    def displace(self, r, phi=0.0, mode=0): return self._add('D', (r, phi), (mode,))
    def squeeze(self, r, phi=0.0, mode=0): return self._add('S', (r, phi), (mode,))
    def rotate(self, phi, mode=0): return self._add('R', (phi,), (mode,))
    def kerr(self, kappa, mode=0): return self._add('K', (kappa,), (mode,))
    def cubic_phase(self, gamma, mode=0): return self._add('V', (gamma,), (mode,))
    def beamsplitter(self, theta, phi=0.0, modes=(0, 1)): return self._add('BS', (theta, phi), tuple(modes))
    def loss(self, eta, mode=0): return self._add('LOSS', (eta,), (mode,))

    def extend(self, other):
        assert (other.n_modes, other.cutoff) == (self.n_modes, self.cutoff)
        self.gates.extend(other.gates)
        return self

    def repeated(self, k):
        out = QumodeCircuit(self.n_modes, self.cutoff, self.hbar, self.pad)
        out.gates = list(self.gates) * k
        return out

    def __len__(self): return len(self.gates)
    def __repr__(self): return f"QumodeCircuit(n_modes={self.n_modes}, cutoff={self.cutoff}, {len(self.gates)} gates)"
    @property
    def is_unitary(self): return all(g.name != 'LOSS' for g in self.gates)

    # ------------------------------------------------------------------ execution
    def _pads(self):
        return (20, 8) if self.pad is None else (self.pad, self.pad)

    def _matrix(self, g):
        p1, p2 = self._pads()
        L = self.cutoff
        if g.name == 'BS': return F.beamsplitter_gate(L, g.params[0], g.params[1], p2)
        if g.name == 'LOSS': return None
        if g.name == 'V': return F.single_mode_gate('V', L, g.params[0], self.hbar, p1)
        return F.single_mode_gate(g.name, L, g.params[0], g.params[1] if len(g.params) > 1 else 0.0, p1)

    def run(self, state):
        """Run the circuit on a state vector (array of shape (L,)*n_modes or (L**n_modes,)) or a density matrix
        (shape (L,)*2n_modes or (L**n, L**n)).  The output has the same shape as the input."""
        L, M = self.cutoff, self.n_modes
        arr = np.asarray(state, dtype=complex)
        in_shape = arr.shape
        if arr.size == L ** M:
            mode_kind, psi = 'ket', arr.reshape((L,) * M)
        elif arr.size == L ** (2 * M):
            mode_kind, psi = 'rho', arr.reshape((L,) * (2 * M))
        else:
            raise ValueError("state does not match cutoff^n_modes (vector) or cutoff^(2 n_modes) (density matrix)")
        if mode_kind == 'ket' and not self.is_unitary:
            psi = np.einsum(psi.reshape(-1), [0], psi.conj().reshape(-1), [1], [0, 1]).reshape((L,) * (2 * M))   # promote to |psi><psi|
            mode_kind = 'rho'
        for g in self.gates:
            if g.name == 'LOSS':
                K = F.loss_kraus(L, g.params[0])
                psi = sum(F.apply_single(F.apply_single(psi, k, g.modes[0], M, L), k.conj(), g.modes[0], M, L, ket_axes_offset=M) for k in K)
                continue
            U = self._matrix(g)
            ap = (lambda x, V, off=0: F.apply_two(x, V, g.modes[0], g.modes[1], L, off)) if g.name == 'BS' else \
                 (lambda x, V, off=0: F.apply_single(x, V, g.modes[0], M, L, off))
            psi = ap(psi, U)
            if mode_kind == 'rho':
                psi = ap(psi, U.conj(), M)
        if mode_kind == 'ket' and arr.size == L ** M:
            return psi.reshape(in_shape)
        return psi.reshape((L ** M, L ** M)) if len(in_shape) == 2 and in_shape[0] == L ** M else psi

    def unitary(self):
        """Full L^M x L^M matrix of a unitary circuit (columns are the images of the Fock basis states)."""
        if not self.is_unitary: raise ValueError("circuit contains loss gates")
        D = self.cutoff ** self.n_modes
        cols = [self.run(np.eye(D)[:, j]).reshape(-1) for j in range(D)]
        return np.array(cols).T

    # ------------------------------------------------------------------ interoperability
    def to_strawberryfields(self, ket=None):
        """Return a Strawberry Fields Program with the same gates (requires strawberryfields)."""
        import strawberryfields as sf
        prog = sf.Program(self.n_modes)
        ops = sf.ops
        with prog.context as q:
            if ket is not None:
                ops.Ket(np.asarray(ket).reshape((self.cutoff,) * self.n_modes)) | tuple(q) if self.n_modes > 1 else ops.Ket(np.asarray(ket)) | q
            for g in self.gates:
                if g.name == 'D': ops.Dgate(*g.params) | q[g.modes[0]]
                elif g.name == 'S': ops.Sgate(*g.params) | q[g.modes[0]]
                elif g.name == 'R': ops.Rgate(g.params[0]) | q[g.modes[0]]
                elif g.name == 'K': ops.Kgate(g.params[0]) | q[g.modes[0]]
                elif g.name == 'V': ops.Vgate(-3 * self.hbar * g.params[0]) | q[g.modes[0]]      # SF: V(g) = exp(i g x^3 / (3 hbar))
                elif g.name == 'BS': ops.BSgate(*g.params) | (q[g.modes[0]], q[g.modes[1]])
                elif g.name == 'LOSS': ops.LossChannel(g.params[0]) | q[g.modes[0]]
        return prog
