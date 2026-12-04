"""Polynomial bosonic Hamiltonians built from mode operators."""
import numpy as np
from ._fock import destroy


class BosonicHamiltonian:
    """H = sum_j c_j * (product of mode operators).

    A term is ``(coefficient, [(op, mode), ...])`` with ``op`` one of
    ``'a'`` (annihilation), ``'ad'`` (creation), ``'n'`` (number), ``'q'`` (a + a^dagger),
    ``'pp'`` (-i (a - a^dagger)), ``'x'``, ``'p'`` (hbar-dependent quadratures) and ``'I'``.
    The operators of a term are multiplied in the given order.  The Hamiltonian can be built on any Fock
    cutoff, which is what the exact-reference calculations use (a larger cutoff than the simulation).
    """

    def __init__(self, n_modes, terms=(), hbar=2.0):
        self.n_modes = n_modes
        self.terms = [(complex(c), tuple(ops)) for c, ops in terms]
        self.hbar = hbar

    def __add__(self, other):
        assert self.n_modes == other.n_modes
        return BosonicHamiltonian(self.n_modes, self.terms + other.terms, self.hbar)

    def __rmul__(self, scalar):
        return BosonicHamiltonian(self.n_modes, [(scalar * c, ops) for c, ops in self.terms], self.hbar)

    def _mode_op(self, name, N):
        a = destroy(N)
        ad = a.conj().T
        s = np.sqrt(self.hbar / 2)
        return {'a': a, 'ad': ad, 'n': ad @ a, 'q': a + ad, 'pp': -1j * (a - ad), 'x': s * (a + ad),
                'p': -1j * s * (a - ad), 'I': np.eye(N)}[name]

    def matrix(self, cutoff):
        """Dense matrix on ``cutoff``^n_modes Fock states (mode 0 is the slowest index)."""
        N, M = cutoff, self.n_modes
        eye = np.eye(N)

        def embed(op, mode):
            mats = [eye] * M
            mats[mode] = op
            out = mats[0]
            for m_ in mats[1:]:
                out = np.kron(out, m_)
            return out

        H = np.zeros((N ** M, N ** M), dtype=complex)
        for c, ops in self.terms:
            T = np.eye(N ** M, dtype=complex)
            for name, mode in ops:
                T = T @ embed(self._mode_op(name, N), mode)
            H += c * T
        return H

    def __repr__(self):
        return f"BosonicHamiltonian(n_modes={self.n_modes}, {len(self.terms)} terms)"
