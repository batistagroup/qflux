"""Low-level Fock-space matrices (NumPy/SciPy only).

Gate matrices follow the convention of the Strawberry Fields Fock backend: the exact matrix elements of the
gate are computed on a Fock space enlarged by ``pad`` levels and then truncated to ``cutoff`` levels
(``pad=0`` gives the "hard truncation" exp(truncated generator) instead).
"""
from functools import lru_cache
import numpy as np
import scipy.linalg as sla


def destroy(N):
    """Annihilation operator on N Fock levels."""
    return np.diag(np.sqrt(np.arange(1, N)), 1).astype(complex)


def _frozen(a):
    a.setflags(write=False)
    return a


@lru_cache(maxsize=1024)
def single_mode_gate(kind, cutoff, p1, p2, pad):
    """cutoff x cutoff matrix of a single-mode gate.

    kind 'D': displacement D(alpha), alpha = p1 * exp(i p2);   'S': squeezing S(z), z = p1 * exp(i p2);
    'R': rotation exp(i p1 n);   'K': Kerr exp(i p1 n^2);   'V': cubic phase exp(-i p1 x^3), x = sqrt(p2/2)(a + a^dagger) (p2 = hbar).
    """
    N = cutoff + pad
    a = destroy(N)
    ad = a.conj().T
    n = ad @ a
    if kind == 'D':
        al = p1 * np.exp(1j * p2)
        G = al * ad - np.conj(al) * a
    elif kind == 'S':
        z = p1 * np.exp(1j * p2)
        G = (np.conj(z) * a @ a - z * ad @ ad) / 2
    elif kind == 'R':
        G = 1j * p1 * n
    elif kind == 'K':
        G = 1j * p1 * n @ n
    elif kind == 'V':
        x = np.sqrt(p2 / 2) * (a + ad)
        G = -1j * p1 * x @ x @ x
    else:
        raise ValueError(f"unknown gate kind {kind!r}")
    return _frozen(sla.expm(G)[:cutoff, :cutoff])


@lru_cache(maxsize=256)
def beamsplitter_gate(cutoff, theta, phi, pad):
    """cutoff^2 x cutoff^2 matrix of BS(theta, phi) = exp[theta (e^{i phi} a1 a2^dagger - e^{-i phi} a1^dagger a2)]."""
    N = cutoff + pad
    a = destroy(N)
    I = np.eye(N)
    A, B = np.kron(a, I), np.kron(I, a)
    G = theta * (np.exp(1j * phi) * A @ B.conj().T - np.exp(-1j * phi) * A.conj().T @ B)
    U = sla.expm(G)
    idx = [i * N + j for i in range(cutoff) for j in range(cutoff)]
    return _frozen(U[np.ix_(idx, idx)])


@lru_cache(maxsize=256)
def loss_kraus(cutoff, eta):
    """Kraus operators K_j = sqrt((1-eta)^j / j!) eta^{n/2} a^j of the pure-loss channel with transmissivity eta."""
    from math import factorial
    a = destroy(cutoff)
    n = np.arange(cutoff)
    out = []
    aj = np.eye(cutoff, dtype=complex)
    for j in range(cutoff):
        out.append(np.sqrt((1 - eta) ** j / factorial(j)) * (np.diag(eta ** (n / 2)) @ aj))
        aj = a @ aj
    return tuple(_frozen(k) for k in out)


def apply_single(psi, U, mode, n_modes, cutoff, ket_axes_offset=0):
    """Apply a single-mode matrix to axis ``mode`` of a tensor with ``n_modes`` Fock axes (+ offset)."""
    ax = mode + ket_axes_offset
    out = np.tensordot(U, psi, axes=([1], [ax]))
    return np.moveaxis(out, 0, ax)


def apply_two(psi, U2, m1, m2, cutoff, ket_axes_offset=0):
    """Apply a two-mode matrix (cutoff^2 x cutoff^2, mode m1 major) to axes m1, m2."""
    U4 = U2.reshape(cutoff, cutoff, cutoff, cutoff)
    a1, a2 = m1 + ket_axes_offset, m2 + ket_axes_offset
    out = np.tensordot(U4, psi, axes=([2, 3], [a1, a2]))
    return np.moveaxis(out, [0, 1], [a1, a2])
