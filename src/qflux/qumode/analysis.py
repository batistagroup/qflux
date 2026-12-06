"""Observables of Fock-space states: populations, photon numbers, entanglement, fidelity, Wigner function, energies."""
import numpy as np
import scipy.linalg as sla
from ._fock import destroy


def as_tensor(state, cutoff, n_modes):
    arr = np.asarray(state, dtype=complex)
    if arr.size == cutoff ** n_modes: return arr.reshape((cutoff,) * n_modes)
    if arr.size == cutoff ** (2 * n_modes): return arr.reshape((cutoff,) * (2 * n_modes))
    raise ValueError("state does not match the cutoff and the number of modes")


def is_density(state, cutoff, n_modes):
    return np.asarray(state).size == cutoff ** (2 * n_modes)


def fock_probabilities(state, cutoff, n_modes):
    """Joint photon-number distribution P(n_1, ..., n_M) (works for kets and density matrices)."""
    t = as_tensor(state, cutoff, n_modes)
    if t.ndim == n_modes: return np.abs(t) ** 2
    D = cutoff ** n_modes
    return np.real(np.diag(t.reshape(D, D))).reshape((cutoff,) * n_modes)


def mean_photon_number(state, cutoff, n_modes, mode):
    P = fock_probabilities(state, cutoff, n_modes)
    axes = tuple(i for i in range(n_modes) if i != mode)
    return float(np.sum(np.arange(cutoff) * P.sum(axis=axes)))


def reduced_density_matrix(state, cutoff, n_modes, keep):
    """Density matrix of the modes in ``keep`` (a tuple of mode indices), tracing out the others."""
    keep = tuple(keep)
    t = as_tensor(state, cutoff, n_modes)
    M = n_modes
    out = list(keep) + [M + k for k in keep]
    if t.ndim == M:                                   # pure state: |psi><psi| contracted over the traced modes
        bra = [i if i not in keep else M + i for i in range(M)]
        rho = np.einsum(t, list(range(M)), t.conj(), bra, out)
    else:                                             # density matrix with axes (ket..., bra...)
        idx = list(range(2 * M))
        for i in range(M):
            if i not in keep: idx[M + i] = i
        rho = np.einsum(t, idx, out)
    d = cutoff ** len(keep)
    return rho.reshape(d, d)


def schmidt_spectrum(psi, cutoff, n_modes=2):
    """Squared Schmidt coefficients of a two-mode pure state."""
    c = as_tensor(psi, cutoff, n_modes).reshape(cutoff, cutoff)
    c = c / np.linalg.norm(c)
    return np.linalg.svd(c, compute_uv=False) ** 2


def entanglement_entropy(psi, cutoff):
    lam = schmidt_spectrum(psi, cutoff)
    lam = lam[lam > 1e-15]
    return float(-np.sum(lam * np.log(lam)))


def fidelity(a, b):
    """|<a|b>|^2 / (<a|a><b|b>) for two pure states."""
    a, b = np.asarray(a, complex).ravel(), np.asarray(b, complex).ravel()
    return float(abs(np.vdot(a, b)) ** 2 / (np.vdot(a, a).real * np.vdot(b, b).real))


def expectation(op, state):
    """<psi|op|psi>/<psi|psi> for a ket, or Tr(op rho)/Tr(rho) for a density matrix."""
    st = np.asarray(state, complex)
    D = op.shape[0]
    if st.size == D:
        v = st.reshape(-1)
        return complex(np.vdot(v, op @ v) / np.vdot(v, v))
    r = st.reshape(D, D)
    return complex(np.trace(op @ r) / np.trace(r))


def wigner(state, cutoff, xvec=None, pad=40):
    """Wigner function W(x, p) of a single-mode state (ket or density matrix) on the grid ``xvec`` x ``xvec``.

    Convention: x = (a + a^dagger)/sqrt(2), p = (a - a^dagger)/(i sqrt 2), hbar = 1 (vacuum: W(0,0) = 1/pi),
    W(alpha) = (1/pi) sum_n (-1)^n <n| D(-alpha) rho D(alpha) |n>.   Returns (xvec, W) with W[ip, ix].
    """
    arr = np.asarray(state, complex)
    xvec = np.linspace(-4, 4, 61) if xvec is None else np.asarray(xvec)
    N = cutoff + pad
    a = destroy(N); ad = a.conj().T
    sign = (-1.0) ** np.arange(N)
    W = np.zeros((len(xvec), len(xvec)))
    if arr.size == cutoff:
        psi = np.zeros(N, complex); psi[:cutoff] = arr.ravel()
        for ip, p in enumerate(xvec):
            for ix, x in enumerate(xvec):
                al = (x + 1j * p) / np.sqrt(2)
                phi = sla.expm(-(al * ad - np.conj(al) * a)) @ psi
                W[ip, ix] = np.sum(sign * np.abs(phi) ** 2) / np.pi
    else:
        rho = np.zeros((N, N), complex); rho[:cutoff, :cutoff] = arr.reshape(cutoff, cutoff)
        for ip, p in enumerate(xvec):
            for ix, x in enumerate(xvec):
                al = (x + 1j * p) / np.sqrt(2)
                Dm = sla.expm(-(al * ad - np.conj(al) * a))
                W[ip, ix] = np.sum(sign * np.real(np.diag(Dm @ rho @ Dm.conj().T))) / np.pi
    return xvec, W


# ---------------------------------------------------------------------------------- analytic energies
def _shift(c, di, dj):
    """Zero-padded shift: shift(c, di, dj)[i, j] = c[i + di, j + dj]."""
    d1, d2 = c.shape
    out = np.zeros_like(c, dtype=complex)
    out[max(0, -di):d1 - max(0, di), max(0, -dj):d2 - max(0, dj)] = c[max(0, di):d1 - max(0, -di), max(0, dj):d2 - max(0, -dj)]
    return out


def vibronic_energy(c, omega1, omega2, lam, kappa1, kappa2):
    """<H>/<psi|psi> of H = w1 n1 + w2 n2 + lam q1 q2 + k1 q1 + k2 q2 (q = a + a^dagger) from the amplitudes c[i, j],
    using analytic Fock-basis sums (no matrix is built)."""
    c = np.asarray(c, complex)
    nrm = np.vdot(c, c).real
    c = c / np.sqrt(nrm)
    d1, d2 = c.shape
    i = np.arange(d1)[:, None]; j = np.arange(d2)[None, :]
    P = np.abs(c) ** 2
    n1, n2 = np.sum(i * P), np.sum(j * P)
    q1 = np.vdot(c, np.sqrt(i + 1) * _shift(c, 1, 0) + np.sqrt(i) * _shift(c, -1, 0))
    q2 = np.vdot(c, np.sqrt(j + 1) * _shift(c, 0, 1) + np.sqrt(j) * _shift(c, 0, -1))
    bil = (np.vdot(c, np.sqrt(i + 1) * np.sqrt(j + 1) * _shift(c, 1, 1)) + np.vdot(c, np.sqrt(i + 1) * np.sqrt(j) * _shift(c, 1, -1))
           + np.vdot(c, np.sqrt(i) * np.sqrt(j + 1) * _shift(c, -1, 1)) + np.vdot(c, np.sqrt(i) * np.sqrt(j) * _shift(c, -1, -1)))
    return float(np.real(omega1 * n1 + omega2 * n2 + lam * bil + kappa1 * q1 + kappa2 * q2))


def bose_hubbard_energy_parts(c, J, U):
    """(<hopping>, <on-site>) of H = J (a1^dag a2 + a2^dag a1) + (U/2) sum_i n_i (n_i - 1) for amplitudes c[i, j]
    (normalized by <psi|psi>)."""
    c = np.asarray(c, complex)
    c = c / np.sqrt(np.vdot(c, c).real)
    d1, d2 = c.shape
    i = np.arange(d1)[:, None]; j = np.arange(d2)[None, :]
    hop = 2 * J * np.real(np.vdot(c, np.sqrt(i + 1) * np.sqrt(j) * _shift(c, 1, -1)))      # <a1^dag a2 + a2^dag a1> = 2 Re<a1^dag a2>
    on = U / 2 * np.sum(np.abs(c) ** 2 * (i ** 2 + j ** 2 - i - j))
    return float(hop), float(on)
