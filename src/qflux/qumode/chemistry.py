"""Minimal electronic-structure tools for the qumode VQE examples (NumPy/SciPy only): STO-3G integrals of s-type atoms, restricted
Hartree-Fock, Jordan-Wigner qubit Hamiltonians as matrices, and their decomposition into Pauli words.

Intended for small benchmark molecules (H2, linear H chains in the STO-3G basis).  Atomic units are used internally (bond lengths are
given in angstrom).  Not a replacement for a quantum-chemistry package.
"""
import itertools
import numpy as np
from scipy.special import erf

BOHR_PER_ANGSTROM = 1.8897259886
# STO-3G 1s exponents and contraction coefficients of hydrogen (zeta = 1.24)
_H_EXP = np.array([3.42525091, 0.62391373, 0.16885540])
_H_COEF = np.array([0.15432897, 0.53532814, 0.44463454])

I2 = np.eye(2); PX = np.array([[0, 1], [1, 0]], complex); PY = np.array([[0, -1j], [1j, 0]]); PZ = np.diag([1.0, -1.0]).astype(complex)
PAULI = {'I': I2.astype(complex), 'X': PX, 'Y': PY, 'Z': PZ}


def _F0(t):
    t = np.asarray(t, float)
    return np.where(t < 1e-10, 1.0 - t / 3.0, 0.5 * np.sqrt(np.pi / np.maximum(t, 1e-300)) * erf(np.sqrt(np.maximum(t, 1e-300))))


def _norm(a): return (2 * a / np.pi) ** 0.75


def _prim_integrals(exps, coefs, centers, charges):
    """Contracted s-type AO integrals: overlap S, core Hamiltonian h = T + V, and two-electron tensor (ab|cd) (chemists' order)."""
    n = len(centers)
    K = len(exps)
    S = np.zeros((n, n)); T = np.zeros((n, n)); V = np.zeros((n, n)); eri = np.zeros((n,) * 4)
    for i in range(n):
        for j in range(n):
            RAB2 = np.sum((centers[i] - centers[j]) ** 2)
            for a, ca in zip(exps, coefs):
                for b, cb in zip(exps, coefs):
                    p = a + b; mu = a * b / p; Rp = (a * centers[i] + b * centers[j]) / p
                    pref = ca * cb * _norm(a) * _norm(b)
                    ov = (np.pi / p) ** 1.5 * np.exp(-mu * RAB2)
                    S[i, j] += pref * ov
                    T[i, j] += pref * mu * (3 - 2 * mu * RAB2) * ov
                    for Zc, Rc in zip(charges, centers):
                        V[i, j] += -pref * Zc * 2 * np.pi / p * np.exp(-mu * RAB2) * _F0(p * np.sum((Rp - Rc) ** 2))
    for i, j, k, l in itertools.product(range(n), repeat=4):
        val = 0.0
        for a, ca in zip(exps, coefs):
            for b, cb in zip(exps, coefs):
                p = a + b; Rp = (a * centers[i] + b * centers[j]) / p; kab = np.exp(-a * b / p * np.sum((centers[i] - centers[j]) ** 2))
                for c, cc in zip(exps, coefs):
                    for d, cd in zip(exps, coefs):
                        q = c + d; Rq = (c * centers[k] + d * centers[l]) / q; kcd = np.exp(-c * d / q * np.sum((centers[k] - centers[l]) ** 2))
                        val += (ca * cb * cc * cd * _norm(a) * _norm(b) * _norm(c) * _norm(d) * 2 * np.pi ** 2.5 / (p * q * np.sqrt(p + q)) * kab * kcd
                                * _F0(p * q / (p + q) * np.sum((Rp - Rq) ** 2)))
        eri[i, j, k, l] = val
    return S, T + V, eri


def hydrogen_chain_integrals(distances_angstrom):
    """AO integrals of a linear hydrogen chain with the given consecutive H-H distances (angstrom)."""
    pos = np.concatenate([[0.0], np.cumsum(np.atleast_1d(distances_angstrom))]) * BOHR_PER_ANGSTROM
    centers = [np.array([0.0, 0.0, z]) for z in pos]
    S, h, eri = _prim_integrals(_H_EXP, _H_COEF, centers, [1.0] * len(centers))
    e_nuc = sum(1.0 / abs(pos[i] - pos[j]) for i in range(len(pos)) for j in range(i + 1, len(pos)))
    return S, h, eri, e_nuc


def rhf(S, h, eri, n_electrons, max_iter=200, tol=1e-12):
    """Restricted Hartree-Fock; returns (orbital energies, MO coefficients, electronic energy)."""
    n = S.shape[0]
    s, U = np.linalg.eigh(S); X = U @ np.diag(s ** -0.5) @ U.T
    nocc = n_electrons // 2
    C = X.copy()
    Pm = np.zeros((n, n)); E_old = 0.0
    for _ in range(max_iter):
        J = np.einsum('ijkl,kl->ij', eri, Pm); Kx = np.einsum('ikjl,kl->ij', eri, Pm)
        F = h + J - 0.5 * Kx
        e, Cp = np.linalg.eigh(X.T @ F @ X); C = X @ Cp
        Pm = 2 * C[:, :nocc] @ C[:, :nocc].T
        E = 0.5 * np.sum(Pm * (h + F))
        if abs(E - E_old) < tol: break
        E_old = E
    return e, C, E


def spin_orbital_integrals(h_ao, eri_ao, C):
    """One- and two-electron integrals in the spin-orbital basis (orbital p = 2*spatial + spin, spin 0 = alpha, 1 = beta).
    Returns h[p, q] and the physicists' tensor g[p, q, r, s] = <pq|rs>."""
    h_mo = C.T @ h_ao @ C
    eri_mo = np.einsum('ijkl,ia,jb,kc,ld->abcd', eri_ao, C, C, C, C, optimize=True)      # (ab|cd)
    n = C.shape[1]; M = 2 * n
    h = np.zeros((M, M)); g = np.zeros((M,) * 4)
    for p in range(M):
        for q in range(M):
            if p % 2 == q % 2: h[p, q] = h_mo[p // 2, q // 2]
    for p, q, r, s in itertools.product(range(M), repeat=4):
        if p % 2 == r % 2 and q % 2 == s % 2:
            g[p, q, r, s] = eri_mo[p // 2, r // 2, q // 2, s // 2]
    return h, g


def jordan_wigner_operators(n_qubits):
    """Annihilation operators a_p = Z_0...Z_{p-1} (|0><1|)_p as dense matrices (qubit 0 is the most significant)."""
    sm = np.array([[0, 1], [0, 0]], complex)
    ops = []
    for p in range(n_qubits):
        mats = [PZ] * p + [sm] + [I2.astype(complex)] * (n_qubits - p - 1)
        out = mats[0]
        for m in mats[1:]: out = np.kron(out, m)
        ops.append(out)
    return ops


def fermionic_hamiltonian_matrix(h, g, e_nuc=0.0):
    """H = e_nuc + sum h_pq a+_p a_q + 1/2 sum <pq|rs> a+_p a+_q a_s a_r as a 2^M x 2^M matrix via the Jordan-Wigner map."""
    M = h.shape[0]
    a = jordan_wigner_operators(M); ad = [x.conj().T for x in a]
    H = e_nuc * np.eye(2 ** M, dtype=complex)
    for p in range(M):
        for q in range(M):
            if abs(h[p, q]) > 1e-14: H += h[p, q] * ad[p] @ a[q]
    for p, q, r, s in itertools.product(range(M), repeat=4):
        if abs(g[p, q, r, s]) > 1e-14: H += 0.5 * g[p, q, r, s] * ad[p] @ ad[q] @ a[s] @ a[r]
    return H


def pauli_decomposition(H, tol=1e-10):
    """H = sum_w c_w P_w; returns {word: coefficient} for all Pauli words (strings over 'IXYZ') with |c| > tol."""
    n = int(np.log2(H.shape[0])); out = {}
    for word in itertools.product('IXYZ', repeat=n):
        P = PAULI[word[0]]
        for ch in word[1:]: P = np.kron(P, PAULI[ch])
        c = np.trace(P.conj().T @ H) / H.shape[0]
        if abs(c) > tol: out[''.join(word)] = c.real if abs(c.imag) < tol else c
    return out


def pauli_matrix(word):
    P = PAULI[word[0]]
    for ch in word[1:]: P = np.kron(P, PAULI[ch])
    return P


def number_operator_matrix(n_qubits):
    a = jordan_wigner_operators(n_qubits)
    return sum(x.conj().T @ x for x in a)


def h2_hamiltonian(distance_angstrom):
    """Four-qubit (Jordan-Wigner) Hamiltonian of H2 in the STO-3G basis.  Returns a dict with the matrix, the Pauli decomposition,
    the nuclear repulsion and the exact two-electron (FCI) ground-state energy.  Spin orbitals: sigma_g alpha, sigma_g beta, sigma_u alpha, sigma_u beta."""
    S, h_ao, eri, e_nuc = hydrogen_chain_integrals([distance_angstrom])
    _, C, e_hf = rhf(S, h_ao, eri, 2)
    h, g = spin_orbital_integrals(h_ao, eri, C)
    H = fermionic_hamiltonian_matrix(h, g, e_nuc)
    N = number_operator_matrix(4)
    sector = np.abs(np.diag(N).real - 2) < 1e-9
    evals = np.linalg.eigvalsh(H[np.ix_(sector, sector)])
    return dict(matrix=H, pauli=pauli_decomposition(H), e_nuc=e_nuc, e_hf=e_hf + e_nuc, e_fci=float(evals[0]), e_min_full=float(np.linalg.eigvalsh(H)[0]),
                distance=distance_angstrom)


def h2_pauli_words():
    """The 14 Pauli words of the H2 Hamiltonian (identity excluded), in the order Z-type words then the four exchange words."""
    return ['ZIII', 'IZII', 'IIZI', 'IIIZ', 'ZZII', 'IIZZ', 'ZIZI', 'IZIZ', 'ZIIZ', 'IZZI', 'XYYX', 'YXXY', 'XXYY', 'YYXX']
