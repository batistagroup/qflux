"""Carrier and sideband pulses: analytic state preparation, direct native-pulse synthesis, leakage replay and Lie-algebra checks.

Conventions (as in the manuscript): the qubit-oscillator space is spanned by |q, n>, stored with the index q * nlev + n (q = 0, 1; n = 0 .. nlev-1),
    V_c(theta, phi) = exp[ i theta/2 ( e^{i phi} |1><0| + e^{-i phi} |0><1| ) (x) 1 ],
    V_s(theta, phi) = exp[ i theta/2 ( e^{i phi} |1><0| (x) a + e^{-i phi} |0><1| (x) a^dagger ) ],
i.e. V = exp[ (i/2)(x X + y Y) ] with x = theta cos(phi), y = theta sin(phi), X = A + A^dagger, Y = i (A - A^dagger) and A = |1><0| (x) (1 or a).
The oscillator is truncated hard at ``nlev`` levels, so a sideband pulse on nlev = L levels is the "hard cutoff" model and nlev > L levels allows leakage
out of the computational space (the first L levels).
"""
import numpy as np
from scipy.optimize import minimize
from ._fock import destroy
from .gradients import frechet_expm_derivs

SIGMA_PLUS = np.array([[0, 0], [1, 0]], dtype=complex)           # |1><0|


def generators(nlev, kind):
    """Hermitian generators (X, Y) of a carrier or sideband pulse on a space with ``nlev`` oscillator levels."""
    I = np.eye(nlev)
    A = np.kron(SIGMA_PLUS, I if kind == 'carrier' else destroy(nlev))
    return A + A.conj().T, 1j * (A - A.conj().T)


def pulse_matrix(kind, theta, phi, nlev):
    """Unitary of a carrier or sideband pulse on ``nlev`` oscillator levels (dimension 2 nlev)."""
    X, Y = generators(nlev, kind)
    x, y = theta * np.cos(phi), theta * np.sin(phi)
    w, V = np.linalg.eigh(0.5 * (x * X + y * Y))
    return (V * np.exp(1j * w)) @ V.conj().T


def sequence_unitary(pulses, nlev):
    """Product V_N ... V_1 of a list of pulses ``(kind, theta, phi)`` (the first pulse acts first)."""
    U = np.eye(2 * nlev, dtype=complex)
    for kind, theta, phi in pulses:
        U = pulse_matrix(kind, theta, phi, nlev) @ U
    return U


# ------------------------------------------------------------------------------------------------ state preparation
def _carrier_update(c, theta, phi):
    C, S = np.cos(theta / 2), np.sin(theta / 2)
    c0, c1 = c[0].copy(), c[1].copy()
    c[0] = C * c0 + 1j * np.exp(-1j * phi) * S * c1
    c[1] = 1j * np.exp(1j * phi) * S * c0 + C * c1


def _sideband_update(c, theta, phi):
    L = c.shape[1]
    for m in range(1, L):
        C, S = np.cos(np.sqrt(m) * theta / 2), np.sin(np.sqrt(m) * theta / 2)
        c0m, c1m = c[0, m], c[1, m - 1]
        c[0, m] = C * c0m + 1j * np.exp(-1j * phi) * S * c1m
        c[1, m - 1] = 1j * np.exp(1j * phi) * S * c0m + C * c1m


def state_preparation_pulses(target, L, tol=1e-14):
    """Analytic preparation of a pure state of the qubit-oscillator space {|q, n>, n < L} by sequential elimination of the amplitudes from the top
    (Eqs. of the section on state preparation): carrier pulses eliminate |1, n>, sideband pulses eliminate |0, n>.

    ``target`` is the vector of amplitudes with index q * L + n.  Returns (pulses, phase, stages): ``pulses`` is the list of the 2L - 1 pulses
    ``(kind, theta, phi)`` that prepares the target from |0, 0> (the inverse of the elimination sequence, first pulse first), ``phase`` is the global
    phase Phi (the prepared state is e^{i Phi} times the target) and ``stages`` the amplitude arrays c[q, n] after every elimination pulse."""
    c = np.asarray(target, dtype=complex).reshape(2, L).copy()
    c /= np.linalg.norm(c)
    elim, stages = [], [c.copy()]
    for n in range(L - 1, -1, -1):
        a, b = c[0, n], c[1, n]                                              # carrier step: eliminate |1, n>
        if abs(b) < tol: theta, phi = 0.0, 0.0
        else: theta, phi = 2 * np.arctan2(abs(b), abs(a)), np.pi / 2 + np.angle(b) - np.angle(a)
        _carrier_update(c, theta, phi); elim.append(('carrier', theta, phi)); stages.append(c.copy())
        if n >= 1:                                                           # sideband step: eliminate |0, n> using |1, n - 1>
            a, b = c[0, n], c[1, n - 1]
            if abs(a) < tol: theta, phi = 0.0, 0.0
            else: theta, phi = 2 / np.sqrt(n) * np.arctan2(abs(a), abs(b)), -np.pi / 2 + np.angle(b) - np.angle(a)
            _sideband_update(c, theta, phi); elim.append(('sideband', theta, phi)); stages.append(c.copy())
    phase = float(np.angle(c[0, 0]))
    pulses = [(kind, -theta, phi) for kind, theta, phi in reversed(elim)]     # inverse pulse: theta -> -theta
    return pulses, phase, stages


def embed(vec, L, nlev):
    """Embed a vector with index q * L + n into the space with ``nlev`` oscillator levels (index q * nlev + n)."""
    v = np.asarray(vec, complex).reshape(2, L)
    out = np.zeros((2, nlev), dtype=complex); out[:, :L] = v
    return out.reshape(-1)


# ------------------------------------------------------------------------------------------------ direct native-pulse synthesis
def haar_su(d, seed):
    """Haar-random element of SU(d) with a fixed seed."""
    rng = np.random.default_rng(seed)
    Z = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    Q = Q * (np.diag(R) / np.abs(np.diag(R)))
    return Q / np.linalg.det(Q) ** (1 / d)


def alternating_schedule(n_pulses):
    return ['carrier' if k % 2 == 0 else 'sideband' for k in range(n_pulses)]


def _cost_and_grad(params, schedule, target, L):
    d = 2 * L
    mats, dmats = [], []
    gens = {k: generators(L, k) for k in ('carrier', 'sideband')}
    for k, kind in enumerate(schedule):
        X, Y = gens[kind]; x, y = params[2 * k], params[2 * k + 1]
        A = 0.5j * (x * X + y * Y)
        V, (dVx, dVy) = frechet_expm_derivs(A, [0.5j * X, 0.5j * Y])
        mats.append(V); dmats.append((dVx, dVy))
    n = len(schedule)
    P = [np.eye(d, dtype=complex)]
    for V in mats: P.append(V @ P[-1])
    z = np.trace(target.conj().T @ P[-1])
    cost = 1 - abs(z) ** 2 / d ** 2
    grad = np.zeros(2 * n); S = np.eye(d, dtype=complex)
    Ud = target.conj().T
    for k in range(n - 1, -1, -1):
        M = P[k] @ Ud @ S                                               # Tr(U^dag S dV P) = sum(M * dV^T)
        for j in range(2):
            grad[2 * k + j] = -2 / d ** 2 * np.real(np.conj(z) * np.sum(M * dmats[k][j].T))
        S = S @ mats[k]
    return cost, grad


def native_pulse_synthesis(target, L, n_pulses=72, seed=0, budget=20000, init_scale=1.0):
    """Direct optimization of an alternating carrier/sideband schedule of ``n_pulses`` pulses on the hard-truncated space of L oscillator levels so that
    the sequence equals ``target`` (2L x 2L) up to a global phase.  The parameters are the Cartesian pulse parameters (x_k, y_k) = theta_k (cos phi_k, sin phi_k);
    the cost is C = 1 - |Tr(U_tar^dag U_seq)|^2 / d^2 with its exact gradient, minimized with L-BFGS-B.
    Returns a dict with the schedule, the parameters, the pulses (kind, theta, phi), the cost, the Frobenius error up to a global phase and the sequence unitary."""
    schedule = alternating_schedule(n_pulses)
    rng = np.random.default_rng(seed)
    x0 = init_scale * rng.normal(size=2 * n_pulses)
    res = minimize(lambda p: _cost_and_grad(p, schedule, target, L), x0, jac=True, method='L-BFGS-B',
                   options={'maxiter': budget, 'maxfun': 2 * budget, 'ftol': 1e-16, 'gtol': 1e-12})
    p = res.x.reshape(-1, 2)
    pulses = [(kind, float(np.hypot(x, y)), float(np.arctan2(y, x))) for kind, (x, y) in zip(schedule, p)]
    U = sequence_unitary(pulses, L)
    chi = np.angle(np.trace(target.conj().T @ U))
    return dict(schedule=schedule, params=res.x, pulses=pulses, cost=float(res.fun), fidelity=float(1 - res.fun), n_iter=int(res.nit),
                frobenius_error=float(np.linalg.norm(np.exp(-1j * chi) * U - target)), unitary=U)


def leakage_replay(pulses, target, L, nlev):
    """Replay a pulse sequence designed on L levels in a simulator with ``nlev`` >= L oscillator levels (no hard truncation at L).  K is the
    block of the full propagator between computational basis states (first L levels).  Returns (P_ret, F_tr_leak, K) with
    P_ret = Tr(K^dag K)/d and F_tr_leak = |Tr(U_tar^dag K)|^2 / d^2 (Eq. of the leakage test)."""
    U = sequence_unitary(pulses, nlev)
    idx = [q * nlev + n for q in range(2) for n in range(L)]
    K = U[np.ix_(idx, idx)]
    d = 2 * L
    return float(np.real(np.trace(K.conj().T @ K)) / d), float(abs(np.trace(target.conj().T @ K)) ** 2 / d ** 2), K


def lie_algebra_dimension(L, tol=1e-9, maxit=60):
    """Dimension of the real Lie algebra generated by i X_c, i Y_c, i X_s, i Y_s of the hard-truncated model with L oscillator levels."""
    gens = []
    for kind in ('carrier', 'sideband'):
        gens += [1j * M for M in generators(L, kind)]
    basis = []
    def add(M):
        v = np.concatenate([M.real.ravel(), M.imag.ravel()])
        for b in basis: v = v - np.dot(b, v) * b
        nrm = np.linalg.norm(v)
        if nrm > tol * max(1.0, np.linalg.norm(M)):
            basis.append(v / nrm); return True
        return False
    frontier = [g for g in gens if add(g)]
    for _ in range(maxit):
        new = []
        for g in gens:
            for b in frontier:
                c = g @ b - b @ g
                if np.linalg.norm(c) > 1e-12 and add(c): new.append(c)
        if not new: break
        frontier = new
    return len(basis)
