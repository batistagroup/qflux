"""Exact (analytic) gradients of the synthesis and VQE costs for the ECD+R and SNAP+D ansatzes (reverse-mode over the blocks).

Every block B_j(p_j) of an ansatz is a matrix; the circuit is U = B_d ... B_1.  An ansatz provides ``block(xb)`` and
``block_trace_grad(xb, M)`` = [tr(M dB/dp_k)]_k.  With prefix states r_j = B_{j-1}...B_1 e_0 and suffix row vectors g_j built from the cost,
every cost of the form  f(U e_0)  or  f(U)  gets its exact gradient with O(depth) block products.
"""
import numpy as np


def frechet_expm_derivs(A, dAs):
    """exp(A) and its derivatives along the matrices ``dAs`` for a *normal* (here anti-Hermitian) matrix A."""
    w, V = np.linalg.eigh(-1j * A)                 # A = V (i w) V^dagger
    mu = 1j * w
    E = np.exp(mu)
    dm = mu[:, None] - mu[None, :]
    num = E[:, None] - E[None, :]
    same = np.abs(dm) < 1e-12
    Phi = np.where(same, E[:, None], num / np.where(same, 1, dm))
    Vh = V.conj().T
    D = (V * E) @ Vh
    return D, [V @ (Phi * (Vh @ dA @ V)) @ Vh for dA in dAs]


def _prefix_states(ans, x, depth, e0):
    r = [e0]
    Bs = []
    for j in range(depth):
        B = ans.block(ans.block_params(x, j))
        Bs.append(B)
        r.append(B @ r[-1])
    return Bs, r


def unitary_loss_and_grad(ans, x, depth, V):
    """C = (1/L^2) sum |V - U_gb|^2 over the qubit-ground block and its gradient."""
    L = ans.cutoff
    n = ans.dim
    Bs = [ans.block(ans.block_params(x, j)) for j in range(depth)]
    R = [np.eye(n, dtype=complex)]
    for B in Bs: R.append(B @ R[-1])
    U = R[-1]
    W = np.zeros((n, n), dtype=complex)
    W[:L, :L] = np.asarray(V, complex) - U[:L, :L]
    f = float(np.sum(np.abs(W[:L, :L]) ** 2) / L ** 2)
    Wh = W.conj().T
    T = [None] * depth
    acc = np.eye(n, dtype=complex)
    for j in range(depth - 1, -1, -1):
        T[j] = acc; acc = acc @ Bs[j]
    grad = np.zeros(len(x))
    for j in range(depth):
        M = R[j] @ Wh @ T[j]
        grad[ans.block_slice(j)] = -2.0 / L ** 2 * np.real(ans.block_trace_grad(ans.block_params(x, j), M))
    return f, grad


def _state_pass(ans, x, depth):
    n = ans.dim
    e0 = np.zeros(n, dtype=complex); e0[0] = 1.0
    Bs, r = _prefix_states(ans, x, depth, e0)
    return Bs, r


def state_infidelity_and_grad(ans, x, depth, target):
    """f = 1 - |<target|psi>|^2 with psi = qubit-ground part of U|0,0> (unnormalized), and its gradient."""
    L = ans.cutoff
    Bs, r = _state_pass(ans, x, depth)
    u = r[-1]
    psi = u[:L]
    t = np.asarray(target, complex)
    c = np.vdot(t, psi)
    f = float(1 - abs(c) ** 2)
    gT = np.zeros(ans.dim, dtype=complex); gT[:L] = np.conj(c) * np.conj(t)           # row vector conj(c) <t| P
    grad = np.zeros(len(x))
    G = [None] * depth
    for j in range(depth - 1, -1, -1):
        G[j] = gT; gT = gT @ Bs[j]
    for j in range(depth):
        M = np.outer(r[j], G[j])
        grad[ans.block_slice(j)] = -2.0 * np.real(ans.block_trace_grad(ans.block_params(x, j), M))
    return f, grad


def energy_and_grad(ans, x, depth, H):
    """E = <psi|H|psi>/<psi|psi> with psi the qubit-ground part of U|0,0>, H a Hermitian L x L matrix; exact gradient."""
    L = ans.cutoff
    Bs, r = _state_pass(ans, x, depth)
    psi = r[-1][:L]
    nrm = np.vdot(psi, psi).real
    E = float(np.vdot(psi, H @ psi).real / nrm)
    gT = np.zeros(ans.dim, dtype=complex)
    gT[:L] = np.conj(psi) @ (H - E * np.eye(L))                                    # <psi|(H - E) P
    grad = np.zeros(len(x))
    G = [None] * depth
    for j in range(depth - 1, -1, -1):
        G[j] = gT; gT = gT @ Bs[j]
    for j in range(depth):
        M = np.outer(r[j], G[j])
        grad[ans.block_slice(j)] = 2.0 / nrm * np.real(ans.block_trace_grad(ans.block_params(x, j), M))
    return E, grad
