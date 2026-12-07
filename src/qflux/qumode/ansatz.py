"""Parameterized circuits for qumode state preparation and unitary synthesis.

* ``ECDRotationAnsatz``  - blocks ECD(beta) [R(theta, phi) (x) 1] on qubit (x) qumode (4 parameters per block).
* ``SNAPDisplacementAnsatz`` - blocks SNAP(theta) D(alpha) on the qumode (L + 1 parameters per block).
* ``SidebandAnsatz`` - carrier and sideband pulses with the closing sideband angle (3 parameters per block).
* ``ThreeLevelSidebandAnsatz`` (``'sideband3'``, in :mod:`qflux.qumode.threelevel`) - the same idea on a three-level (g, e, f) transmon with
  dispersive shifts, Stark shifts and a detuned sideband (4 parameters per block).

The qubit-ground block <0,n|U|0,m> of the circuit (an L x L matrix) is what is compared with a target.
"""
import numpy as np
import scipy.linalg as sla
from ._fock import destroy, single_mode_gate

_X = np.array([[0, 1], [1, 0]], dtype=complex)
_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)


class Ansatz:
    name = 'ansatz'
    params_per_block = None

    def __init__(self, cutoff):
        self.cutoff = cutoff

    def n_params(self, depth):
        return self.params_per_block(depth) if callable(self.params_per_block) else self.params_per_block * depth

    def ground_block(self, x, depth):
        raise NotImplementedError

    def initial_guess(self, depth, rng):
        raise NotImplementedError


def _displace(alpha, L):
    a = destroy(L)
    return sla.expm(alpha * a.conj().T - np.conj(alpha) * a)


class ECDRotationAnsatz(Ansatz):
    """U_j = ECD(beta_j) [R(theta_j, phi_j) (x) 1],  ECD(beta) = |0><1| (x) D(beta/2) + |1><0| (x) D(-beta/2),
    R(theta, phi) = exp[-i theta/2 (cos phi X + sin phi Y)].  Parameters per block: (Re beta, Im beta, theta, phi)."""
    name = 'ecd-rot'
    params_per_block = 4

    @staticmethod
    def rotation(theta, phi):
        n = np.cos(phi) * _X + np.sin(phi) * _Y
        return np.cos(theta / 2) * np.eye(2) - 1j * np.sin(theta / 2) * n

    def ecd(self, beta):
        L = self.cutoff
        Dp = _displace(beta / 2, L)
        Z = np.zeros((L, L), dtype=complex)
        return np.block([[Z, Dp], [Dp.conj().T, Z]])

    def circuit_matrix(self, x, depth):
        """Full 2L x 2L unitary (qubit (x) qumode, qubit index slowest)."""
        L = self.cutoff
        U = np.eye(2 * L, dtype=complex)
        for j in range(depth):
            br, bi, th, ph = x[4 * j:4 * j + 4]
            U = self.ecd(br + 1j * bi) @ np.kron(self.rotation(th, ph), np.eye(L)) @ U
        return U

    def ground_block(self, x, depth):
        L = self.cutoff
        return self.circuit_matrix(x, depth)[:L, :L]

    def initial_guess(self, depth, rng):
        x = rng.uniform(-np.pi, np.pi, 4 * depth)
        x[0::4] = rng.normal(0, 0.5, depth); x[1::4] = rng.normal(0, 0.5, depth)
        return x

    def amplitudes(self, x, depth):
        """The ECD amplitudes beta_j."""
        x = np.asarray(x)
        return x[0:4 * depth:4] + 1j * x[1:4 * depth:4]


class SNAPDisplacementAnsatz(Ansatz):
    """U_j = S(theta_j) D(alpha_j) with S = sum_n exp(i theta_n)|n><n|; theta_0 = 0 (global phase), so each block has
    L - 1 phases and the complex amplitude alpha (L + 1 parameters): [theta_1 .. theta_{L-1}, Re alpha, Im alpha]."""
    name = 'snap-disp'

    @property
    def params_per_block(self):
        return self.cutoff + 1

    def n_params(self, depth):
        return (self.cutoff + 1) * depth

    def circuit_matrix(self, x, depth):
        L = self.cutoff
        U = np.eye(L, dtype=complex)
        for j in range(depth):
            p = x[(L + 1) * j:(L + 1) * (j + 1)]
            theta = np.concatenate([[0.0], p[:L - 1]])
            U = np.diag(np.exp(1j * theta)) @ _displace(p[L - 1] + 1j * p[L], L) @ U
        return U

    ground_block = circuit_matrix

    def initial_guess(self, depth, rng):
        L = self.cutoff
        x = rng.uniform(-np.pi, np.pi, (L + 1) * depth)
        idx = np.concatenate([np.arange(L - 1, (L + 1) * depth, L + 1), np.arange(L, (L + 1) * depth, L + 1)])
        x[idx] = rng.normal(0, 0.5, len(idx))
        return x

    def phases(self, x, depth):
        """SNAP phases theta_n (blocks x L), with theta_0 = 0."""
        L = self.cutoff
        return np.concatenate([np.zeros((depth, 1)), np.asarray(x).reshape(depth, L + 1)[:, :L - 1]], axis=1)


class SidebandAnsatz(Ansatz):
    """Carrier and sideband pulses of a dispersively coupled qubit-oscillator device (basis |q,n> -> index q*L + n):

        V_c(t, p) = exp[ i t/2 (e^{ip}|1><0| + e^{-ip}|0><1|) ] (x) 1_L,
        V_s(t, p) = exp[ i t/2 (e^{ip}|1><0| (x) a + e^{-ip}|0><1| (x) a^dagger) ].

    The sideband is evaluated on one extra Fock level |0, L> and restricted to the computational space; for the closing angle
    t_s = kpi / sqrt(L) with kpi = 2 pi it is exactly unitary there (boundary rotation = -1), for other angles it leaks.
    One block is V_s^dagger(t_s, p_s) V_c^dagger(t_c, p_c); the free parameters per block are (t_c, p_c, p_s)."""
    name = 'sideband'
    params_per_block = 3

    def __init__(self, cutoff, kpi=2 * np.pi):
        super().__init__(cutoff)
        self.kpi = kpi

    @property
    def closing_angle(self):
        return self.kpi / np.sqrt(self.cutoff)

    def carrier(self, theta, phi):
        c, s = np.cos(theta / 2), np.sin(theta / 2)
        e = np.exp(1j * phi)
        return np.kron(np.array([[c, 1j * np.conj(e) * s], [1j * e * s, c]]), np.eye(self.cutoff))

    def sideband(self, theta, phi):
        L = self.cutoff
        Lf = L + 1
        a = destroy(Lf)
        sp = np.array([[0, 0], [1, 0]]); sm = sp.T
        G = np.exp(1j * phi) * np.kron(sp, a) + np.exp(-1j * phi) * np.kron(sm, a.conj().T)
        U = sla.expm(0.5j * theta * G)
        keep = [q * Lf + n for q in (0, 1) for n in range(L)]
        return U[np.ix_(keep, keep)]

    def block(self, c_theta, c_phi, s_phi, s_theta=None):
        s_theta = self.closing_angle if s_theta is None else s_theta
        return self.sideband(s_theta, s_phi).conj().T @ self.carrier(c_theta, c_phi).conj().T

    def full_operator(self, x, depth):
        """The 2L x 2L matrix of the whole circuit (not only the qubit-ground block)."""
        x = np.asarray(x)
        ct, cp, sp_ = x[:depth], x[depth:2 * depth], x[2 * depth:3 * depth]
        U = np.eye(2 * self.cutoff, dtype=complex)
        for d in range(depth):
            U = self.block(ct[d], cp[d], sp_[d]) @ U
        return U

    def ground_block(self, x, depth):
        L = self.cutoff
        return self.full_operator(x, depth)[:L, :L]

    def closure_error(self, x, depth):
        """|| U^dagger U - 1 || of the full circuit restricted to the computational space (0 when the space is closed)."""
        U = self.full_operator(x, depth)
        return float(np.linalg.norm(U.conj().T @ U - np.eye(2 * self.cutoff)))

    def leakage_curve(self, theta_over_closing, phi=0.4):
        """Probability retained in the computational space by a single sideband pulse of angle theta = x * closing angle:
        returns (worst case over input states, average over basis states, boundary element <1,L-1|V_s|1,L-1>)."""
        L = self.cutoff
        worst, avg, bnd = [], [], []
        for xi in np.atleast_1d(theta_over_closing):
            S = self.sideband(xi * 2 * np.pi / np.sqrt(L), phi)
            sv = np.linalg.svd(S, compute_uv=False)
            worst.append(sv.min() ** 2); avg.append(np.linalg.norm(S) ** 2 / (2 * L)); bnd.append(S[2 * L - 1, 2 * L - 1].real)
        return np.array(worst), np.array(avg), np.array(bnd)

    def initial_guess(self, depth, rng):
        return rng.uniform(0, 2 * np.pi, 3 * depth)

    # ---------------------------------------------------------------------------- PyTorch training (optional)
    def train_torch(self, target, depth, epochs=10000, lr=0.025, decay_steps=1000, decay_rate=0.5,
                    threshold=1e-12, threshold_diff=1e-10, seed=None, verbose=False):
        """Train the 3*depth angles with Adam and a step-decay learning rate (requires PyTorch).  Returns (params, history)."""
        import math
        import torch
        L = self.cutoff
        Lf = L + 1
        if seed is not None: torch.manual_seed(seed)
        Q = torch.as_tensor(np.asarray(target, dtype=complex), dtype=torch.complex128)
        a = torch.diag(torch.sqrt(torch.arange(1, Lf, dtype=torch.float64)), diagonal=1).to(torch.complex128).contiguous()
        ad = a.T.contiguous()
        sp = torch.tensor([[0, 0], [1, 0]], dtype=torch.complex128); sm = torch.tensor([[0, 1], [0, 0]], dtype=torch.complex128)
        keep = torch.tensor([q * Lf + n for q in (0, 1) for n in range(L)])
        eye = torch.eye(L, dtype=torch.complex128)
        th_s = torch.tensor(self.closing_angle, dtype=torch.float64)

        def carrier(t, p):
            c, s = torch.cos(t / 2), torch.sin(t / 2)
            e, em = torch.exp(1j * p), torch.exp(-1j * p)
            blk = torch.stack([torch.stack([c + 0j, 1j * em * s]), torch.stack([1j * e * s, c + 0j])])
            return torch.kron(blk, eye)

        # V_s(theta, phi) = P V_s(theta, 0) P^dagger with P = diag(exp(i phi q)): the closing angle is fixed, so the matrix
        # exponential is computed once and each block only applies two diagonal phases
        S0 = torch.matrix_exp(0.5j * th_s * (torch.kron(sp, a) + torch.kron(sm, ad)))[keep][:, keep]
        ones = torch.ones(L, dtype=torch.complex128)

        def sideband(t, p):
            ph = torch.cat([ones, torch.exp(1j * p) * ones])
            return (ph[:, None] * S0) * torch.conj(ph)[None, :]

        params = torch.nn.Parameter(torch.empty(3 * depth, dtype=torch.float64).uniform_(0, 2 * math.pi))
        opt = torch.optim.Adam([params], lr=lr)
        sched = torch.optim.lr_scheduler.StepLR(opt, step_size=decay_steps, gamma=decay_rate)
        history = []
        for epoch in range(epochs):
            opt.zero_grad()
            U = torch.eye(2 * L, dtype=torch.complex128)
            for d in range(depth):
                U = (torch.conj(sideband(th_s, params[2 * depth + d])).T @ torch.conj(carrier(params[d], params[depth + d])).T) @ U
            cost = torch.sum(torch.abs(Q - U[:L, :L]) ** 2) / L ** 2
            cost.backward(); opt.step(); sched.step()
            history.append(cost.item())
            if verbose and epoch % 1000 == 0: print(f"epoch {epoch:5d}: loss = {history[-1]:.3e}")
            if history[-1] < threshold: break
            if epoch >= decay_steps and abs(history[-1] - history[-2]) < threshold_diff: break
        return params.detach().numpy().copy(), history


ANSATZES = {'ecd-rot': ECDRotationAnsatz, 'ecd': ECDRotationAnsatz, 'snap-disp': SNAPDisplacementAnsatz, 'snap': SNAPDisplacementAnsatz,
            'sideband': SidebandAnsatz}


_THREE_LEVEL_NAMES = ('sideband3', 'sideband-3level', 'three-level', 'threelevel')


def make_ansatz(ansatz, cutoff, **kwargs):
    if isinstance(ansatz, Ansatz): return ansatz
    if ansatz in _THREE_LEVEL_NAMES:
        from .threelevel import ThreeLevelSidebandAnsatz          # imported lazily: threelevel imports this module
        return ThreeLevelSidebandAnsatz(cutoff, **kwargs)
    try:
        return ANSATZES[ansatz](cutoff, **kwargs)
    except KeyError:
        raise ValueError(f"unknown ansatz {ansatz!r}; choose from {sorted(ANSATZES) + list(_THREE_LEVEL_NAMES)}") from None
