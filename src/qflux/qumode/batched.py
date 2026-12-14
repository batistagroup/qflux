"""Batched evaluation and training of the three-level sideband ansatz (many random starts at once, optionally on a GPU).

:class:`BatchedThreeLevel` evaluates ``B`` circuits of a :class:`~qflux.qumode.threelevel.ThreeLevelSidebandAnsatz` at once: the pulses of all
circuits are built as batches of Hamiltonians and exponentiated together, so that on a GPU hundreds or thousands of random starts are
optimized in parallel (Adam).  It uses exactly the constants of the ansatz (device, window ``delta_range`` / ``delta_max``, bounds
``theta_bounds``, dynamical phase, legacy EF phase), so a circuit of the batch equals the circuit of the sequential code
(``ansatz.ground_block(x, depth)``) to round-off; the losses are those of ``unitary_loss_and_grad`` and ``state_loss_and_grad``.

Use it through ``Qumode.synthesize_unitary(V, 'sideband3', method='adam', num_starts=..., torch_device='cuda')`` (and ``synthesize_state``), or
directly:

>>> bt = BatchedThreeLevel(ansatz, torch_device='cuda')
>>> X, losses, history = bt.train('unitary', V, depth=8, num_starts=1000, epochs=2000)

Two backends share the same code: ``'torch'`` (PyTorch, differentiable, CPU or CUDA) and ``'numpy'`` (a reference implementation
without gradients, used by the tests and as a CPU batch evaluator).  PyTorch is imported only when a torch backend is created.
"""
import numpy as np
import scipy.linalg as sla

TWO_PI = 2 * np.pi


# ================================================================================================ backends
class _NumpyOps:
    """Reference backend (no gradients)."""
    name = 'numpy'

    def __init__(self, dtype='float64', expm='auto'):
        self.rd = np.float64 if dtype == 'float64' else np.float32
        self.cd = np.complex128 if dtype == 'float64' else np.complex64
        self.expm_kind = 'scipy' if expm in ('auto', 'builtin', 'scipy') else expm
        self.device = 'cpu'

    def const(self, a):
        a = np.asarray(a)
        return a.astype(self.cd if np.iscomplexobj(a) else self.rd)

    def cplx(self, r): return r.astype(self.cd)
    def expi(self, phi): return np.exp(1j * phi).astype(self.cd)
    def conj(self, z): return np.conj(z)
    def exp(self, x): return np.exp(x)
    def sqrt(self, x): return np.sqrt(x)
    def sigmoid(self, x): return 1.0 / (1.0 + np.exp(-x))
    def tanh(self, x): return np.tanh(x)
    def abs2(self, z): return z.real ** 2 + z.imag ** 2
    def sum(self, z, axes): return np.sum(z, axis=axes)
    def cat(self, parts, axis): return np.concatenate(parts, axis=axis)
    def ones(self, shape, complex_=False): return np.ones(shape, dtype=self.cd if complex_ else self.rd)
    def eye(self, D): return np.eye(D, dtype=self.cd)
    def max_norm(self, A): return float(np.abs(A).sum(axis=-1).max())

    def expm(self, A):
        if self.expm_kind == 'taylor': return _taylor_expm(self, A)
        out = np.empty_like(A)
        for k in range(A.shape[0]): out[k] = sla.expm(A[k])
        return out


class _TorchOps:
    """PyTorch backend (differentiable; CPU or CUDA)."""
    name = 'torch'

    def __init__(self, torch_device=None, dtype='float64', expm='auto'):
        try:
            import torch
        except ImportError as err:                       # pragma: no cover
            raise ImportError("the torch backend needs PyTorch (pip install torch); backend='numpy' needs no extra package") from err
        self.torch = torch
        self.device = torch.device(torch_device if torch_device is not None else ('cuda' if torch.cuda.is_available() else 'cpu'))
        self.rd = torch.float64 if dtype == 'float64' else torch.float32
        self.cd = torch.complex128 if dtype == 'float64' else torch.complex64
        self.expm_kind = 'builtin' if expm in ('auto', 'builtin') else expm

    def const(self, a):
        a = np.asarray(a)
        return self.torch.as_tensor(a, dtype=self.cd if np.iscomplexobj(a) else self.rd, device=self.device)

    def cplx(self, r): return r.to(self.cd)
    def expi(self, phi): return self.torch.complex(self.torch.cos(phi), self.torch.sin(phi))
    def conj(self, z): return self.torch.conj(z)
    def exp(self, x): return self.torch.exp(x)
    def sqrt(self, x): return self.torch.sqrt(x)
    def sigmoid(self, x): return self.torch.sigmoid(x)
    def tanh(self, x): return self.torch.tanh(x)
    def abs2(self, z): return z.real ** 2 + z.imag ** 2
    def sum(self, z, axes): return self.torch.sum(z, dim=axes)
    def cat(self, parts, axis): return self.torch.cat(parts, dim=axis)
    def ones(self, shape, complex_=False): return self.torch.ones(shape, dtype=self.cd if complex_ else self.rd, device=self.device)
    def eye(self, D): return self.torch.eye(D, dtype=self.cd, device=self.device)
    def max_norm(self, A): return float(A.detach().abs().sum(dim=-1).amax().item())

    def expm(self, A):
        if self.expm_kind == 'taylor': return _taylor_expm(self, A)
        return self.torch.linalg.matrix_exp(A)


def _taylor_expm(o, A, order=14):
    """Matrix exponential by scaling and squaring with a Taylor series (only matrix products: differentiable without any special support)."""
    nrm = max(o.max_norm(A), 1e-16)
    s = max(0, int(np.ceil(np.log2(nrm / 0.5))))
    A = A / (2.0 ** s)
    I = o.eye(A.shape[-1])
    E = I
    for k in range(order, 0, -1):
        E = I + (A @ E) / k
    for _ in range(s):
        E = E @ E
    return E


def make_ops(backend='torch', torch_device=None, dtype='float64', expm='auto'):
    if backend == 'numpy': return _NumpyOps(dtype, expm)
    if backend == 'torch': return _TorchOps(torch_device, dtype, expm)
    raise ValueError("backend must be 'torch' or 'numpy'")


# ================================================================================================ the batched ansatz
class BatchedThreeLevel:
    """Batched circuits of a :class:`ThreeLevelSidebandAnsatz` (parameter arrays of shape ``(B, 4 * depth)`` in the parametrization of the ansatz).

    Parameters
    ----------
    ansatz : ThreeLevelSidebandAnsatz
        provides the device, the cutoff and the reparametrization (``theta_bounds``, ``delta_max``, ``delta_range``).
    backend : 'torch' (default) or 'numpy'
    torch_device : e.g. ``'cuda'``, ``'cuda:1'``, ``'cpu'``; default: CUDA if available, else CPU.
    dtype : 'float64' (default) or 'float32' (complex64 matrices: faster on GPUs, round-off ~1e-6).
    expm : 'auto' / 'builtin' (``torch.linalg.matrix_exp``) or 'taylor' (scaling and squaring with matrix products: needs no autograd support
        of ``matrix_exp``, uses more memory).
    """

    def __init__(self, ansatz, backend='torch', torch_device=None, dtype='float64', expm='auto'):
        self.A = ansatz
        self.ops = o = make_ops(backend, torch_device, dtype, expm)
        c = ansatz._c
        self.L, self.M, self.D = ansatz.cutoff, ansatz.M, 3 * ansatz.M
        self.H_ge0, self.A_ge, self.A_ge_d = o.const(c['H_ge0']), o.const(c['A_ge']), o.const(c['A_ge_d'])
        self.Hsb0, self.Pf, self.Bop, self.Bop_d = o.const(c['Hsb0']), o.const(c['Pf']), o.const(c['B']), o.const(c['B_d'])
        self.Uef = o.const(ansatz._Uef)                        # constant EF pi pulse (with the legacy phase if the device has it)
        self.eye = o.eye(self.D)
        self.Lam0 = float(c['Lam0'])

    # ---------------------------------------------------------------------------------------- parametrization
    def physical(self, X, depth):
        """Physical controls ``(theta, phi_q, phi_SB, delta)``, each of shape (B, depth), from the parameters (the reparametrization of the ansatz)."""
        o, A = self.ops, self.A
        R = X.reshape(X.shape[0], depth, 4)
        th, pq, ps, dl = R[..., 0], R[..., 1], R[..., 2], R[..., 3]
        if A.theta_bounds is not None:
            lo, hi = A.theta_bounds; th = lo + (hi - lo) * o.sigmoid(th)
        if A.delta_max is not None:
            dl = A.delta_max * o.tanh(dl)
        if A.delta_range is not None:
            lo, hi = A.delta_range; dl = lo + (hi - lo) * o.sigmoid(dl)
        return th, pq, ps, dl

    # ---------------------------------------------------------------------------------------- pulses
    def _ge(self, th, phi):
        o, dev = self.ops, self.A.device
        E = o.expi(phi)[:, None, None]
        amp = o.cplx(0.5 * dev.om_ge * th / np.pi)[:, None, None]
        H = self.H_ge0 + amp * (E * self.A_ge + o.conj(E) * self.A_ge_d)
        return o.expm((-1j * TWO_PI * dev.t_ge) * H)

    def _sb(self, phi, dl):
        o, dev = self.ops, self.A.device
        Bn, M = phi.shape[0], self.M
        E = o.expi(phi)[:, None, None]
        t = 1.0 / (2.0 * o.sqrt(self.L * dev.eps ** 2 + (dl / 2.0) ** 2))                      # (B,)
        H = self.Hsb0 + o.cplx(dl + self.Lam0)[:, None, None] * self.Pf + dev.eps * (E * self.Bop + o.conj(E) * self.Bop_d)
        U = o.expm((-1j * o.cplx(TWO_PI * t))[:, None, None] * H)                           # exp(-i 2 pi t H)
        if dev.keep_dynamical_phase:                                                          # dispersive frame: phase exp(+i 2 pi (delta + Lam0) t) on the |f> rows
            ph = o.expi(TWO_PI * (dl + self.Lam0) * t)
            F = o.cat([o.ones((Bn, 2 * M), True), ph[:, None] * o.ones((1, M), True)], 1)
            U = F[:, :, None] * U
        return U

    # ---------------------------------------------------------------------------------------- circuits and losses
    def circuit(self, X, depth):
        """Full circuits on the simulated space, shape (B, 3(L+1), 3(L+1)): the batched ``ansatz.circuit_matrix``.

        The pulses of all layers of all starts are exponentiated together (two batched matrix exponentials, ``B * depth`` matrices each, instead of
        ``2 * depth`` small calls), which matters on a GPU where every small call costs a kernel launch; the layers are then multiplied."""
        th, pq, ps, dl = self.physical(X, depth)
        Bn, D = X.shape[0], self.D
        Ug = self._ge(th.reshape(-1), pq.reshape(-1)).reshape(Bn, depth, D, D)
        Us = self._sb(ps.reshape(-1), dl.reshape(-1)).reshape(Bn, depth, D, D)
        blk = (Us @ self.Uef) @ (Ug @ self.Uef)                       # SB . EF . GE . EF of every layer, shape (B, depth, D, D)
        U = blk[:, 0]
        for j in range(1, depth):
            U = blk[:, j] @ U
        return U

    def ground_block(self, X, depth):
        """Qubit-ground blocks, shape (B, L, L)."""
        L = self.L
        return self.circuit(X, depth)[:, :L, :L]

    def unitary_loss(self, X, depth, V, phase_invariant=True):
        """Per-start loss of ``ansatz.unitary_loss_and_grad`` (shape (B,))."""
        o, L = self.ops, self.L
        G = self.ground_block(X, depth)
        Vc = o.const(np.asarray(V, complex))[None]
        if phase_invariant:
            T = o.sum(o.conj(Vc) * G, (-2, -1))                                              # Tr(V^dagger G)
            aT = o.sqrt(o.abs2(T) + 1e-30)                                                   # |T| with a gradient that is finite at T = 0
            return (L + o.sum(o.abs2(G), (-2, -1)) - 2 * aT) / L ** 2
        return o.sum(o.abs2(Vc - G), (-2, -1)) / L ** 2

    def state_loss(self, X, depth, psi):
        """Per-start loss ``1 - |<psi| U |g,0>|^2`` of ``ansatz.state_loss_and_grad`` (shape (B,))."""
        o = self.ops
        G = self.ground_block(X, depth)
        p = o.const(np.asarray(psi, complex).ravel())[None, :]
        amp = o.sum(o.conj(p) * G[:, :, 0], (-1,))
        return 1.0 - o.abs2(amp)

    def loss(self, kind, target, X, depth, phase_invariant=True):
        if kind == 'unitary': return self.unitary_loss(X, depth, target, phase_invariant)
        if kind == 'state': return self.state_loss(X, depth, target)
        raise ValueError("kind must be 'unitary' or 'state'")

    # ---------------------------------------------------------------------------------------- training (PyTorch)
    def train(self, kind, target, depth, num_starts=64, epochs=1500, lr=0.02, decay_steps=500, decay_rate=0.5, threshold=1e-10,
              seed=None, phase_invariant=True, X0=None, verbose=0, check_every=10):
        """Adam on ``num_starts`` random starts in parallel (the starts are independent: the sum of the losses is minimized and Adam is
        elementwise).  Returns ``(X, losses, history)``: the final parameters (num_starts, 4 depth) and losses as NumPy arrays, and the
        best loss every ``check_every`` epochs.  Stops early when the best loss is below ``threshold``."""
        o = self.ops
        if o.name != 'torch': raise RuntimeError("training needs the torch backend (use backend='torch')")
        torch = o.torch
        if X0 is None:
            rng = np.random.default_rng(seed)
            X0 = np.stack([self.A.initial_guess(depth, rng) for _ in range(num_starts)])
        X = torch.tensor(np.asarray(X0, float), dtype=o.rd, device=o.device, requires_grad=True)
        opt = torch.optim.Adam([X], lr=lr)
        sched = torch.optim.lr_scheduler.StepLR(opt, step_size=decay_steps, gamma=decay_rate) if decay_steps else None
        tgt = np.asarray(target, complex)
        history = []
        for ep in range(epochs):
            opt.zero_grad()
            try:
                l = self.loss(kind, tgt, X, depth, phase_invariant)
                l.sum().backward()
            except RuntimeError as err:                    # an old PyTorch without autograd for the complex matrix_exp: use matrix products instead
                if ep > 0 or o.expm_kind == 'taylor': raise
                import warnings
                warnings.warn("torch.linalg.matrix_exp could not be differentiated (%s); using expm='taylor'" % str(err).splitlines()[0])
                o.expm_kind = 'taylor'; opt.zero_grad()
                l = self.loss(kind, tgt, X, depth, phase_invariant)
                l.sum().backward()
            opt.step()
            if sched is not None: sched.step()
            if ep % check_every == 0 or ep == epochs - 1:
                m = float(l.detach().min().item()); history.append(m)
                if verbose and (ep % (10 * check_every) == 0): print('epoch %d: best loss %.3e' % (ep, m))
                if m < threshold: break
        with torch.no_grad():
            final = self.loss(kind, tgt, X, depth, phase_invariant)
        return X.detach().cpu().numpy(), final.detach().cpu().numpy(), history
