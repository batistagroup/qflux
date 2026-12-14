"""State preparation and unitary synthesis by variational optimization."""
from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import minimize
from .ansatz import make_ansatz, SidebandAnsatz
from .threelevel import ThreeLevelSidebandAnsatz


@dataclass
class SynthesisResult:
    """Outcome of a synthesis run."""
    kind: str                    # 'state' or 'unitary'
    ansatz: object
    depth: int
    params: np.ndarray
    loss: float
    history: list
    target: np.ndarray
    method: str = 'BFGS'
    n_iter: int = 0
    extras: dict = field(default_factory=dict)

    @property
    def n_params(self): return len(self.params)
    @property
    def cutoff(self): return self.ansatz.cutoff

    def block(self):
        """L x L matrix implemented by the optimized circuit (qubit-ground block)."""
        return self.ansatz.ground_block(self.params, self.depth)

    def prepared_state(self):
        """The qumode state produced from the vacuum (first column of the block)."""
        return self.block()[:, 0]

    @property
    def fidelity(self):
        """State fidelity |<target|prepared>|^2 (state) or the gate fidelity |Tr(V^dagger U)|/L (unitary)."""
        if self.kind == 'state':
            return float(abs(np.vdot(self.target, self.prepared_state())) ** 2)
        return float(abs(np.trace(self.target.conj().T @ self.block())) / self.cutoff)

    def __repr__(self):
        return (f"SynthesisResult({self.kind}, {self.ansatz.name}, depth={self.depth}, params={self.n_params}, "
                f"loss={self.loss:.3e}, fidelity={self.fidelity:.6f})")


def _optimize(loss, x0, budget, method, threshold, verbose, loss_and_grad=None):
    history = [float(loss(x0))]
    count = {'n': 0}

    def callback(xk):
        count['n'] += 1
        history.append(float(loss(xk)))
        if verbose > 1 and count['n'] % 50 == 0: print(f"  iteration {count['n']:4d}: loss = {history[-1]:.3e}")
        if history[-1] < threshold: raise StopIteration

    if loss_and_grad is not None:                    # exact gradients (sideband ansatz)
        opts = {'maxiter': budget, 'gtol': 1e-13} if method == 'BFGS' else {'maxiter': budget, 'gtol': 1e-13, 'ftol': 1e-16}
        res = minimize(loss_and_grad, x0, method=method, jac=True, callback=callback, options=opts)
    else:
        res = minimize(loss, x0, method=method, jac='3-point' if method in ('BFGS', 'L-BFGS-B', 'CG') else None,
                       callback=callback, options={'maxiter': budget})
    if verbose: print(f"{method}: {count['n']} iterations, final loss {float(loss(res.x)):.3e}")
    return res.x, history, count['n']


_TRAIN_KEYS = ('epochs', 'lr', 'decay_steps', 'decay_rate', 'threshold_diff', 'num_starts', 'torch_device', 'dtype', 'expm', 'polish', 'polish_budget', 'polish_top', 'check_every', 'X0')


def synthesize_state(target, ansatz='ecd-rot', depth=8, budget=500, method='BFGS', threshold=1e-12,
                     restarts=3, seed=None, verbose=0, gradient='fd', **ansatz_kwargs):
    """Find ``depth`` blocks that map the vacuum (qubit in |0>) onto the target qumode state: minimizes 1 - |<target|U|0,0>|^2.
    If a run stalls above 1e-8 it is repeated from a new random start (up to ``restarts`` runs, default 3); the best run is returned.  Defaults: ``budget=500`` iterations.
    With ``ansatz='sideband3'`` the options of the three-level ansatz are keywords: ``device=``, ``delta_range`` ('auto' for the one-sided window of the resonances,
    recommended for a device; the default None leaves the detuning unconstrained), ``delta_max`` and ``theta_bounds``."""
    psi = np.asarray(target.full() if hasattr(target, 'full') else target, dtype=complex).ravel()
    psi = psi / np.linalg.norm(psi)
    train_kwargs = {k: ansatz_kwargs.pop(k) for k in list(ansatz_kwargs) if k in _TRAIN_KEYS}
    A = make_ansatz(ansatz, len(psi), **ansatz_kwargs)
    if method.lower() == 'adam':                                                       # batched PyTorch training of the three-level ansatz
        if not isinstance(A, ThreeLevelSidebandAnsatz): raise ValueError("method='adam' for states is only implemented for the three-level sideband ansatz")
        x, hist, extras = A.train_torch(psi, depth, kind='state', threshold=threshold, seed=seed, verbose=bool(verbose), **train_kwargs)
        return SynthesisResult('state', A, depth, x, extras['loss'], hist, psi, 'adam', len(hist), extras=extras)
    loss = lambda x: 1.0 - abs(np.vdot(psi, A.ground_block(x, depth)[:, 0])) ** 2
    lag = None
    if hasattr(A, 'state_loss_and_grad'):                 # three-level sideband: analytic gradients
        lag = lambda x: A.state_loss_and_grad(x, depth, psi)
    elif gradient == 'exact' and hasattr(A, 'block_trace_grad'):
        from .gradients import state_infidelity_and_grad
        lag = lambda x: state_infidelity_and_grad(A, x, depth, psi)
    best = None
    for k in range(restarts):
        rng = np.random.default_rng(None if seed is None else seed + k)
        x, hist, nit = _optimize(loss, A.initial_guess(depth, rng), budget, method, threshold, verbose, lag)
        l = float(loss(x))
        if best is None or l < best[0]: best = (l, x, hist, nit)
        if best[0] < 1e-8: break
    return SynthesisResult('state', A, depth, best[1], best[0], best[2], psi, method, best[3])


def synthesize_unitary(target, ansatz='snap-disp', depth=8, budget=200, method='BFGS', threshold=1e-12,
                       restarts=1, seed=None, verbose=0, gradient='fd', **ansatz_kwargs):
    """Find ``depth`` blocks whose qubit-ground block reproduces the L x L target unitary: minimizes
    (1/L^2) sum |V_nm - U_nm|^2.  With ``ansatz='sideband3'`` (three-level transmon, ``device=`` selects the calibration) the loss is, by default, insensitive to a
    global phase, (1/L^2) min_phi ||V - e^{i phi} U||^2; pass ``phase_invariant=False`` for the plain Frobenius distance.  The options of the three-level ansatz are passed as keywords: ``delta_range`` ('auto' = the one-sided window [chi_f (L - 1), 0] that contains every sideband
    resonance, recommended for a device; (lo, hi) for your own window; None, the default, leaves the detuning unconstrained), ``delta_max`` (symmetric window, only to
    reproduce the classification manuscript) and ``theta_bounds``; the EF pulse strength and the dynamical phase of |f> belong to the ``device``.  Defaults: ``budget=200``
    BFGS iterations and one start per call (``restarts=1``).  With ``ansatz='sideband'`` and ``method='adam'`` the angles are trained with PyTorch
    (Adam with a step-decay learning rate; extra keyword arguments ``epochs``, ``lr``, ... are passed on). The sideband ansatz
    uses exact (analytic) gradients also with the default SciPy methods."""
    V = np.asarray(target.full() if hasattr(target, 'full') else target, dtype=complex)
    L = V.shape[0]
    train_kwargs = {k: ansatz_kwargs.pop(k) for k in list(ansatz_kwargs) if k in _TRAIN_KEYS}
    phase_invariant = ansatz_kwargs.pop('phase_invariant', True)       # only used by the three-level ansatz
    A = make_ansatz(ansatz, L, **ansatz_kwargs)
    if method.lower() == 'adam' and isinstance(A, ThreeLevelSidebandAnsatz):           # batched PyTorch training (GPU), exact-gradient polish
        x, hist, extras = A.train_torch(V, depth, kind='unitary', threshold=threshold, seed=seed, verbose=bool(verbose), phase_invariant=phase_invariant, **train_kwargs)
        return SynthesisResult('unitary', A, depth, x, extras['loss'], hist, V, 'adam', len(hist), extras=extras)
    if method.lower() == 'adam':
        if not isinstance(A, SidebandAnsatz): raise ValueError("method='adam' (PyTorch) is only implemented for the sideband and the three-level sideband ansatz")
        x, hist = A.train_torch(V, depth, threshold=threshold, seed=seed, verbose=bool(verbose), **train_kwargs)
        return SynthesisResult('unitary', A, depth, x, float(hist[-1]), hist, V, 'adam', len(hist))
    loss = lambda x: np.sum(np.abs(V - A.ground_block(x, depth)) ** 2) / L ** 2
    lag = (lambda x: A.loss_and_grad(x, depth, V)) if isinstance(A, SidebandAnsatz) else None
    if hasattr(A, 'unitary_loss_and_grad'):               # three-level sideband: analytic gradients, global phase optional
        lag = lambda x: A.unitary_loss_and_grad(x, depth, V, phase_invariant)
        loss = lambda x: lag(x)[0]
    if lag is None and gradient == 'exact' and hasattr(A, 'block_trace_grad'):
        from .gradients import unitary_loss_and_grad
        lag = lambda x: unitary_loss_and_grad(A, x, depth, V)
    best = None
    for k in range(restarts):
        rng = np.random.default_rng(None if seed is None else seed + k)
        x, hist, nit = _optimize(loss, A.initial_guess(depth, rng), budget, method, threshold, verbose, lag)
        l = float(loss(x))
        if best is None or l < best[0]: best = (l, x, hist, nit)
    return SynthesisResult('unitary', A, depth, best[1], best[0], best[2], V, method, best[3])


def variational_optimize(build_state, cost, x0, method='BFGS', budget=100, threshold=0.0, verbose=0):
    """Generic variational loop for circuits made of native gates.

    ``build_state(x)`` returns the output state (e.g. ``circuit.run(psi0)`` of a circuit built from the parameters ``x``);
    ``cost(state)`` returns the scalar to minimize.  Returns (x_opt, cost_history).  Used for the coherent-state and
    Hong-Ou-Mandel examples (see ``Qumode.fit_coherent_state`` and ``Qumode.maximize_hom``)."""
    f = lambda x: float(cost(build_state(x)))
    x, hist, _ = _optimize(f, np.asarray(x0, float), budget, method, threshold, verbose)
    return x, hist
