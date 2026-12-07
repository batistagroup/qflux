"""State preparation and unitary synthesis by variational optimization."""
from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import minimize
from .ansatz import make_ansatz, SidebandAnsatz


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


def _optimize(loss, x0, budget, method, threshold, verbose, fg=None):
    """Minimize ``loss`` (finite-difference gradients) or, when ``fg(x) -> (loss, grad)`` is given, use analytic gradients."""
    history = [float(loss(x0))]
    count = {'n': 0}
    cache = {}

    if fg is not None:
        def fun(x):                                   # scipy calls fun at trial points; remember the last few for the callback
            key = np.asarray(x, float).tobytes()
            if key not in cache:
                if len(cache) > 8: cache.clear()
                cache[key] = fg(x)
            return cache[key]
        history = [float(fun(x0)[0])]

    def callback(xk):
        count['n'] += 1
        history.append(float(fun(xk)[0]) if fg is not None else float(loss(xk)))
        if verbose > 1 and count['n'] % 50 == 0: print(f"  iteration {count['n']:4d}: loss = {history[-1]:.3e}")
        if history[-1] < threshold: raise StopIteration

    if fg is not None:
        opts = {'maxiter': budget}
        if method == 'BFGS': opts['gtol'] = 1e-11                     # exact gradients: converge much tighter than the 1e-5 default
        elif method == 'L-BFGS-B': opts.update(ftol=1e-15, gtol=1e-11)
        res = minimize(lambda x: fun(x)[0], x0, method=method, jac=lambda x: fun(x)[1], callback=callback, options=opts)
    else:
        res = minimize(loss, x0, method=method, jac='3-point' if method in ('BFGS', 'L-BFGS-B', 'CG') else None,
                       callback=callback, options={'maxiter': budget})
    if verbose: print(f"{method}: {count['n']} iterations, final loss {float(loss(res.x)):.3e}")
    return res.x, history, count['n']


def synthesize_state(target, ansatz='ecd-rot', depth=8, budget=500, method='BFGS', threshold=1e-12,
                     restarts=3, seed=None, verbose=0, **ansatz_kwargs):
    """Find ``depth`` blocks that map the vacuum (qubit in |0>) onto the target qumode state: minimizes 1 - |<target|U|0,0>|^2.
    If a run stalls above 1e-8 it is repeated from a new random start (up to ``restarts`` runs); the best run is returned.
    ``ansatz`` may be 'ecd-rot', 'snap-disp', 'sideband' (two-level) or 'sideband3' (three-level transmon; pass ``device=`` to
    choose a :class:`ThreeLevelDevice`), which is optimized with analytic gradients."""
    psi = np.asarray(target.full() if hasattr(target, 'full') else target, dtype=complex).ravel()
    psi = psi / np.linalg.norm(psi)
    A = make_ansatz(ansatz, len(psi), **ansatz_kwargs)
    loss = lambda x: 1.0 - abs(np.vdot(psi, A.ground_block(x, depth)[:, 0])) ** 2
    fg = (lambda x: A.state_loss_and_grad(x, depth, psi)) if hasattr(A, 'state_loss_and_grad') else None   # analytic gradients (sideband3)
    best = None
    for k in range(restarts):
        rng = np.random.default_rng(None if seed is None else seed + k)
        x, hist, nit = _optimize(loss, A.initial_guess(depth, rng), budget, method, threshold, verbose, fg)
        l = float(loss(x))
        if best is None or l < best[0]: best = (l, x, hist, nit)
        if best[0] < 1e-8: break
    return SynthesisResult('state', A, depth, best[1], best[0], best[2], psi, method, best[3])


def synthesize_unitary(target, ansatz='snap-disp', depth=8, budget=200, method='BFGS', threshold=1e-12,
                       restarts=1, seed=None, verbose=0, **ansatz_kwargs):
    """Find ``depth`` blocks whose qubit-ground block reproduces the L x L target unitary: minimizes
    (1/L^2) sum |V_nm - U_nm|^2.  With ``ansatz='sideband'`` and ``method='adam'`` the angles are trained with PyTorch
    (Adam with a step-decay learning rate; extra keyword arguments ``epochs``, ``lr``, ... are passed on).  With
    ``ansatz='sideband3'`` (three-level transmon, ``device=`` selects the calibration) the loss is, by default, insensitive to a
    global phase, (1/L^2) min_phi ||V - e^{i phi} U||^2; pass ``phase_invariant=False`` for the plain Frobenius distance."""
    V = np.asarray(target.full() if hasattr(target, 'full') else target, dtype=complex)
    L = V.shape[0]
    train_kwargs = {k: ansatz_kwargs.pop(k) for k in list(ansatz_kwargs) if k in ('epochs', 'lr', 'decay_steps', 'decay_rate', 'threshold_diff')}
    phase_invariant = ansatz_kwargs.pop('phase_invariant', True)       # only used by the three-level ansatz
    A = make_ansatz(ansatz, L, **ansatz_kwargs)
    if method.lower() == 'adam':
        if not isinstance(A, SidebandAnsatz): raise ValueError("method='adam' (PyTorch) is only implemented for the sideband ansatz")
        x, hist = A.train_torch(V, depth, threshold=threshold, seed=seed, verbose=bool(verbose), **train_kwargs)
        return SynthesisResult('unitary', A, depth, x, float(hist[-1]), hist, V, 'adam', len(hist))
    if hasattr(A, 'unitary_loss_and_grad'):               # three-level sideband: analytic gradients, global phase optional
        fg = lambda x: A.unitary_loss_and_grad(x, depth, V, phase_invariant)
        loss = lambda x: fg(x)[0]
    else:
        fg = None
        loss = lambda x: np.sum(np.abs(V - A.ground_block(x, depth)) ** 2) / L ** 2
    best = None
    for k in range(restarts):
        rng = np.random.default_rng(None if seed is None else seed + k)
        x, hist, nit = _optimize(loss, A.initial_guess(depth, rng), budget, method, threshold, verbose, fg)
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
