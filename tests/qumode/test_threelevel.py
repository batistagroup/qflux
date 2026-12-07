import sys, os
import numpy as np
import pytest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from qflux.qumode import Qumode, SidebandAnsatz, ThreeLevelDevice, ThreeLevelSidebandAnsatz, make_ansatz


def _fd(f, x, h=1e-6):
    g = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = h; g[i] = (f(x + e) - f(x - e)) / (2 * h)
    return g


def test_registry_and_accessors():
    A = make_ansatz('sideband3', 5)
    assert isinstance(A, ThreeLevelSidebandAnsatz) and A.n_params(7) == 28 and A.M == 6
    assert isinstance(Qumode(5).sideband3_ansatz(ThreeLevelDevice.ideal()), ThreeLevelSidebandAnsatz)
    try:
        make_ansatz('nonsense', 5); raise AssertionError('unknown ansatz name should raise')
    except ValueError:
        pass


def test_closure_and_unitarity_for_any_detuning():
    A = ThreeLevelSidebandAnsatz(6); rng = np.random.default_rng(0)
    x = A.initial_guess(8, rng); x[3::4] = rng.uniform(-2, 2, 8)
    assert A.closure_error(x, 8) < 1e-12                       # the control subspace is closed although the sideband is detuned
    for dl in (0.0, 0.3, -1.1, 2.0): assert abs(A.boundary_return(0.4, dl) - 1) < 1e-12
    U = A.circuit_matrix(x, 8); assert np.linalg.norm(U.conj().T @ U - np.eye(U.shape[0])) < 1e-12


def test_durations():
    A = ThreeLevelSidebandAnsatz(9); x = np.zeros(16)                  # 4 blocks, delta = 0: the head of the manuscript
    assert abs(A.duration(x, 4) - 1.8) < 5e-3
    x = np.random.default_rng(1).uniform(-1, 1, 16)
    assert abs(A.duration(x, 4) - sum(t for _, t in A.pulse_list(x, 4))) < 1e-12


def test_ideal_device_matches_two_level_sideband():
    """With no dispersive/Stark shifts the sideband pulse equals the two-level V_s of SidebandAnsatz on {g, f}."""
    L = 5; A3 = ThreeLevelSidebandAnsatz(L, ThreeLevelDevice.ideal()); A2 = SidebandAnsatz(L)
    phi = 0.7
    U3 = A3.sb_pulse(phi, 0.0); idx = [A3.index(j, n) for j in (0, 2) for n in range(L)]
    U2 = A2.sideband(A2.closing_angle, phi + np.pi)                    # exp(-i x) = V_s with the phase shifted by pi
    assert np.abs(U3[np.ix_(idx, idx)] - U2).max() < 1e-12


def test_analytic_gradients_match_finite_differences():
    A = ThreeLevelSidebandAnsatz(5); rng = np.random.default_rng(2); depth = 4
    x = A.initial_guess(depth, rng); x[3::4] = rng.uniform(-1, 1, depth)
    psi = rng.normal(size=5) + 1j * rng.normal(size=5); psi /= np.linalg.norm(psi)
    V = np.linalg.qr(rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5)))[0]
    assert np.abs(A.state_loss_and_grad(x, depth, psi)[1] - _fd(lambda z: A.state_loss_and_grad(z, depth, psi)[0], x)).max() < 1e-7
    for pi in (True, False):
        g = A.unitary_loss_and_grad(x, depth, V, pi)[1]
        assert np.abs(g - _fd(lambda z: A.unitary_loss_and_grad(z, depth, V, pi)[0], x)).max() < 1e-7


def test_state_preparation_fock():
    q = Qumode(6)
    res = q.synthesize_state(q.fock(2), 'sideband3', 5, budget=400, restarts=4, seed=1)
    assert res.n_params == 20 and res.fidelity > 0.99 and res.ansatz.closure_error(res.params, res.depth) < 1e-10


def test_unitary_synthesis_shift_gate_with_global_phase_freedom():
    V = np.exp(0.9j) * Qumode.shift_gate(2)                            # a global phase must not matter
    res = Qumode(2).synthesize_unitary(V, 'sideband3', 4, budget=1500, restarts=4, seed=0)
    assert res.fidelity > 0.999 and res.n_params == 16
    strict = Qumode(2).synthesize_unitary(V, 'sideband3', 4, budget=300, restarts=1, seed=0, phase_invariant=False)
    assert strict.loss >= res.loss - 1e-9                              # the phase-sensitive loss cannot be lower than the invariant one


def test_noise_models_consistency():
    A = ThreeLevelSidebandAnsatz(4); rng = np.random.default_rng(3); depth = 3
    x = A.initial_guess(depth, rng); psi = rng.normal(size=4) + 0j; psi /= np.linalg.norm(psi)
    F0 = abs(np.vdot(psi, A.ground_block(x, depth)[:, 0])) ** 2
    assert abs(A.noisy_state_fidelity(x, depth, psi, 0.0) - F0) < 1e-10
    F1, F2 = A.noisy_state_fidelity(x, depth, psi, 1.0), A.noisy_state_fidelity(x, depth, psi, 20.0)
    assert F1 <= F0 + 1e-9 and F2 < F1
    D = 3 * A.M; r0 = np.zeros((D, D), complex); r0[0, 0] = 1
    assert abs(np.trace(A.evolve_density(x, depth, r0, 5.0)) - 1) < 1e-9
    # process fidelity at zero noise equals |Tr(V^dag U_gg)|^2 / L^2
    V = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
    Pf = A.noisy_process_fidelity(x, depth, V, 0.0)
    assert abs(Pf - abs(np.trace(V.conj().T @ A.ground_block(x, depth))) ** 2 / 16) < 1e-10


def test_threelevel_plots_smoke():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    q = Qumode(4)
    r1 = q.synthesize_state(q.fock(1), 'sideband3', 2, budget=20, restarts=1, seed=0)
    r2 = q.synthesize_unitary(Qumode.qft_gate(4), 'sideband3', 2, budget=20, seed=0)
    for r in (r1, r2): q.plot_synthesis(r); q.plot_sideband3_circuit(r)
    q.compare_synthesis([r1, r2]); plt.close('all')


def test_bounded_detuning_parametrization():
    A = ThreeLevelSidebandAnsatz(5, delta_max=2.0); rng = np.random.default_rng(4); depth = 4
    x = A.initial_guess(depth, rng); x[3::4] = rng.uniform(-4, 4, depth)           # unconstrained variables
    assert np.all(np.abs(A.controls(x, depth)[:, 3]) < 2.0)                         # physical detunings are bounded
    psi = rng.normal(size=5) + 0j; psi /= np.linalg.norm(psi)
    assert np.abs(A.state_loss_and_grad(x, depth, psi)[1] - _fd(lambda z: A.state_loss_and_grad(z, depth, psi)[0], x)).max() < 1e-7
    V = np.linalg.qr(rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5)))[0]
    assert np.abs(A.unitary_loss_and_grad(x, depth, V)[1] - _fd(lambda z: A.unitary_loss_and_grad(z, depth, V)[0], x)).max() < 1e-7
    assert A.closure_error(x, depth) < 1e-12
    q = Qumode(5); res = q.synthesize_state(q.fock(2), 'sideband3', 5, budget=300, restarts=3, seed=1, delta_max=2.0)
    assert np.all(np.abs(res.ansatz.controls(res.params, 5)[:, 3]) < 2.0) and res.fidelity > 0.98


def test_classifier_loss_gradient_probabilities_and_heisenberg():
    rng = np.random.default_rng(5); depth = 3
    for kw in (dict(), dict(delta_max=2.0, theta_bounds=(np.pi / 18, 2 * np.pi))):
        A = ThreeLevelSidebandAnsatz(5, **kw); x = A.initial_guess(depth, rng)
        psi = rng.normal(size=(6, 5)); psi /= np.linalg.norm(psi, axis=1, keepdims=True); y = (rng.random(6) > 0.5).astype(float)
        g = A.classifier_loss_and_grad(x, depth, psi, y)[1]
        assert np.abs(g - _fd(lambda z: A.classifier_loss_and_grad(z, depth, psi, y)[0], x)).max() < 1e-7
        U = A.circuit_matrix(x, depth); Pg = A.ground_projector(); v = np.zeros((6, 3 * A.M), complex); v[:, :5] = psi
        assert np.abs(np.real(np.einsum('bi,ij,bj->b', v.conj(), U.conj().T @ Pg @ U, v)) - A.classifier_probabilities(x, depth, psi)).max() < 1e-12
        for s in (0.0, 1.0):                                   # Heisenberg-picture observable == forward evolution
            O = A.heisenberg_observable(x, depth, scale=s)
            for b in range(2):
                out = A.evolve_density(x, depth, np.outer(v[b], v[b].conj()), s)
                assert abs(np.real(v[b].conj() @ O @ v[b]) - np.real(np.trace(Pg @ out))) < 1e-10


def test_theta_bounds_and_lindblad_generator():
    A = ThreeLevelSidebandAnsatz(4, delta_max=2.0, theta_bounds=(np.pi / 18, 2 * np.pi)); x = np.array([-30, 0.1, 0.2, 5.0, 30, 0.3, 0.4, -5.0])
    c = A.controls(x, 2)
    assert np.all(c[:, 0] > np.pi / 18 - 1e-9) and np.all(c[:, 0] < 2 * np.pi + 1e-9) and np.all(np.abs(c[:, 3]) < 2.0 + 1e-12)
    x0 = A.initial_guess(5, np.random.default_rng(0)); assert np.all(np.abs(x0[0::4]) <= 1) and np.all(np.abs(x0[3::4]) <= 0.2)
    from scipy.sparse.linalg import expm_multiply
    D = 3 * A.M; Lg = A.lindblad_generator(np.zeros((D, D)), 1.0)
    r0 = np.zeros((D, D), complex); r0[A.index(1, 0), A.index(1, 0)] = 1                  # |e,0>: decays with T1,ge
    r = expm_multiply(Lg * 10.0, r0.reshape(-1)).reshape(D, D)
    assert abs(r[A.index(1, 0), A.index(1, 0)].real - np.exp(-10.0 / A.device.T1_ge)) < 1e-9
