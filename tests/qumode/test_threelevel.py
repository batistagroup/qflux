import sys, os
import numpy as np
import pytest
from qflux.qumode import Qumode, SidebandAnsatz, ThreeLevelDevice, ThreeLevelSidebandAnsatz, make_ansatz
import scipy.linalg as sla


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
    dev = ThreeLevelDevice(); A = ThreeLevelSidebandAnsatz(9); x = np.zeros(16)       # 4 blocks, delta = 0: the head of the manuscript
    assert abs(A.duration(x, 4) - 4 * (2 * dev.t_ef + dev.t_ge + A.t_sb(0.0))) < 1e-12
    M = ThreeLevelSidebandAnsatz(9, ThreeLevelDevice.manuscript())
    assert abs(M.duration(x, 4) - 1.8) < 5e-3                                          # the 1.8 us of the manuscript (EF as long as GE)
    x = np.random.default_rng(1).uniform(-1, 1, 16)
    assert abs(A.duration(x, 4) - sum(t for _, t in A.pulse_list(x, 4))) < 1e-12
    assert abs(M.duration(x, 4) - sum(t for _, t in M.pulse_list(x, 4))) < 1e-12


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


# =========================================================================================== the three review points
def _hand_layer(dev, d, M, theta, phi_q, phi_sb, delta, keep_phase):
    """One block written out from the Hamiltonians (the model of the sideband QML tutorial), without using the module's pulses.  The sideband is the
    propagator in the frame of the drive; with ``keep_phase`` it is multiplied by exp(+i 2 pi Lam t_SB) on the |f> rows (dispersive frame)."""
    a = np.diag(np.sqrt(np.arange(1, M)), 1).astype(complex); I3, Im = np.eye(3), np.eye(M)
    op = lambda j, k: np.kron(np.outer(I3[j], I3[k]), Im).astype(complex)
    chi, st = [0.0, dev.chi_e, dev.chi_f], [0.0, dev.stark_e, dev.stark_f]
    Hchi = sum(chi[j] * op(j, j) @ np.kron(np.eye(3), a.conj().T @ a) for j in range(3))
    expm = lambda H, t: sla.expm(-2j * np.pi * H * t)
    U_ef = expm(Hchi + 0.5 * dev.om_ef * (op(2, 1) + op(1, 2)), 1 / (2 * dev.om_ef))
    G = np.exp(1j * phi_q) * op(1, 0)
    U_ge = expm(Hchi + 0.5 * dev.om_ge * (theta / np.pi) * (G + G.conj().T), 1 / (2 * dev.om_ge))
    B = np.exp(1j * phi_sb) * np.kron(np.outer(I3[2], I3[0]), a)
    Lam = delta - chi[2] * (d - 1) - st[2]
    Hsb = Hchi + sum(st[j] * op(j, j) for j in range(3)) + Lam * op(2, 2) + dev.eps * (B + B.conj().T)
    t = 1 / (2 * np.sqrt(d * dev.eps ** 2 + (delta / 2) ** 2))
    U_sb = expm(Hsb, t)
    if keep_phase:
        F = np.ones(3 * M, complex); F[2 * M:] = np.exp(2j * np.pi * Lam * t); U_sb = F[:, None] * U_sb
    return U_sb @ U_ef @ U_ge @ U_ef


def test_ef_pulse_is_sqrt2_stronger_by_default():
    dev = ThreeLevelDevice()
    assert abs(dev.om_ef - np.sqrt(2) * dev.om_ge) < 1e-12 and abs(dev.t_ef - dev.t_ge / np.sqrt(2)) < 1e-15
    old = ThreeLevelDevice.manuscript()
    assert old.om_ef == old.om_ge and old.keep_dynamical_phase is False and ThreeLevelDevice(om_ef=6.70656).om_ef == 6.70656
    assert dev.with_(om_ge=5.0).om_ef == dev.om_ef                                      # an entry that is set is kept by with_
    for bad in (dict(om_ge=0.0), dict(om_ef=-1.0), dict(eps=0.0)):
        try: ThreeLevelDevice(**bad); raise AssertionError('invalid device accepted')
        except ValueError: pass
    A = ThreeLevelSidebandAnsatz(5, dev); M = A.M
    (H_ef, t_ef), (H_ge, t_ge) = A.pulse_list(np.array([np.pi, 0, 0, 0.0]), 1)[:2]
    assert abs(abs(H_ef[M, 2 * M]) / abs(H_ge[0, M]) - np.sqrt(2)) < 1e-12 and abs(t_ge / t_ef - np.sqrt(2)) < 1e-12
    U = A.ef_pulse(); assert abs(abs(U[A.index(2, 0), A.index(1, 0)]) - 1) < 1e-12        # a pi pulse: complete e <-> f swap at n = 0


def test_manuscript_device_is_the_rotating_frame_model_of_0_5_0_and_default_has_the_phase():
    rng = np.random.default_rng(6); d, depth = 4, 3
    x = np.concatenate([[rng.uniform(0.5, 5), rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(-1.2, -0.1)] for _ in range(depth)])
    for dev, keep in ((ThreeLevelDevice.manuscript(), False), (ThreeLevelDevice(), True), (ThreeLevelDevice(keep_dynamical_phase=True, om_ef=6.70656), True)):
        A = ThreeLevelSidebandAnsatz(d, dev); ref = np.eye(3 * A.M, dtype=complex)
        for j in range(depth): ref = _hand_layer(dev, d, A.M, *x[4 * j:4 * j + 4], keep) @ ref
        assert np.abs(A.circuit_matrix(x, depth) - ref).max() < 1e-12


def test_dynamical_phase_against_time_domain_lab_frame_integration():
    """Independent check of the frame phase: integrate the Schroedinger equation of the dispersive-frame Hamiltonian with the sideband
    drive oscillating at the drive frequency, H(t) = H_free + eps (exp(+i 2 pi Lam t) B + h.c.), and compare with sb_pulse."""
    A = ThreeLevelSidebandAnsatz(3); c = A._c; eps, delta, phi = A.device.eps, -0.7, 0.9
    t_sb = float(A.t_sb(delta)); Lam = delta + c['Lam0']; steps = 1500; dt = t_sb / steps
    B = np.exp(1j * phi) * c['B']; U = np.eye(3 * A.M, dtype=complex)
    for k in range(steps):
        tt = (k + 0.5) * dt
        H = c['Hsb0'] + eps * (np.exp(2j * np.pi * Lam * tt) * B + np.exp(-2j * np.pi * Lam * tt) * B.conj().T)
        U = sla.expm(-2j * np.pi * dt * H) @ U
    assert np.abs(U - A.sb_pulse(phi, delta)).max() < 2e-4                              # midpoint rule, error ~ 1/steps^2 (5e-5 at 1500 steps, 1e-5 at 3200)
    A0 = ThreeLevelSidebandAnsatz(3, ThreeLevelDevice(keep_dynamical_phase=False))
    assert np.abs(U - A0.sb_pulse(phi, delta)).max() > 0.1                              # without the phase the lab-frame pulse is not reproduced


def test_dynamical_phase_value_and_flag():
    A, A0 = ThreeLevelSidebandAnsatz(5), ThreeLevelSidebandAnsatz(5, ThreeLevelDevice(keep_dynamical_phase=False)); dev, L = A.device, 5
    delta = -0.8
    omega_d = dev.stark_f + dev.chi_f * (L - 1) - delta
    assert abs(A.dynamical_phase(delta) - 2 * np.pi * omega_d * A.t_sb(delta)) < 1e-12
    U, U0 = A.sb_pulse(0.3, delta), A0.sb_pulse(0.3, delta); f = slice(2 * A.M, 3 * A.M)
    assert np.abs(U[f] - np.exp(-1j * A.dynamical_phase(delta)) * U0[f]).max() < 1e-12 and np.abs(np.delete(U, np.s_[f], 0) - np.delete(U0, np.s_[f], 0)).max() < 1e-12
    assert abs(A.dynamical_phase(-0.9)) > 2 * np.pi * 2                                  # several turns for the nominal calibration
    assert A0._frame(delta) is None and abs(np.abs(A._frame(delta)) - 1).max() < 1e-15
    # the closure and the boundary return do not depend on the phase
    assert abs(A.boundary_return(0.4, delta) - 1) < 1e-12 and A.closure_error(np.array([1.0, 0.2, 0.3, delta] * 2), 2) < 1e-12
    # controls that need the phase do not transfer: trained with it, evaluated without it
    q = Qumode(3); res = q.synthesize_unitary(Qumode.shift_gate(3), 'sideband3', 6, budget=600, restarts=2, seed=3)
    F_with = res.fidelity; Bn = ThreeLevelSidebandAnsatz(3, ThreeLevelDevice(keep_dynamical_phase=False))
    F_without = abs(np.trace(Qumode.shift_gate(3).conj().T @ Bn.ground_block(res.params, 6)) / 3) ** 2
    assert F_with > 0.9 and F_without < 0.6 * F_with


def test_one_sided_detuning_window():
    for L in (3, 5, 9):
        A = ThreeLevelSidebandAnsatz(L, delta_range='auto'); chi_f = A.device.chi_f
        lo, hi = A.detuning_window(); res = A.resonant_detunings()
        assert abs(lo - chi_f * (L - 1)) < 1e-12 and hi == 0.0 and np.all(res >= lo - 1e-12) and np.all(res <= hi + 1e-12) and abs(res[0] - lo) < 1e-12 and res[-1] == 0.0
        M = A.M; Af = ThreeLevelSidebandAnsatz(L)                                    # the resonances are real resonances of the sideband Hamiltonian
        for i in range(L):
            H = Af.pulse_list(np.array([np.pi / 2, 0, 0, res[i]]), 1)[3][0]
            assert abs(H[2 * M + i, 2 * M + i].real - H[i + 1, i + 1].real) < 1e-12
        reach = lambda an: [an.controls(np.array([0, 0, 0, r]), 1)[0, 3] for r in (-40.0, 40.0)]
        r_lo, r_hi = reach(A); assert abs(r_lo - lo) < 1e-9 and abs(r_hi - hi) < 1e-9     # the whole window is reachable
    sym = ThreeLevelSidebandAnsatz(9, delta_max=2.0); res9 = sym.resonant_detunings()
    assert int(np.sum(np.abs(res9) < 2.0)) == 6 and np.all(np.abs(res9[:3]) > 2.0)          # +-2 MHz misses the doublets 0, 1, 2 at L = 9
    for bad in (dict(delta_range='nonsense'), dict(delta_range=(1.0, -1.0)), dict(delta_range='auto', delta_max=2.0)):
        try: ThreeLevelSidebandAnsatz(4, **bad); raise AssertionError('invalid window accepted')
        except ValueError: pass
    x0 = ThreeLevelSidebandAnsatz(5, delta_range='auto').initial_guess(6, np.random.default_rng(0)); assert np.all(np.abs(x0[3::4]) <= 1)


def test_gradients_with_one_sided_window_and_both_frames():
    rng = np.random.default_rng(8); depth = 3
    for dev in (ThreeLevelDevice(), ThreeLevelDevice.manuscript()):
        A = ThreeLevelSidebandAnsatz(4, dev, delta_range='auto', theta_bounds=(np.pi / 18, 2 * np.pi)); x = A.initial_guess(depth, rng)
        psi = rng.normal(size=4) + 1j * rng.normal(size=4); psi /= np.linalg.norm(psi)
        V = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
        P = rng.normal(size=(5, 4)); P /= np.linalg.norm(P, axis=1, keepdims=True); y = np.array([1., 0., 1., 0., 1.])
        for f in (lambda z: A.state_loss_and_grad(z, depth, psi), lambda z: A.unitary_loss_and_grad(z, depth, V), lambda z: A.classifier_loss_and_grad(z, depth, P, y)):
            assert np.abs(f(x)[1] - _fd(lambda z: f(z)[0], x)).max() < 1e-7
        assert A.closure_error(x, depth) < 1e-12


def test_synthesis_with_the_one_sided_window():
    q = Qumode(5); res = q.synthesize_state(q.fock(2), 'sideband3', 5, budget=300, restarts=3, seed=1, delta_range='auto')
    lo, hi = res.ansatz.detuning_window(); dl = res.ansatz.controls(res.params, 5)[:, 3]
    assert np.all(dl >= lo - 1e-12) and np.all(dl <= hi + 1e-12) and res.fidelity > 0.98
    assert isinstance(Qumode(4).sideband3_ansatz(delta_range='auto', theta_bounds=(0.1, 6.0)), ThreeLevelSidebandAnsatz)


def test_lindblad_paths_contain_the_frame_phase():
    rng = np.random.default_rng(9); depth = 2
    for dev in (ThreeLevelDevice(), ThreeLevelDevice.manuscript()):
        A = ThreeLevelSidebandAnsatz(3, dev); x = A.initial_guess(depth, rng); x[3::4] = [-0.8, -0.3]; D = 3 * A.M
        psi = np.zeros(D, complex); psi[:3] = rng.normal(size=3) + 1j * rng.normal(size=3); psi /= np.linalg.norm(psi)
        U = A.circuit_matrix(x, depth); out = A.evolve_density(x, depth, np.outer(psi, psi.conj()), 0.0)
        assert np.abs(out - np.outer(U @ psi, (U @ psi).conj())).max() < 1e-10               # zero noise: the Lindblad evolution is the unitary one
        O = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)); O = O + O.conj().T
        assert abs(np.trace(O @ out) - psi.conj() @ A.heisenberg_observable(x, depth, O, 0.0) @ psi) < 1e-9
        assert len(A.pulse_steps(x, depth)) == 4 * depth and (A.pulse_steps(x, depth)[3][2] is None) == (not dev.keep_dynamical_phase)


# =========================================================================================== legacy EF phase (first release of the JC-control code)
_JC_CAL = dict(eps=0.7699611115611255, chi_e=-0.19878036671960797, chi_f=-0.38271723554952297, stark_f=-13.715578950465964,
               stark_e=-13.715578950465964 / 2, om_ge=2 * (1 / 16 / 0.023251488095238096))        # example calibration of the JC-control code


def _from_jc(th, ph, sp, dl):
    """Controls in the conventions of the JC-control code -> parameter vector of the ansatz (detuning of opposite sign, shifted phases)."""
    x = np.empty(4 * len(th)); x[0::4], x[1::4], x[2::4], x[3::4] = th, np.pi / 2 - np.asarray(ph), -np.asarray(sp), -np.asarray(dl)
    return x


def test_legacy_ef_phase_is_a_diagonal_phase_after_the_ef_pulse():
    for bad in ('other', ''):
        try: ThreeLevelDevice(ef_phase=bad); raise AssertionError('invalid ef_phase accepted')
        except ValueError: pass
    try: ThreeLevelDevice(ef_phase='legacy', carrier_offres=True); raise AssertionError('legacy with off-resonant carriers accepted')
    except ValueError: pass
    dev, old = ThreeLevelDevice(), ThreeLevelDevice(ef_phase='legacy')
    assert dev.ef_phase == 'consistent' and dev.with_(ef_phase='legacy').ef_phase == 'legacy'
    A, B = ThreeLevelSidebandAnsatz(4, dev), ThreeLevelSidebandAnsatz(4, old); M = A.M
    n = np.arange(M); ph = np.exp(-2j * np.pi * n * 0.5 * (dev.chi_e + dev.chi_f) * (dev.t_ge - dev.t_ef))       # phase of the pair (e,n), (f,n) over t_ge - t_ef
    F = np.ones(3 * M, complex); F[M:2 * M] = ph; F[2 * M:] = ph
    assert np.abs(B.ef_pulse() - F[:, None] * A.ef_pulse()).max() < 1e-13
    assert np.abs(B.ge_pulse(1.1, 0.3) - A.ge_pulse(1.1, 0.3)).max() == 0 and np.abs(B.sb_pulse(0.2, -0.4) - A.sb_pulse(0.2, -0.4)).max() == 0
    om = ThreeLevelDevice(om_ef=ThreeLevelDevice().om_ge, ef_phase='legacy')        # EF as long as GE: the phases agree, legacy = consistent
    assert np.abs(ThreeLevelSidebandAnsatz(3, om).ef_pulse() - ThreeLevelSidebandAnsatz(3, om.with_(ef_phase='consistent')).ef_pulse()).max() < 1e-15
    # the circuit, the gradients and the Lindblad paths follow
    rng = np.random.default_rng(4); depth = 2
    x = B.initial_guess(depth, rng); x[3::4] = [-0.8, -0.3]
    psi = rng.normal(size=4) + 1j * rng.normal(size=4); psi /= np.linalg.norm(psi)
    g = B.state_loss_and_grad(x, depth, psi)[1]
    assert np.abs(g - _fd(lambda z: B.state_loss_and_grad(z, depth, psi)[0], x)).max() < 1e-7
    D = 3 * B.M; v = np.zeros(D, complex); v[:4] = psi
    out = B.evolve_density(x, depth, np.outer(v, v.conj()), 0.0); U = B.circuit_matrix(x, depth)
    assert np.abs(out - np.outer(U @ v, (U @ v).conj())).max() < 1e-10
    assert np.abs(U - A.circuit_matrix(x, depth)).max() > 1e-3                        # the models differ
    assert B.pulse_steps(x, depth)[0][2] is not None and A.pulse_steps(x, depth)[0][2] is None


def test_legacy_ef_phase_reproduces_the_fidelities_reported_by_the_first_release():
    """Controls printed by the first release of the JC-control code (shift gate with 6 layers, state transfer with 4 layers) and the fidelities that its
    own code reported: 0.9898467907 and 0.9987834641 (the controls are printed with 7 digits).  The consistent EF phase gives 0.96545 and 0.99051."""
    rad = np.deg2rad
    th = rad([319.8367004, 66.2323532, 249.5612030, 66.1167679, 141.9753876, 206.9970245]); ph = rad([14.4790077, 43.6600380, 100.3513870, 431.4495239, 274.3402100, 121.7106476])
    sph = rad([-69.4696808, 233.5176392, 303.0590820, 376.0415955, 184.5788727, 335.5210266]); det = np.array([-0.0129763, 1.4096783, 0.1531850, 0.7436831, 0.9389703, 0.5639905])
    X = np.roll(np.eye(3), 1, axis=0).astype(complex)
    gate = lambda dev: abs(np.trace(X.conj().T @ ThreeLevelSidebandAnsatz(3, dev).ground_block(_from_jc(th, ph, sph, det), 6)) / 3) ** 2
    cal = dict(_JC_CAL)
    assert abs(gate(ThreeLevelDevice(ef_phase='legacy', **cal)) - 0.9898467907) < 5e-7
    assert abs(gate(ThreeLevelDevice(**cal)) - 0.9654487915) < 1e-6
    th = rad([231.8849945, 136.7238770, 102.9518661, 53.7842560]); ph = rad([417.2263489, 145.5402069, -40.7444572, 78.8033447])
    sph = rad([319.5777283, 196.3289490, 164.8961945, 137.5363312]); psi = np.array([0, 1, 1], complex) / np.sqrt(2)
    state = lambda dev: abs(np.vdot(psi, ThreeLevelSidebandAnsatz(3, dev).ground_block(_from_jc(th, ph, sph, np.zeros(4)), 4)[:, 0])) ** 2
    assert abs(state(ThreeLevelDevice(ef_phase='legacy', **cal)) - 0.9987834641) < 5e-7
    assert abs(state(ThreeLevelDevice(**cal)) - 0.9905129984) < 1e-6


# =========================================================================================== batched evaluation and training (GPU)
def _batch_cases():
    return [dict(), dict(device=ThreeLevelDevice(ef_phase='legacy'), delta_range='auto', theta_bounds=(0.3, 6.0)),
            dict(device=ThreeLevelDevice.manuscript(), delta_max=2.0, theta_bounds=(0.1, 6.2)), dict(device=ThreeLevelDevice(carrier_offres=True))]


def test_batched_numpy_backend_equals_the_sequential_ansatz():
    """The batch code (shared by the torch and numpy backends) equals ansatz.circuit_matrix and the two losses of the exact-gradient code."""
    from qflux.qumode import BatchedThreeLevel
    rng = np.random.default_rng(0); depth, L, nb = 3, 4, 4
    V = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))[0]
    psi = rng.normal(size=L) + 1j * rng.normal(size=L); psi /= np.linalg.norm(psi)
    for kw in _batch_cases():
        A = ThreeLevelSidebandAnsatz(L, **kw); X = np.stack([A.initial_guess(depth, rng) for _ in range(nb)])
        for expm in ('auto', 'taylor'):
            bt = BatchedThreeLevel(A, backend='numpy', expm=expm)
            C = bt.circuit(X, depth)
            assert max(np.abs(C[b] - A.circuit_matrix(X[b], depth)).max() for b in range(nb)) < 1e-12
            for pi_ in (True, False):
                assert max(abs(bt.unitary_loss(X, depth, V, pi_)[b] - A.unitary_loss_and_grad(X[b], depth, V, pi_)[0]) for b in range(nb)) < 1e-12
            assert max(abs(bt.state_loss(X, depth, psi)[b] - A.state_loss_and_grad(X[b], depth, psi)[0]) for b in range(nb)) < 1e-12
    th, pq, ps, dl = BatchedThreeLevel(ThreeLevelSidebandAnsatz(4, delta_range='auto', theta_bounds=(0.3, 6.0)), backend='numpy').physical(np.array([[-50.0, 0, 0, -50.0, 50.0, 0, 0, 50.0]]), 2)
    A = ThreeLevelSidebandAnsatz(4, delta_range='auto', theta_bounds=(0.3, 6.0)); lo, hi = A.detuning_window()
    assert abs(th[0, 0] - 0.3) < 1e-12 and abs(th[0, 1] - 6.0) < 1e-12 and abs(dl[0, 0] - lo) < 1e-12 and abs(dl[0, 1] - hi) < 1e-12


def test_taylor_matrix_exponential_for_the_norms_of_the_pulses():
    from qflux.qumode.batched import _NumpyOps, _taylor_expm
    import scipy.linalg as sla
    o = _NumpyOps(); A = ThreeLevelSidebandAnsatz(9); c = A._c
    for delta in (-3.0, 0.0):
        Am = (-2j * np.pi * float(A.t_sb(delta))) * (c['Hsb0'] + (delta + c['Lam0']) * c['Pf'] + A.device.eps * (c['B'] + c['B_d']))
        assert np.abs(_taylor_expm(o, Am[None])[0] - sla.expm(Am)).max() < 1e-12


def test_adam_synthesis_needs_pytorch_and_says_so():
    try:
        import torch  # noqa
        return                                            # with PyTorch the real tests below run instead
    except ImportError: pass
    q = Qumode(3)
    for call in (lambda: q.synthesize_state(q.fock(1), 'sideband3', depth=2, method='adam', num_starts=2, epochs=2),
                 lambda: q.synthesize_unitary(Qumode.shift_gate(3), 'sideband3', depth=2, method='adam', num_starts=2, epochs=2)):
        try: call(); raise AssertionError('must need PyTorch')
        except ImportError as e: assert 'PyTorch' in str(e)
    try: Qumode(3).synthesize_state(Qumode(3).fock(1), 'snap-disp', depth=2, method='adam'); raise AssertionError('adam for states is three-level only')
    except ValueError: pass


def test_torch_backend_matches_the_sequential_ansatz_and_its_exact_gradients():
    """Needs PyTorch (CPU is enough).  Values equal the sequential code to round-off and the autograd gradient of the batched loss equals the analytic gradient."""
    torch = pytest.importorskip('torch')
    from qflux.qumode import BatchedThreeLevel
    rng = np.random.default_rng(1); depth, L, nb = 3, 4, 3
    V = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))[0]
    psi = rng.normal(size=L) + 1j * rng.normal(size=L); psi /= np.linalg.norm(psi)
    for kw in _batch_cases()[:3]:
        A = ThreeLevelSidebandAnsatz(L, **kw); X = np.stack([A.initial_guess(depth, rng) for _ in range(nb)])
        for expm in ('builtin', 'taylor'):
            bt = BatchedThreeLevel(A, backend='torch', torch_device='cpu', expm=expm)
            Xt = torch.tensor(X, dtype=torch.float64, requires_grad=True)
            C = bt.circuit(Xt, depth).detach().numpy()
            assert max(np.abs(C[b] - A.circuit_matrix(X[b], depth)).max() for b in range(nb)) < 1e-10
            for kind, tgt, pi_ in (('unitary', V, True), ('unitary', V, False), ('state', psi, True)):
                Xt = torch.tensor(X, dtype=torch.float64, requires_grad=True)
                loss = bt.loss(kind, tgt, Xt, depth, pi_); loss.sum().backward(); g = Xt.grad.numpy()
                for b in range(nb):
                    ref = A.unitary_loss_and_grad(X[b], depth, V, pi_) if kind == 'unitary' else A.state_loss_and_grad(X[b], depth, psi)
                    assert abs(float(loss[b]) - ref[0]) < 1e-10 and np.abs(g[b] - ref[1]).max() < 1e-7, (kw, expm, kind)


def test_adam_batched_synthesis_state_and_unitary():
    """Needs PyTorch.  Many starts in parallel, then the exact-gradient polish of the best one."""
    pytest.importorskip('torch')
    q = Qumode(3); dev = ThreeLevelDevice()
    psi = np.zeros(3, complex); psi[1] = psi[2] = 1 / np.sqrt(2)
    r = q.synthesize_state(psi, 'sideband3', depth=4, method='adam', num_starts=16, epochs=400, lr=0.05, seed=0, device=dev, delta_range=(0.0, 0.0),
                           theta_bounds=(np.pi / 9, 2 * np.pi), torch_device='cpu')
    assert r.method == 'adam' and r.fidelity > 0.99 and len(r.extras['losses']) == 16 and r.extras['polished'] and r.extras['loss'] <= r.extras['adam_best_loss'] + 1e-15
    r2 = q.synthesize_unitary(Qumode.shift_gate(3), 'sideband3', depth=8, method='adam', num_starts=16, epochs=300, lr=0.05, seed=0, device=dev, delta_range='auto',
                              theta_bounds=(np.pi / 9, 2 * np.pi), polish=False, torch_device='cpu')
    assert not r2.extras['polished'] and np.min(r2.extras['losses']) < 0.5 and r2.history[-1] <= r2.history[0]
    r3 = q.synthesize_unitary(Qumode.shift_gate(3), 'sideband3', depth=8, method='adam', num_starts=16, epochs=300, lr=0.05, seed=0, device=dev, delta_range='auto',
                              theta_bounds=(np.pi / 9, 2 * np.pi), dtype='float32', torch_device='cpu')
    assert r3.extras['loss'] < 0.5
    if __import__('torch').cuda.is_available():
        rg = q.synthesize_state(psi, 'sideband3', depth=4, method='adam', num_starts=256, epochs=200, seed=0, torch_device='cuda')
        assert 'cuda' in rg.extras['torch_device'] and rg.fidelity > 0.9
