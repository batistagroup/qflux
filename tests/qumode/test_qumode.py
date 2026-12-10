import sys, os
import numpy as np
import pytest
from qflux.qumode import Qumode, QumodeCircuit, SidebandAnsatz, analysis

VIB = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)


def test_wigner_values():
    q = Qumode(10)
    x, W = q.wigner(q.fock(0)); assert abs(W[30, 30] * np.pi - 1) < 1e-9
    x, W = q.wigner(q.fock(1)); assert abs(W[30, 30] * np.pi + 1) < 1e-9
    dx = x[1] - x[0]; assert abs(W.sum() * dx * dx - 1) < 1e-3
    rho = np.diag([0.5, 0.5] + [0] * 8); assert abs(q.wigner(rho)[1][30, 30]) < 1e-9


def test_loss_channel_coherent_state():
    q = Qumode(16); alpha, eta = 1.2, 0.4
    rho = q.circuit().loss(eta).run(q.coherent(alpha))
    assert abs(np.trace(rho.reshape(16, 16)).real - 1) < 1e-6
    assert abs(q.mean_photon_number(rho) - eta * alpha ** 2) < 1e-6


def test_bose_hubbard_paper_values():
    q = Qumode(10, 2); bh = dict(J=1.0, U=1.5)
    psi = q.bose_hubbard_circuit(t=1.086, steps=20, **bh).run(q.fock(2, 0))
    P = [abs(psi[i, j]) ** 2 for i, j in [(0, 2), (1, 1), (2, 0)]]
    assert np.allclose(P, [0.522, 0.236, 0.242], atol=6e-4)
    assert abs(q.bose_hubbard_energy(psi, **bh)[2] - 1.4602) < 5e-4
    exact = q.evolve_exact(q.bose_hubbard_hamiltonian(**bh), q.fock(2, 0), 1.086)
    assert q.fidelity(exact, psi) > 0.999


def test_analytic_energies_match_matrices():
    q = Qumode(8, 2); rng = np.random.default_rng(3)
    c = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    assert abs(q.vibronic_energy(c, **VIB) - q.expectation(q.vibronic_hamiltonian(**VIB).matrix(8), c).real) < 1e-10
    bh = dict(J=1.0, U=1.5)
    assert abs(q.bose_hubbard_energy(c, **bh)[2] - q.expectation(q.bose_hubbard_hamiltonian(**bh).matrix(8), c).real) < 1e-10


def test_vibronic_circuit_converges_to_exact():
    q = Qumode(10, 2)
    exact = q.evolve_exact(q.vibronic_hamiltonian(**VIB), q.vacuum(), 1.0)
    assert q.fidelity(exact, q.vibronic_circuit(t=1.0, steps=20, **VIB).run(q.vacuum())) > 0.9999
    conv = q.trotter_convergence('vibronic', [4, 8, 16, 32], 1.0, **VIB)
    ratios = conv['energy error'][:-1] / conv['energy error'][1:]
    assert np.all(ratios > 1.6) and np.all(ratios < 2.4)          # first-order convergence: error halves when n doubles


def test_open_system_trace_and_photon_decay():
    q = Qumode(10, 2)
    kw = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)
    rho0 = q.open_vibronic_circuit(loss1=0.0, loss2=0.0, t=2.0, steps=20, **kw).run(q.vacuum())
    rho = q.open_vibronic_circuit(loss1=0.5, loss2=0.5, t=2.0, steps=20, **kw).run(q.vacuum())
    assert abs(np.trace(rho.reshape(100, 100)).real - 1) < 1e-3
    assert q.mean_photon_number(rho, 0) < q.mean_photon_number(rho0, 0)


def test_variational_examples():
    r = Qumode(6).fit_coherent_state(np.exp(1j * np.pi / 4), seed=0)
    assert r['fidelity'] > 0.99 and abs(r['phi'] - np.pi / 4) < 0.05
    h = Qumode(7, 2).maximize_hom(seed=0)
    assert h['probability'] > 0.999 and abs(abs(h['theta']) - np.pi / 4) < 0.01


def test_snap_state_and_unitary_synthesis():
    q = Qumode(10); v = q.fock(3)
    assert q.synthesize_state(v, 'snap-disp', 3, seed=5).loss < 1e-8
    V = Qumode.pauli_gate('XZ', 2.0)
    res = Qumode(4).synthesize_unitary(V, 'snap-disp', 8, seed=2)
    assert res.loss < 1e-8 and res.fidelity > 0.9999 and res.n_params == 40


def test_ecd_state_synthesis_small():
    res = Qumode(5).synthesize_state(Qumode(5).fock(2), 'ecd-rot', 5, seed=1, restarts=4)
    assert res.n_params == 20 and res.fidelity > 0.99


def test_sideband_closure_and_leakage():
    sb = SidebandAnsatz(6); x = sb.initial_guess(10, np.random.default_rng(0))
    assert sb.closure_error(x, 10) < 1e-12
    worst, avg, bnd = sb.leakage_curve([0.5, 1.0, 2.0])
    assert worst[0] < 1e-3 and abs(worst[1] - 1) < 1e-12 and abs(bnd[1] + 1) < 1e-12 and abs(worst[2] - 1) < 1e-12
    bad = SidebandAnsatz(6, kpi=np.pi)
    assert bad.closure_error(bad.initial_guess(10, np.random.default_rng(0)), 10) > 0.1


def test_sideband_numpy_training_shift_gate():
    res = Qumode(2).synthesize_unitary(Qumode.shift_gate(2), 'sideband', 8, budget=400, restarts=4, seed=0)
    assert res.fidelity > 0.99 and res.ansatz.closure_error(res.params, res.depth) < 1e-10


def test_sideband_torch_training():
    torch = pytest.importorskip('torch')
    res = Qumode(2).synthesize_unitary(Qumode.shift_gate(2), 'sideband', 8, method='adam', epochs=1500, seed=0)
    assert res.fidelity > 0.95


def test_circuit_unitary_matches_run():
    q = Qumode(6, 2)
    c = q.circuit().displace(0.2, 0.3, 0).squeeze(0.1, 0.4, 1).rotate(0.5, 0).kerr(0.05, 1).beamsplitter(0.3, 0.2)
    U = c.unitary()
    psi0 = q.vacuum(); psi0[1, 0] = 1; psi0 /= np.linalg.norm(psi0)
    assert U.shape == (36, 36) and np.allclose(U @ psi0.reshape(-1), c.run(psi0).reshape(-1), atol=1e-12)


def test_sideband_exact_gradient():
    sb = SidebandAnsatz(5); d = 7
    x = sb.initial_guess(d, np.random.default_rng(1)); V = Qumode.qft_gate(5)
    f, g = sb.loss_and_grad(x, d, V)
    loss = lambda y: np.sum(np.abs(V - sb.ground_block(y, d)) ** 2) / 25
    assert abs(f - loss(x)) < 1e-12
    eps = 1e-6
    fd = np.array([(loss(x + e) - loss(x - e)) / (2 * eps) for e in np.eye(3 * d) * eps])
    assert np.abs(g - fd).max() < 1e-8


def test_sideband_qft_exact_gradient_training():
    res = Qumode(4).synthesize_unitary(Qumode.qft_gate(4), 'sideband', 16, budget=1500, method='L-BFGS-B', restarts=3, seed=0)
    assert res.fidelity > 0.99 and res.ansatz.closure_error(res.params, res.depth) < 1e-10


def test_plot_functions_smoke():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    q = Qumode(8, 2)
    psi = q.vibronic_circuit(t=1.0, steps=10, **VIB).run(q.vacuum())
    q.plot_output_state(psi); q.plot_wigner(psi, mode=0)
    layer = q.bose_hubbard_circuit(t=1.0, steps=1, J=1.0, U=1.5)
    states = q.trajectory(layer, q.fock(2, 0), 5)
    q.plot_populations(np.arange(6), [[abs(s[0, 2]) ** 2, abs(s[1, 1]) ** 2, abs(s[2, 0]) ** 2] for s in states], ['02', '11', '20'])
    q.plot_trotter_convergence(q.trotter_convergence('vibronic', [2, 4, 8], 1.0, **VIB))
    q1 = Qumode(6)
    r1 = q1.synthesize_state(q1.fock(2), 'snap-disp', 3, seed=1); r2 = q1.synthesize_unitary(Qumode.qft_gate(6), 'snap-disp', 4, budget=20, seed=1)
    q1.plot_synthesis(r1); q1.plot_synthesis(r2); q1.compare_synthesis([r1, r2])
    sb = q1.sideband_ansatz(); q1.plot_leakage(sb, n=50)
    plt.close('all')


def test_exact_gradients_ecd_snap():
    from qflux.qumode import gradients as G
    from qflux.qumode.ansatz import ECDRotationAnsatz, SNAPDisplacementAnsatz
    rng = np.random.default_rng(0); L = 4; d = 2
    V = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))[0]
    tgt = rng.normal(size=L) + 1j * rng.normal(size=L); tgt /= np.linalg.norm(tgt)
    H = rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)); H = H + H.conj().T
    for A in (ECDRotationAnsatz(L), SNAPDisplacementAnsatz(L)):
        x = A.initial_guess(d, rng)
        for fun in (lambda y: G.unitary_loss_and_grad(A, y, d, V), lambda y: G.state_infidelity_and_grad(A, y, d, tgt), lambda y: G.energy_and_grad(A, y, d, H)):
            f, g = fun(x)
            fd = np.array([(fun(x + e)[0] - fun(x - e)[0]) / 2e-6 for e in np.eye(len(x)) * 1e-6])
            assert np.abs(g - fd).max() < 1e-7


def test_h2_hamiltonian_and_vqe():
    from qflux.qumode import chemistry as ch
    d = Qumode.h2_hamiltonian(0.7414)
    assert abs(d['e_fci'] + 1.13727) < 2e-5 and abs(d['e_hf'] + 1.1167) < 2e-4 and len(d['pauli']) == 15
    assert abs(d['e_min_full'] - d['e_fci']) < 1e-10
    q = Qumode(16)
    H = q.qumode_hamiltonian(d['pauli'])
    for ans, depth, tol in (('snap-disp', 4, 1e-8), ('ecd-rot', 9, 1e-8)):
        r = q.vqe(H, ans, depth, restarts=4, exact=d['e_fci'])
        assert abs(r.energy - d['e_fci']) < tol


def test_pauli_library_two_qubits_and_mapped_hamiltonian():
    q = Qumode(4)
    lib = q.pauli_library(['ZI', 'IZ', 'XX'], 'snap-disp', 6).compile(budget=3000, restarts=1)
    assert max(lib.losses.values()) < 1e-6
    H = q.qumode_hamiltonian({'II': 0.3, 'ZI': 0.5, 'IZ': -0.2, 'XX': 0.1}, lib)
    assert np.abs(H.matrix(mapped=True) - H.matrix(mapped=False)).max() < 1e-2


def test_linear_combination_decreases_loss():
    from qflux.qumode import synthesize_linear_combination
    from qflux.qumode import chemistry as ch
    W = ch.pauli_matrix('ZI') + ch.pauli_matrix('IZ')
    r = synthesize_linear_combination(W, terms=3, depth=4, budget=60, seed=0)
    assert r['loss'] < r['history'][0]


def test_sideband_state_preparation_exact_and_leak_free():
    from qflux.qumode import sideband as sb
    rng = np.random.default_rng(3)
    for L in (2, 3, 4):
        psi = rng.normal(size=2 * L) + 1j * rng.normal(size=2 * L); psi /= np.linalg.norm(psi)
        pulses, phase, stages = sb.state_preparation_pulses(psi, L)
        assert len(pulses) == 2 * L - 1
        out = sb.sequence_unitary(pulses, L) @ sb.embed(np.eye(2 * L)[0], L, L)
        assert abs(np.vdot(psi, out) - np.exp(-1j * phase)) < 1e-10
        big = (sb.sequence_unitary(pulses, L + 4) @ sb.embed(np.eye(2 * L)[0], L, L + 4)).reshape(2, L + 4)
        assert np.sum(np.abs(big[:, L:]) ** 2) < 1e-20


def test_sideband_lie_algebra_dimensions_and_direct_synthesis():
    from qflux.qumode import sideband as sb
    assert sb.lie_algebra_dimension(2) == 10 and sb.lie_algebra_dimension(3) == 35
    U = sb.haar_su(6, 1)
    p = np.random.default_rng(0).normal(size=12); sch = sb.alternating_schedule(6)
    f, g = sb._cost_and_grad(p, sch, U, 3)
    fd = np.array([(sb._cost_and_grad(p + e, sch, U, 3)[0] - sb._cost_and_grad(p - e, sch, U, 3)[0]) / 2e-6 for e in np.eye(12) * 1e-6])
    assert np.abs(g - fd).max() < 1e-7
    r = sb.native_pulse_synthesis(U, 3, 72, seed=0)
    assert r['fidelity'] > 1 - 1e-10
    Pret, Fleak, K = sb.leakage_replay(r['pulses'], U, 3, 3)
    assert abs(Pret - 1) < 1e-10 and abs(Fleak - r['fidelity']) < 1e-9
    assert sb.leakage_replay(r['pulses'], U, 3, 7)[0] < 0.9


def test_scan_h2_returns_benchmarks():
    s = Qumode.scan_h2([0.7414, 2.0], 'snap-disp', depth=4, restarts=1, budget=300)
    assert set(('vqe', 'fci', 'hf', 'error')) <= set(s)
    assert np.all(s['hf'] > s['fci'] + 1e-3)                     # Hartree-Fock lies above the exact energy
    assert abs(s['hf'][0] - (-1.1167)) < 2e-3 and abs(s['fci'][0] - (-1.1373)) < 2e-3
