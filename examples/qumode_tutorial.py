"""Tour of the Qumode class: reproduces the main results of the Part VIII tutorial with a few lines each.

Run:  python examples/qumode_tutorial.py      (add --plots to show the figures)
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from qflux.qumode import Qumode

PLOTS = '--plots' in sys.argv
if PLOTS:
    import matplotlib.pyplot as plt

# ---- 1. two-mode vibronic coupling: Trotter circuit, validation against exact propagation, energy ----------------------------
q = Qumode(cutoff=10, n_modes=2)
vib = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)
circuit = q.vibronic_circuit(t=1.0, steps=20, **vib)
psi = circuit.run(q.vacuum())
exact = q.evolve_exact(q.vibronic_hamiltonian(**vib), q.vacuum(), 1.0)
print(f"[vibronic] P(0,0) = {abs(psi[0, 0])**2:.5f} (exact {abs(exact[0, 0])**2:.5f}), overlap with exact = {q.fidelity(exact, psi):.6f}")
print(f"[vibronic] energy = {q.vibronic_energy(psi, **vib):.6f}, entanglement entropy = {q.entanglement_entropy(psi):.5f}")
conv = q.trotter_convergence('vibronic', [2, 4, 8, 16, 32], 1.0, **vib)
print("[vibronic] energy error versus Trotter layers:", {int(n): round(float(e), 6) for n, e in zip(conv['steps'], conv['energy error'])})

# ---- 2. Bose-Hubbard: populations, tunnelling trajectory, energy -------------------------------------------------------------
bh = dict(J=1.0, U=1.5)
psi_bh = q.bose_hubbard_circuit(t=1.086, steps=20, **bh).run(q.fock(2, 0))
print("[Bose-Hubbard] populations of |0,2>, |1,1>, |2,0> :", np.round([abs(psi_bh[i, j])**2 for i, j in [(0, 2), (1, 1), (2, 0)]], 4))
print("[Bose-Hubbard] (hopping, on-site, total) energy   :", np.round(q.bose_hubbard_energy(psi_bh, **bh), 4), "(initial state: 1.5)")
layer = q.circuit().extend(q.bose_hubbard_circuit(t=1.086 / 20, steps=1, **bh))
states = q.trajectory(layer, q.fock(2, 0), 20)
E = [q.bose_hubbard_energy(s, **bh)[2] for s in states]
print(f"[Bose-Hubbard] energy along the trajectory: min {min(E):.4f}, max {max(E):.4f}")

# ---- 3. open system: Markovian photon loss on both modes -----------------------------------------------------------------
rho = q.open_vibronic_circuit(loss1=0.10, loss2=0.06, t=10.0, steps=200, omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04).run(q.vacuum())
print(f"[open system] trace = {np.trace(rho.reshape(100, 100)).real:.4f}, <n1> = {q.mean_photon_number(rho, 0):.4f}")

# ---- 4. variational optimization: coherent state and Hong-Ou-Mandel ------------------------------------------------------
fit = Qumode(6).fit_coherent_state(np.exp(1j * np.pi / 4), seed=0)
print(f"[coherent state] r = {fit['r']:.4f}, phi = {fit['phi']:.4f} (pi/4 = {np.pi/4:.4f}), fidelity = {fit['fidelity']:.5f}")
hom = Qumode(7, 2).maximize_hom(seed=0)
print(f"[HOM] theta = {hom['theta']:.4f}, P(|2,0>)+P(|0,2>) = {hom['probability']:.6f}")

# ---- 5. synthesis with the ECD+R and SNAP+D ansatzes ------------------------------------------------------------------------
q1 = Qumode(10)
target = q1.fock(3)
snap = q1.synthesize_state(target, 'snap-disp', depth=3, seed=5)
print("[synthesis] |3> with SNAP+D :", snap)
ecd = q1.synthesize_state(target, 'ecd-rot', depth=8, seed=5, restarts=4)      # ECD+R is slower: finite-difference gradients
print("[synthesis] |3> with ECD+R  :", ecd)
q4 = Qumode(4)
print("[synthesis] exp(2i X1 Z2)   :", q4.synthesize_unitary(Qumode.pauli_gate('XZ', 2.0), 'snap-disp', depth=8, seed=2))

# ---- 6. carrier + sideband ansatz: closure and training ---------------------------------------------------------------------
sb = Qumode(6).sideband_ansatz()
worst, avg, bnd = sb.leakage_curve([0.5, 1.0, 2.0])
print(f"[sideband] retained probability (worst case) at 0.5, 1, 2 closing angles: {np.round(worst, 4)}; boundary element at the closing angle: {bnd[1]:.3f}")
q2 = Qumode(2)
res = q2.synthesize_unitary(Qumode.shift_gate(2), 'sideband', depth=8, budget=400, restarts=4, seed=0)
print("[sideband] 2-level shift gate (NumPy optimizer):", res, f"closure error {res.ansatz.closure_error(res.params, res.depth):.1e}")
print("           for the 6-dimensional QFT use method='adam' (PyTorch):  Qumode(6).synthesize_unitary(Qumode.qft_gate(6), 'sideband', 36, method='adam')")

if PLOTS:
    q.plot_output_state(psi); q.plot_wigner(psi, mode=0); q.plot_trotter_convergence(conv)
    q1.plot_synthesis(snap); q1.plot_synthesis(ecd); q1.compare_synthesis([snap, ecd]); q1.plot_leakage(sb)
    plt.show()
