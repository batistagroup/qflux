# The Carrier–Sideband Ansatz

On a dispersively coupled transmon–cavity device, the operations that are native to the hardware are a **carrier** pulse, which rotates the qubit, and a **sideband** pulse, which exchanges an excitation between the qubit and the oscillator. In the basis \( |q,n\rangle \) (qubit state \( q \), photon number \( n \)),

\[ V_{\mathrm{c}}(\theta,\varphi) = \exp\!\Big[ \tfrac{i\theta}{2} \big( e^{i\varphi}|1\rangle\langle 0| + e^{-i\varphi}|0\rangle\langle 1| \big) \Big] \otimes \mathbb{1}_{L}, \]

\[ V_{\mathrm{s}}(\theta,\varphi) = \exp\!\Big[ \tfrac{i\theta}{2} \big( e^{i\varphi}|1\rangle\langle 0|\otimes\hat{a} + e^{-i\varphi}|0\rangle\langle 1|\otimes\hat{a}^{\dagger} \big) \Big]. \]

The carrier rotates \( |0,n\rangle \leftrightarrow |1,n\rangle \) with the same angle for every \( n \). The sideband rotates \( |0,n\rangle \leftrightarrow |1,n-1\rangle \) with the angle \( \sqrt{n}\,\theta \), so different Fock levels rotate at different speeds. Together they generate all rotations on every two-level block, which is why the pair is universal.

!!! tip "Run it yourself"
    Section 7 of the [Colab tutorial](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/Qumode_tutorial.ipynb) runs the examples of this page: leakage and the closing angle, synthesis with the constrained ansatz, state preparation by sequential elimination for \( L=3 \), direct synthesis of an \( SU(6) \) unitary with the leakage test, and the controllability check of the hard-truncated model.

## Leakage and the closing angle

The sideband also couples \( |1,L-1\rangle \) to \( |0,L\rangle \), a state *outside* the truncated space. A generic pulse therefore leaks population out of the computational space, and a circuit optimized in the truncated model may not be a physical gate.

The remedy is to fix the sideband angle at the **closing angle** \( \theta = 2\pi/\sqrt{L} \). The boundary pair is then rotated by \( \sqrt{L}\,\theta = 2\pi \), which acts as \( -\mathbb{1} \) on \( \{|1,L-1\rangle, |0,L\rangle\} \): nothing leaks and the computational space is closed at every step. Each block of the ansatz then has only three free angles (the carrier \( \theta \) and \( \varphi \), and the sideband \( \varphi \)).

`q.sideband_ansatz()` returns the ansatz object. Its `leakage_curve` method gives the probability retained by a single sideband pulse as a function of its angle, in units of the closing angle, for the worst-case input and on average, together with the boundary element \( \langle 1,L-1|V_{\mathrm s}|1,L-1\rangle = \cos(\sqrt{L}\,\theta/2) \), which equals \( -1 \) at the closing angle.

```python
import numpy as np
from qflux.qumode import Qumode

q = Qumode(cutoff=6)
sb = q.sideband_ansatz()                                  # closing angle 2 pi / sqrt(L)
print('closing angle =', sb.closing_angle)
fig = Qumode.plot_leakage(sb)
```

![Leakage of a sideband pulse](../../img/qumode/sideband_fig1.png)

The retained probability is exactly 1 at multiples of the closing angle and drops in between. The method `closure_error` is \( \| U^{\dagger}U - \mathbb{1} \| \) of the whole circuit restricted to the computational space: it vanishes when every sideband pulse uses the closing angle and is of order one otherwise.

```python
x = sb.initial_guess(10, np.random.default_rng(0))        # a random 10-block circuit
print('closure error, closing angle     :', sb.closure_error(x, 10))     # ~ 1e-15
bad = q.sideband_ansatz(kpi=np.pi)                        # sideband angle pi/sqrt(L): not closing
print('closure error, angle pi/sqrt(L) :', bad.closure_error(x, 10))     # order one
```

## Synthesizing a gate

`q.synthesize_unitary(V, 'sideband', depth)` trains the \( 3d \) angles of \( d \) blocks, each block being \( V_{\mathrm s}^{\dagger}V_{\mathrm c}^{\dagger} \). For this ansatz the optimizer uses the **exact gradient** of the cost, obtained by reverse-mode differentiation through the blocks (no automatic-differentiation library is needed), so even large problems are quick. As an example, the shift gate of a two-level oscillator, \( |0\rangle \leftrightarrow |1\rangle \), needs 8 blocks for 99% fidelity:

```python
q2 = Qumode(cutoff=2)
res = q2.synthesize_unitary(Qumode.shift_gate(2), 'sideband', depth=8, budget=400, restarts=4, seed=0)
print(res)                                                 # fidelity 0.9997
print('closure error of the trained circuit:', res.ansatz.closure_error(res.params, res.depth))
print(np.round(res.block(), 3))
fig = Qumode.plot_sideband_circuit(res)
```

![Trained sideband circuit](../../img/qumode/sideband_fig2.png)

The figure shows the learning curve, the trained angles of every block, and the singular values of the qubit-ground block (all close to 1 for a good unitary).

## Larger targets

The same call synthesizes larger gates. The 6-level quantum Fourier transform needs about 36 blocks for a fidelity above 99%; the number of blocks grows roughly quadratically with \( L \), at two to three times the parameter-counting bound \( (L^{2}-1)/3 \).

```python
res_qft = Qumode(cutoff=6).synthesize_unitary(Qumode.qft_gate(6), 'sideband', depth=36,
                                               budget=3000, method='L-BFGS-B', restarts=3, seed=0)
print(res_qft)                                             # fidelity > 0.99
fig = Qumode.plot_sideband_circuit(res_qft)
```

![Trained circuit for the 6-level Fourier transform](../../img/qumode/sideband_fig3.png)

As an alternative to the exact gradient, `method='adam'` trains the angles with PyTorch and automatic differentiation (Adam with a step-decay learning rate; requires PyTorch).

## State preparation by sequential elimination

Any pure state of the qubit–oscillator space \( \{|q,n\rangle : q=0,1;\ n<L\} \) can be prepared with exactly \( 2L-1 \) carrier and sideband pulses. The problem is solved *backward*: starting from the target, the amplitudes are eliminated from the highest oscillator manifold downwards, and the preparation sequence is the inverse of the elimination sequence.

At stage \( n \), with all amplitudes above manifold \( n \) already zero, a **carrier** pulse eliminates \( |1,n\rangle \) and a **sideband** pulse eliminates \( |0,n\rangle \) by transferring its amplitude to \( |1,n-1\rangle \):

\[ \theta_{\mathrm c}=2\,\mathrm{atan2}(|b|,|a|),\quad \phi_{\mathrm c}=\tfrac{\pi}{2}+\arg b-\arg a \qquad (a=c_{0,n},\ b=c_{1,n}), \]

\[ \theta_{\mathrm s}=\tfrac{2}{\sqrt{n}}\,\mathrm{atan2}(|a|,|b|),\quad \phi_{\mathrm s}=-\tfrac{\pi}{2}+\arg b-\arg a \qquad (a=\tilde c_{0,n},\ b=\tilde c_{1,n-1}). \]

Neither pulse is selective: each one also rotates the amplitudes of the lower manifolds, so all amplitudes are updated after every pulse. The ordered elimination protects the manifolds that are already empty, so the sequence is exact in the ideal model.

`sideband.state_preparation_pulses(psi, L)` returns the pulses of the preparation sequence (first pulse first), the global phase \( \Phi \) (the prepared state is \( e^{-i\Phi} \) times the target), and the amplitudes after every elimination pulse. Amplitudes are indexed by `q * L + n`.

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import sideband as sb

L = 3                                                        # oscillator levels: 2L = 6 amplitudes
rng = np.random.default_rng(3)
psi = rng.normal(size=2 * L) + 1j * rng.normal(size=2 * L); psi /= np.linalg.norm(psi)

pulses, phase, stages = sb.state_preparation_pulses(psi, L)
for k, (kind, theta, phi) in enumerate(pulses, 1):
    print(f'{k}: {kind:8s} theta = {theta:+.4f}, phi = {phi:+.4f}')

out = sb.sequence_unitary(pulses, L) @ sb.embed(np.eye(2 * L)[0], L, L)       # apply the pulses to |0,0>
print('fidelity:', abs(np.vdot(psi, out))**2)                                   # 1.000000000000

big = (sb.sequence_unitary(pulses, L + 4) @ sb.embed(np.eye(2 * L)[0], L, L + 4)).reshape(2, L + 4)
print('probability outside the computational space:', np.sum(abs(big[:, L:])**2))   # ~1e-32

names = ['target'] + [f'after {kind}' for kind, _, _ in reversed(pulses)]
fig, ax = plt.subplots(1, len(stages), figsize=(2.1 * len(stages), 2.6), sharey=True)
for a, c, name in zip(ax, stages, names):
    a.imshow(abs(c), vmin=0, vmax=1, cmap='viridis'); a.set_title(name, fontsize=8)
    a.set_xticks(range(L)); a.set_yticks([0, 1]); a.set_xlabel('n')
ax[0].set_ylabel('qubit q'); plt.tight_layout()
```

![Amplitudes after each elimination pulse](../../img/qumode/sideband_fig4.png)

The figure shows \( |c_{q,n}| \) of the target and after each elimination pulse: the amplitudes of the highest manifold disappear first, and at the end only \( |0,0\rangle \) is left. Replaying the sequence in a simulator with four extra oscillator levels shows that the state never leaves the computational space.

## Direct synthesis of a unitary and the leakage test

A target *unitary* must be reproduced on every input, not only on one state. A direct approach chooses a schedule of carrier and sideband pulses and optimizes all of their parameters at once. `sideband.native_pulse_synthesis(target, L, n_pulses)` optimizes an alternating schedule with the Cartesian pulse parameters \( (x_k, y_k)=\theta_k(\cos\phi_k,\sin\phi_k) \), which avoids the undefined phase at \( \theta=0 \). The cost is \( 1-F_{\mathrm{tr}} \) with the global-phase-insensitive \( F_{\mathrm{tr}}=|\mathrm{Tr}(U_{\mathrm{tar}}^{\dagger}U_{\mathrm{seq}})|^{2}/d^{2} \), and its gradient is exact (prefix and suffix products and the Fréchet derivative of each pulse), supplied to L-BFGS-B. As an example, we synthesize a fixed-seed Haar-random \( SU(6) \) unitary (the oscillator has \( L=3 \) levels) with 72 pulses and 144 parameters.

```python
target = sb.haar_su(2 * L, seed=1)                           # fixed-seed Haar-random SU(6) target
syn = sb.native_pulse_synthesis(target, L, n_pulses=72, seed=0)
print(f"F_tr = {syn['fidelity']:.15f}, Frobenius error = {syn['frobenius_error']:.1e}")   # F_tr = 0.99999999999998, 6e-08

U = syn['unitary']; chi = np.angle(np.trace(target.conj().T @ U))
print([round(float(np.linalg.norm(np.exp(-1j * chi) * U[:, j] - target[:, j])), 9) for j in range(2 * L)])   # all six columns

theta = [p[1] for p in syn['pulses']]
fig, ax = plt.subplots(figsize=(6, 3))
ax.bar(range(len(theta)), theta, color=['C0' if p[0] == 'carrier' else 'C1' for p in syn['pulses']])
ax.set_xlabel('pulse k'); ax.set_ylabel(r'pulse area $\theta_k$'); ax.set_title('blue: carrier, orange: sideband')
plt.tight_layout()
```

![Pulse areas of the optimized schedule](../../img/qumode/sideband_fig5.png)

The synthesis is excellent on the truncated space, but that does not make it a physical gate. In the hard-cutoff model the sideband never couples \( |1,L-1\rangle \) to \( |0,L\rangle \); on a real oscillator it does. `sideband.leakage_replay(pulses, target, L, nlev)` replays the same sequence with \( n_{\mathrm{lev}} \ge L \) oscillator levels and returns the averaged retention \( P_{\mathrm{ret}}=\mathrm{Tr}(K^{\dagger}K)/d \) and the leakage-aware fidelity \( F_{\mathrm{tr,leak}}=|\mathrm{Tr}(U_{\mathrm{tar}}^{\dagger}K)|^{2}/d^{2} \), where \( K \) is the block of the propagator between computational states.

```python
nlevs = [3, 4, 5, 6, 7, 8, 10, 12, 14]
rows = [sb.leakage_replay(syn['pulses'], target, L, n)[:2] for n in nlevs]
for n, (P_ret, F_leak) in zip(nlevs, rows):
    print(f'n_lev = {n:2d}: P_ret = {P_ret:.4f}, F_tr,leak = {F_leak:.5f}')

fig, ax = plt.subplots(figsize=(5.5, 3.4))
ax.plot(nlevs, [r[0] for r in rows], 'o-', label=r'$P_{\mathrm{ret}}$'); ax.plot(nlevs, [r[1] for r in rows], 's-', label=r'$F_{\mathrm{tr,leak}}$')
ax.set_xlabel('oscillator levels of the simulator'); ax.set_yscale('log'); ax.legend(); plt.tight_layout()
```

![Leakage when the optimized sequence is replayed with more oscillator levels](../../img/qumode/sideband_fig6.png)

!!! warning "A good fit on the truncated space is not a physical gate"
    With \( n_{\mathrm{lev}}=L \) the replay reproduces the hard-cutoff values (\( P_{\mathrm{ret}}=1 \), \( F_{\mathrm{tr,leak}}=F_{\mathrm{tr}} \)). Adding oscillator levels makes the retention fall steeply, and it converges only for about ten levels or more (here \( P_{\mathrm{ret}}\approx0.385 \) and \( F_{\mathrm{tr,leak}}\approx0.009 \)); the value at seven levels is not converged. The numbers depend on the target and on the optimized sequence. This is why the constrained ansatz above fixes the sideband angle at the closing angle \( 2\pi/\sqrt{L} \).

## Controllability of the hard-truncated model

The generators of the carrier, \( i\sigma_x\otimes\mathbb 1 \) and \( i\sigma_y\otimes\mathbb 1 \), and of the sideband, \( i(\sigma_+\otimes a+\sigma_-\otimes a^{\dagger}) \) and \( -(\sigma_+\otimes a-\sigma_-\otimes a^{\dagger}) \), with \( a \) truncated to \( L \) levels, generate a Lie algebra whose dimension tells whether the truncated model is controllable. `sideband.lie_algebra_dimension(L)` adds commutators until no new independent matrix appears.

```python
for L_ in (2, 3, 4):
    print(L_, sb.lie_algebra_dimension(L_), 4 * L_**2 - 1)     # (2: 10 vs 15), (3: 35 vs 35), (4: 63 vs 63)
```

For \( L=2 \) the algebra has dimension 10, smaller than \( \dim\mathfrak{su}(4)=15 \), whereas for \( L=3 \) and \( L=4 \) it is the full \( \dim\mathfrak{su}(2L) \) (35 and 63). Controllability of the *hard-truncated* Hamiltonian is a statement about the modified model, not about the physical oscillator, for which the leakage test above is the relevant check.

!!! note "Hardware"
    On dispersively coupled devices the sideband is activated through a drive-assisted Raman process and the carrier is a composite pulse on the \( g \)–\( e \) and \( e \)–\( f \) transmon transitions. Encoding the ancilla in \( |g\rangle \) and \( |f\rangle \) makes ancilla relaxation detectable. The derivations are in the Supporting Information of Part VIII.

!!! tip "Device-level model"
    The ideal two-level ansatz of this page has a device-level counterpart for a three-level (g, e, f) transmon, with dispersive shifts, fixed pulse durations, detuning controls and Lindblad noise: see [The Three-Level Transmon Sideband Ansatz](threelevel.md).
