# The Carrier–Sideband Ansatz

On a dispersively coupled transmon–cavity device, the operations that are native to the hardware are a **carrier** pulse, which rotates the qubit, and a **sideband** pulse, which exchanges an excitation between the qubit and the oscillator. In the basis \( |q,n\rangle \) (qubit state \( q \), photon number \( n \)),

\[ V_{\mathrm{c}}(\theta,\varphi) = \exp\!\Big[ \tfrac{i\theta}{2} \big( e^{i\varphi}|1\rangle\langle 0| + e^{-i\varphi}|0\rangle\langle 1| \big) \Big] \otimes \mathbb{1}_{L}, \]

\[ V_{\mathrm{s}}(\theta,\varphi) = \exp\!\Big[ \tfrac{i\theta}{2} \big( e^{i\varphi}|1\rangle\langle 0|\otimes\hat{a} + e^{-i\varphi}|0\rangle\langle 1|\otimes\hat{a}^{\dagger} \big) \Big]. \]

The carrier rotates \( |0,n\rangle \leftrightarrow |1,n\rangle \) with the same angle for every \( n \). The sideband rotates \( |0,n\rangle \leftrightarrow |1,n-1\rangle \) with the angle \( \sqrt{n}\,\theta \), so different Fock levels rotate at different speeds. Together they generate all rotations on every two-level block, which is why the pair is universal.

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

!!! note "Hardware"
    On dispersively coupled devices the sideband is activated through a drive-assisted Raman process and the carrier is a composite pulse on the \( g \)–\( e \) and \( e \)–\( f \) transmon transitions. Encoding the ancilla in \( |g\rangle \) and \( |f\rangle \) makes ancilla relaxation detectable. The derivations are in the Supporting Information of Part VIII.
