# The Three-Level Transmon Sideband Ansatz

The carrier–sideband ansatz of the [previous page](sideband.md) treats the qubit as an ideal two-level system and the pulses as ideal rotations. The module `qflux.qumode.threelevel` is the device-level version of the same idea for a **three-level transmon** with levels \( |g\rangle, |e\rangle, |f\rangle \) that is dispersively coupled to an oscillator and driven by square pulses. It adds what a real device has and the ideal model does not:

- photon-number-dependent carriers (dispersive shifts \( \chi_e, \chi_f \)) and sideband-drive Stark shifts;
- pulse durations that are *fixed by the device*, so that the total duration of a circuit is part of the cost;
- a **detuning** \( \delta_{\mathrm{SB}} \) of the sideband as a control, which keeps the control subspace closed;
- Lindblad noise (relaxation, dephasing, oscillator loss) and exact gradients of the training losses.

It is used by the sideband-classification tutorial (`sideband_qml_tutorial`), where the same model trains a four-layer binary classifier. Everything is NumPy and SciPy.

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode, ThreeLevelDevice, ThreeLevelSidebandAnsatz
```

## The device

`ThreeLevelDevice` holds the calibration. Frequencies are in MHz (\( H/h \)) and times in microseconds; a pulse is \( e^{-2\pi i H t} \). The defaults are the nominal parameters of the classification manuscript.

| Field | Meaning |
|---|---|
| `eps` | sideband matrix element \( \varepsilon\sqrt{n+1} \) between \( |f,n\rangle \) and \( |g,n+1\rangle \) |
| `chi_e`, `chi_f` | dispersive shifts per photon, relative to \( g \) |
| `stark_e`, `stark_f` | extra shifts while the sideband drive is on |
| `om_ge`, `om_ef` | carrier \( \pi \)-pulse Rabi frequencies (a \( \pi \) pulse lasts \( 1/(2\,\mathrm{om}) \)) |
| `alpha`, `carrier_offres` | \( f_{ef}-f_{ge} \); used only if the off-resonant carrier couplings are kept |
| `T1_ge`, `T1_ef`, `Tphi_ge`, `Tphi_ef`, `T1_osc` | relaxation, dephasing and oscillator lifetimes (µs) |

```python
dev = ThreeLevelDevice.nominal()                 # the manuscript's calibration
ideal = ThreeLevelDevice.ideal()                 # no dispersive or Stark shifts: a reference
slow = dev.with_(T1_ge=20.0, T1_ef=10.0)         # change individual entries
print(dev.t_carrier, 'us for a carrier pi pulse')
```

## One block

A block is \( U = \mathrm{SB}(\varphi_{\mathrm{SB}},\delta_{\mathrm{SB}})\;\mathrm{EF}(\pi)\;\mathrm{GE}(\theta_q,\varphi_q)\;\mathrm{EF}(\pi) \) (the rightmost pulse acts first). It has four controls \( (\theta_q, \varphi_q, \varphi_{\mathrm{SB}}, \delta_{\mathrm{SB}}) \), stored block by block in the parameter vector. The oscillator has \( L \) levels that carry data (`cutoff`, the control dimension) plus one **guard level**, so \( M=L+1 \) levels are simulated and the joint basis \( |j,n\rangle \) has the index `j * M + n`.

```python
A = ThreeLevelSidebandAnsatz(9, dev)             # control dimension L = 9, M = 10 simulated levels
print(A.name, '| L =', A.cutoff, '| M =', A.M, '| parameters per block =', A.params_per_block)

x = np.array([np.pi / 2, 0.3, 0.2, 0.5])         # one block: theta_q, phi_q, phi_SB, delta_SB (MHz)
for name, (H, t) in zip(('EF(pi)', 'GE', 'EF(pi)', 'SB'), A.pulse_list(x, 1)):
    print(f'{name:7s} duration {t:.4f} us')
print('block duration: %.4f us' % A.duration(x, 1))                          # -> 0.4486 us
print('sideband duration at delta = 0: %.4f us' % A.t_sb(0.0))               # 1 / (2 sqrt(L eps^2))
```

The sideband lasts \( t_{\mathrm{SB}}=1/\bigl(2\sqrt{L\varepsilon^{2}+(\delta/2)^{2}}\bigr) \). With this duration the **boundary pair** \( |f,L-1\rangle\leftrightarrow|g,L\rangle \), which couples the data levels to the guard level, completes a \( 2\pi \) rotation and returns to itself with \( U=-1 \), for *any* detuning \( \delta \). The control subspace \( \{|j,n\rangle : n<L\} \) is therefore closed at the end of every pulse, as for the closing angle of the two-level ansatz.

```python
rng = np.random.default_rng(0)
for delta in (0.0, 0.3, -0.7, 1.5):
    print(f'delta = {delta:5.2f} MHz: |boundary return - 1| = {abs(A.boundary_return(0.4, delta) - 1):.1e}')

xr = A.initial_guess(4, rng); xr[3::4] = rng.uniform(-2, 2, 4)             # random controls and detunings, 4 blocks
print('closure error of a random 4-block circuit: %.1e' % A.closure_error(xr, 4))    # -> 1.4e-14
U = A.circuit_matrix(xr, 4)
print('unitarity error: %.1e' % np.linalg.norm(U.conj().T @ U - np.eye(len(U))))
```

### Bounded controls

`delta_max` and `theta_bounds` implement the training recipe of the classification manuscript: with `delta_max=2.0` the detuning is \( \delta_{\mathrm{SB}}=2\tanh r \) MHz, and with `theta_bounds=(np.pi/18, 2*np.pi)` the carrier angle is \( \theta_q=\pi/18+(2\pi-\pi/18)\,\mathrm{sigmoid}(r) \), so that the parameter vector holds unconstrained variables. `A.controls(x, depth)` returns the physical controls.

```python
Ab = ThreeLevelSidebandAnsatz(9, dev, delta_max=2.0, theta_bounds=(np.pi / 18, 2 * np.pi))
c = Ab.controls(np.random.default_rng(1).normal(size=16), 4)          # shape (4 blocks, 4 controls), physical units
print(np.round(c, 3))
```

## State preparation and unitary synthesis

`'sideband3'` is accepted by `synthesize_state` and `synthesize_unitary`; the calibration is chosen with `device=`. Both use exact analytic gradients, so the BFGS runs converge without finite differences. The unitary loss is insensitive to a global phase unless you pass `phase_invariant=False`.

```python
q = Qumode(10)
res = q.synthesize_state(q.fock(3), 'sideband3', depth=8, budget=1000, restarts=2, seed=1, device=dev)
print(res)                                                                            # -> loss 2.9e-05, fidelity 0.999971, 3.31 us
Ast = res.ansatz
print('closure error %.1e, duration %.2f us' % (Ast.closure_error(res.params, res.depth), Ast.duration(res.params, res.depth)))
fig = Qumode.plot_sideband3_circuit(res)
```

![State preparation of the Fock state |3> with the three-level ansatz](../../img/qumode/threelevel_fig1.png)

The panels show the loss history, the angles \( \theta_q,\varphi_q,\varphi_{\mathrm{SB}} \) of each block, the sideband detunings, and the transmon populations after every block: a block can leave population in \( e \) and \( f \), and the optimized circuit as a whole brings the transmon back to \( g \), where the target is read. The closure of the control subspace concerns the *oscillator* levels, not the transmon.

```python
V = Qumode.pauli_gate('XZ', 2.0)                                                      # a two-qubit-like gate on a 4-level qumode
r2 = Qumode(4).synthesize_unitary(V, 'sideband3', depth=12, budget=3000, restarts=2, seed=0, device=dev)
print(r2, '| %.2f us' % r2.ansatz.duration(r2.params, r2.depth))                      # -> loss 8.5e-07, fidelity 0.9983
fig = Qumode.plot_sideband3_circuit(r2)
```

![Unitary synthesis with the three-level ansatz](../../img/qumode/threelevel_fig2.png)

## Exact gradients and the classifier loss

The losses are differentiated analytically with Fréchet derivatives of the pulse exponentials. A finite-difference check:

```python
def fd(f, x, h=1e-6):
    g = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = h; g[i] = (f(x + e) - f(x - e)) / (2 * h)
    return g

A5 = ThreeLevelSidebandAnsatz(5); depth = 4; rg = np.random.default_rng(2)
x5 = A5.initial_guess(depth, rg); x5[3::4] = rg.uniform(-1, 1, depth)
psi = rg.normal(size=5) + 1j * rg.normal(size=5); psi /= np.linalg.norm(psi)
g_exact = A5.state_loss_and_grad(x5, depth, psi)[1]
print('max |analytic - finite difference| = %.1e' % np.abs(g_exact - fd(lambda z: A5.state_loss_and_grad(z, depth, psi)[0], x5)).max())   # -> 5.1e-11
```

For classification, an input is encoded as the amplitudes of the first \( L \) oscillator levels with the transmon in \( g \), and the output is the probability of finding the transmon in \( g \) after the circuit, \( p(1|x)=\langle\psi|U^{\dagger}\Pi_g U|\psi\rangle \) (all simulated oscillator levels count, there is no postselection). `classifier_probabilities` returns it for a batch, and `classifier_loss_and_grad` returns the mean Bernoulli negative log-likelihood and its exact gradient, including the chain rule of `delta_max` and `theta_bounds`.

```python
Ac = ThreeLevelSidebandAnsatz(9, dev, delta_max=2.0, theta_bounds=(np.pi / 18, 2 * np.pi))
xc = np.random.default_rng(3).normal(size=16)                                         # 4 layers
batch = np.random.default_rng(4).normal(size=(6, 9)); batch /= np.linalg.norm(batch, axis=1, keepdims=True)
labels = np.array([1, 0, 1, 0, 1, 0])
print('p(1|x) =', np.round(Ac.classifier_probabilities(xc, 4, batch), 3))
loss, grad = Ac.classifier_loss_and_grad(xc, 4, batch, labels)
print('loss = %.4f, |grad| = %.3f' % (loss, np.linalg.norm(grad)))
```

## Noise

The same pulses can be simulated with a Lindblad master equation (relaxation \( e\to g \) and \( f\to e \), pure dephasing of the \( g\)–\( e \) and \( e\)–\( f \) coherences, and oscillator loss), with the rates of the device scaled by a factor `scale`. `noisy_state_fidelity` evolves \( |g,0\rangle \) and returns the overlap with the target, `noisy_process_fidelity` the process fidelity of a unitary (it costs \( L^2 \) evolutions), `evolve_density` evolves any operator, and `heisenberg_observable` propagates an observable backwards through the noisy circuit, so that a *shared* circuit (a classifier head) needs one backward propagation instead of one forward propagation per input.

```python
scales = [0.0, 0.5, 1.0, 2.0, 4.0]
fid = [Ast.noisy_state_fidelity(res.params, res.depth, q.fock(3), s) for s in scales]
for s, f in zip(scales, fid): print(f'noise x{s:3.1f}: fidelity of |3> = {f:.4f}')                  # -> fidelity 1.000 at s = 0, 0.944 at s = 1, 0.797 at s = 4
fig, ax = plt.subplots(figsize=(5, 3.4))
ax.plot(scales, fid, 'o-'); ax.set_xlabel('noise multiplier'); ax.set_ylabel(r'fidelity of $|3\rangle$')
ax.set_title(f'{Ast.duration(res.params, res.depth):.1f} us circuit'); plt.tight_layout()
```

![Fidelity of the prepared state against the noise multiplier](../../img/qumode/threelevel_fig3.png)

!!! note "What the model contains"
    The default model keeps only the resonant carriers and photon-number-dependent shifts (`carrier_offres=False`, as in the classification manuscript); set `carrier_offres=True` to include the off-resonant carrier couplings and the detunings given by `alpha`. The oscillator cutoff has one guard level beyond the control dimension; the results do not change when more levels are simulated (use `cutoff=` in the noisy-evaluation methods to check). The numbers of the nominal calibration describe the device of that manuscript and are not predictions for other hardware.
