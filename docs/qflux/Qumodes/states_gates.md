# States, Gates and Wigner Functions

This page introduces the basic objects of the `Qumode` class: the states of an oscillator, the native gates that act on them, and the phase-space picture that makes non-classical states visible.

## Fock, coherent and cat states

The functions `vacuum()`, `fock(n)`, `coherent(alpha)` and `state(amplitudes)` return arrays of Fock amplitudes. `probabilities(state)` gives the photon-number distribution and `mean_photon_number(state)` its mean. A coherent state \( |\alpha\rangle \) has a Poisson distribution with mean \( |\alpha|^{2} \), whereas a Fock state \( |n\rangle \) has exactly \( n \) quanta.

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode

q = Qumode(cutoff=20)
vac, fock3 = q.vacuum(), q.fock(3)
coh = q.coherent(1.5 * np.exp(1j * np.pi / 4))              # |alpha| = 1.5

print('mean photon numbers:', q.mean_photon_number(vac), q.mean_photon_number(fock3), q.mean_photon_number(coh))

fig, ax = plt.subplots(1, 3, figsize=(13, 3.2), sharey=True)
for a, (name, s) in zip(ax, [('vacuum', vac), ('Fock state |3>', fock3), ('coherent state', coh)]):
    a.bar(range(12), q.probabilities(s)[:12]); a.set_title(name); a.set_xlabel('photon number n')
ax[0].set_ylabel('probability'); plt.tight_layout()
```

![Photon-number distributions](../../img/qumode/states_gates_fig1.png)

## The Wigner function

The Wigner function \( W(x,p) \) is a quasi-probability distribution on phase space. It can be negative, and **negative values are a hallmark of non-classical states**. The vacuum and coherent states are Gaussian blobs, positive everywhere; a Fock state \( |n\rangle \) shows \( n \) concentric rings of alternating sign; and a superposition of two coherent states (a *cat state*) shows interference fringes between its two lobes.

```python
cat = q.state(q.coherent(2.0) + q.coherent(-2.0))            # even cat state, normalized

fig, ax = plt.subplots(1, 4, figsize=(16, 3.6))
for a, (name, s) in zip(ax, [('vacuum', vac), ('|3>', fock3), ('coherent state', coh), ('cat state', cat)]):
    q.plot_wigner(s, ax=a, lim=5, title=name)
plt.tight_layout()
```

![Wigner functions of four states](../../img/qumode/states_gates_fig2.png)

`q.wigner(state)` returns the grid and the values, `(xvec, W)`, if you want to process them yourself. For a multimode state, `q.wigner(state, mode=i)` returns the Wigner function of the reduced state of mode `i`.

## Native gates and circuits

A `QumodeCircuit` collects the native gates `displace`, `squeeze`, `rotate`, `kerr`, `cubic_phase`, `beamsplitter` and `loss`. The circuit is created with `q.circuit()` and applied with `circuit.run(state)`; every gate method returns the circuit, so calls can be chained.

- Displacing the vacuum gives a coherent state.
- Squeezing narrows one quadrature of the Wigner function at the expense of the other.
- The **Kerr gate** is non-Gaussian: acting on a coherent state it bends the Gaussian blob into a banana and, for larger strengths, splits it into a cat state.

```python
alpha = 1.5
displaced = q.circuit().displace(alpha)                        # D(alpha)|0> = |alpha>
squeezed  = q.circuit().squeeze(0.6)                           # squeezed vacuum S(0.6)|0>
kerr      = q.circuit().displace(alpha).kerr(0.08)             # Kerr gate on a coherent state
print(kerr)

fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for a, (name, c) in zip(ax, [('displaced vacuum', displaced), ('squeezed vacuum', squeezed), ('coherent state + Kerr gate', kerr)]):
    q.plot_wigner(c.run(vac), ax=a, lim=5, title=name)
plt.tight_layout()
print(q.fidelity(displaced.run(vac), q.coherent(alpha)))       # 1.0
```

![Wigner functions after native gates](../../img/qumode/states_gates_fig3.png)

## Gates as matrices, and the effect of the cutoff

For small systems `circuit.unitary()` returns the full matrix: its columns are the images of the Fock states. Because the Fock space is truncated, a gate that moves population above the cutoff is *not exactly unitary*: the norm of a column is the probability that stays inside the truncated space. This is a quick test of whether the cutoff is large enough.

```python
for cutoff in (6, 12, 20):
    U = Qumode(cutoff).circuit().displace(1.5).unitary()
    print(f'cutoff {cutoff:2d}: norm of the image of |0> = {np.linalg.norm(U[:, 0]):.6f}, of |5> = {np.linalg.norm(U[:, 5]):.6f}')
```

!!! tip "Circuits can be reused"
    A circuit is just a list of gates. It can be run on any state, repeated with `circuit.repeated(k)`, appended to another circuit with `circuit.extend(other)`, and turned into a matrix with `unitary()`.
