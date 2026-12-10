# Variational Optimization

Many circuits cannot be derived analytically, but their parameters can be *learned*. The variational loop is always the same:

1. a parameterized circuit \( U(\boldsymbol{\lambda}) \) prepares a state \( |\psi(\boldsymbol{\lambda})\rangle \);
2. a **cost function**, here the infidelity with a target state, measures how far the state is from the goal;
3. a classical optimizer (SciPy's BFGS, with finite-difference gradients) updates the parameters;
4. repeat until the cost stops decreasing.

The same loop underlies the state preparation and gate synthesis of the [next page](synthesis.md), where the cost is the infidelity of a state or the distance to a target unitary. Here it is demonstrated on two textbook problems with known answers, so that you can see that the optimizer finds them, and then on a problem of your own design.

## Learning a coherent state

`q.fit_coherent_state(alpha)` finds the displacement \( D(re^{i\varphi}) \) that prepares the coherent state \( |\alpha\rangle \) from the vacuum. The answer is known analytically (\( r=|\alpha| \), \( \varphi=\arg\alpha \)). The initial parameters are almost zero, so the fidelity starts at \( e^{-|\alpha|^{2}} \), the overlap of the vacuum with \( |\alpha\rangle \).

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode

q = Qumode(cutoff=6)
fit = q.fit_coherent_state(np.exp(1j * np.pi / 4), seed=0)         # target alpha with |alpha| = 1, arg = pi/4
print(f"r = {fit['r']:.4f}, phi = {fit['phi']:.4f} (pi/4 = {np.pi/4:.4f}), fidelity = {fit['fidelity']:.5f}")

fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
ax[0].plot(1 - np.array(fit['history'])); ax[0].set_xlabel('BFGS iteration'); ax[0].set_ylabel('fidelity')
q.plot_wigner(fit['state'], ax=ax[1], lim=4, title='learned state')
plt.tight_layout()
```

![Coherent-state fit](../../img/qumode/variational_fig1.png)

The fidelity reaches 0.9988, limited by the truncation of the coherent state at a cutoff of 6.

## The Hong–Ou–Mandel effect

When two photons enter the two ports of a 50:50 beamsplitter, \( |1,1\rangle \), they always leave together, in \( |2,0\rangle + |0,2\rangle \): the coincidence probability vanishes. `q.maximize_hom()` *discovers* this by maximizing \( P(|2,0\rangle)+P(|0,2\rangle) \) over the beamsplitter angle and phase. For a beamsplitter of angle \( \theta \) the bunching probability is \( \sin^{2}(2\theta) \), maximal at \( \theta=\pm\pi/4 \) for any phase.

```python
q2 = Qumode(cutoff=7, n_modes=2)
hom = q2.maximize_hom(seed=0)
print(f"theta = {hom['theta']:.4f} (pi/4 = {np.pi/4:.4f}), P(|2,0>) + P(|0,2>) = {hom['probability']:.6f}")

th = np.linspace(-np.pi / 2, np.pi / 2, 300)
fig, ax = plt.subplots(figsize=(5, 3.6))
ax.plot(th, np.sin(2 * th)**2); ax.axvline(hom['theta'], color='r', ls='--')
ax.set_xlabel('beamsplitter angle'); ax.set_ylabel('bunching probability'); ax.set_title(r'landscape $\sin^2(2\theta)$')
```

![Hong–Ou–Mandel landscape](../../img/qumode/variational_fig2.png)

## Your own problem

For any other problem, build the circuit inside a function of the parameters `x` and pass the cost to `q.optimize(build_state, cost, x0)`. As an example, we learn the squeezing amplitude and phase that prepare a given squeezed state:

```python
target = q.circuit().squeeze(0.5, 0.3).run(q.vacuum())                  # the state to reproduce
build  = lambda x: q.circuit().squeeze(x[0], x[1]).run(q.vacuum())      # circuit with parameters x = (r, phi)
cost   = lambda psi: 1 - q.fidelity(target, psi)                        # infidelity

x_opt, history = q.optimize(build, cost, x0=[0.1, 0.1], budget=100)
print(x_opt, history[-1])                                               # (0.5, 0.3) and an infidelity of ~1e-10
```

`q.optimize` returns the optimal parameters and the cost history. Keyword arguments select the SciPy method (`method='BFGS'`), the iteration budget (`budget`) and a stopping threshold (`threshold`).

!!! tip "Gradients"
    The optimizers use finite-difference gradients, which is simple and robust for tens of parameters. For circuits with hundreds of parameters, differentiate through the circuit with an automatic-differentiation library; the sideband ansatz offers a PyTorch implementation (see [The Carrier–Sideband Ansatz](sideband.md)).
