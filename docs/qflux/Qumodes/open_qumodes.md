# Photon Loss and Open Dynamics

Real oscillators lose energy to their environment. For photons the dominant process is loss, which is described by a **pure-loss channel** with transmissivity \( \eta = e^{-\kappa\tau} \): over a time \( \tau \), each photon survives with probability \( \eta \). The channel is *not unitary*, so it acts on density matrices; `qflux` implements it with the Kraus operators

\[ K_{j} = \sqrt{\frac{(1-\eta)^{j}}{j!}}\; \eta^{\hat{n}/2}\, \hat{a}^{\,j}, \qquad \rho \rightarrow \sum_{j} K_{j}\,\rho\,K_{j}^{\dagger}. \]

A circuit that contains a `loss` gate is run on a density matrix; if you pass a state vector it is promoted automatically. Alternating a unitary Trotter layer and a loss channel simulates a Lindblad evolution (compare with the dilation approach of the [Open Systems](../Open_Systems/basics.md) section).

## A lossy coherent state

A coherent state stays coherent under loss, with \( \alpha \rightarrow \sqrt{\eta}\,\alpha \), so the mean photon number becomes \( \eta|\alpha|^{2} \).

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode

q = Qumode(cutoff=20)
eta = 0.5
rho = q.circuit().loss(eta).run(q.coherent(2.0))
print('trace =', np.trace(rho.reshape(20, 20)).real)                       # 1.0
print('mean photon number =', q.mean_photon_number(rho), ' expected eta |alpha|^2 =', eta * 4.0)
```

## Decoherence of a cat state

A cat state loses its interference fringes under loss: the negativity of the Wigner function decays faster than the photon number. This is why non-classical states are so fragile.

```python
cat = q.state(q.coherent(2.0) + q.coherent(-2.0))

fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
q.plot_wigner(cat, ax=ax[0], lim=5, title='cat state')
q.plot_wigner(q.circuit().loss(0.9).run(cat), ax=ax[1], lim=5, title='after loss, eta = 0.9')
q.plot_wigner(q.circuit().loss(0.6).run(cat), ax=ax[2], lim=5, title='after loss, eta = 0.6')
plt.tight_layout()
```

![A cat state under photon loss](../../img/qumode/open_qumodes_fig1.png)

## Open vibronic dynamics

`q.open_vibronic_circuit(..., loss1, loss2, t, steps)` is the vibronic Trotter layer followed by a loss channel on each mode, with loss rates `loss1` and `loss2`. We compare the dynamics with and without loss, following the density matrix along the trajectory.

!!! warning "Choose a stable coupling"
    The vibronic Hamiltonian is dynamically unstable when \( \lambda > \sqrt{\omega_{1}\omega_{2}}/2 \approx 0.285 \) (see [Vibronic Coupling](vibronic.md)). Photon numbers then grow exponentially, a Fock cutoff of 8 keeps only about 30% of the norm after \( t=10 \) even without loss, and any comparison between the two runs is dominated by truncation. The example below uses \( \lambda = 0.2 \), for which the cutoff retains more than 99.8% of the norm. The last panel shows the retained norm so that you can check this for any parameters.

```python
q8 = Qumode(cutoff=8, n_modes=2)
dyn = dict(omega1=0.5, omega2=0.65, lam=0.2, kappa1=0.08, kappa2=-0.04)
t_total, n_steps = 10.0, 100
dt = t_total / n_steps
rho0 = q8.density_matrix(q8.vacuum())

results = {}
for label, (g1, g2) in {'no loss': (0.0, 0.0), 'with loss (0.10, 0.06)': (0.10, 0.06)}.items():
    layer = q8.open_vibronic_circuit(loss1=g1, loss2=g2, t=dt, steps=1, **dyn)
    rhos = q8.trajectory(layer, rho0, n_steps)
    results[label] = dict(
        p00=[q8.probabilities(r)[0, 0] for r in rhos],
        p1=[q8.probabilities(r)[1, 0] + q8.probabilities(r)[0, 1] for r in rhos],
        n=[q8.mean_photon_number(r, 0) + q8.mean_photon_number(r, 1) for r in rhos],
        norm=[np.trace(r.reshape(64, 64)).real for r in rhos])

tt = np.arange(n_steps + 1) * dt
fig, ax = plt.subplots(1, 4, figsize=(19, 3.8))
for label, res in results.items():
    for a, key in zip(ax, ['p00', 'p1', 'n', 'norm']):
        a.plot(tt, res[key], label=label)
for a, title in zip(ax, ['vacuum population', 'one-photon populations', 'mean photon number', 'retained norm']):
    a.set_title(title); a.set_xlabel('time'); a.legend(fontsize=8)
plt.tight_layout()
```

![Open vibronic dynamics](../../img/qumode/open_qumodes_fig2.png)

Loss returns population to the vacuum: at late times the open evolution has a higher vacuum population and a lower mean photon number than the closed one.
