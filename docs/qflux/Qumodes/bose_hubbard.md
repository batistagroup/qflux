# Bose–Hubbard Dimer

The two-site Bose–Hubbard model describes bosons (photons, phonons, cold atoms) hopping between two sites with an on-site repulsion,

\[ H = J\left( \hat{a}_{1}^{\dagger}\hat{a}_{2} + \hat{a}_{2}^{\dagger}\hat{a}_{1} \right) + \frac{U}{2} \sum_{i=1,2} \hat{n}_{i}\left( \hat{n}_{i} - 1 \right). \]

The hopping term is a beamsplitter, and the on-site term, which is *non-Gaussian*, is the Kerr gate: \( e^{-i(U\Delta t/2)\,\hat{n}(\hat{n}-1)} = K(r)\,R(-r) \) with \( r = -U\Delta t/2 \). The total number of bosons is conserved, so a state with two bosons on site 1, \( |2,0\rangle \), only ever populates \( |0,2\rangle \), \( |1,1\rangle \) and \( |2,0\rangle \).

## Trotter circuit and final populations

```python
import numpy as np
from qflux.qumode import Qumode

q = Qumode(cutoff=10, n_modes=2)
bh = dict(J=1.0, U=1.5)

circuit = q.bose_hubbard_circuit(t=1.086, steps=20, **bh)
psi = circuit.run(q.fock(2, 0))
print([round(abs(psi[i, j])**2, 4) for i, j in [(0, 2), (1, 1), (2, 0)]])    # [0.5224, 0.2357, 0.2419]
```

A large part of the population has tunnelled to the other site. The exact evolution gives the same populations to \( 5\times10^{-4} \):

```python
H = q.bose_hubbard_hamiltonian(**bh)
exact = q.evolve_exact(H, q.fock(2, 0), 1.086)
print([round(abs(exact[i, j])**2, 4) for i, j in [(0, 2), (1, 1), (2, 0)]])  # [0.5225, 0.2352, 0.2423]
```

## Tunnelling dynamics

`q.trajectory(layer, state, n)` applies a one-layer circuit repeatedly and returns all intermediate states, so the whole time evolution costs one pass. The exact populations come from `q.evolve_exact` evaluated at a list of times.

```python
import matplotlib.pyplot as plt

k, t_end = 20, 1.086
layer = q.bose_hubbard_circuit(t=t_end / k, steps=1, **bh)                  # one Trotter layer
states = q.trajectory(layer, q.fock(2, 0), k)
times = np.arange(k + 1) * t_end / k
conf = [(0, 2), (1, 1), (2, 0)]
pops = [[abs(s[i, j])**2 for i, j in conf] for s in states]

tt = np.linspace(0, t_end, 60)
exact_states = q.evolve_exact(H, q.fock(2, 0), tt)
pops_exact = np.array([[abs(s[i, j])**2 for i, j in conf] for s in exact_states])

fig, ax = plt.subplots(figsize=(6, 4))
q.plot_populations(times, pops, [r'$|0,2\rangle$', r'$|1,1\rangle$', r'$|2,0\rangle$'], exact=(tt, pops_exact), ax=ax)
ax.set_title('boson tunnelling (lines: exact propagation)')
```

![Tunnelling of two bosons](../../img/qumode/bose_hubbard_fig1.png)

## Energy conservation

`q.bose_hubbard_energy(state, J, U)` returns the hopping energy, the on-site energy and their sum. The exact dynamics conserves the total energy, so its drift along the Trotter trajectory measures the Trotter error. The initial state \( |2,0\rangle \) has \( E = U = 1.5 \); at the final time the circuit gives \( E \approx 1.4602 \), a 2.6% deviation that is the first-order Trotter error at \( k = 20 \) layers.

```python
E = np.array([q.bose_hubbard_energy(s, **bh) for s in states])       # columns: hopping, on-site, total

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(times, E[:, 0], label='hopping'); ax.plot(times, E[:, 1], label='on-site')
ax.plot(times, E[:, 2], 'k', lw=2, label='total')
ax.set_xlabel('time'); ax.set_ylabel('energy'); ax.legend()
print('energy at t = 1.086:', round(E[-1, 2], 4), '(initial state:', round(E[0, 2], 4), ')')
```

![Energy exchange](../../img/qumode/bose_hubbard_fig2.png)

To see the error shrink with the number of layers, use `q.trotter_convergence('bose-hubbard', [5, 10, 20, 40], 1.086, **bh)`.
