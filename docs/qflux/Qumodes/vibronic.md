# Vibronic Coupling

Molecules are not static: electronic transitions couple to vibrations, and vibrational modes couple to each other. A minimal model of two coupled vibrational modes with linear displacements is the vibronic-coupling Hamiltonian

\[ H = \omega_{1}\hat{n}_{1} + \omega_{2}\hat{n}_{2} + \lambda\, \hat{q}_{1}\hat{q}_{2} + \kappa_{1}\hat{q}_{1} + \kappa_{2}\hat{q}_{2}, \qquad \hat{q}_{i} = \hat{a}_{i}+\hat{a}_{i}^{\dagger}. \]

The first two terms are two harmonic oscillators, the third mixes them, and the last two displace them. All terms are generators of native continuous-variable gates, so the evolution can be simulated with a circuit of rotations, displacements, squeezers and beamsplitters.

## The Trotter circuit

Each Trotter layer of duration \( \Delta t = t/k \) applies

- the free rotation \( e^{-i\omega_{i}\Delta t\,\hat{n}_{i}} = R(-\omega_{i}\Delta t) \);
- the linear term \( e^{-i\kappa_{i}\Delta t\,\hat{q}_{i}} = D(-i\kappa_{i}\Delta t) \), a displacement with an *imaginary* amplitude (the term \( \kappa\hat{q} \) generates displacements along momentum);
- the bilinear coupling \( e^{-ig\,\hat{q}_{1}\hat{q}_{2}} \), with \( g = \lambda\Delta t \).

The coupling is decomposed in two steps. Writing \( \hat{q}_{1}\hat{q}_{2} = \tfrac{1}{2}(\hat{q}_{+}^{2}-\hat{q}_{-}^{2}) \) with \( \hat{q}_{\pm} = (\hat{q}_{1}\pm\hat{q}_{2})/\sqrt{2} \), a 50:50 beamsplitter turns the coupling into two independent quadratic phases,

\[ e^{-ig\,\hat{q}_{1}\hat{q}_{2}} = \mathrm{BS}\!\left(\tfrac{\pi}{4},0\right) \Big[ e^{-ig\hat{q}_{1}^{2}/2}\, e^{+ig\hat{q}_{2}^{2}/2} \Big] \mathrm{BS}^{\dagger}\!\left(\tfrac{\pi}{4},0\right), \]

and each quadratic phase is a squeezer and a rotation, \( e^{\mp ig\hat{q}^{2}/2} \simeq R(\mp g)\,S(g,\pm\pi/2) \), because \( \hat{q}^{2} = \hat{a}^{2}+\hat{a}^{\dagger 2}+2\hat{n}+1 \). This last relation holds to first order in \( g \), with corrections of the same order as the Trotter error.

`q.vibronic_circuit(..., t, steps)` builds all of this for you:

```python
import numpy as np
from qflux.qumode import Qumode

q = Qumode(cutoff=10, n_modes=2)
vib = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)

circuit = q.vibronic_circuit(t=1.0, steps=20, **vib)
print(circuit)
```

## Running and validating the circuit

A circuit that runs without errors is not necessarily a circuit for the Hamiltonian you meant. The safest habit is to compare with an exact reference. `q.evolve_exact` exponentiates the Hamiltonian on a larger Fock space and truncates, so it does not depend on the simulation cutoff.

```python
H = q.vibronic_hamiltonian(**vib)
psi_exact = q.evolve_exact(H, q.vacuum(), t=1.0)
psi = circuit.run(q.vacuum())

pops = lambda s: [abs(s[i, j])**2 for i, j in [(0, 0), (1, 0), (0, 1)]]
print('exact  :', np.round(pops(psi_exact), 6))
print('Trotter:', np.round(pops(psi), 6))
print('overlap with the exact state:', q.fidelity(psi_exact, psi))
```

For these parameters the circuit with 20 layers has an overlap of 0.999988 with the exact state.

## Photon numbers and entanglement

The vibronic coupling entangles the two modes. `q.plot_output_state(psi)` shows the joint photon-number distribution, the distribution of each mode and the Schmidt spectrum of the state; the entropy of the Schmidt spectrum quantifies the entanglement.

```python
print('entanglement entropy:', q.entanglement_entropy(psi))
print('mean photon numbers :', q.mean_photon_number(psi, 0), q.mean_photon_number(psi, 1))
fig = q.plot_output_state(psi)
```

![Output state of the vibronic circuit](../../img/qumode/vibronic_fig1.png)

## Energy

The energy \( E = \langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle \) can be computed from the Fock amplitudes with analytic sums (no matrix is built), or as a matrix expectation value. The two agree to round-off:

```python
print('analytic sums:', q.vibronic_energy(psi, **vib))
print('matrix       :', q.expectation(H.matrix(10), psi).real)
```

## How many Trotter layers?

`q.trotter_convergence` compares the circuit with the exact evolution for several numbers of layers and returns the state infidelity and the energy error. For a first-order product formula the energy error should halve when the number of layers doubles. A curve that *levels off* would signal a circuit that does not implement the Hamiltonian (a modeling error), not a Trotter error.

```python
conv = q.trotter_convergence('vibronic', [2, 4, 8, 16, 32, 64], 1.0, **vib)
for n, e in zip(conv['steps'], conv['energy error']):
    print(f'{int(n):3d} layers: energy error {e:.2e}')
fig = q.plot_trotter_convergence(conv)
```

![Trotter convergence](../../img/qumode/vibronic_fig2.png)

!!! warning "Strong coupling"
    Written with \( \hat{x}_i = \hat{a}_i + \hat{a}_i^{\dagger} \), the Hamiltonian is \( \sum_i \omega_i (\hat{x}_i^2 + \hat{p}_i^2)/4 + \lambda \hat{x}_1 \hat{x}_2 + \dots \), which is bounded from below only if the quadratic form in \( \hat{x} \) is positive definite, i.e. for \( \lambda^{2} < \omega_{1}\omega_{2}/4 \) (\( \lambda < 0.285 \) for the parameters above). For stronger coupling the dynamics is unstable and photon numbers grow exponentially, so a fixed Fock cutoff leaks and the simulated populations are dominated by truncation. Check `np.vdot(psi, psi)` after a circuit whenever the parameters change.
