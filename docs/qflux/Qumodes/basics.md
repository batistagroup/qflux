# Anatomy of a Qumode Simulation

To run a qumode simulation, we need to define some key quantities. This page walks you through the process of defining them within `qflux`.

As a reminder, the task at hand is to compute the time evolution of a state of one or more bosonic modes according to the Schrödinger equation,

\[ \left| \psi (t) \right\rangle = e^{- i H t} \left| \psi_{0} \right\rangle, \]

in units with \( \hbar = 1 \) for the Hamiltonian. A quantum computer built from native continuous-variable gates cannot apply \( e^{-iHt} \) in one step, so we approximate it with the first-order **Trotter formula**

\[ e^{-iHt} \approx \Big[ \prod_{j} e^{-i H_{j} t/k} \Big]^{k}, \qquad H = \sum_j H_j , \]

in which every factor is a native gate. To do this, we must:

- Define the system: the number of modes and the Fock cutoff.
- Define the initial state \( \psi_{0} \).
- Define the Hamiltonian describing the system of interest.
- Define the total time \( t \) and the number of Trotter steps \( k \).

## Definition of the System

The system is an instance of the `Qumode` class. It stores the Fock cutoff (`cutoff`, the number of levels kept per mode), the number of modes (`n_modes`) and the quadrature convention (`hbar`, default 2).

```python
from qflux.qumode import Qumode

q = Qumode(cutoff=10, n_modes=2)
print(q)
```

The Hilbert space has dimension `cutoff ** n_modes`. States are stored as arrays with one axis per mode, so that `psi[n1, n2]` is the amplitude of the Fock state \( |n_1, n_2\rangle \).

!!! warning "Choosing the cutoff"
    The cutoff must be larger than the number of excitations that the dynamics can populate. A useful diagnostic is the **norm retained in the truncated space**: if a circuit that should be unitary returns a state whose norm is clearly below one, population has leaked above the cutoff and the cutoff has to be increased.

## Definition of the Initial State

The initial state is the object \( \psi_{0} \). The `Qumode` class provides the common choices:

```python
vac   = q.vacuum()                  # |0, 0>
fock  = q.fock(2, 0)                # two quanta in mode 1, none in mode 2
coh   = q.coherent([1.0, 0.5j])     # product of coherent states |alpha_1>|alpha_2>
```

A coherent state \( |\alpha\rangle \) is the closest quantum analogue of a classical oscillation with amplitude \( \alpha \); in the Fock basis,

\[ \left| \alpha \right\rangle = e^{-\frac{1}{2}|\alpha|^{2}} \sum_{n=0}^{\text{cutoff}-1} \frac{\alpha^{n}}{\sqrt{n!}} \left| n \right\rangle . \]

`qflux` also provides functionality for **custom state initialization**: any array of amplitudes of the right size can be turned into a normalized state with `q.state(...)`. As an example, a two-mode state with one quantum shared between the modes:

```python
import numpy as np

def shared_quantum(cutoff):
    """(|1,0> + i |0,1>) / sqrt(2) as an array of Fock amplitudes."""
    psi = np.zeros((cutoff, cutoff), dtype=complex)
    psi[1, 0] = 1.0
    psi[0, 1] = 1.0j
    return psi

psi0 = q.state(shared_quantum(q.cutoff))
print(q.probabilities(psi0)[:2, :2])
```

## Defining the Hamiltonian

The next step is to define the Hamiltonian. In `qflux.qumode` a bosonic Hamiltonian is a sum of products of mode operators,

\[ H = \sum_{j} c_{j} \; O_{j,1} O_{j,2} \cdots , \]

stored symbolically in the `BosonicHamiltonian` class, so that the same object can be turned into a matrix for any cutoff. The available operators are `'a'`, `'ad'`, `'n'`, `'q'` (equal to \( \hat{a}+\hat{a}^{\dagger} \)), `'x'`, `'p'` and `'I'`.

`qflux` provides two Hamiltonians out of the box, which are used throughout this section. The two-mode **vibronic-coupling** Hamiltonian,

\[ H = \omega_{1}\hat{n}_{1} + \omega_{2}\hat{n}_{2} + \lambda\, \hat{q}_{1}\hat{q}_{2} + \kappa_{1}\hat{q}_{1} + \kappa_{2}\hat{q}_{2}, \qquad \hat{q} = \hat{a}+\hat{a}^{\dagger}, \]

and the two-site **Bose–Hubbard** Hamiltonian,

\[ H = J\left( \hat{a}_{1}^{\dagger}\hat{a}_{2} + \hat{a}_{2}^{\dagger}\hat{a}_{1} \right) + \frac{U}{2} \sum_{i=1,2} \hat{n}_{i}\left( \hat{n}_{i} - 1 \right). \]

```python
vib = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)
bh  = dict(J=1.0, U=1.5)

H_vib = q.vibronic_hamiltonian(**vib)
H_bh  = q.bose_hubbard_hamiltonian(**bh)
print(H_vib, H_bh)
print(H_vib.matrix(10).shape)        # dense matrix on a cutoff of 10
```

`qflux` also supports **arbitrary customization** of the Hamiltonian with the `.hamiltonian(terms)` method. A term is a pair `(coefficient, [(operator, mode), ...])`. For example, a single Kerr oscillator \( H = \omega \hat{n} + \frac{K}{2}\hat{n}(\hat{n}-1) \) with a weak drive \( \epsilon\,\hat{q} \):

```python
q1 = Qumode(cutoff=20)
omega, K, eps = 1.0, 0.25, 0.1
H_custom = q1.hamiltonian([
    (omega,  [('n', 0)]),
    (K / 2,  [('n', 0), ('n', 0)]),
    (-K / 2, [('n', 0)]),
    (eps,    [('q', 0)]),
])
print(H_custom)
```

## Definition of the Time Grid

Given a total propagation time \( t \) and a number of Trotter steps \( k \), each Trotter layer evolves the system by \( \Delta t = t/k \). There are two ways to compute the dynamics.

**Exact evolution** diagonalizes the Hamiltonian on a Fock space enlarged by a few levels and truncates the result, so that it can serve as a reference that is free of the simulation cutoff:

```python
psi_exact = q.evolve_exact(H_vib, q.vacuum(), t=1.0)

times = [0.0, 0.5, 1.0]                               # a list of times gives a list of states
states = q.evolve_exact(H_vib, q.vacuum(), times)
```

**Trotter circuits** are built with `q.vibronic_circuit(..., t, steps)` and `q.bose_hubbard_circuit(..., t, steps)`; `steps` is the number of layers \( k \). The circuit is a list of native gates that can be run on any state:

```python
circuit = q.vibronic_circuit(t=1.0, steps=20, **vib)
print(circuit)                                         # QumodeCircuit(n_modes=2, cutoff=10, 200 gates)
psi = circuit.run(q.vacuum())
print(q.fidelity(psi_exact, psi))
```

To follow the whole trajectory with one pass, build a **single layer** with `steps=1` and `t=dt`, and apply it repeatedly with `q.trajectory`:

```python
k, t = 20, 1.0
layer = q.vibronic_circuit(t=t / k, steps=1, **vib)
states = q.trajectory(layer, q.vacuum(), k)            # states after 0, 1, ..., k layers
times = np.arange(k + 1) * t / k
```

The following pages use these ingredients for specific physical problems.
