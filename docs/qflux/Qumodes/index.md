# Qumodes and Hybrid Qubit–Qumode Devices: Documentation and User Guide

A **qumode** is a quantum harmonic oscillator used as an information carrier: a vibrational mode of a molecule, a mode of a microwave cavity, a phonon or a mechanical resonator. Unlike a qubit, a qumode has an unbounded ladder of energy levels (Fock states \( |0\rangle, |1\rangle, |2\rangle, \dots \)) and continuous variables (position and momentum), which makes it the natural language for electron–vibration coupling, bosonic lattices and light–matter interaction. When a qumode is coupled to a qubit, the resulting **hybrid qubit–qumode device** can prepare non-Gaussian states and implement arbitrary unitaries on the oscillator.

This section of the documentation describes the `Qumode` class of `qflux`, which collects the tools of the Part VIII tutorial *Hybrid Qubit–Qumode Devices* in one object:

- states, operators and the native continuous-variable gates (displacement, squeezing, rotation, Kerr, beamsplitter, cubic phase, photon loss);
- bosonic Hamiltonians and their exact time evolution, which serves as a reference for circuits;
- first-order Trotter circuits for the vibronic-coupling and Bose–Hubbard models, and open-system dynamics with photon loss;
- observables: photon-number distributions, entanglement, energies and Wigner functions;
- variational optimization, and state preparation and unitary synthesis with three universal hybrid gate sets: echoed conditional displacement with qubit rotations (ECD+R), SNAP gates with displacements (SNAP+D), and carrier and sideband pulses;
- electronic-structure VQE: the qubit Hamiltonian of H₂, its mapping to one qumode, and ECD-VQE and SNAP-VQE with exact gradients.

Everything is implemented with NumPy and SciPy; [PyTorch](https://pytorch.org) (training of the sideband ansatz with automatic differentiation) is optional.

!!! note "Importing the module"
    The examples in this section use `from qflux.qumode import Qumode`; no additional installation is needed beyond `qflux` itself.

## A first example

```python
import numpy as np
from qflux.qumode import Qumode

q = Qumode(cutoff=10, n_modes=2)                              # two modes, truncated at 10 Fock levels
vib = dict(omega1=0.5, omega2=0.65, lam=0.12, kappa1=0.08, kappa2=-0.04)

circuit = q.vibronic_circuit(t=1.0, steps=20, **vib)          # Trotter circuit of native gates
psi = circuit.run(q.vacuum())                                 # run it on the vacuum
exact = q.evolve_exact(q.vibronic_hamiltonian(**vib), q.vacuum(), 1.0)   # exact reference
print(q.fidelity(exact, psi))                                 # 0.999988
```

## Guide to this section

| Page | What you will learn |
| --- | --- |
| [Anatomy of a Qumode Simulation](basics.md) | The ingredients of a simulation: the system, the initial state, the Hamiltonian, and the Trotter time grid |
| [States, Gates and Wigner Functions](states_gates.md) | Fock, coherent and cat states, native gates, and phase-space pictures |
| [Vibronic Coupling](vibronic.md) | Trotter circuit for two coupled vibrational modes, validation and convergence |
| [Bose–Hubbard Dimer](bose_hubbard.md) | Tunnelling of bosons between two sites and energy conservation |
| [Photon Loss and Open Dynamics](open_qumodes.md) | Pure-loss channels, decoherence of cat states, open vibronic dynamics |
| [Variational Optimization](variational.md) | Learning circuit parameters: coherent states, the Hong–Ou–Mandel effect, custom problems |
| [State Preparation and Gate Synthesis](synthesis.md) | Compiling Fock states and unitaries with ECD+R and SNAP+D |
| [The Carrier–Sideband Ansatz](sideband.md) | Leakage and the closing angle, synthesis with hardware-native pulses, state preparation by elimination, direct synthesis and the leakage test |
| [The Three-Level Transmon Ansatz](threelevel.md) | The device-level sideband ansatz for a g–e–f transmon: calibration, closure for any detuning, the EF pulse, the settings that matter for an experiment (EF pulse strength, one-sided detuning window `delta_range='auto'`, dynamical phase), the full list of options and defaults, and the one-sided detuning window and the dynamical phase of the f level, synthesis, exact gradients, classifier loss and Lindblad noise |
| [Electronic-Structure VQE](electronic_structure.md) | Mapping the H₂ Hamiltonian to a qumode and solving it with ECD and SNAP trial states |
| [Source Code](qumode_api.md) | The API reference |

## Conventions

- A system has `n_modes` modes, each truncated at `cutoff` Fock levels. States are arrays of shape `(cutoff,)*n_modes` (kets) or `(cutoff,)*2*n_modes` (density matrices).
- With `hbar=2` (the default) the position is \( \hat{x} = \hat{a} + \hat{a}^{\dagger} \). Pass `hbar=1` for \( \hat{x} = (\hat{a}+\hat{a}^{\dagger})/\sqrt{2} \).
- Gates: \( D(\alpha) = e^{\alpha \hat{a}^{\dagger} - \alpha^{*} \hat{a}} \), \( S(z) = e^{(z^{*}\hat{a}^{2} - z \hat{a}^{\dagger 2})/2} \), \( R(\phi) = e^{i\phi \hat{n}} \), \( K(\kappa) = e^{i\kappa \hat{n}^{2}} \), and the beamsplitter \( \mathrm{BS}(\theta,\phi) = e^{\theta(e^{i\phi}\hat{a}_1\hat{a}_2^{\dagger} - e^{-i\phi}\hat{a}_1^{\dagger}\hat{a}_2)} \).
- Gate matrix elements are computed on a larger Fock space and then truncated to `cutoff`.
- Wigner functions use \( \hbar = 1 \), so that the vacuum has \( W(0,0) = 1/\pi \).

## Version, notebooks and reference

This documentation describes version **0.7.1** of `qflux.qumode`; the [Release Notes](release_notes.md) list what changed since 0.6.0.

An executable version of this guide, `Qumode_tutorial.ipynb`, can be opened in [Google Colab](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/Qumode_tutorial.ipynb). Its Section 7 covers the carrier–sideband ansatz (including state preparation for \( L=3 \), direct synthesis and the leakage test, and in 7.7 the three-level device model) and its Section 8 the electronic-structure VQE. The theory behind each construction, and the scripts used in the manuscript, are in the Supporting Information of Part VIII of the QFlux tutorial series.

Two further notebooks use the three-level model of [The Three-Level Transmon Sideband Ansatz](threelevel.md): [`jaynes_cummings_control_qflux.ipynb`][nb-jc] optimizes a qutrit shift gate and a state transfer for an oscillator coupled to a transmon qutrit, analyzes result files and tests the sensitivity of the controls to the device model (with an optional PyTorch/GPU step), and [`sideband_qml_tutorial.ipynb`][nb-qml] trains and tests a sideband classifier with exact gradients and Lindblad noise.

<!-- TODO: replace the two URLs below by the final locations of the notebooks. -->
[nb-jc]: https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/jaynes_cummings_control_qflux.ipynb
[nb-qml]: https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/sideband_qml_tutorial.ipynb
