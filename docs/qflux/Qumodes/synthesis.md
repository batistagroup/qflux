# State Preparation and Gate Synthesis

A qumode coupled to a qubit can be programmed: given a target state or a target unitary on the oscillator, we look for a short circuit of native hybrid gates that implements it. There are two compilation tasks.

- **State preparation.** Find parameters \( \boldsymbol{\lambda} \) such that \( U(\boldsymbol{\lambda}) \) maps the vacuum, with the qubit in \( |0\rangle \), onto a target state \( |\psi\rangle \). The cost is
  \[ C_{\text{state}} = 1 - \big| \langle 0, \psi | U(\boldsymbol{\lambda}) | 0, 0 \rangle \big|^{2}. \]
- **Unitary synthesis.** Find parameters such that the qubit-ground block \( U_{nm} = \langle 0,n|U|0,m\rangle \) reproduces a target \( L\times L \) unitary \( V \). The cost is
  \[ C_{\text{unitary}} = \frac{1}{L^{2}} \sum_{n,m=0}^{L-1} \big| V_{nm} - U_{nm}(\boldsymbol{\lambda}) \big|^{2}. \]

Two ansatzes are available through the same interface (a third, based on carrier and sideband pulses, is the subject of [the next page](sideband.md)):

- **ECD+R** (`'ecd-rot'`): blocks \( \mathrm{ECD}(\beta)\,[R(\theta,\varphi)\otimes\mathbb{1}] \) acting on qubit \( \otimes \) qumode, with the echoed conditional displacement \( \mathrm{ECD}(\beta) = |0\rangle\langle 1|\otimes D(\beta/2) + |1\rangle\langle 0|\otimes D(-\beta/2) \). Each block has 4 real parameters.
- **SNAP+D** (`'snap-disp'`): blocks \( S(\boldsymbol{\theta})\,D(\alpha) \) on the qumode, where the SNAP gate \( S(\boldsymbol{\theta}) = \sum_n e^{i\theta_n}|n\rangle\langle n| \) applies an arbitrary phase to each Fock level. With the global phase fixed, each block has \( L+1 \) real parameters.

Both are universal, but universality says nothing about efficiency: the number of blocks needed depends on the target. The result of a synthesis is a `SynthesisResult` with the loss, the fidelity, the parameters, the history, the prepared state (`prepared_state()`) and the block matrix (`block()`). If a run stalls, the optimizer restarts from a new random guess (`restarts=`); pass `seed=` for reproducible runs.

## Preparing a Fock state

The Fock state \( |3\rangle \) is a hard target: it has a negative Wigner function and no Gaussian circuit can prepare it. SNAP+D needs 3 blocks:

```python
import numpy as np
from qflux.qumode import Qumode

q = Qumode(cutoff=10)
res_snap = q.synthesize_state(q.fock(3), 'snap-disp', depth=3, seed=5)
print(res_snap)                      # SynthesisResult(state, snap-disp, depth=3, params=33, loss=8.050e-12, fidelity=1.000000)
fig = q.plot_synthesis(res_snap)
```

![Preparation of the Fock state |3> with SNAP+D](../../img/qumode/synthesis_fig1.png)

The figure shows the learning curve, the Wigner functions of the target and of the prepared state, and the SNAP phases of each block. ECD+R needs about 8 blocks; its gradients are finite differences, so the run takes about half a minute:

```python
res_ecd = q.synthesize_state(q.fock(3), 'ecd-rot', depth=8, seed=5, restarts=3)
print(res_ecd)
fig = q.plot_synthesis(res_ecd)
```

![Preparation of the Fock state |3> with ECD+R](../../img/qumode/synthesis_fig2.png)

For ECD+R the last panel shows the amplitudes \( \beta_{j} \) of the conditional displacements in phase space, joined in block order: the circuit builds the state by a sequence of displacements of different size and direction.

## Synthesizing gates

A qumode with cutoff \( 2^{n} \) can be used as a register of \( n \) qubits (a \( 2^{n} \)-level qudit). `Qumode.pauli_gate('XZ', 2.0)` is the two-qubit gate \( e^{2i X_{1}Z_{2}} \) for \( L=4 \); the cubic phase gate \( e^{-0.3\,i\hat{x}^{3}} \) (\( L=8 \), \( \hbar=1 \)) is the standard non-Gaussian resource of continuous-variable computing.

```python
V_xz = Qumode.pauli_gate('XZ', 2.0)                       # exp(2i X1 Z2), 4 x 4
q4 = Qumode(cutoff=4)
r_snap_xz = q4.synthesize_unitary(V_xz, 'snap-disp', depth=8, seed=2)
r_ecd_xz  = q4.synthesize_unitary(V_xz, 'ecd-rot', depth=10, seed=2)
print(r_snap_xz); print(r_ecd_xz)
fig = q4.plot_synthesis(r_snap_xz)
```

![Synthesis of a two-qubit gate with SNAP+D](../../img/qumode/synthesis_fig3.png)

```python
q8 = Qumode(cutoff=8, hbar=1)
V_cubic = q8.cubic_phase_gate(0.3)                        # exp(-0.3 i x^3), truncated position operator
r_snap_cu = q8.synthesize_unitary(V_cubic, 'snap-disp', depth=6, budget=200, seed=3)
r_ecd_cu  = q8.synthesize_unitary(V_cubic, 'ecd-rot', depth=14, budget=100, seed=3)
print(r_snap_cu); print(r_ecd_cu)
```

## Comparing the ansatzes

`Qumode.compare_synthesis` overlays the learning curves and final losses of several results:

```python
fig = Qumode.compare_synthesis(
    [res_snap, res_ecd, r_snap_xz, r_ecd_xz, r_snap_cu, r_ecd_cu],
    labels=['|3>: SNAP+D', '|3>: ECD+R', 'XZ gate: SNAP+D', 'XZ gate: ECD+R', 'cubic: SNAP+D', 'cubic: ECD+R'])
```

![Comparison of the ansatzes](../../img/qumode/synthesis_fig4.png)

!!! note "How to read the comparison"
    Which ansatz ends lower depends on the target, on the random start and on the iteration budget. In typical runs SNAP+D is far better on the small two-qubit gate and the two are comparable on the Fock state; neither reaches round-off accuracy on the cubic phase gate within the budgets used here (with the 200-iteration budget used in the manuscript, ECD+R reaches a lower loss than SNAP+D on this gate, with large run-to-run variation). Single runs are not a ranking: use more restarts and iterations before drawing conclusions. The hardware requirements also matter as much as the loss. SNAP needs a large dispersive shift to resolve individual Fock levels, which makes ancilla-induced dephasing the dominant error; ECD works with weak dispersive coupling but relies on large displacements that transiently populate levels far above the cutoff.
