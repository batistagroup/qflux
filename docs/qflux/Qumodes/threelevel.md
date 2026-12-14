# The Three-Level Transmon Sideband Ansatz

The carrier–sideband ansatz of the [previous page](sideband.md) treats the qubit as an ideal two-level system and the pulses as ideal rotations. The module `qflux.qumode.threelevel` is the device-level version of the same idea for a **three-level transmon** with levels \( |g\rangle, |e\rangle, |f\rangle \) that is dispersively coupled to an oscillator and driven by square pulses. It adds what a real device has and the ideal model does not:

- photon-number-dependent carriers (dispersive shifts \( \chi_e, \chi_f \)) and sideband-drive Stark shifts;
- pulse durations that are *fixed by the device*, so that the total duration of a circuit is part of the cost;
- a **detuning** \( \delta_{\mathrm{SB}} \) of the sideband as a control, which keeps the control subspace closed;
- Lindblad noise (relaxation, dephasing, oscillator loss) and exact gradients of the training losses.

This page describes version **0.7.1** of `qflux.qumode` (`import qflux.qumode as qm; print(qm.__version__)`); what changed since version 0.6.0 is listed in the [Release Notes](release_notes.md).

It is used by the sideband-classification tutorial ([`sideband_qml_tutorial.ipynb`][nb-qml]), where the same model trains a four-layer binary classifier, and by the notebook [`jaynes_cummings_control_qflux.ipynb`][nb-jc], which optimizes a qutrit shift gate and a state transfer, analyzes result files and tests the sensitivity of the controls to the device model. Everything is NumPy and SciPy.

!!! note "Settings that matter for an experiment"
    Three details of the device model decide whether the controls found in a simulation work on a device. Each has one setting:

    | Detail | Setting | Default | For an experiment |
    |---|---|---|---|
    | EF pulse strength | `ThreeLevelDevice(om_ef=...)` | `None` = `sqrt(2) * om_ge`: the EF pulse is \( \sqrt2 \) stronger and shorter than the GE pulse | keep the default, or give the calibrated `om_ef`; `om_ef=om_ge` is the model of version 0.5.0 |
    | Sideband detuning window | `ThreeLevelSidebandAnsatz(..., delta_range=...)` | `None`: the detuning is a free, **unconstrained** control | `delta_range='auto'`: the one-sided window \( [\chi_f (L-1), 0] \) that contains every resonance; `(lo, hi)` for your own window |
    | Dynamical phase of \( |f\rangle \) | `ThreeLevelDevice(keep_dynamical_phase=...)` | `True` | keep `True`; `False` is the model of version 0.5.0, whose controls do not transfer |

    Recommended call for a device: `ThreeLevelSidebandAnsatz(L, device, delta_range='auto', theta_bounds=(np.pi / 18, 2 * np.pi))`, or the same keywords in `synthesize_unitary` / `synthesize_state` with `'sideband3'`. All options, defaults and conventions are listed in [Options and defaults](#options-and-defaults).

!!! warning "The detuning window is an option, not the default"
    The EF pulse strength and the dynamical phase are part of the default model since version 0.6.0. The detuning window is not: without `delta_range` the detuning is unconstrained, so the optimizer may choose detunings outside the physically useful window (for example positive ones, since every resonance has a non-positive detuning). The older symmetric window `delta_max=2.0` is still available; for \( L=9 \) it reaches only 6 of the 9 resonances. Pass `delta_range='auto'` for any optimization whose controls are meant for a device.

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode, ThreeLevelDevice, ThreeLevelSidebandAnsatz
```

## The device

`ThreeLevelDevice` holds the calibration. Frequencies are in MHz (\( H/h \)) and times in microseconds; a pulse is \( e^{-2\pi i H t} \). The defaults are the nominal parameters of the classification manuscript, with the EF pulse and the dynamical phase of the corrected model.

| Field | Meaning | Default |
|---|---|---|
| `eps` | sideband matrix element \( \varepsilon\sqrt{n+1} \) between \( |f,n\rangle \) and \( |g,n+1\rangle \) | 0.736 MHz |
| `chi_e`, `chi_f` | dispersive shifts per photon, relative to \( g \) (\( \chi_f<0 \): every sideband resonance has a non-positive detuning) | -0.204, -0.384 MHz |
| `stark_e`, `stark_f` | extra shifts while the sideband drive is on | -6.44, -12.88 MHz |
| `om_ge` | Rabi frequency of the GE \( \pi \) pulse; the pulse lasts \( 1/(2\,\mathrm{om\_ge}) \) | 6.707 MHz (74.6 ns) |
| `om_ef` | Rabi frequency of the EF \( \pi \) pulse. `None` means `sqrt(2) * om_ge`; give the calibrated value to use another strength, `om_ge` for equal strength (version 0.5.0) | `None`: 9.485 MHz (52.7 ns) |
| `alpha`, `carrier_offres` | anharmonicity \( f_{ef}-f_{ge} \); whether the off-resonant carrier couplings are kept | -114 MHz, `False` |
| `T1_ge`, `T1_ef`, `Tphi_ge`, `Tphi_ef`, `T1_osc` | relaxation, dephasing and oscillator lifetimes (µs), used by the noise functions only | 55.83, 28.85, 81.76, 99.94, 1298 |
| `keep_dynamical_phase` | keep the dynamical phase of \( |f\rangle \) of the sideband pulse; `False` removes it (version 0.5.0) | `True` |
| `ef_phase` | `'consistent'`: dispersive phase of the EF pulse over its own duration; `'legacy'`: over the GE duration, the convention of earlier JC-control result files (see [below](#the-ef-phase-of-earlier-result-files-ef_phaselegacy)) | `'consistent'` |

```python
dev = ThreeLevelDevice.nominal()                 # the manuscript's calibration
ideal = ThreeLevelDevice.ideal()                 # no dispersive or Stark shifts: a reference
old = ThreeLevelDevice.manuscript()              # version 0.5.0: EF as strong as GE, no dynamical phase
slow = dev.with_(T1_ge=20.0, T1_ef=10.0)         # change individual entries
print('GE pi pulse %.1f ns, EF pi pulse %.1f ns (version 0.5.0: %.1f ns)' % (dev.t_ge * 1e3, dev.t_ef * 1e3, old.t_ef * 1e3))   # -> 74.6 ns, 52.7 ns (74.6 ns)
```

## Options and defaults

This section lists every setting that affects the model or the optimization, with its default. The physics of the three main settings is explained in [Three details of the device model](#three-details-of-the-device-model).

### Presets of the device

| Constructor | Model |
|---|---|
| `ThreeLevelDevice()` or `ThreeLevelDevice.nominal()` | the nominal calibration of the classification manuscript, with the EF pulse \( \sqrt2 \) stronger and the dynamical phase kept |
| `ThreeLevelDevice.manuscript()` | the model of version 0.5.0: EF pulse as strong as the GE pulse (`om_ef=om_ge`), no dynamical phase (`keep_dynamical_phase=False`) |
| `ThreeLevelDevice.ideal()` | no dispersive or Stark shifts, a reference |
| `device.with_(**entries)` | a copy with individual entries changed, for example `with_(om_ef=9.0)` or `with_(stark_f=-12.9)` |

### Options of the ansatz

`ThreeLevelSidebandAnsatz(cutoff, device=None, delta_max=None, delta_range=None, theta_bounds=None)`

| Option | Default | Meaning | For an experiment |
|---|---|---|---|
| `cutoff` | required | control dimension \( L \); the simulation keeps \( L+1 \) oscillator levels | |
| `device` | `ThreeLevelDevice()` | the calibration, including the EF pulse strength and the dynamical phase | the calibrated device |
| `delta_range` | `None` | window of the sideband detuning, \( \delta_{\mathrm{SB}}=\mathrm{lo}+(\mathrm{hi}-\mathrm{lo})\,\mathrm{sigmoid}(r) \). `'auto'`: the one-sided window \( [\chi_f(L-1),0] \) that contains the resonance of every doublet. `(lo, hi)`: your own window in MHz. `None`: the detuning is a free, unconstrained control | **`'auto'`** |
| `delta_max` | `None` | symmetric window \( \delta_{\mathrm{SB}}=\delta_{\max}\tanh r \); cannot be combined with `delta_range` | only to reproduce the classification manuscript (`2.0`); too small for large \( L \) |
| `theta_bounds` | `None` | range of the GE angle, \( \theta_q=\mathrm{lo}+(\mathrm{hi}-\mathrm{lo})\,\mathrm{sigmoid}(r) \) | `(np.pi / 18, 2 * np.pi)` |

With a window or bounds set, the stored parameter vector holds the unconstrained variables \( r \); `controls(x, depth)` always returns the physical controls.

Versions: the default EF pulse `om_ef = sqrt(2) * om_ge`, `keep_dynamical_phase`, `delta_range` (with `resonant_detunings`, `detuning_window`, `dynamical_phase`) and `ThreeLevelDevice.manuscript()` are available since version 0.6.0; `ef_phase` and `method='adam'` (with `BatchedThreeLevel`) since 0.7.0; version 0.7.1 only makes the exact gradients faster.

### Quantities of the model

| Call | Returns |
|---|---|
| `A.detuning_window()` | the window \( (\chi_f(L-1), 0) \) of `delta_range='auto'`, in MHz |
| `A.resonant_detunings()` | the detuning \( \chi_f(L-1-i) \) at which the doublet \( |f,i\rangle\leftrightarrow|g,i+1\rangle \) is resonant, \( i=0,\dots,L-1 \) |
| `A.dynamical_phase(delta)` | the phase \( \varphi_f \) of \( |f\rangle \) in one sideband pulse (radians, not wrapped) |
| `A.t_sb(delta)` | the duration of the sideband pulse (µs) |
| `A.controls(x, depth)` | the physical controls, shape `(depth, 4)`: \( \theta_q \) (rad), \( \varphi_q \), \( \varphi_{\mathrm{SB}} \), \( \delta_{\mathrm{SB}} \) (MHz) |
| `A.duration(x, depth)` | the total duration of the circuit (µs) |
| `A.pulse_steps(x, depth)` | the circuit as triples (H, t, F), including the frame phases, for noise and hardware export |

### Sign conventions

The drive frequency of the sideband is \( \omega_d=\mathrm{stark}_f+\chi_f(L-1)-\delta_{\mathrm{SB}} \). With \( \chi_f<0 \) the resonances are at \( \delta_{\mathrm{SB}}=\chi_f(L-1-i)\le0 \): a positive detuning moves away from every resonance. The JC-control code uses the opposite sign of the detuning and other phase offsets; controls convert with

| JC-control code | `qflux.qumode` |
|---|---|
| detuning \( \delta \) | \( -\delta_{\mathrm{SB}} \) |
| GE phase \( \phi \) | \( \varphi_q=\pi/2-\phi \) |
| sideband phase \( \phi_{\mathrm{SB}} \) | \( \varphi_{\mathrm{SB}}=-\phi_{\mathrm{SB}} \) |

(the notebook [`jaynes_cummings_control_qflux.ipynb`][nb-jc] implements both directions as `to_jc` and `from_jc`).

### Options of the synthesis functions

`synthesize_state(target, 'sideband3', depth=8, ...)` and `synthesize_unitary(target, 'sideband3', depth=8, ...)` take the options of the ansatz (`device=`, `delta_range`, `delta_max`, `theta_bounds`) as keywords, and:

| Option | Default | Meaning |
|---|---|---|
| `depth` | 8 | number of blocks |
| `method` | `'BFGS'` | SciPy method with exact gradients (`'L-BFGS-B'`, ...); `'adam'` trains many random starts in parallel with PyTorch, see [Many starts in parallel](#many-starts-in-parallel-batching-and-gpus) |
| `budget` | 500 (state), 200 (unitary) | iterations of one run |
| `restarts` | 3 (state), 1 (unitary) | number of runs from random starts; the best is returned |
| `seed` | `None` | seed of the random starts |
| `threshold` | 1e-12 | stop when the loss falls below it |
| `phase_invariant` | `True` (unitary) | the unitary loss ignores a global phase; `False` uses the plain Frobenius distance |

The settings of the three main details at a glance (default model, and the two windows):

```python
d0 = ThreeLevelDevice()
A_free = ThreeLevelSidebandAnsatz(9, d0)                                   # default: unconstrained detuning
A_auto = ThreeLevelSidebandAnsatz(9, d0, delta_range='auto')               # the one-sided window
A_sym = ThreeLevelSidebandAnsatz(9, d0, delta_max=2.0)                     # the symmetric window of the classification manuscript
print('EF/GE Rabi frequency %.4f; EF pi pulse %.1f ns, GE pi pulse %.1f ns' % (d0.om_ef / d0.om_ge, d0.t_ef * 1e3, d0.t_ge * 1e3))   # -> 1.4142; 52.7 and 74.6 ns
print('dynamical phase kept: %s; phi_f(delta=0)/2pi = %.2f turns' % (d0.keep_dynamical_phase, A_free.dynamical_phase(0.0) / (2 * np.pi)))   # -> True; -3.61
print('delta_range=None  :', A_free.delta_range, '(the detuning is not constrained)')
print('delta_range=auto  : window [%.2f, %.2f] MHz reaches %d of 9 resonances' % (*A_auto.detuning_window(), np.sum(A_auto.resonant_detunings() >= A_auto.detuning_window()[0] - 1e-9)))   # -> [-3.07, 0.00]; 9
print('delta_max=2.0     : |delta| < 2 MHz reaches %d of 9 resonances' % np.sum(np.abs(A_sym.resonant_detunings()) < 2.0))   # -> 6
print('resonances (MHz):', np.round(A_auto.resonant_detunings(), 2), '| all non-positive:', bool(np.all(A_auto.resonant_detunings() <= 1e-12)))
```

## One block

A block is \( U = \mathrm{SB}(\varphi_{\mathrm{SB}},\delta_{\mathrm{SB}})\;\mathrm{EF}(\pi)\;\mathrm{GE}(\theta_q,\varphi_q)\;\mathrm{EF}(\pi) \) (the rightmost pulse acts first). It has four controls \( (\theta_q, \varphi_q, \varphi_{\mathrm{SB}}, \delta_{\mathrm{SB}}) \), stored block by block in the parameter vector. The oscillator has \( L \) levels that carry data (`cutoff`, the control dimension) plus one **guard level**, so \( M=L+1 \) levels are simulated and the joint basis \( |j,n\rangle \) has the index `j * M + n`.

```python
A = ThreeLevelSidebandAnsatz(9, dev)             # control dimension L = 9, M = 10 simulated levels
print(A.name, '| L =', A.cutoff, '| M =', A.M, '| parameters per block =', A.params_per_block)

x = np.array([np.pi / 2, 0.3, 0.2, 0.5])         # one block: theta_q, phi_q, phi_SB, delta_SB (MHz)
for name, (H, t) in zip(('EF(pi)', 'GE', 'EF(pi)', 'SB'), A.pulse_list(x, 1)):
    print(f'{name:7s} duration {t:.4f} us')                                # EF 0.0527, GE 0.0746, EF 0.0527, SB 0.2249
print('block duration: %.4f us' % A.duration(x, 1))                          # -> 0.4049 us
print('sideband duration at delta = 0: %.4f us' % A.t_sb(0.0))               # 1 / (2 sqrt(L eps^2))
```

The sideband lasts \( t_{\mathrm{SB}}=1/\bigl(2\sqrt{L\varepsilon^{2}+(\delta/2)^{2}}\bigr) \). With this duration the **boundary pair** \( |f,L-1\rangle\leftrightarrow|g,L\rangle \), which couples the data levels to the guard level, completes a \( 2\pi \) rotation and returns to itself with \( U=-1 \), for *any* detuning \( \delta \). The control subspace \( \{|j,n\rangle : n<L\} \) is therefore closed at the end of every pulse, as for the closing angle of the two-level ansatz.

```python
rng = np.random.default_rng(0)
for delta in (0.0, 0.3, -0.7, 1.5):
    print(f'delta = {delta:5.2f} MHz: |boundary return - 1| = {abs(A.boundary_return(0.4, delta) - 1):.1e}')

xr = A.initial_guess(4, rng); xr[3::4] = rng.uniform(-2, 2, 4)             # random controls and detunings, 4 blocks
print('closure error of a random 4-block circuit: %.1e' % A.closure_error(xr, 4))    # -> 1.1e-14
U = A.circuit_matrix(xr, 4)
print('unitarity error: %.1e' % np.linalg.norm(U.conj().T @ U - np.eye(len(U))))
```

## Three details of the device model

Three details decide whether controls found in a simulation work on a device. The EF pulse strength and the dynamical phase are part of the default model since version 0.6.0; the detuning window is a setting of the ansatz (`delta_range='auto'`, see the table above and [Options and defaults](#options-and-defaults)).

**The EF pulse.** The e–f matrix element of a transmon is \( \sqrt2 \) larger than the g–e one, so at the same drive amplitude the EF pulse is \( \sqrt2 \) stronger and \( \sqrt2 \) shorter than the GE pulse. The device therefore has `om_ef = sqrt(2) * om_ge` by default: the EF \( \pi \) pulse lasts 52.7 ns instead of 74.6 ns, the circuit is shorter, and the pulse is less photon-number selective. The entry is a calibration: give `om_ef` explicitly if your device differs.

```python
M = A.M
(H_ef, t_ef), (H_ge, t_ge) = A.pulse_list(np.array([np.pi, 0, 0, 0.0]), 1)[:2]
print('EF/GE coupling ratio %.4f; durations %.1f ns (EF) and %.1f ns (GE)' % (abs(H_ef[M, 2 * M]) / abs(H_ge[0, M]), t_ef * 1e3, t_ge * 1e3))   # -> 1.4142; 52.7 and 74.6 ns
```

**The detuning window.** The sideband drive is referenced to the boundary transition, and \( \delta_{\mathrm{SB}} \) is the detuning of that pair. The pair \( |f,i\rangle\leftrightarrow|g,i+1\rangle \) is shifted by the dispersive shift \( \chi_f \) per photon relative to it, so it is resonant at \( \delta_{\mathrm{SB}}=\chi_f\,(L-1-i) \): **all resonances lie on one side of zero**, between \( \chi_f(L-1) \) and \( 0 \). A symmetric window wastes half of its range, and `delta_max=2.0` (MHz) does not reach the lowest doublets once \( |\chi_f|(L-1)>2 \) MHz: at \( L=9 \) the doublets \( i=0,1,2 \) are out of reach. `delta_range='auto'` bounds the detuning to the window \( [\chi_f(L-1),0] \) (a pair `(lo, hi)` gives another window), with \( \delta=\mathrm{lo}+(\mathrm{hi}-\mathrm{lo})\,\mathrm{sigmoid}(r) \) and exact gradients; `resonant_detunings()` and `detuning_window()` return the resonances and the window.

```python
for L in (3, 5, 7, 9):
    AL = ThreeLevelSidebandAnsatz(L, dev, delta_range='auto')
    lo, hi = AL.detuning_window()
    n2 = int(np.sum(np.abs(AL.resonant_detunings()) <= 2.0))
    print(f'L = {L}: window [{lo:.2f}, {hi:.2f}] MHz; a symmetric +-2 MHz window reaches {n2} of {L} doublets')   # -> 3 of 3, 5 of 5, 6 of 7, 6 of 9
```

**The dynamical phase of \( |f\rangle \).** A sideband pulse is computed in the frame of the drive, where the Hamiltonian is static. The blocks, however, are composed in the dispersive frame, and going back to it multiplies the states with \( |f\rangle \) by \( e^{-i\varphi_f} \), \( \varphi_f=2\pi\,\omega_d\,t_{\mathrm{SB}} \) with the drive frequency \( \omega_d=\mathrm{stark}_f+\chi_f(L-1)-\delta_{\mathrm{SB}} \). The phase is the same for every photon number, but it is not small (here about \( -3.3 \) turns at \( \delta=-0.9 \) MHz) and it depends on \( \delta \), so it cannot be absorbed into \( \varphi_{\mathrm{SB}} \); it also depends on `stark_f`, which therefore has to be calibrated. `A.dynamical_phase(delta)` returns \( \varphi_f \); `circuit_matrix`, the exact gradients and the Lindblad functions contain it, while `pulse_list` returns the Hamiltonians of the rotating frame, so that the product of their propagators differs from `circuit_matrix` by exactly this phase:

```python
import scipy.linalg
xb = np.array([1.1, 0.3, 0.2, -0.9])                                   # one block with delta = -0.9 MHz
rot = np.eye(3 * M, dtype=complex)
for H, t in A.pulse_list(xb, 1): rot = scipy.linalg.expm(-2j * np.pi * H * t) @ rot
W = np.diag(A.circuit_matrix(xb, 1) @ np.linalg.inv(rot))
f = slice(2 * M, 3 * M)                                                # the |f, n> rows
print('phi_f = %.2f rad; the phase on every |f> row: %.4f rad (= -phi_f mod 2 pi); on g and e: %.0e' % (
      A.dynamical_phase(-0.9), np.angle(W[f][0]), np.abs(np.delete(W, f) - 1).max()))                  # -> phi_f = -20.98 rad; 2.1271 rad; 1e-15
```

```python
res9 = A.resonant_detunings(); lo, hi = A.detuning_window()
fig, ax = plt.subplots(1, 2, figsize=(10, 3.7))
ax[0].axhspan(-2, 2, color='C1', alpha=0.2, label=r'symmetric window $\delta_{max}=2$ MHz')
ax[0].axhspan(lo, hi, color='C2', alpha=0.2, label=r'one-sided window $[\chi_f(L-1), 0]$')
ax[0].plot(np.arange(9), res9, 'ko', label=r'resonance of $|f,i\rangle\leftrightarrow|g,i+1\rangle$')
ax[0].set_xlabel('doublet index $i$'); ax[0].set_ylabel(r'$\delta_{SB}$ (MHz)'); ax[0].set_title('$L=9$'); ax[0].legend(fontsize=7.5, loc='lower right')
for L, col in ((3, 'C0'), (9, 'C3')):
    AL = ThreeLevelSidebandAnsatz(L, dev); d = np.linspace(*AL.detuning_window(), 200)
    ax[1].plot(d, AL.dynamical_phase(d) / (2 * np.pi), color=col, label=f'$L={L}$')
ax[1].set_xlabel(r'$\delta_{SB}$ (MHz)'); ax[1].set_ylabel(r'$\varphi_f/2\pi$ (turns)'); ax[1].set_title(r'dynamical phase of $|f\rangle$'); ax[1].legend()
plt.tight_layout()
```

![Detuning window and dynamical phase](../../img/qumode/threelevel_fig1.png)

The left panel shows the nine resonances at \( L=9 \) with the symmetric and the one-sided window; the right panel shows \( \varphi_f/2\pi \) over the window for \( L=3 \) and \( L=9 \). Controls trained without these details do not transfer: see [Controls and the model](#controls-and-the-model) below.

### Bounded controls

`delta_max` and `theta_bounds` implement the training recipe of the classification manuscript: with `delta_max=2.0` the detuning is \( \delta_{\mathrm{SB}}=2\tanh r \) MHz (a symmetric window), and with `theta_bounds=(np.pi/18, 2*np.pi)` the carrier angle is \( \theta_q=\pi/18+(2\pi-\pi/18)\,\mathrm{sigmoid}(r) \), so that the parameter vector holds unconstrained variables. `delta_range='auto'` replaces the symmetric window by the one-sided window of the resonances (it cannot be combined with `delta_max`). `A.controls(x, depth)` returns the physical controls.

```python
Ab = ThreeLevelSidebandAnsatz(9, dev, delta_max=2.0, theta_bounds=(np.pi / 18, 2 * np.pi))
c = Ab.controls(np.random.default_rng(1).normal(size=16), 4)          # shape (4 blocks, 4 controls), physical units
print(np.round(c, 3))

Ar = ThreeLevelSidebandAnsatz(9, dev, delta_range='auto', theta_bounds=(np.pi / 18, 2 * np.pi))
cr = Ar.controls(np.random.default_rng(1).normal(size=16), 4)
print('one-sided window', np.round(Ar.detuning_window(), 2), 'MHz; detunings', np.round(cr[:, 3], 2))      # -> [-3.07, -0.], [-2.41, -1.10, -1.13, -1.09]
```

## State preparation and unitary synthesis

**About the numbers in the comments.** Results of optimizations (fidelities, losses, durations) are those of the run documented here; the random starts and the path of the optimizer make the last digits differ between machines and software versions.

`'sideband3'` is accepted by `synthesize_state` and `synthesize_unitary`; the calibration is chosen with `device=` and the options of the ansatz (`delta_range`, `delta_max`, `theta_bounds`) are passed as keywords. Both use exact analytic gradients, so the BFGS runs converge without finite differences. The unitary loss is insensitive to a global phase unless you pass `phase_invariant=False`.

```python
q = Qumode(10)
res = q.synthesize_state(q.fock(3), 'sideband3', depth=8, budget=1000, restarts=2, seed=1, device=dev)
print(res)                                                                            # -> loss 3.7e-05, fidelity 0.99996, 2.61 us
Ast = res.ansatz
print('closure error %.1e, duration %.2f us' % (Ast.closure_error(res.params, res.depth), Ast.duration(res.params, res.depth)))
fig = Qumode.plot_sideband3_circuit(res)
```

![State preparation of the Fock state |3> with the three-level ansatz](../../img/qumode/threelevel_fig2.png)

The panels show the loss history, the angles \( \theta_q,\varphi_q,\varphi_{\mathrm{SB}} \) of each block, the sideband detunings, and the transmon populations after every block: a block can leave population in \( e \) and \( f \), and the optimized circuit as a whole brings the transmon back to \( g \), where the target is read. The closure of the control subspace concerns the *oscillator* levels, not the transmon.

```python
V = Qumode.pauli_gate('XZ', 2.0)                                                      # a two-qubit-like gate on a 4-level qumode
r2 = Qumode(4).synthesize_unitary(V, 'sideband3', depth=12, budget=3000, restarts=2, seed=0, device=dev)
print(r2, '| %.2f us' % r2.ansatz.duration(r2.params, r2.depth))                      # -> loss 4.0e-06, fidelity 0.9964, 6.10 us
fig = Qumode.plot_sideband3_circuit(r2)
```

![Unitary synthesis with the three-level ansatz](../../img/qumode/threelevel_fig3.png)

### Controls and the model

The trained controls are specific to the model they were trained in. Evaluating the controls of the \( |3\rangle \) preparation in modified devices shows how much each detail matters: without the dynamical phase the state is lost, an EF pulse as slow as the GE pulse costs 4%, and an error of 50 kHz in `stark_f` costs little for this circuit (it enters \( \varphi_f \) through \( \omega_d \)).

```python
def prep_fidelity(device):
    B = ThreeLevelSidebandAnsatz(10, device)                                          # same parametrization, other device
    return abs(np.vdot(q.fock(3), B.ground_block(res.params, res.depth)[:, 0])) ** 2

for name, d in [('model of the training', dev), ('dynamical phase dropped', dev.with_(keep_dynamical_phase=False)),
                ('EF as slow as GE (om_ef = om_ge)', dev.with_(om_ef=dev.om_ge)), ('stark_f + 0.05 MHz', dev.with_(stark_f=dev.stark_f + 0.05))]:
    print(f'{name:34s} F = {prep_fidelity(d):.4f}')                                    # -> 1.0000, 0.1834, 0.9612, 0.9968
```

## The EF phase of earlier result files (`ef_phase='legacy'`)

*New in version 0.7.0.*

Earlier versions of the JC-control code accumulated the dispersive phase of the EF pulse over the GE duration \( \tau_{\mathrm{GE}} \) while the rotation itself lasts \( \tau_{\mathrm{EF}}=\tau_{\mathrm{GE}}/\sqrt2 \). The pair \( \{|e,n\rangle,|f,n\rangle\} \) then carries the extra phase \( \exp[-2\pi i\,n\,\tfrac12(\chi_e+\chi_f)(\tau_{\mathrm{GE}}-\tau_{\mathrm{EF}})] \), about \( 0.05\,n \) rad for the example calibration. `ThreeLevelDevice(ef_phase='legacy')` applies this diagonal phase after every EF pulse (circuits, exact gradients and the Lindblad functions follow), so that the controls found with that code can be evaluated, or the code compared with the consistent model. It is defined for the resonant model (`carrier_offres=False`); a model that is wrong in this way is not recommended for new work.

The block evaluates the controls of a four-layer state transfer printed by an earlier version of the JC-control code (in its conventions: the detuning has the opposite sign of `qflux.qumode`, and the carrier and sideband phases are shifted, see the conversion in the first lines). The fidelity reported by that code was 0.9987834641; the consistent model gives a lower value for the same controls.

```python
rad = np.deg2rad                                          # controls of an earlier result file (degrees), in the conventions of the JC-control code
th = rad([231.8849945, 136.7238770, 102.9518661, 53.7842560]); ph = rad([417.2263489, 145.5402069, -40.7444572, 78.8033447])
sph = rad([319.5777283, 196.3289490, 164.8961945, 137.5363312])
x = np.empty(16); x[0::4], x[1::4], x[2::4], x[3::4] = th, np.pi / 2 - ph, -sph, 0.0      # qflux: phi_q = pi/2 - phi, phi_SB = -phi_SB, delta = -delta
cal = dict(eps=0.7699611115611255, chi_e=-0.19878036671960797, chi_f=-0.38271723554952297, stark_f=-13.715578950465964,
           stark_e=-13.715578950465964 / 2, om_ge=2 / (16 * 0.023251488095238096))             # example calibration of the JC-control code
target = np.array([0, 1, 1]) / np.sqrt(2)
for ef in ('legacy', 'consistent'):
    Ae = ThreeLevelSidebandAnsatz(3, ThreeLevelDevice(ef_phase=ef, **cal))
    print(f'ef_phase={ef:10s} fidelity {abs(np.vdot(target, Ae.ground_block(x, 4)[:, 0])) ** 2:.7f}')       # -> legacy 0.9987834 (reported 0.9987835), consistent 0.9905130
```

## Many starts in parallel: batching and GPUs

*New in version 0.7.0.*

The default optimizers (`method='BFGS'`, `'L-BFGS-B'`, ...) run one random start at a time with exact gradients. For searches with hundreds or thousands of starts, `method='adam'` trains all starts **in parallel with PyTorch**: the circuits of all starts are built as batches of Hamiltonians and exponentiated together (on a GPU with `torch_device='cuda'`), Adam minimizes the sum of the losses (the starts are independent), and the best starts can be refined with BFGS and the exact gradients of the ansatz (`polish=True`, the default). The parametrization (`delta_range`, `delta_max`, `theta_bounds`), the dynamical phase and the EF phase of the device are those of the sequential code: a circuit of the batch equals `ansatz.circuit_matrix(x, depth)` to round-off, and the losses are those of `unitary_loss_and_grad` and `state_loss_and_grad`.

| option | meaning |
|---|---|
| `num_starts` | number of random starts trained at once (default 64) |
| `epochs`, `lr`, `decay_steps`, `decay_rate` | Adam steps, learning rate and step decay (defaults 1500, 0.02, 500, 0.5) |
| `torch_device` | `'cuda'`, `'cuda:1'`, `'cpu'`; default: CUDA if available |
| `dtype` | `'float64'` (default) or `'float32'` (faster on GPUs, loss limited to about 1e-6) |
| `expm` | `'builtin'` (`torch.linalg.matrix_exp`) or `'taylor'` (scaling and squaring with matrix products: needs no autograd support of `matrix_exp`, more memory); a failing `builtin` falls back to `'taylor'` with a warning |
| `polish`, `polish_top`, `polish_budget` | refine the best `polish_top` starts with BFGS (default: the best one, 300 iterations) |

The result is an ordinary `SynthesisResult`; `result.extras` holds the final loss of every start (`'losses'`), the device that was used, and the best loss before the polish (`'adam_best_loss'`). The class `BatchedThreeLevel` (`from qflux.qumode import BatchedThreeLevel`) gives direct access to the batched circuits and losses; with `backend='numpy'` it needs no PyTorch (a reference implementation without gradients).

**Speed.** The pulses are small matrices (\( 3(L+1)\times3(L+1) \)), so the time per epoch is set by the number of GPU operations, not by arithmetic: more starts per batch are nearly free, more epochs are not (the pulses of all layers are exponentiated in two batched calls to keep that number small). A GPU does not speed up the default SciPy optimizers. GPUs with slow double precision (for example the T4 of Google Colab) need `dtype='float32'`; the polish afterwards runs in double precision on the CPU. The first call also initializes CUDA. `examples/check_torch_setup.py` measures the time per epoch of your device.

```python
try:
    import torch
except ImportError:
    print('PyTorch is not installed: method=\'adam\' needs it (pip install torch)')
else:
    dev_ = 'cuda' if torch.cuda.is_available() else 'cpu'
    res_b = Qumode(3).synthesize_unitary(Qumode.shift_gate(3), 'sideband3', depth=8, method='adam', num_starts=32, epochs=300, lr=0.05, seed=0,
                                         delta_range='auto', theta_bounds=(np.pi / 9, 2 * np.pi), torch_device=dev_)
    print(res_b, '| Adam %.2e -> polished %.2e' % (res_b.extras['adam_best_loss'], res_b.extras['loss']), '|', res_b.extras['torch_device'])
```

## Exact gradients and the classifier loss

The losses are differentiated analytically with the Fréchet derivatives of the pulse exponentials. The propagator of every GE and sideband pulse and its derivatives with respect to the controls come from one eigendecomposition of the Hermitian pulse Hamiltonian (since version 0.7.1; before, from `scipy.linalg.expm_frechet`): the results agree to round-off and one loss-and-gradient evaluation is about three times faster (1.6 ms instead of 4.7 ms for 6 layers and \( L=3 \)). A finite-difference check:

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
print('max |analytic - finite difference| = %.1e' % np.abs(g_exact - fd(lambda z: A5.state_loss_and_grad(z, depth, psi)[0], x5)).max())   # -> about 5e-11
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
for s, f in zip(scales, fid): print(f'noise x{s:3.1f}: fidelity of |3> = {f:.4f}')                  # -> fidelity 1.000 at s = 0, 0.955 at s = 1, 0.834 at s = 4
fig, ax = plt.subplots(figsize=(5, 3.4))
ax.plot(scales, fid, 'o-'); ax.set_xlabel('noise multiplier'); ax.set_ylabel(r'fidelity of $|3\rangle$')
ax.set_title(f'{Ast.duration(res.params, res.depth):.1f} us circuit'); plt.tight_layout()
```

![Fidelity of the prepared state against the noise multiplier](../../img/qumode/threelevel_fig4.png)

!!! note "What the model contains"
    The default model keeps only the resonant carriers and photon-number-dependent shifts (`carrier_offres=False`, as in the classification manuscript); set `carrier_offres=True` to include the off-resonant carrier couplings and the detunings given by `alpha`. The EF pulse is \( \sqrt2 \) stronger than the GE pulse and the sideband keeps the dynamical phase of \( |f\rangle \); results obtained with version 0.5.0 (EF as strong as GE, no dynamical phase) are reproduced with `ThreeLevelDevice.manuscript()`. The oscillator cutoff has one guard level beyond the control dimension; the results do not change when more levels are simulated (use `cutoff=` in the noisy-evaluation methods to check). The numbers of the nominal calibration describe the device of that manuscript and are not predictions for other hardware.

## Example: a classifier head trained with exact gradients and tested with noise

A complete small workflow with the functions of this page: encode the inputs as amplitudes of the first \( L \) oscillator levels (transmon in \( g \)), train the circuit with `classifier_loss_and_grad` (the exact gradient of the mean cross-entropy, including the chain rule of `delta_range` and `theta_bounds`), and test the trained circuit with Lindblad noise. For the noise test, `heisenberg_observable` propagates the ground projector \( \Pi_g \) *backwards* through the noisy circuit once, giving an operator \( O_s \) with \( p_s(1|x)=\langle\psi_x|O_s|\psi_x\rangle \) for every input; this replaces one forward evolution per input and is checked below against `evolve_density` for one input. The data are two noisy clusters of amplitude vectors, so the example runs in a second; the block uses `delta_range='auto'` as recommended above.

```python
L_c, depth_c = 4, 3
Ahead = ThreeLevelSidebandAnsatz(L_c, ThreeLevelDevice(), delta_range='auto', theta_bounds=(np.pi / 18, 2 * np.pi))
rng = np.random.default_rng(0)

def make_data(n):                                          # two clusters of amplitude vectors on the first L levels, normalized
    y = rng.integers(0, 2, n); centers = np.array([[1, 0.3, 0, 0], [0, 0.3, 1, 0.5]])
    X = centers[y] + 0.30 * rng.normal(size=(n, L_c))
    return (X / np.linalg.norm(X, axis=1, keepdims=True)).astype(complex), y

Xtr, ytr = make_data(80); Xte, yte = make_data(200)

x = Ahead.initial_guess(depth_c, np.random.default_rng(1))   # trainable variables (r_theta, phi_q, phi_SB, r_delta) of every layer
m, v = np.zeros_like(x), np.zeros_like(x)                    # Adam with exact gradients
for t_ in range(1, 201):
    loss, g = Ahead.classifier_loss_and_grad(x, depth_c, Xtr, ytr)
    m = 0.9 * m + 0.1 * g; v = 0.999 * v + 0.001 * g ** 2
    x = x - 0.05 * (m / (1 - 0.9 ** t_)) / (np.sqrt(v / (1 - 0.999 ** t_)) + 1e-8)
    if t_ in (1, 50, 200): print('epoch %3d: training loss %.4f' % (t_, loss))     # -> 0.7174, 0.1980, 0.1519
p = Ahead.classifier_probabilities(x, depth_c, Xte)
print('test accuracy %.3f; circuit duration %.2f us' % (np.mean((p >= 0.5) == (yte == 1)), Ahead.duration(x, depth_c)))        # -> 0.980; 1.53 us

for s in (0.0, 1.0, 4.0, 16.0, 64.0):                      # noise multiplier of all rates of the device
    O = Ahead.heisenberg_observable(x, depth_c, scale=s)    # one backward propagation for all inputs
    ps = np.real(np.einsum('bi,ij,bj->b', Xte.conj(), O[:L_c, :L_c], Xte))
    pc = np.clip(ps, 1e-7, 1 - 1e-7)
    print('noise x%4.1f: accuracy %.3f, test loss %.3f, mean p(1|x) of class 0 / 1: %.3f / %.3f' % (
          s, np.mean((ps >= 0.5) == (yte == 1)), -np.mean(yte * np.log(pc) + (1 - yte) * np.log(1 - pc)), ps[yte == 0].mean(), ps[yte == 1].mean()))
# -> x0: 0.980, 0.160, 0.191 / 0.915;  x1: 0.980, 0.172;  x4: 0.985, 0.211;  x16: 0.990, 0.357, 0.213 / 0.639;  x64: 0.460, 0.685, 0.380 / 0.424

psi0 = np.zeros(3 * Ahead.M, complex); psi0[:L_c] = Xte[0]                       # the backward observable against the forward evolution of one input
rho = Ahead.evolve_density(x, depth_c, np.outer(psi0, psi0.conj()), 1.0)
O1 = Ahead.heisenberg_observable(x, depth_c, scale=1.0)
print('forward %.10f, backward %.10f' % (np.real(np.trace(Ahead.ground_projector() @ rho)), np.real(psi0.conj() @ O1 @ psi0)))   # -> 0.7969090624 for both
```

The accuracy stays high while the noise grows because the decision threshold \( p=0.5 \) still separates the classes; the test loss and the class means of \( p(1|x) \) show the degradation, and at a noise multiplier of 64 the classifier fails. The study with real data (image features encoded in the Fock amplitudes, heads trained with minibatches and several seeds, noise sweeps, the preparation of the input states with the same ansatz) is the notebook [`sideband_qml_tutorial.ipynb`][nb-qml].

<!-- TODO: replace the two URLs below by the final locations of the notebooks. -->
[nb-jc]: https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/jaynes_cummings_control_qflux.ipynb
[nb-qml]: https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/tutorial/sideband_qml_tutorial.ipynb
