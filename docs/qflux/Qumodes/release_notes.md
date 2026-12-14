# Release Notes of `qflux.qumode`

This documentation describes version **0.7.1**. The installed version is `qflux.qumode.__version__`; the complete history is `CHANGELOG.md` of the package. Results of optimizations (fidelities, losses) can differ in the last digits between versions, because the random starts and the path of the optimizers change.

## 0.7.1: faster exact gradients, documentation of the options

- **Faster gradients.** The propagators of the GE and sideband pulses and their derivatives are computed from one eigendecomposition of the Hermitian pulse Hamiltonian instead of two calls of `scipy.linalg.expm_frechet`. Losses and gradients agree with the previous implementation to round-off; one loss-and-gradient evaluation is about three times faster (1.6 ms instead of 4.7 ms for 6 layers and \( L=3 \)). This speeds up `method='BFGS'`, `'L-BFGS-B'` and the polish after `method='adam'`; the default models do not change. See [Exact gradients and the classifier loss](threelevel.md#exact-gradients-and-the-classifier-loss).
- **Documentation.** The three-level page has a table of the [settings that matter for an experiment](threelevel.md), a full list of [options and defaults](threelevel.md#options-and-defaults) (presets, options of the ansatz, quantities of the model, sign conventions, options of the synthesis functions), and a worked [classifier example](threelevel.md#example-a-classifier-head-trained-with-exact-gradients-and-tested-with-noise). The API page lists every public name.

## 0.7.0: legacy EF phase and batched training

Both are options; the defaults are unchanged.

- **`ThreeLevelDevice(ef_phase='legacy')`** accumulates the dispersive phase of the EF pulse over the duration of the GE pulse, the convention of earlier JC-control result files, so that their controls can be evaluated. `'consistent'` (default) accumulates it over the EF duration. See [The EF phase of earlier result files](threelevel.md#the-ef-phase-of-earlier-result-files-ef_phaselegacy).
- **`method='adam'`** for `'sideband3'` trains `num_starts` random starts in parallel with PyTorch (`torch_device='cuda'` for a GPU, `dtype='float32'` for GPUs with slow double precision) and polishes the best starts with the exact gradients; `BatchedThreeLevel` gives access to the batched circuits and losses. See [Many starts in parallel](threelevel.md#many-starts-in-parallel-batching-and-gpus). The batched training has been run on a Tesla T4 and an A100; the unit tests of the package that need PyTorch are skipped without it.

## 0.6.0: the three-level model for an experiment

- **EF pulse.** `ThreeLevelDevice.om_ef` defaults to `sqrt(2) * om_ge`: the EF pulse is \( \sqrt2 \) stronger and shorter than the GE pulse.
- **Detuning window.** `delta_range='auto'` bounds the sideband detuning to the one-sided window \( [\chi_f(L-1),0] \) that contains every resonance, with `resonant_detunings()` and `detuning_window()`. It is an option; the default leaves the detuning unconstrained, and the symmetric `delta_max` window remains available.
- **Dynamical phase of \( |f\rangle \).** `keep_dynamical_phase=True` (default) keeps the phase of \( |f\rangle \) in every sideband pulse, with `dynamical_phase(delta)` and `pulse_steps`.
- **Behaviour change.** Circuits, losses, durations and trained controls of version 0.5.0 differ, and controls trained without the dynamical phase do not transfer to a device. `ThreeLevelDevice.manuscript()` reproduces the model of 0.5.0. See [Settings that matter for an experiment](threelevel.md).

## 0.5.0

The three-level sideband ansatz with Hamiltonian pulses, Lindblad evaluation and exact gradients, and the electronic-structure VQE.
