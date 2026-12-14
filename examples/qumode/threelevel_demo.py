"""Three-level sideband ansatz: the EF pulse, the one-sided detuning window, the dynamical phase, state preparation, unitary synthesis, noise.
python examples/threelevel_demo.py"""
import numpy as np
from qflux.qumode import Qumode, ThreeLevelDevice, ThreeLevelSidebandAnsatz

dev = ThreeLevelDevice.nominal()                      # corrected model: EF pulse sqrt(2) stronger than GE, dynamical phase of |f> kept
old = ThreeLevelDevice.manuscript()                   # the model of version 0.5.0 / of the classification manuscript
print('GE pi pulse %.1f ns, EF pi pulse %.1f ns (0.5.0: %.1f ns)' % (dev.t_ge * 1e3, dev.t_ef * 1e3, old.t_ef * 1e3))
A = ThreeLevelSidebandAnsatz(9, dev, delta_range='auto')
lo, hi = A.detuning_window()
print('resonances (MHz):', np.round(A.resonant_detunings(), 2), '-> one-sided window [%.2f, %.2f]; delta_max = 2 reaches %d of 9' % (lo, hi, int(np.sum(np.abs(A.resonant_detunings()) < 2.0))))
print('dynamical phase of |f> at delta = -0.9 MHz: %.2f rad' % A.dynamical_phase(-0.9))

q = Qumode(10)
res = q.synthesize_state(q.fock(3), 'sideband3', depth=8, budget=1000, restarts=2, seed=1, device=dev, delta_range='auto')
A = res.ansatz
print(res); print('closure error %.1e, duration %.2f us' % (A.closure_error(res.params, res.depth), A.duration(res.params, res.depth)))
for s in (0.0, 1.0, 2.0):
    print('noise x%.1f: fidelity of |3> = %.4f' % (s, A.noisy_state_fidelity(res.params, res.depth, q.fock(3), s)))
V = Qumode.pauli_gate('XZ', 2.0)
r2 = Qumode(4).synthesize_unitary(V, 'sideband3', depth=12, budget=3000, restarts=2, seed=0, device=dev, delta_range='auto')
print(r2, '| %.2f us' % r2.ansatz.duration(r2.params, r2.depth))
