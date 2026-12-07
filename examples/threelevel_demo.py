"""Three-level sideband ansatz: state preparation, unitary synthesis and noisy evaluation.   python examples/threelevel_demo.py"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from qflux_qumode import Qumode, ThreeLevelDevice

dev = ThreeLevelDevice.nominal()
q = Qumode(10)
res = q.synthesize_state(q.fock(3), 'sideband3', depth=8, budget=1000, restarts=2, seed=1, device=dev)
A = res.ansatz
print(res); print('closure error %.1e, duration %.2f us' % (A.closure_error(res.params, res.depth), A.duration(res.params, res.depth)))
for s in (0.0, 1.0, 2.0):
    print('noise x%.1f: fidelity of |3> = %.4f' % (s, A.noisy_state_fidelity(res.params, res.depth, q.fock(3), s)))
V = Qumode.pauli_gate('XZ', 2.0)
r2 = Qumode(4).synthesize_unitary(V, 'sideband3', depth=12, budget=3000, restarts=2, seed=0, device=dev)
print(r2, '| %.2f us' % r2.ansatz.duration(r2.params, r2.depth))
