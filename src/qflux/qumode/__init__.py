"""qflux.qumode - qumode (continuous-variable) and hybrid qubit-qumode simulation tools for QFlux.

Main entry point: :class:`Qumode`.  Everything is implemented with NumPy/SciPy; PyTorch (Adam training of the two-level sideband
ansatz) is optional. The three-level (g, e, f) transmon sideband ansatz (``'sideband3'``, :mod:`qflux.qumode.threelevel`) is NumPy/SciPy only and
trains with analytic gradients; since 0.6.0 its EF pulse is sqrt(2) stronger than the GE pulse, the detuning can be bounded to the one-sided window of the
resonances (``delta_range='auto'``) and the sideband pulse keeps the dynamical phase of |f> (``ThreeLevelDevice.manuscript()`` is the model of 0.5.0).
Since 0.7.0 ``ThreeLevelDevice(ef_phase='legacy')`` reproduces the EF phase of the first release of the JC-control code and
``synthesize_unitary`` / ``synthesize_state`` with ``method='adam'`` train many random starts in parallel with PyTorch (GPU, :mod:`qflux.qumode.batched`).
"""
from .qumode import Qumode
from .circuit import QumodeCircuit, Gate
from .hamiltonian import BosonicHamiltonian
from .ansatz import ECDRotationAnsatz, SNAPDisplacementAnsatz, SidebandAnsatz, make_ansatz
from .threelevel import ThreeLevelDevice, ThreeLevelSidebandAnsatz
from .batched import BatchedThreeLevel
from .synthesis import SynthesisResult, synthesize_state, synthesize_unitary, variational_optimize
from .vqe import PauliLibrary, QumodeHamiltonian, VQEResult, scan_h2, synthesize_linear_combination      # (the function vqe.vqe is Qumode.vqe)
from . import analysis, chemistry, gradients, models, sideband, visualization

__all__ = ['Qumode', 'QumodeCircuit', 'Gate', 'BosonicHamiltonian', 'ECDRotationAnsatz', 'SNAPDisplacementAnsatz', 'SidebandAnsatz',
           'ThreeLevelDevice', 'ThreeLevelSidebandAnsatz', 'BatchedThreeLevel', 'make_ansatz', 'SynthesisResult', 'synthesize_state', 'synthesize_unitary', 'variational_optimize',
           'PauliLibrary', 'QumodeHamiltonian', 'VQEResult', 'scan_h2', 'synthesize_linear_combination',
           'analysis', 'chemistry', 'gradients', 'models', 'sideband', 'visualization']
__version__ = '0.7.1'
