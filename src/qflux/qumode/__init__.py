"""qflux.qumode - qumode (continuous-variable) and hybrid qubit-qumode simulation tools for QFlux.

Main entry point: :class:`Qumode`.  Everything is implemented with NumPy/SciPy; PyTorch (Adam training of the two-level sideband
ansatz) is optional. The three-level (g, e, f) transmon sideband ansatz (``'sideband3'``, :mod:`qflux.qumode.threelevel`) is NumPy/SciPy only and
trains with analytic gradients.
"""
from .qumode import Qumode
from .circuit import QumodeCircuit, Gate
from .hamiltonian import BosonicHamiltonian
from .ansatz import ECDRotationAnsatz, SNAPDisplacementAnsatz, SidebandAnsatz, make_ansatz
from .threelevel import ThreeLevelDevice, ThreeLevelSidebandAnsatz
from .synthesis import SynthesisResult, synthesize_state, synthesize_unitary, variational_optimize
from .vqe import PauliLibrary, QumodeHamiltonian, VQEResult, scan_h2, synthesize_linear_combination      # (the function vqe.vqe is Qumode.vqe)
from . import analysis, chemistry, gradients, models, sideband, visualization

__all__ = ['Qumode', 'QumodeCircuit', 'Gate', 'BosonicHamiltonian', 'ECDRotationAnsatz', 'SNAPDisplacementAnsatz', 'SidebandAnsatz',
           'ThreeLevelDevice', 'ThreeLevelSidebandAnsatz', 'make_ansatz', 'SynthesisResult', 'synthesize_state', 'synthesize_unitary', 'variational_optimize',
           'PauliLibrary', 'QumodeHamiltonian', 'VQEResult', 'scan_h2', 'synthesize_linear_combination',
           'analysis', 'chemistry', 'gradients', 'models', 'sideband', 'visualization']
__version__ = '0.5.0'
