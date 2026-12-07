"""qflux_qumode - qumode (continuous-variable) and hybrid qubit-qumode simulation tools for QFlux.

Main entry point: :class:`Qumode`.  Everything is implemented with NumPy/SciPy; Strawberry Fields (circuit export) and PyTorch
(Adam training of the two-level sideband ansatz) are optional.  The three-level sideband ansatz
(``'sideband3'``) is NumPy/SciPy only and trains with analytic gradients.
"""
from .qumode import Qumode
from .circuit import QumodeCircuit, Gate
from .hamiltonian import BosonicHamiltonian
from .ansatz import ECDRotationAnsatz, SNAPDisplacementAnsatz, SidebandAnsatz, make_ansatz
from .threelevel import ThreeLevelDevice, ThreeLevelSidebandAnsatz
from .synthesis import SynthesisResult, synthesize_state, synthesize_unitary, variational_optimize
from . import analysis, models, visualization

__all__ = ['Qumode', 'QumodeCircuit', 'Gate', 'BosonicHamiltonian', 'ECDRotationAnsatz', 'SNAPDisplacementAnsatz', 'SidebandAnsatz',
           'ThreeLevelDevice', 'ThreeLevelSidebandAnsatz', 'make_ansatz', 'SynthesisResult', 'synthesize_state', 'synthesize_unitary', 'variational_optimize',
           'analysis', 'models', 'visualization']
__version__ = '0.2.1'
