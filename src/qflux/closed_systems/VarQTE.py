import numpy as np
import numpy.typing as npt
from typing import Any, List, Optional, Tuple

from tqdm import tqdm

from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import SparsePauliOp
from qiskit_aer.noise import NoiseModel
from qiskit_aer.primitives import EstimatorV2 as Estimator
from qiskit_ibm_runtime.fake_provider import FakeSherbrooke


# FakeSherbrooke is expensive to construct; reuse one device and its noise model.
_sherbrooke_backend: Any = None
_sherbrooke_noise: Any = None


def _sherbrooke() -> Tuple[Any, NoiseModel]:
    """Return the FakeSherbrooke backend and an Aer noise model built from it."""
    global _sherbrooke_backend, _sherbrooke_noise
    if _sherbrooke_backend is None or _sherbrooke_noise is None:
        _sherbrooke_backend = FakeSherbrooke()
        _sherbrooke_noise = NoiseModel.from_backend(_sherbrooke_backend)
    return _sherbrooke_backend, _sherbrooke_noise


def _run_estimator(
    qc: QuantumCircuit,
    observable: SparsePauliOp,
    shots: int,
    noisy: bool,
) -> Any:
    """Estimate ``observable`` on ``qc``.

    Aer ``EstimatorV2`` ignores ``run_options["shots"]`` and returns the exact
    statevector expectation unless ``default_precision`` is set. A shot budget
    of ``shots`` is the precision ``1/sqrt(shots)``.

    Gate errors in the FakeSherbrooke noise model apply only to that device's
    basis. With ``noisy=True`` the circuit is transpiled onto FakeSherbrooke
    and the observable is mapped with the transpiler layout before the noisy
    simulation.
    """
    # Look up Estimator at call time so callers can replace qflux's estimator.
    options: dict[str, Any] = {"default_precision": float(1.0 / np.sqrt(shots))}
    circuit = qc
    measured = observable
    if noisy:
        backend, noise_model = _sherbrooke()
        circuit = transpile(qc, backend=backend, optimization_level=1, seed_transpiler=7)
        measured = observable.apply_layout(circuit.layout)
        options["backend_options"] = {"noise_model": noise_model}
    estimator = Estimator(options=options)
    return estimator.run([(circuit, measured)]).result()[0]


def _truncated_svd_pinv(matrix: npt.ArrayLike, cutoff: float) -> npt.NDArray[np.float64]:
    """Pseudoinverse of ``matrix`` that drops singular values below ``cutoff``.

    Discarded modes are set to zero and do not contribute to the parameter update.
    """
    left, singular_values, right_h = np.linalg.svd(np.asarray(matrix, dtype=float))
    inverse_singular = np.array(
        [1.0 / value if value >= cutoff else 0.0 for value in singular_values],
        dtype=float,
    )
    return right_h.T @ np.diag(inverse_singular) @ left.T


# Custom Exception for Unsupported Ansatz Choice:
class UnsupportedAnsatz(Exception):
    """Custom exception for unsupported ansatz."""
    pass


# Default construct ansatz to TwolocalAnsatz
def Construct_Ansatz(init_circ: QuantumCircuit, params: npt.NDArray[np.float64], N: int) -> QuantumCircuit:
    # Find the number of layers from the length of params
    n_layers = len(params) // N - 1

    ansatz_builder = TwoLocalAnsatz(N, n_layers=n_layers)
    return ansatz_builder.Construct_Ansatz(init_circ, params, N) 


class TwoLocalAnsatz:

    """
    A class to construct a two-local variational ansatz with rx gates.
    """

    def __init__(self, n_qubits: int, n_layers: int) -> None:

        """
        Initialize the TwoLocalAnsatz class.
        Args:
            n_qubits (int): The number of qubits in the ansatz.
            n_layers (int): The number of layers in the ansatz.
        """
        self.num_qubits = n_qubits
        self.num_layers = n_layers
        self.num_params = n_qubits * (n_layers + 1)  # rx per qubit per layer
    
    # To change the ansatz, apply_param and measure_der must both be modified.
    def apply_param(
        self, params: npt.NDArray[np.float64], i: int, qc: QuantumCircuit, N: int
    ) -> None:
        """Apply parameter i to the quantum circuit currently constructing the ansatz.
            The ansatz must be built in a peicewise manner to allow for hadamard tests
            of the generators of the parameters to later be inserted to measure the A_ij
            and C_i matrix elements.

        Args:
            params (numpy.array): An array containing the values of all the ansatz parameters.
            parameter (int): Index of the parameter being applied.
            qc (QuantumCircuit): The qiskit ansatz quantum circuit currently being constructed.
            N (int): Number of qubits
        """
        qc.rx(params[i], i % N)
        if(i % N == N - 1 and i != len(params) - 1):
            for j in range(N - 1):
                qc.cz(j, j + 1)

    def measure_der(self, i: int, qc: QuantumCircuit, N: int) -> None:
        """Append a Hadamard test to the circuit to measure the generator of parameter i in the ansatz.
            The ansatz currently used is simply the two-local ansatz with only rx gates.
            Therefore the generator is only x-gates on the corresponding qubit.

        Args:
            parameter (int): The index of the parameter whose generator will be measured.
            qc (QuantumCircuit): The qiskit quantum circuit which is in the process of assembling the ansatz.
            N (int): Number of qubits
        """
        qc.cx(N, i % N)

    def A_Circuit(self, params: npt.NDArray[np.float64], i: int, j: int, N: int) -> QuantumCircuit:
        """Constructs the qiskit quantum circuits used to measure each element of the A_ij matrix.

        Args:
            params (numpy.array): A numpy array containing the values of each parameter of the ansatz.
            i (int): The index from A_ij.  This also corresponds to the ansatz parameter i being measured.
            j (int): The index from A_ij.  This also corresponds to the ansatz parameter j being measured.
            N (int): The number of qubits.

        Returns:
            QuantumCircuit: The quantum circuit for an element of the A_ij matrix, in the form of a
                hadamard test of the generators of parameters i and j.  The value of the A_ij matrix
                can be found by measuring the ancilla qubit (qubit N) in the Z basis.
        """
        qc = QuantumCircuit(N + 1, 1)
        qc.h(N)
        for parameter in range(len(params)):  # Apply parameterized gates
            if parameter == i:
                qc.x(N)
                self.measure_der(parameter, qc, N)  # Measure generator for i
                qc.x(N)
            if parameter == j:
                self.measure_der(parameter, qc, N)  # Measure second generator for j
            self.apply_param(params, parameter, qc, N)
        qc.h(N)
        return qc


    def Measure_A(
        self,
        init_circ: QuantumCircuit,
        params: npt.NDArray[np.float64],
        N: int,
        shots: int = 2**10,
        noisy: bool = False,
    ) -> npt.NDArray[np.float64]:
        """Create the A_ij matrix through measuring quantum circuits corresponding to each element.

        Args:
            init_circ (QuantumCircuit): The qiskit circuit representing the initial state of the system.
            params (numpy.array): A numpy array which contains the values of each parameter of the ansatz.
            N (int): The number of qubits.
            shots (int, optional): Number of shots used to estimate each element of the A_ij matrix,
                as EstimatorV2 precision ``1/sqrt(shots)``. Defaults to 2**10.
            noisy (bool, optional): If True, transpile each circuit onto FakeSherbrooke and simulate
                with that device's noise model. Defaults to False.

        Returns:
            numpy.array: The A_ij matrix
        """
        A = [[0.0 for i in range(len(params))] for j in range(len(params))]
        for i in range(len(params)):
            for j in range(len(params) - i):
                qc = QuantumCircuit(N + 1, 1)
                ansatz = self.A_Circuit(params, i, i + j, N)
                qc = qc.compose(init_circ, [k for k in range(N)])
                qc = qc.compose(ansatz, [k for k in range(N + 1)])

                observable = SparsePauliOp.from_list([("Z" + "I" * N, 1.0)])
                result = _run_estimator(qc, observable, shots, noisy)
                A[i][i + j] = 0.25 * result.data.evs
                A[i + j][i] = A[i][i + j]
        return np.array(A)


    def C_Circuit(
        self,
        params: npt.NDArray[np.float64],
        i: int,
        pauli_string: str,
        N: int,
        evolution_type: str = "real",
    ) -> QuantumCircuit:

        """Create the qiskit quantum circuits to measure each element of the C_i vector.

        Args:
            params (numpy.array): A numpy array which contains the values of each parameter of the ansatz.
            i (int): The index of the C_i vector being measured. This also corresponds
                to the index i of the parameter whose generator will be measured
            pauli_string (str): A string containing a description of the pauli operator of the Hamiltonian which will be measured.
            N (int): The number of qubits.
            evolution_type (str, optional): This determines if the evolution will be real-time or imaginary-time
                through the addition of an extra gate. Defaults to "real".

        Returns:
            QuantumCircuit: The quantum circuit for an element of the C_i matrix, in the form of a
                hadamard test of the generators of parameter i.  The value of the C_i matrix
                can be found by measuring the ancilla qubit (qubit N) in the Z basis.
        """
        qc = QuantumCircuit(N + 1, 1)
        qc.h(N)
        if evolution_type == "imaginary":
            qc.s(N)  # To get only imaginary component
        else:
            qc.z(N)
        for parameter in range(len(params)):  # Apply parameterized gates
            if parameter == i:
                qc.x(N)
                self.measure_der(parameter, qc, N)  # Measure generators
                qc.x(N)
            self.apply_param(params, parameter, qc, N)
        pauli_measure(qc, pauli_string)
        qc.h(N)
        return qc


    def Measure_C(
        self,
        init_circ: QuantumCircuit,
        params: npt.NDArray[np.float64],
        H: SparsePauliOp,
        N: int,
        shots: int = 2**10,
        evolution_type: str = "real",
        noisy: bool = False,
    ) -> npt.NDArray[np.float64]:
        """Create the C_i vector through measuring quantum circuits corresponding to each element.

        Args:
            init_circ (QuantumCircuit): A qiskit circuit constructing the initial state of the system.
            params (numpy.array): A numpy array containing the values of the parameters of the ansatz.
            H (SparsePauliOp): The Hamiltonian.
            N (int): The number of qubits.
            shots (int, optional): Number of shots used to estimate each element of the C_i vector,
                as EstimatorV2 precision ``1/sqrt(shots)``. Defaults to 2**10.
            evolution_type (str, optional): This determines if the evolution will be real-time or imaginary-time
                through the addition of an extra gate. Defaults to "real".
            noisy (bool, optional): If True, transpile each circuit onto FakeSherbrooke and simulate
                with that device's noise model. Defaults to False.

        Returns:
            numpy.array: The C_i vector.
        """
        C = [0.0 for i in range(len(params))]
        for i in range(len(params)):
            for pauli_string in range(len(H.paulis)):
                qc = QuantumCircuit(N + 1, 1)
                ansatz = self.C_Circuit(
                    params, i, H.paulis[pauli_string], N, evolution_type=evolution_type
                )
                qc = qc.compose(init_circ, [k for k in range(N)])
                qc = qc.compose(ansatz, [k for k in range(N + 1)])

                observable = SparsePauliOp.from_list([("Z" + "I" * N, 1.0)])
                result = _run_estimator(qc, observable, shots, noisy)
                C[i] -= 1 / 2 * H.coeffs[pauli_string].real * result.data.evs
        return np.array(C)
    
        
    def Construct_Ansatz(
        self, init_circ: QuantumCircuit, params: npt.NDArray[np.float64] = None, param_init: float = 0.0, N: int = None
    ) -> QuantumCircuit:
        """Construct the full ansatz for use in measuring observables.

        Args:
            init_circ (QuantumCircuit): A qiskit circuit constructing the initial state of the system.
            params (numpy.array): A numpy vector containing the values of the parameters of the ansatz at a specific time.
            N (int): The number of qubits.

        Returns:
            QuantumCircuit: The full ansatz as a qiskit.QuantumCircuit.
        """
        if(params is None):
            num_params = self.num_qubits * (self.num_layers + 1)
            params = np.full(num_params, param_init)  # Allows uniform angle preparation 
        if(N is None):
            N = self.num_qubits
        qc = QuantumCircuit(N, 0)
        qc = qc.compose(init_circ, [k for k in range(N)])

        ansatz = QuantumCircuit(N, 0)
        for parameter in range(len(params)):  # Apply parameterized gates
            self.apply_param(params, parameter, ansatz, N)

        qc = qc.compose(ansatz, [k for k in range(N)])
        return qc

class ExcitationPreservingAnsatz:

    def __init__(self, n_qubits, n_layers):
        self.num_qubits = n_qubits
        self.num_layers = n_layers
        self.num_params = self.num_qubits * (self.num_layers + 1) + (self.num_qubits-1) * self.num_layers
        
    #Excitation Preserving Ansatz
    def apply_param(self, params, parameter, qc, N):
        if(parameter % (2*N-1) < N):
            qc.rz(params[parameter], parameter % (2*N-1))
        else:
            qc.rxx(params[parameter], (parameter % (2*N-1)) - N, (parameter % (2*N-1)) - N + 1)
            qc.ryy(params[parameter], (parameter % (2*N-1)) - N, (parameter % (2*N-1)) - N + 1)

    def measure_der(self, parameter, qc, N, XX=True):
        if(parameter % (2*N-1) < N):
            qc.cz(N, parameter % (2*N-1))
        else:
            localqc = QuantumCircuit(2)
            localqc.rxx(np.pi, 0, 1)
            localqc.s(0)
            localqc.x(0)
            localqc.s(0)
            localqc.x(0)
            localgate = localqc.to_gate().control(1)
            qc.append(localgate, [N, parameter % (2*N-1) - N, parameter % (2*N-1) - N + 1])
            
    def A_Circuit(self, params, i, j, N, XX1, XX2):
        qc = QuantumCircuit(N+1, 1)
        qc.h(N)
        for parameter in range(len(params)):# Apply parameterized gates
            if(parameter == i):
                qc.x(N)
                self.measure_der(parameter, qc, N, XX1) # Measure generators
                qc.x(N)
            if(parameter == j):
                self.measure_der(parameter, qc, N, XX2) # Measure second generators
            self.apply_param(params, parameter, qc, N)
        qc.h(N)
        return qc

    def Measure_A(self, init_circ, params, N, shots=2**10, noisy=False):
        A = [[0.0 for i in range(len(params))] for j in range(len(params))]
        for i in range(len(params)):
            for j in range(len(params)-i):
                if(i%(2*N-1) < N):
                    if((i+j)%(2*N-1) < N):
                        qc = QuantumCircuit(N+1, 1)
                        ansatz = self.A_Circuit(params, i, i+j, N, True, True)
                        qc = qc.compose(init_circ, [k for k in range(N)])
                        qc = qc.compose(ansatz, [k for k in range(N+1)])
                        
                        observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                        result = _run_estimator(qc.decompose(), observable, shots, noisy)
                        
                        A[i][i+j] += 1/4*result.data.evs
                        if(j != 0):
                            A[i+j][i] += 1/4*result.data.evs
                    else:
                        for XX2 in [True, False]:
                            qc = QuantumCircuit(N+1, 1)
                            ansatz = self.A_Circuit(params, i, i+j, N, True, XX2)
                            qc = qc.compose(init_circ, [k for k in range(N)])
                            qc = qc.compose(ansatz, [k for k in range(N+1)])
                            
                            observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                            result = _run_estimator(qc.decompose(), observable, shots, noisy)
                            
                            A[i][i+j] += 1/4*result.data.evs#*1/2
                            if(j != 0):
                                A[i+j][i] += 1/4*result.data.evs#*1/2
                else:
                    for XX1 in [True, False]:
                        if((i+j)%(2*N-1) < N):
                            qc = QuantumCircuit(N+1, 1)
                            ansatz = self.A_Circuit(params, i, i+j, N, XX1, True)
                            qc = qc.compose(init_circ, [k for k in range(N)])
                            qc = qc.compose(ansatz, [k for k in range(N+1)])
                            
                            observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                            result = _run_estimator(qc.decompose(), observable, shots, noisy)
                            
                            A[i][i+j] += 1/4*result.data.evs#*1/2
                            if(j != 0):
                                A[i+j][i] += 1/4*result.data.evs#*1/2
                        else:
                            for XX2 in [True, False]:
                                qc = QuantumCircuit(N+1, 1)
                                ansatz = self.A_Circuit(params, i, i+j, N, XX1, XX2)
                                qc = qc.compose(init_circ, [k for k in range(N)])
                                qc = qc.compose(ansatz, [k for k in range(N+1)])
                                
                                observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                                result = _run_estimator(qc.decompose(), observable, shots, noisy)
                                
                                A[i][i+j] += 1/4*result.data.evs#*1/4
                                if(j != 0):
                                    A[i+j][i] += 1/4*result.data.evs#*1/4
        return A

    def C_Circuit(self, params, i, pauli_string, N, XX, evolution_type="real"):
        qc = QuantumCircuit(N+1, 1)
        qc.h(N)
        if(evolution_type=="imaginary"):
            qc.s(N)#To get only imaginary component
        else:
            qc.z(N)
        for parameter in range(len(params)): # Apply parameterized gates
            if(parameter == i):
                qc.x(N)
                self.measure_der(parameter, qc, N, XX) # Measure generators
                qc.x(N)
            self.apply_param(params, parameter, qc, N)
        pauli_measure(qc, pauli_string)
        qc.h(N)
        return qc

    def Measure_C(self, init_circ, params, H, N, shots=2**10, evolution_type="real", noisy=False):
        C = [0.0 for i in range(len(params))]
        for i in range(len(params)):
            for pauli_string in range(len(H.paulis)):
                if(i%(2*N-1) < N):
                    qc = QuantumCircuit(N+1, 1)
                    ansatz = self.C_Circuit(params, i, H.paulis[pauli_string], N, True, evolution_type=evolution_type)
                    qc = qc.compose(init_circ, [k for k in range(N)])
                    qc = qc.compose(ansatz, [k for k in range(N+1)])
                    
                    observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                    result = _run_estimator(qc.decompose(), observable, shots, noisy)

                    C[i] -= 1/2*H.coeffs[pauli_string].real*result.data.evs
                else:
                    for XX in [True, False]:
                        qc = QuantumCircuit(N+1, 1)
                        ansatz = self.C_Circuit(params, i, H.paulis[pauli_string], N, XX, evolution_type=evolution_type)
                        qc = qc.compose(init_circ, [k for k in range(N)])
                        qc = qc.compose(ansatz, [k for k in range(N+1)])
                        
                        observable = SparsePauliOp.from_list([("Z"+"I"*N, 1.0)])
                        result = _run_estimator(qc.decompose(), observable, shots, noisy)

                        C[i] -= 1/2*H.coeffs[pauli_string].real*result.data.evs#*1/2
        return C

    def Construct_Ansatz(self, init_circ=None, params=None, param_init: float = 0.0, N=None):
        if(params is None):
            num_params = self.num_qubits * (self.num_layers + 1) + (self.num_qubits-1) * self.num_layers
            params = np.full(num_params, param_init)  # Allows uniform angle preparation 

        if(N is None):
            N = self.num_qubits
        qc = QuantumCircuit(N)
        if(init_circ is None):
            init_circ = QuantumCircuit(N)
        qc.compose(init_circ, [k for k in range(N)], inplace=True)
        for parameter in range(len(params)):# Apply parameterized gates
            self.apply_param(params, parameter, qc, N)
        return qc



def pauli_measure(qc: QuantumCircuit, pauli_string: str) -> None:
    """Measure the given pauli string on the provided quantum circuit using a hadamard test.

    Args:
        qc (QuantumCircuit): The quantum circuit ansatz being constructed.
        pauli_string (str): The pauli string to be measured as a string.
    """
    N = len(pauli_string)
    for i in range(len(pauli_string)):  # Measure Pauli Strings
        if str(pauli_string[i]) == "X":
            qc.cx(N, i)
        if str(pauli_string[i]) == "Y":
            qc.cy(N, i)
        if str(pauli_string[i]) == "Z":
            qc.cz(N, i)



def ansatz_energy(
    init_circ: QuantumCircuit,
    params: npt.NDArray[np.float64],
    H: SparsePauliOp,
    shots: int = 2**14,
    noisy: bool = False,
    ansatz_type = "TwoLocal",
) -> Tuple[float, float]:
    """Measure the energy of the ansatz.

    Args:
        init_circ (QuantumCircuit): A qiskit circuit constructing the initial state of the system.
        params (numpy.array): A numpy vector containing the values of the parameters of the ansatz at a specific time.
        H (SparsePauliOp): The Hamiltonian.
        shots (_type_, optional): Number of shots used to estimate the energy, as EstimatorV2
            precision ``1/sqrt(shots)``. Defaults to 2**14.
        noisy (bool, optional): If True, transpile the ansatz onto FakeSherbrooke and simulate
            with that device's noise model. Defaults to False.
        ansatz_type (str, optional): The type of ansatz to use. Defaults to "TwoLocal".
    Returns:
        (float, float): Return (energy, variance) from the measured observables.
    """
    N = H.num_qubits

    if(ansatz_type == "TwoLocal"):
        ansatz_builder = TwoLocalAnsatz(N, (len(params)//N)//2)
    elif(ansatz_type == "ExcitationPreserving"):
        ansatz_builder = ExcitationPreservingAnsatz(N, (len(params)//N)//2)
    qc = ansatz_builder.Construct_Ansatz(init_circ, params, N)
    result = _run_estimator(qc, H, shots, noisy)
    return result.data.evs, result.data.stds


def VarQRTE(
    n_reps_ansatz: int,
    hamiltonian: SparsePauliOp,
    total_time: float = 1.0,
    timestep: float = 0.1,
    init_circ: Optional[QuantumCircuit] = None,
    param_init: float = 0.0,
    shots: int = 2**10,
    noisy: bool = False,
    ansatz_type: str = "TwoLocal",
    svd_cutoff: float = 1e-2,
) -> List[npt.NDArray[np.float64]]:
    """The Variational Quantum Real Time Evolution (VarQRTE) algorithm.  This uses quantum circuits to measure
        the elements of two objects, the A_ij matrix and the C_i vector.

        Note: The only supported arguments for `ansatz_type` at this time are: "TwoLocal" or "ExcitationPreserving".

    Args:
        n_reps_ansatz (int): The number of repetitions of the variational ansatz used to simulate Real-Time evolution.
        hamiltonian (SparsePauliOp): The Hamiltonian of the system.
        total_time (float, optional): A float to determine the total evolution time of the quantum system. Defaults to 1.0.
        timestep (float, optional): A float to determine the size of a single timestep. Defaults to 0.1.
        init_circ (QuantumCircuit, optional): A qiskit circuit constructing the initial state of the system.. Defaults to None.
        shots (int, optional): Number of shots used to estimate each observable, as EstimatorV2
            precision ``1/sqrt(shots)``. Defaults to 2**10.
        noisy (bool, optional): If True, transpile each circuit onto FakeSherbrooke and simulate
            with that device's noise model. Defaults to False.
        ansatz_type (str, optional): The type of ansatz to use. Defaults to "TwoLocal".
        svd_cutoff (float, optional): Singular values of A below this value are discarded when
            forming the truncated-SVD pseudoinverse. Defaults to 1e-2.
    Returns:
        numpy.array: An array containing all the parameter values of the ansatz throughout its time evolution.
            These values can be put into Construct_Ansatz, or anstaz_energy to obtain observables of the system.
    """
    if init_circ is None:
        init_circ = QuantumCircuit(hamiltonian.num_qubits)

    if(ansatz_type == "TwoLocal"):
        ansatz_builder = TwoLocalAnsatz(hamiltonian.num_qubits, n_reps_ansatz)
        initial_params = np.full(hamiltonian.num_qubits * (n_reps_ansatz + 1), param_init)
    elif(ansatz_type == "ExcitationPreserving"):
        ansatz_builder = ExcitationPreservingAnsatz(hamiltonian.num_qubits, n_reps_ansatz)
        initial_params = np.full(hamiltonian.num_qubits * (n_reps_ansatz + 1) + (hamiltonian.num_qubits-1) * n_reps_ansatz, param_init)
    else:
        raise UnsupportedAnsatz("Error: ansatz_type must be either 'TwoLocal' or 'ExcitationPreserving'.")
    
    num_timesteps = int(total_time / timestep)
    all_params = [np.copy(initial_params)]
    my_params = np.copy(initial_params)  # Reset Initial Parameters after each run

    for i in tqdm(range(num_timesteps), desc="Time evolution", colour="green"):
    
        #print(f"Simulating Time={str(timestep*(i+1))}                      ", end="\r")
        theta_dot = np.array([0.0 for j in range(len(my_params))])
        A = ansatz_builder.Measure_A(
            init_circ, my_params, hamiltonian.num_qubits, shots=shots, noisy=noisy
        )
        C = ansatz_builder.Measure_C(
            init_circ,
            my_params,
            hamiltonian,
            hamiltonian.num_qubits,
            shots=shots,
            evolution_type="real",
            noisy=noisy,
        )

        # Invert A with a truncated SVD. Modes below svd_cutoff do not update theta.
        A_inv = _truncated_svd_pinv(A, svd_cutoff)
        theta_dot = np.matmul(A_inv, C)
        my_params -= theta_dot * timestep
        all_params.append(np.copy(my_params))

    return all_params


def VarQITE(
    n_reps_ansatz: int,
    hamiltonian: SparsePauliOp,
    total_time: float,
    timestep: float,
    init_circ: Optional[QuantumCircuit] = None,
    shots: int = 2**10,
    noisy: bool = False,
    ansatz_type: str = "TwoLocal",
    svd_cutoff: float = 1e-2,
) -> List[npt.NDArray[np.float64]]:
    """The Variational Quantum Imaginary Time Evolution (VarQITE) algorithm.  This uses quantum circuits to measure
        the elements of two objects, the A_ij matrix and the C_i vector.

    Args:
        n_reps_ansatz (int): The number of repetitions of the variational ansatz used to simulate Imaginary-Time evolution.
        hamiltonian (SparsePauliOp): The Hamiltonian of the system.
        total_time (float, optional): A float to determine the total evolution time of the quantum system. Defaults to 1.0.
        timestep (float, optional): A float to determine the size of a single timestep. Defaults to 0.1.
        init_circ (QuantumCircuit, optional): A qiskit circuit constructing the initial state of the system.. Defaults to None.
        shots (int, optional): Number of shots used to estimate each observable, as EstimatorV2
            precision ``1/sqrt(shots)``. Defaults to 2**10.
        noisy (bool, optional): If True, transpile each circuit onto FakeSherbrooke and simulate
            with that device's noise model. Defaults to False.
        ansatz_type (str, optional): The type of ansatz to use. Defaults to "TwoLocal".
        svd_cutoff (float, optional): Singular values of A below this value are discarded when
            forming the truncated-SVD pseudoinverse. Defaults to 1e-2.
    Returns:
        numpy.array: An array containing all the parameter values of the ansatz throughout its time evolution.
            These values can be put into Construct_Ansatz, or anstaz_energy to obtain observables of the system.
    """
    if init_circ is None:
        init_circ = QuantumCircuit(hamiltonian.num_qubits)

    if(ansatz_type == "TwoLocal"):
        ansatz_builder = TwoLocalAnsatz(hamiltonian.num_qubits, n_reps_ansatz)
        initial_params = np.zeros(hamiltonian.num_qubits * (n_reps_ansatz + 1))
    elif(ansatz_type == "ExcitationPreserving"):
        ansatz_builder = ExcitationPreservingAnsatz(hamiltonian.num_qubits, n_reps_ansatz)
        initial_params = np.zeros(hamiltonian.num_qubits * (n_reps_ansatz + 1) + (hamiltonian.num_qubits-1) * n_reps_ansatz)
    else:
        raise UnsupportedAnsatz("Error: ansatz_type must be either 'TwoLocal' or 'ExcitationPreserving'.")
        
    num_timesteps = int(total_time / timestep)
    all_params = [np.copy(initial_params)]
    my_params = np.copy(initial_params)  # Reset Initial Parameters after each run
    
    for i in tqdm(range(num_timesteps), desc="Time evolution", colour="green"):

        #print(f"Timestep: {str(i*timestep)}                      ", end="\r")
        theta_dot = np.array([0.0 for j in range(len(my_params))])
        A = np.array(
            ansatz_builder.Measure_A(
                init_circ, my_params, hamiltonian.num_qubits, shots=shots, noisy=noisy
            )
        )
        C = np.array(
            ansatz_builder.Measure_C(
                init_circ,
                my_params,
                hamiltonian,
                hamiltonian.num_qubits,
                shots=shots,
                noisy=noisy,
                evolution_type="imaginary",
            )
        )

        # Invert A with a truncated SVD. Modes below svd_cutoff do not update theta.
        A_inv = _truncated_svd_pinv(A, svd_cutoff)
        theta_dot = np.matmul(A_inv, C)

        my_params += theta_dot * timestep
        all_params.append(np.copy(my_params))

    return all_params
