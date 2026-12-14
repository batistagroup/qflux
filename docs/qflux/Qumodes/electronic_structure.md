# Electronic-Structure VQE with ECD and SNAP Trial States

The variational quantum eigensolver (VQE) finds the ground-state energy of a molecule by minimizing the energy of a parameterized trial state. This page shows how a molecular Hamiltonian is mapped to **one qumode** and solved with the hybrid ansatzes of the [synthesis](synthesis.md) page, following the approach of Dutta *et al.*, [J. Chem. Theory Comput. 2025, 21, 2281](https://doi.org/10.1021/acs.jctc.4c01400), for the hydrogen molecule.

The idea has three steps.

1. **Qubit Hamiltonian.** After a fermion-to-qubit map (here Jordan–Wigner), the electronic Hamiltonian is a sum of Pauli words, \( H_{Q} = \sum_{\mu} g_{\mu}\, \mathbb{P}_{\mu} \). For \( \mathrm{H}_2 \) in the STO-3G basis there are four qubits and 14 non-trivial Pauli words.
2. **Qubit-to-qumode mapping.** Four qubits have the dimension of a qumode truncated at \( L = 2^{4} = 16 \) levels. Each Pauli word is a \( 16 \times 16 \) unitary that is compiled once into a hybrid circuit; the circuits do not depend on the geometry.
3. **VQE.** The trial state \( |\psi\rangle \) is prepared from the vacuum by an ECD+R or SNAP+D circuit, and \( E = \langle\psi|H|\psi\rangle \) is minimized. On hardware each \( \mathrm{Re}\langle\psi|U_{\mu}|\psi\rangle \) is measured with a Hadamard test.

## The qubit Hamiltonian

`Qumode.h2_hamiltonian(R)` computes the STO-3G integrals, the Hartree–Fock orbitals and the Jordan–Wigner matrix with no external quantum-chemistry package. The result is a dictionary with the matrix, the Pauli decomposition, the nuclear repulsion, and the Hartree–Fock and exact (full configuration interaction) energies.

```python
import numpy as np
import matplotlib.pyplot as plt
from qflux.qumode import Qumode

d = Qumode.h2_hamiltonian(0.7414)                         # bond length in angstrom
print('E(HF) = %.6f, E(FCI) = %.6f Hartree' % (d['e_hf'], d['e_fci']))
for word, c in sorted(d['pauli'].items(), key=lambda kv: -abs(kv[1]))[:6]:
    print(f'  {word}  {c.real:+.6f}')
```

At 0.7414 Å the exact energy is −1.13727 Hartree. The Pauli words are the \( Z \)-type words (\( ZIII \), \( ZZII \), …) and the four exchange words \( XYYX \), \( YXXY \), \( XXYY \), \( YYXX \); only the coefficients change with the bond length.

## SNAP-VQE and ECD-VQE

The trial state comes from 4 SNAP+D blocks (68 parameters), or from 9 ECD+R blocks (36 parameters) followed by the projection of the qubit onto \( |0\rangle \),

\[ |0\rangle_{Q} \otimes |\psi\rangle_{R} = \frac{P_{0}|\Psi\rangle}{\sqrt{\langle\Psi|P_{0}|\Psi\rangle}}, \qquad P_{0} = |0\rangle\langle 0| \otimes \mathbb{1}. \]

`q.vqe(H, ansatz, depth)` minimizes the energy with BFGS. The gradient is **exact**: it is computed by reverse-mode differentiation through the blocks, including the norm of the projected state, so no finite differences are needed.

```python
q16 = Qumode(cutoff=16)                                   # 4 qubits = one qumode with L = 16
H = q16.qumode_hamiltonian(d['pauli'])

res_snap = q16.vqe(H, 'snap-disp', depth=4, restarts=4, exact=d['e_fci'])
res_ecd = q16.vqe(H, 'ecd-rot', depth=9, restarts=6, exact=d['e_fci'])
for name, r in [('SNAP-VQE', res_snap), ('ECD-VQE', res_ecd)]:
    print(f'{name}: E = {r.energy:.10f}, error = {r.energy - d["e_fci"]:.1e} Hartree, {r.n_params} parameters, {r.n_iter} iterations')
```

## The dissociation curve

Repeating the optimization along the bond length, each time starting from the previous parameters (`Qumode.scan_h2`), gives the potential-energy curve. With the exact Pauli words both ansatzes reproduce the exact curve.

```python
R = np.round(np.arange(0.3, 3.01, 0.15), 2)
scan_snap = Qumode.scan_h2(R, 'snap-disp', depth=4, restarts=4)
scan_ecd = Qumode.scan_h2(R, 'ecd-rot', depth=9, restarts=6)
fci = scan_snap['fci']                                          # benchmarks: exact (FCI) and restricted Hartree-Fock energies
hf = np.array([Qumode.h2_hamiltonian(r)['e_hf'] for r in R])

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(R, fci, 'k-', label='exact (FCI)'); ax[0].plot(R, hf, color='gray', ls='--', label='Hartree-Fock (RHF)'); ax[0].fill_between(R, fci, hf, color='0.9', label='correlation energy')
ax[0].plot(R, scan_snap['vqe'], 'rx', label='SNAP-VQE'); ax[0].plot(R, scan_ecd['vqe'], 'bo', ms=4, mfc='none', label='ECD-VQE')
ax[0].set_xlabel('H-H distance (Å)'); ax[0].set_ylabel('energy (Hartree)'); ax[0].legend()
ax[1].semilogy(R, np.abs(hf - fci), color='gray', ls='--', label='Hartree-Fock (RHF)')
ax[1].semilogy(R, np.abs(scan_snap['error']) + 1e-16, 'rx', label='SNAP-VQE'); ax[1].semilogy(R, np.abs(scan_ecd['error']) + 1e-16, 'bo', ms=4, mfc='none', label='ECD-VQE')
ax[1].axhline(1.6e-3, color='orange', ls='--', label='chemical accuracy'); ax[1].set_ylim(1e-16, 1)
ax[1].set_xlabel('H-H distance (Å)'); ax[1].set_ylabel('|E − E_FCI| (Hartree)'); ax[1].legend(fontsize=8, loc='center left', bbox_to_anchor=(0.01, 0.4))
plt.tight_layout()
```

![Dissociation curve of H2 with qumode VQE](../../img/qumode/electronic_structure_fig1.png)

The restricted Hartree–Fock (RHF) energy is the second benchmark. Its error grows from about 0.02 Hartree near equilibrium to 0.28 Hartree at 3 Å, because a single determinant cannot describe the dissociation of the bond (the shaded area is the correlation energy that it misses). Both VQE ansatzes follow the exact curve; with the exact Pauli words their errors are below \( 10^{-15} \) Hartree on this coarse grid.

## Compiling the Pauli words

On a device the Pauli words are replaced by compiled circuits. Each word is a \( 16 \times 16 \) unitary, compiled into 16 SNAP+D blocks (\( 16 \times 17 = 272 \) parameters, just above the 256 degrees of freedom of a unitary) with the unitary synthesis of the [synthesis](synthesis.md) page. The optimization has many local minima, so the best of several random starts is kept, and the library of 14 words takes about half an hour; the cell below is switched off by default.

```python
COMPILE = False                                           # True: about two minutes for one word
if COMPILE:
    lib = q16.pauli_library(['ZZII'], 'snap-disp', depth=16).compile(budget=6000, restarts=2, verbose=True)
    print('parameters of the circuit:', lib.results['ZZII'].n_params)
```

Once all words are compiled, `q16.qumode_hamiltonian(d['pauli'], lib)` builds the Hamiltonian from the compiled circuits (`matrix(mapped=True)`), and `qflux.qumode.vqe.energy_from_library` evaluates the energy of a state with one Hadamard test per Pauli word.

!!! note "What to expect"
    In our simulations of all 14 words (SNAP+D, 16 blocks), seven reached a loss below \( 10^{-12} \) and the other seven between \( 10^{-9} \) and \( 4 \times 10^{-8} \). The loss is a mean over the \( L^{2} \) matrix elements, so \( 10^{-8} \) corresponds to a matrix error of about \( 3 \times 10^{-3} \); VQE energies computed with the compiled circuits then deviate from the exact curve by up to \( 3 \times 10^{-5} \) Hartree, about 50 times below chemical accuracy.

!!! warning "Scope"
    These are noiseless simulations of one molecule with four qubits. The linear-combination mapping of ECD+R (15 circuits per operator) converges slowly, and the multimode generalization with several qumodes and beamsplitter gates of the reference is not implemented here.
