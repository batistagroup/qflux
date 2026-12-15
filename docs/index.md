# Welcome to the QFlux Documentation

![Logo](img/qflux-logo.png)

This is a Python package containing various protocols for performing quantum dynamics simulations with quantum devices. Each submodule contains object-oriented implementations for these protocols as demonstrated in our publication, as well as comprehensive tutorial notebooks designed to help users understand, implement and build upon various simulation techniques for studying quantum dynamics using quantum computer frameworks. Each tutorial is provided as a Jupyter Notebook in Python to offer detailed explanations in both markdown and code comments.

## Installation

To get started with `qflux`, we recommend that you set-up a virtual environment with Python 3.10+. For example, you could create a conda environment: 

```bash
conda create -n qflux_env python=3.12
conda activate qflux_env
```

Once this is completed, qflux can be installed with `pip`:

```
pip install qflux
```

This will install all necessary dependencies and you are now ready to get started!

### Getting Started

You can learn how to use `qflux` through the tutorial-format examples on this documentation website:

- **Closed Systems**
    - [Anatomy of a Dynamics Simulation: Advanced Use Cases](qflux/Closed_Systems/basics.md)
    - [Example: Quantum Harmonic Oscillator](qflux/Closed_Systems/qho_example.md)
    - [Example: Adenine-Thymine Base Pair](qflux/Closed_Systems/AT_basepair.md)
    - [Example: Spin Chain](qflux/Closed_Systems/spinchain.md)
    - [Example: Dynamics for an Arbitrary Hamiltonian](qflux/Closed_Systems/arbitrary_evo.md)
    - [API Documentation](qflux/Closed_Systems/cs_api.md)

- **Open Systems**
    - [Open System Dynamics Overview](qflux/Open_Systems/basics.md)
    - [Spin Chain Demo](qflux/Open_Systems/spinchainOpen.md)
    - [Spin 1/2 Demo](qflux/Open_Systems/spinhalfOpen.md)
    - [Double Well Demo](qflux/Open_Systems/DoubleWellOpen.md)
    - [API Documentation](qflux/Open_Systems/os_api.md)

- **Variational Methods**
    - [Example: Variational Quantum Time Evolution](qflux/Variational_Methods/varQTE.md)
    - [Example: Unrestricted Adaptive Variational Quantum Dynamics in an Amplitude Damping Channel](qflux/Variational_Methods/Vectorized_Adaptive.md)
    - [Example: Stochastic Schrodinger Equation for Open Systems](qflux/Variational_Methods/trajectory_FMO.md)

- **Generalized Quantum Master Equation (GQME)**
    - [Introduction to GQME](qflux/GQME/What_is_GQME.md)
    - [Introduction to TT-TFD](qflux/GQME/What_is_TTTFD.md)
    - [GQME for Spin-Boson model](qflux/GQME/spin_boson_GQME.md)
    - [Quantum Algorithms of GQME](qflux/GQME/quantum_GQME_dilation.md)

- **Hybrid Qubit–Qumode Devices**
    - [Qumodes and Hybrid Devices: Overview](qflux/Qumodes/index.md)
    - [Anatomy of a Qumode Simulation](qflux/Qumodes/basics.md)
    - [States, Gates and Wigner Functions](qflux/Qumodes/states_gates.md)
    - [Vibronic Coupling](qflux/Qumodes/vibronic.md)
    - [Bose–Hubbard Dimer](qflux/Qumodes/bose_hubbard.md)
    - [Photon Loss and Open Dynamics](qflux/Qumodes/open_qumodes.md)
    - [Variational Optimization](qflux/Qumodes/variational.md)
    - [State Preparation and Gate Synthesis](qflux/Qumodes/synthesis.md)
    - [The Carrier–Sideband Ansatz](qflux/Qumodes/sideband.md)
    - [Electronic-Structure VQE](qflux/Qumodes/electronic_structure.md)
    - [API Documentation](qflux/Qumodes/qumode_api.md)
    
We also have companion notebooks for the pre-print manuscripts available:

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Classical Foundations for Quantum Dynamics Simulations - Building Intuition and Computational Workflows](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_I.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Quantum Circuit Implementations of Molecular Dynamics - Closed Quantum Systems](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_II.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Quantum Circuit Implementations of Molecular Dynamics - State Initialization and Unitary Decomposition](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_III.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Dilation Method for Open Quantum Systems](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_IV.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) QMAD - A Module for Adaptive Variational Quantum Algorithms](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_V.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) The Generalized Quantum Master Equation](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VI.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Quantum Error Mitigation and Partial Error Correction](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VIIa.ipynb)
    - [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Restricted Boltzmann Machine (RBM) for VQE (Hydrogen Molecule)](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VIIb.ipynb)
    - [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Probabilistic Error Cancellation (PCE) Examples](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VIIc.ipynb)
    - [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Probabilistic Error Cancellation (PCE) for VQE (Hydrogen Molecule)](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VIId.ipynb)

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg) Hybrid Qubit–Qumode Devices](https://colab.research.google.com/github/batistagroup/qflux/blob/master/demos/manuscript/SI_VIII.ipynb)

## Questions, Issues, and Feature Requests

This package and its accompanying documentation are part of an actively maintained research software project.
If you encounter unexpected behavior, identify a reproducible bug, or have questions not addressed in the documentation, please open a new issue using the [issue templates](https://github.com/batistagroup/qflux/issues/new/choose). We also welcome suggestions for new features or improvements that could enhance the functionality, usability, or scientific scope of the codebase.

## Development Setup

If you're interested in contributing to `qflux`, you should checkout the source code and our [Contribution Guide](CONTRIBUTING.md). If you are unsure where to start, consider browsing the list of open issues or proposed enhancements to identify areas where your expertise could be most impactful.

### Development Installation

The first step to prepare your development environment is to clone the [GitHub repo](https://github.com/batistagroup/qflux) using your preferred method (web/command line interface). For additional information on how to clone a GitHub repo, you can checkout the [GitHub Docs Page](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository). 

Once you've cloned the GitHub repo, you should go to that directory and begin setting up your development environment with the following commands: 

```bash
cd qflux-master/
```

This project uses `uv` for fast and reliable Python package management. To set up your development environment:

```bash
# Create and activate a virtual environment
uv venv
source .venv/bin/activate

# Install the package and all development dependencies
uv pip install -e ".[dev]"
# Initiate pre-commit checks
pre-commit install
uv sync
```

This will install all necessary dependencies, including development tools like pre-commit hooks, testing frameworks, and documentation generators.

### Documentation

This project uses MkDocs with the Material theme for documentation. To work with the documentation locally:

1. Make sure you have all development dependencies installed
2. Run the documentation server:

   ```bash
   mkdocs serve
   ```

3. Open your browser and navigate to `http://127.0.0.1:8000`

The documentation will automatically reload when you make changes to the markdown files.

### Code Quality Tools

We use pre-commit hooks to ensure code quality and consistency. The following tools are configured in `.pre-commit-config.yaml`:

- **Ruff**: A fast Python linter and formatter
  - Runs linting checks with auto-fix capability
  - Handles code formatting

After installing the development dependencies (as described in the Installation section), enable the pre-commit hooks by running:

```bash
pre-commit install
```

Now the hooks will run automatically on every commit, ensuring code quality and consistency.

### Managing Dependencies

This project uses `uv` for fast and reliable dependency management. Here's how to manage your dependencies:

#### Adding New Dependencies

To add a new package dependency:

```bash
uv add package_name
# Add a development dependency
uv add --dev package_name
```

This will:

1. Install the package in your virtual environment
2. Update your `pyproject.toml` with the new dependency
3. Update the `uv.lock` file with exact versions

#### Synchronizing Dependencies

If you pull changes that include new dependencies or switch branches, synchronize your environment:

```bash
uv sync
```

This ensures your virtual environment exactly matches the dependencies specified in the lock file, removing any packages you don't need and installing any that are missing.

### Writing Documentation

This project follows a structured approach to documentation. Each module should have its own markdown file in the `docs/flux/` directory, organized by topic. Documentation files might include:

1. **Overview**: A brief description of the module's purpose and key features
2. **Concepts**: Explanation of important concepts and design decisions
3. **Examples**: Code examples showing common usage patterns
4. **Source Code**: Auto-generated documentation from source code annotations

## Citing QFlux

Please cite the preprint of our work when using this code until the journal version becomes available. (We will add pre-formatted citation here once the pre-print goes live.)

```bibtex
                @article{qflux.2026_1, 
                         year    = {2026}, 
                         title   = {{QFlux}: Classical Foundations for Quantum Dynamics Simulation. Part I - Building Intuition and Computational Workflows}, 
                         author  = {Allen, Brandon C and Dan, Xiaohan and Cabral, Delmar G A and Vu, Nam P and Cianci, Cameron and Soudackov, Alexander V and Dutta, Rishab and Kais, Sabre and Geva, Eitan and Batista, Victor S}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001765/v1}
                        }       

                @article{qflux.2026_2, 
                         year    = {2026}, 
                         title   = {{QFlux}: Quantum Circuit Implementations of Molecular Dynamics. Part {II} - Closed Quantum Systems}, 
                         author  = {Cabral, Delmar G A and Allen, Brandon C and Cianci, Cameron and Soudackov, Alexander V and Dan, Xiaohan and Vu, Nam P and Dutta, Rishab and Kais, Sabre and Geva, Eitan and Batista, Victor S}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001766/v1}
                        }

                @article{qflux.2026_3, 
                         year    = {2026}, 
                         title   = {{QFlux}: Quantum Circuit Implementations of Molecular Dynamics. Part {III} - State Initialization and Unitary Decomposition}, 
                         author  = {Soudackov, Alexander V and Cabral, Delmar G A and Allen, Brandon C and Dan, Xiaohan and Vu, Nam P and Cianci, Cameron and Dutta, Rishab and Kais, Sabre and Geva, Eitan and Batista, Victor S}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001767/v1}
                        }

                @article{qflux.2026_4, 
                         year    = {2026}, 
                         title   = {{QFlux}: An Open-Source Toolkit for Quantum Dynamics Simulations on Quantum Computers. Part {IV} - Dilation Method for Open Quantum Systems}, 
                         author  = {Dan, Xiaohan and Shivpuje, Saurabh and Wang, Yuchen and Cabral, Delmar G A and Allen, Brandon C and Khazaei, Pouya and Soudackov, Alexander V and Hu, Zixuan and Lyu, Ningyi and Geva, Eitan and Kais, Sabre and Batista, Victor S}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001768/v1}
                        }

                @article{qflux.2026_5, 
                         year    = {2026}, 
                         title   = {{QFlux}: An Open-Source Toolkit for Quantum Dynamics Simulations on Quantum Computers. Part V - Adaptive Variational Quantum Algorithms for Open Quantum Systems}, 
                         author  = {Shivpuje, Saurabh and Soudackov, Alexander V and Dan, Xiaohan and Wang, Yuchen and Allen, Brandon C and Cabral, Delmar G A and Hu, Zixuan and Lyu, Ningyi and Geva, Eitan and Batista, Victor S and Kais, Sabre}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001769/v2}
                        }

                @article{qflux.2026_6, 
                         year    = {2026}, 
                         title   = {{QFlux}: An Open-Source Toolkit for Quantum Dynamics Simulations on Quantum Computers. Part {VI} - The Generalized Quantum Master Equation}, 
                         author  = {Dan, Xiaohan and Khazaei, Pouya and Allen, Brandon C and Lyu, Ningyi and Wilson, Callie and Mulvihill, Ellen and Wang, Yuchen and Shivpuje, Saurabh and Kais, Sabre and Batista, Victor S and Geva, Eitan}, 
                         journal = {{ChemRxiv}}, 
                         doi     = {10.26434/chemrxiv.10001770/v1}
                        }
```
## Acknowledgement of Funding

We acknowledge the financial support of the National Science Foundation under award number 2124511, CCI Phase I: NSF Center for Quantum Dynamics on Modular Quantum Devices (CQD-MQD).
