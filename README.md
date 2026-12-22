
# Orbital Generation for Quantum Monte Carlo Calculations

## Overview

This project develops and investigates computational methods for constructing single-particle orbitals and wavefunctions for use in Quantum Monte Carlo (QMC) calculations.

The work forms part of a broader investigation into excitonic systems in semiconductor quantum-dot heterostructures, using continuum models and variational wavefunction approaches.

## Scientific Motivation

Quantum Monte Carlo methods provide a powerful framework for investigating interacting quantum systems.

The accuracy of a QMC calculation depends critically on the quality of its trial wavefunction. Constructing physically appropriate orbitals is therefore an important part of the computational process.

This project explores the mathematical and numerical implementation of orbital functions for confined quantum systems.

## Objectives

- Implement orbital functions for semiconductor quantum-dot models.
- Investigate different confinement geometries and boundary conditions.
- Construct physically motivated wavefunctions.
- Examine the numerical behaviour of orbital parameterisations.
- Prepare and validate orbital inputs for subsequent QMC calculations.

## Physical Models

The project considers quantum-dot confinement models, including:

- Type-I heterostructures.
- Type-II heterostructures.
- Radial confinement and boundary conditions.
- Electron and hole orbital descriptions.

## Mathematical Methods

The implementation investigates polynomial and other parameterised orbital forms, including Bessel-function-based descriptions where appropriate.

Numerical methods are used to evaluate the resulting functions, examine their behaviour and assess their suitability for QMC calculations.

## Software and Tools

- Python
- NumPy
- SciPy
- Matplotlib
- CASINO Quantum Monte Carlo package [where applicable]

## Repository Structure

```text
QMC-Orbitals/
│
├── orbital_functions.py
├── README.md
├── requirements.txt
├── .gitignore
│
└── docs/
    └── mathematical_derivations.md
```

## Validation

Orbital implementations are tested against relevant mathematical properties, including:

- Boundary conditions.
- Normalisation.
- Continuity and physical behaviour.
- Numerical stability.
- Agreement with analytical or independently calculated reference results.

## Future Development

Potential extensions include:
- Improved orbital parameterisations.
- More extensive numerical validation.
- Extension to additional quantum-dot geometries.
- Integration with variational and diffusion Monte Carlo calculations.
- Investigation of orbital optimisation and its effects on calculated energies.

## Author

Samir Rashid  
MPhys Theoretical Physics  
Lancaster University
