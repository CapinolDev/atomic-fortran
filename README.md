# atomic-fortran

`atomic-fortran` is a Fortran library providing data structures and routines for representing atomic-level molecular structures and computing their interactions. It supports managing atoms, residues, chains, and full structures along with functionality for distance calculations, clashes, electrostatic energies, and PDB file output.

---

## Features

- Data types for atoms, residues, chains, and whole molecular structures
- Dynamic allocation and management of collections of atoms, residues, and chains
- Writing molecular structures to PDB format files
- Calculation of atom-to-atom and residue-to-residue distances
- Detection of residue clashes using customizable distance thresholds
- Electrostatic energy calculation between residues based on atomic charges
- Computation of geometric centers and centers of mass of residues
- Translation of residues by 3D vectors
- Construction of residue distance matrices within chains

---

## Modules

### `atomic_types`

Defines key data types:

- `atom_type`
- `residue_type`
- `chain_type`
- `structure_type`

Provides procedures to add atoms, residues, and chains, and to write PDB files.

### `interactions`

Contains functions and subroutines for:

- Distance calculations
- Clash detection
- Electrostatic energy computations
- Residue translations
- Center of mass and geometric center calculations
- Distance matrix generation

---

## Quick Start

1. Create atoms and add them to residues with `add_atom`.
2. Add residues to chains with `add_residue`.
3. Add chains to structures with `add_chain`.
4. Write structures to PDB files via `write_pdb`.
5. Use interaction routines to analyze molecular geometry and energetics.

---

## Requirements

- Modern Fortran compiler (Fortran 90 or later)
- FPM is optional, but very nice
- No additional dependencies

---

## License

Provided as-is without warranties. Free for use and modification.

---

## Contact & Contributions

Questions or contributions? Please create an issue or contact the maintainer.

---

Thank you for using **atomic-fortran** to simplify atomic-level molecular modeling!
