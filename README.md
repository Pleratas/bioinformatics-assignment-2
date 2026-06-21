# PNA Alpha and Epsilon Torsion Angle Calculator

## Overview

This repository contains an Ada command-line program for calculating alpha and epsilon torsion angles from PDB and PDBx/mmCIF structural data.

The project was created as a university bioinformatics programming assignment and later migrated from SVN to Git while preserving version history.

The main program is:

```text
pdbx_pna_torsion_ae
```

It processes molecular structure files and extracts the atom coordinates required to calculate selected PNA backbone torsion angles.

## Features

- Reads PDB and PDBx/mmCIF input
- Supports input from files or standard input
- Calculates alpha and epsilon torsion angles
- Allows selecting only alpha or only epsilon angle output
- Supports Amber and CHARMM force-field atom naming
- Includes a PDB/PDBx line parser module
- Includes shell-based test cases with expected outputs
- Uses a Makefile-based build and test workflow

## Project Structure

```text
.
├── programs/
│   └── pdbx_pna_torsion_ae.adb   # Main Ada program
├── src/
│   ├── pdb_line_parser.ads        # Parser specification
│   └── pdb_line_parser.adb        # Parser implementation
├── tests/
│   ├── cases/                     # Shell test cases
│   ├── data/                      # Minimal structural test data
│   └── outputs/                   # Expected test outputs
├── doc/                           # Assignment-related reference files
├── makefiles/                     # Makefile modules
├── bin/                           # Build output directory
├── .obj/                          # Ada object/build directory
├── Makefile
├── Makeconfig
└── README.md
```

## Requirements

- GNAT Ada compiler
- GNU Make
- Unix-like shell environment, such as Linux, macOS, or WSL

On Ubuntu/WSL, the main dependencies can usually be installed with:

```bash
sudo apt install gnat make
```

## Build

To build the program, run:

```bash
make
```

The executable is created in:

```text
bin/pdbx_pna_torsion_ae
```

## Usage

Show help:

```bash
./bin/pdbx_pna_torsion_ae --help
```

Read from standard input:

```bash
./bin/pdbx_pna_torsion_ae < tests/data/PNA/pdbs/1HZS.pdb
```

Read from a file:

```bash
./bin/pdbx_pna_torsion_ae tests/data/PNA/pdbs/1HZS.pdb
```

Calculate only alpha torsion angles:

```bash
./bin/pdbx_pna_torsion_ae --alpha tests/data/PNA/pdbs/1HZS.pdb
```

Calculate only epsilon torsion angles:

```bash
./bin/pdbx_pna_torsion_ae --epsilon tests/data/PNA/pdbs/1HZS.pdb
```

Use CHARMM atom naming:

```bash
./bin/pdbx_pna_torsion_ae --charmm tests/data/PNA/pdbs/3OK2.pdb
```

Use PDBx/mmCIF input:

```bash
./bin/pdbx_pna_torsion_ae tests/data/PNA/cifs/1HZS.cif
```

## Testing

The repository includes shell-based test cases in:

```text
tests/cases/
```

Expected outputs are stored in:

```text
tests/outputs/
```

If the required Ada toolchain is installed, tests can be run with:

```bash
make test
```

## Data Notes

The original coursework repository contained a larger set of downloaded PDB and PDBx/mmCIF files. For the public GitHub version, only a minimal subset of structural files used by the included test cases is kept.

Additional PDB or mmCIF files can be downloaded from the RCSB Protein Data Bank if needed.

## Cleaning Build Files

Remove generated object files:

```bash
make clean
```

Remove generated executables and dependency files:

```bash
make distclean
```

## Version Control

This project was originally maintained in SVN and later migrated to Git so that the development history could be preserved and shared on GitHub.
