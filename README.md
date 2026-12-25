# mdspass3
`mdspass3`, an extension of mdspass2 with FLTK toolkit,
is an in-house molecular dynamics (MD) visualization and analysis tool developed in Y. Umeno Laboratory
(Institute of Industrial Science, The University of Tokyo).  
It supports several empirical interatomic potentials and provides an interactive GUI for structure editing, MD simulation, visualization, NEB analysis, phonon analysis, and more.

This repository contains the source code, and a pre-built binary for Windows.

---

## Features

- Interactive MD visualization (GUI)
- Support for various empirical potentials  
  (Morse, EAM, ADP, Tersoff, AIREBO (torsional term excluded), etc.)
- NEB (Nudged Elastic Band) analysis
- Phonon dispersion calculation from small unit cells
- Structure editing (add/delete/move atoms, change species)
- Stress analysis (global & local)
- Periodic boundary condition handling
- Configuration measurement tools (distances, bond angles)
- Energy/force-only update mode (no MD)

---

## Directory Structure

```

mdspass3/
├── CONFIG/          # Example configuration file
├── SETDAT/          # Example setting file
├── src/             # Source code, auxiliary libraries & build scripts for macOS
├── CMakeLists.txt   # CMake file
├── forWin/          # Pre-compiled binary for Windows
├── pot/             # Potential files
├── Documents/       # Document files
│   ├── CJS/         # Installation guide and other information
│   ├── development/ # Records of development
│   └── tutorials/   # Tutorials
└── README.md        # This file

```

---

## Download and build
**NB: See License below before downloading.**

### Windows (pre-compiled binary)
- https://github.com/yoshiumeno/mdspass3/tree/main/forWin

### Linux/macOS (compile from source)
- Source code: 
 https://github.com/yoshiumeno/mdspass3/tree/main/src

- CMake file: 
 https://github.com/yoshiumeno/mdspass3/tree/main/CMakeLists.txt

### How to compile (Linux/macOS)

##### on Ubuntu:
```  
sudo apt install cmake libfltk1.3-dev libglu1-mesa-dev liblapack-dev libblas-dev libpng-dev libpng-dev  
cmake -S . -B build  
cd build  
make  
```

##### on macOS:
```
brew install cmake fltk mesa-glu lapack openblas libpng
cmake -S . -B build
cd build
make
```


### How to run

#### Linux/macOS

After compilation, in the `build/` directory, prepare the
initial configuration, simulation parameters and potential files.

```bash
test -e CONFIG || cp ../forWin/CONFIG .
test -e SETDAT || cp ../forWin/SETDAT .
test -d pot || cp -R ../pot .
```

The CONFIG and SETDAT files are platform-independent.
Existing input files are not overwritten by these commands.

Then run:

```bash
./mdspass3
```

#### Windows

Open the `forWin/` directory and run `mdspass3.exe`.
The required DLLs, CONFIG, SETDAT and potential files
are included in this directory.


---

## Related tool: GB Generator

[GB Generator](https://github.com/yoshiumeno/gb-generator) is a standalone Python tool developed in Umeno Laboratory for generating atomistic models of symmetric tilt grain boundaries.

- Rotation-axis families: [001], [110], and [111]
- Crystal structures: FCC, BCC, SC, diamond, zinc blende, rock salt, B2, and cubic perovskite
- Interactive graphical user interface (GUI)
- CONFIG and Extended XYZ file export

GB Generator is used in Part II of the mdspass3 tutorial and exercises.

**[Download GB Generator v1.5](https://github.com/yoshiumeno/gb-generator/releases/tag/v1.5)**

Tutorials in English and Japanese are included in the distribution package.

---

## License and Terms of Use

This software is freely available for:

- Academic research
- Education and personal learning
- Internal industrial research and development
- In-house technical training

No registration or prior permission is required for these purposes.

Users may modify the source code for their own use or for internal use within their organization. Redistribution of the software, including modified versions, is subject to the terms specified in the LICENSE file.

Resale and incorporation into commercial products require prior written permission.

Educational materials accompanying the software are subject to separate terms of use.

Third-party libraries and components remain subject to their respective licenses.

### Citation

If you use this software in your research, we encourage you to acknowledge or cite it in your publications.

### Disclaimer

The software is provided as is, without warranty. Users are responsible for verifying the accuracy and suitability of the simulation results.

For further information, please refer to the LICENSE file.

---

## Contact
Prof. Yoshitaka Umeno
Umeno Laboratory
Institute of Industrial Science, The University of Tokyo

* Website: https://www.cmsm.iis.u-tokyo.ac.jp/index.html
* Email: umeno@iis.u-tokyo.ac.jp 


---
