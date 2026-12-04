---
downloads:
  - file: ../../code/linear_advection.cpp
    title: linear_advection.cpp
  - file: ../../code/burgers_os.cpp
    title: burgers_os.cpp
  - file: ../../code/convection_lin_os.hpp
    title: convection_lin_os.hpp
  - file: ../../code/convection_nonlin_os.hpp
    title: convection_nonlin_os.hpp
  - file: ../../code/CMakeLists.txt
    title: CMakeLists.txt
  - file: ../../code/run_advection_1d.sh
    title: run_advection_1d.sh
  - file: ../../code/run_burgers_1d.sh
    title: run_burgers_1d.sh
  - file: ../../code/mrpost.py
    title: mrpost.py
---

# Programs and data

The simulations of the book are run with two programs based on [samurai](https://github.com/hpc-maths/samurai). They are in the
`code/` directory of the book and can be downloaded from this page.

| File | Content |
|:-|:-|
| `linear_advection.cpp` | 1D linear advection, OS schemes of order 1 to 3 |
| `burgers_os.cpp` | 1D inviscid Burgers, OS schemes of order 1 to 3 |
| `convection_lin_os.hpp` | linear OS fluxes (Daru-Tenaud) |
| `convection_nonlin_os.hpp` | non-linear OS fluxes (Daru-Tenaud), Courant numbers at the interfaces |

## Build

With a [conda/mamba](https://mamba.readthedocs.io) environment containing samurai:

```bash
mamba create -n samurai -c conda-forge samurai cmake cxx-compiler
mamba activate samurai
cmake -S code -B code/build -DCMAKE_BUILD_TYPE=Release
cmake --build code/build -j 8
```

## Run

Both programs accept the options of samurai (`--min-level`, `--max-level`, `--mr-eps`, `--mr-reg`,
`--finer-level-flux`) and their own options (`--help` lists them all). For example:

```bash
# linear advection, OS-3, adaptive mesh with levels 3..10, eps = 1e-5, fluxes at the finest level (s_hat = 1)
code/build/linear_advection --order 3 --min-level 3 --max-level 10 --mr-eps 1e-5 --finer-level-flux -1

# Burgers, order 2, direct evaluation of the fluxes (s_hat = 0), solution at t = k T/8, k = 0..8
code/build/burgers_os --order 2 --min-level 3 --max-level 12 --mr-eps 1e-3 --finer-level-flux 0 --nfiles 8
```

| Option | Meaning |
|:-|:-|
| `--order N` | 1 upwind, 2 Lax-Wendroff, 3 OS-3 |
| `--min-level`, `--max-level` | levels of the adaptive mesh (uniform mesh when they are equal) |
| `--mr-eps`, `--mr-reg` | threshold $\epsilon$ and regularity of the multiresolution |
| `--finer-level-flux 0` / `-1` | $\hat s = 0$ (direct evaluation) / $\hat s = 1$ (fluxes at the finest level) |
| `--Tf`, `--cfl` | final time, Courant number at the finest level |
| `--path`, `--filename` | output directory and file name prefix |
| `--nfiles N` | `1` (default): final solution `<filename>.h5`; `0`: every time step; `N > 1`: solution at $t_k = kT/N$, $k = 0, \dots, N$, `<filename>_level_<min>_<max>_ite_<k>.h5` |

The solutions are saved with `samurai::save` by a function `save` of each program (as in the original programs
`advection_1d_os.cpp` and `burgers_os_ls.cpp`): h5/xdmf files with the fields `u` and `level` of the leaves and the
time $t$ (HDF5 attribute `time` and `<Time>` node of the XDMF file, read by ParaView). The standard output gives the
time of each iteration. The number of leaves, the compression rates and the $L^1$ errors are computed in Python
(`mrpost.py`) from the h5 files.

## Data of the book

The pages of the book read pre-computed data (gzipped h5 files and NumPy archives, in `data/`). Each test case can be
replayed on its own, for one scheme order and one threshold $\epsilon$, with the scripts `run_advection_1d.sh` and
`run_burgers_1d.sh` (a few minutes each):

```bash
code/run_advection_1d.sh 2 1e-4     # linear advection, order 2, eps = 1e-4
code/run_burgers_1d.sh 3 1e-5       # Burgers, order 3, eps = 1e-5
```

For the given order and threshold, a script runs:

- the quasi-exact solution on the uniform mesh at level 15, projected onto the levels 7 to 12 by `mrpost.py`
  (`reference.npz`);
- the reference scheme on the uniform meshes at levels $\ellmax = 7, \dots, 12$ (`uniform/`);
- the adaptive scheme with $\ellmin = 3$, $\ellmax = 7, \dots, 12$, with the direct evaluation of the fluxes
  (`eps<eps>/shat0/`) and with the fluxes at the finest level (`eps<eps>/shat1/`).

The runs at level 12 also save the solution at $t_k = kT/8$, $k = 0, \dots, 8$. The results replace those of
`data/<case>/order0<order>/`, read by the corresponding page of the book (set the variable `DATA_DIR` to write them
elsewhere, e.g. `DATA_DIR=/tmp/data code/run_burgers_1d.sh 1 1e-3`).

Building the book only needs Python (NumPy, Plotly, Matplotlib, SymPy) and Jupyter Book, not samurai:

```bash
jupyter book build --html --execute
```

## Sources

```{literalinclude} ../../code/linear_advection.cpp
:language: cpp
:caption: linear_advection.cpp
```

```{literalinclude} ../../code/burgers_os.cpp
:language: cpp
:caption: burgers_os.cpp
```

```{literalinclude} ../../code/convection_lin_os.hpp
:language: cpp
:caption: convection_lin_os.hpp
```

```{literalinclude} ../../code/convection_nonlin_os.hpp
:language: cpp
:caption: convection_nonlin_os.hpp
```
