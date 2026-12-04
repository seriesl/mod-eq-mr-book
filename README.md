# Modified equation and error analyses of Finite Volume schemes on adaptive meshes tackling convection PDEs

Companion Jupyter Book (MyST) of the paper *Error analyses of Finite Volume schemes on adaptive meshes for convection
PDEs through the combination of multiresolution analysis and modified equation theory* (2026).

> Thomas Bellotti, Loic Gouarin, Josselin Massot, Marc Massot, Pierre Matalon, Laurent Séries, Christian Tenaud

The book is built and deployed to GitHub Pages at each push on `main` (`.github/workflows/deploy.yml`).

## Contents

```
myst.yml                     book configuration (table of contents)
contents/index.md            home page
contents/symbolic/           part 1: modified equations with SymPy (ErrorAnalysis_OSMP_MRA.ipynb)
contents/numeric/            part 2: numerical experiments with samurai
  index.md, codes.md               methodology, programs and data
  advection_1d/, burgers_1d/        one page per (order, eps)
  book_utils.py                     figures and tables used by the notebooks
code/                        C++ programs (samurai) and scripts
  linear_advection.cpp, burgers_os.cpp, *.hpp, CMakeLists.txt
  run_advection_1d.sh        runs of the 1D linear advection for one order and one eps
  run_burgers_1d.sh          runs of the 1D inviscid Burgers equation for one order and one eps
  mrpost.py                  reading of the h5 files, MR reconstruction, quasi-exact solution, errors
data/                        pre-computed results (~8 MB)
references.bib
requirements.txt             Python packages to build the book (continuous integration)
environment.yml              conda environment (book and, optionally, simulations)
```

## Build the book

Only Python is needed (the simulations are pre-computed in `data/`):

```bash
mamba env create -f environment.yml      # or: pip install -r requirements.txt
mamba activate mod-eq-mr-book
jupyter book build --html --execute      # static site in _build/html
jupyter book start --execute             # local preview
```

The notebooks are stored without outputs and executed at build time. After a change in
`contents/numeric/book_utils.py`, remove `_build/execute` to force their execution again.

## Rerun a test case

```bash
cmake -S code -B code/build -DCMAKE_BUILD_TYPE=Release && cmake --build code/build -j 8
code/run_advection_1d.sh 2 1e-4      # linear advection, order 2, eps = 1e-4
code/run_burgers_1d.sh 3 1e-5        # Burgers, order 3, eps = 1e-5
```

Each script rewrites `data/<case>/order0<order>/` (set `DATA_DIR` to write elsewhere). See the page
"Programs and data" of the book.
