# Modified equation and error analyses on adaptive meshes for the resolution of evolutionary PDEs with Finite Volume schemes

Adaptive mesh techniques, such as Adaptive Mesh Refinement (AMR) and adaptive multiresolution, enable computational efficiency
by dynamically refining or coarsening meshes in the resolution of evolutionary PDEs, which are strongly multiscale in space and time.
In this work, we introduce the modified equation analysis for Finite Volume schemes on adaptive meshes, with a focus on adaptive
multiresolution. This approach allows us to quantify how the reference scheme's modified equation is perturbed according to how
fluxes are approximated in the presence of coarse cells in the mesh. By leveraging symbolic computations, we offer a systematic
means of assessing these perturbations. Our findings highlight a crucial point: when high-order schemes are employed, inadequate flux
reconstruction can degrade accuracy, making high-order methods ineffective in smooth regions.

## Contents of this book

This book accompanies the paper and lets the reader replay its results.

1. **Error analysis with symbolic computing.** A SymPy notebook derives the modified equations of the one-step (OS)
   schemes on a uniform mesh, then their perturbation by the multiresolution reconstruction of the fluxes
   (prediction stencil $\hat s$, level jump $\Delta\ell$).
2. **Error analysis on adaptive meshes.** Numerical experiments with the [samurai](https://github.com/hpc-maths/samurai)
   library for the 1D linear advection and the 1D inviscid Burgers equations:
   - the [methodology](numeric/index.md),
   - the [programs and data](numeric/codes.md) (`linear_advection.cpp`, `burgers_os.cpp`), to download and rerun,
   - one page per 1D case (equation, order $1$ to $3$, threshold $\epsilon = 10^{-3}, 10^{-4}, 10^{-5}$) with the errors
     versus the maximum level and the time evolution of the solution, of the adaptive mesh and of the local errors.

> Thomas Bellotti (1), Loic Gouarin (2), Josselin Massot (2), Marc Massot (2), Pierre Matalon (2), Laurent Séries (2), Christian Tenaud (1)
>
> 1. Université Paris-Saclay, CNRS, CentraleSupélec, Laboratoire EM2C, 91190, Gif-sur-Yvette, France
> 2. CMAP, CNRS, École polytechnique, Institut Polytechnique de Paris, 91120 Palaiseau, France
