# Numerical experiments: methodology

The experiments of Section 6 of the paper are replayed with the
[samurai](https://github.com/hpc-maths/samurai) library. This page describes the test cases, the adaptive
multiresolution setting and the way the errors are measured. The programs are described in [](codes.md).

## Test cases

**1D linear advection.** The equation $\partial_t u + V\partial_x u = 0$, with $V = 1$, is solved on $[-1, 1]$ with
periodic boundary conditions and the initial condition $u_0(x) = \cos(\pi x / 2)^{10}$, up to the final time $T = 2$,
that is one period: the exact solution at $T$ is $u_0$. The OS schemes of order 1 to 3 are used with the Courant
number $C = V\Delta t/\Delta x = 0.5$ at the finest level (program `linear_advection`).

**1D inviscid Burgers.** The equation $\partial_t u + \partial_x(u^2/2) = 0$ is solved on $[-1, 1]$ with periodic
boundary conditions and the initial condition $u_0(x) = \frac{1}{2}\left(1 + \sin(\pi(x-1))\right)$, up to the final
time $T = 1/2$. The solution stays smooth, since the shock forms at $t^\star = 2/\pi$. The OS schemes of order 1 to 3
are used with the Courant number $\max\lvert u_0\rvert\,\Delta t/\Delta x = 0.5$ at the finest level (program
`burgers_os`).

The time step is global and fixed, dictated by the finest level $\ellmax$: $\Delta t = 0.5\,\Delta x_{\ellmax}$.

## Adaptive multiresolution

The adaptive meshes are built by multiresolution with a prediction operator of stencil $s = 1$ (third-order
prediction), between the minimum level $\ellmin = 3$ and a maximum level $\ellmax = 7, \dots, 12$, with several thresholds
$\epsilon = 10^{-3}, 10^{-4}, 10^{-5}$. At each time step, the mesh is first adapted (refinement and coarsening), then one step of the scheme is
performed.

Two evaluations of the fluxes are compared. With the **direct evaluation** ($\hat s = 0$), the fluxes are computed
with the values of the leaves, at the level of the leaves (option `--finer-level-flux 0` of samurai). With the
**evaluation at the finest level** ($\hat s = 1$), the values needed by the flux are predicted at level $\ellmax$ with
the prediction operator ($\hat s = s = 1$), and the fluxes are computed at the finest level (option
`--finer-level-flux -1`).

## Errors

- $u$: **quasi-exact solution**, obtained with the same scheme on a uniform mesh at level 15, then
  transferred to the level $\ellmax$ with the fourth-order interpolation;
- $v$: reference scheme on the uniform mesh at level $\ellmax$;
- $w$: adaptive scheme, reconstructed at level $\ellmax$ with the inverse multiresolution transform (zero details below
  the leaves).

The $L^1$ norms are normalised as in the paper, $\|e\|_1 = \sum_k 2^{-\ellmax}\lvert e_k\rvert$. The compression rate is
$1 - N_\text{leaves}/2^{\ellmax}$ at the final time.
