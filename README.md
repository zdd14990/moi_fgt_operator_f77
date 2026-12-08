# `moi_fgt_operator_f77`

Pure fixed-form Fortran 77 (`+ allocatable`) implementation of the 2D adaptive mixed-boundary (`x`-periodic, `z = 0, 1` homogeneous Dirichlet) Method-of-Images Box Fast Gauss Transform (`MOI-BoxFGT`) heat propagator on $[0, 1]^2$:

$$u(x, z) = \frac{1}{\pi \delta} \int_0^1 \int_0^1 G_{\mathrm{mix}}(x, z; y, w; \delta)\,f(y, w)\,\mathrm{d}y\,\mathrm{d}w, \qquad \delta = 4 d \Delta t.$$

## Design Principles
- **Zero `module`s, zero derived `type`s, zero `.mod` files**: every file is standard fixed-form `.f` (`<= 72` columns) using flat subroutine arguments and local `allocatable` workspaces, matching the style of `boxfgt.f`.
- **Native `boxfgt` tree arrays throughout**: physical and output trees directly use `(nboxes, nlevels, ltree, itree, iptr(8), centers, boxsize, fvals)`.
- **Zero external dependencies**: requires only `gfortran` (reference `lapack_f77.f` is bundled in `src/common/`).

## Directory Layout
- `src/common/*.f` — Common Chebyshev, tensor-product, and tree routines from `fgt`.
- `src/bfgt/*.f` — `boxfgt.f` and target-clipped `boxfgt_target.f`.
- `src/moi/moi_tree2d.f` — Adaptive 2:1 level-restricted physical `[0,1]^2` quadtree builder, union linear combination, 2:1 coarsening, point evaluation, and $L_2/L_\infty$/wall-residual norms.
- `src/moi/moi_boxfgt2d.f` — Single-call & multi-channel (`nd >= 1`) adaptive MOI-BoxFGT heat propagator (`iroute = 1`: full 4-quadrant MOI, `iroute = 2`: target-clipped 1-quadrant MOI, `iroute = 3`: doubly periodic `[0,1)^2`).
- `test/test_moi_boxfgt2d.f` — Self-contained validation driver.

## Build & Run
```sh
gmake test
# or compile directly in a single command without make:
gfortran -O3 -std=legacy -fallow-argument-mismatch -w src/common/*.f src/bfgt/*.f src/moi/*.f test/test_moi_boxfgt2d.f -o test_moi_boxfgt2d
./test_moi_boxfgt2d
```
