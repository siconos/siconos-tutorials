# Friction-contact solvers of Siconos/Numerics

Simple stand-alone uses of Siconos/Numerics.

## `gfc3d_nsgs_benchmark.c`: the two NSGS solvers of the global problem

The global friction-contact problem is

```
M v = q + H r,    u = H^T v + b,    K* ∋ u + mu |u_T| e_N ⊥ r ∈ K.
```

The two solvers compared are:

- `GFC3D_NSGS_WR` reduces the problem to W = H^T M^{-1} H and q_red = H^T M^{-1} q + b, then
  runs `fc3d_nsgs` on it.
- `GFC3D_NSGS` (velocity update) gives the same iterates without forming W. It keeps
  v = M^{-1} q + Z r, with Z = M^{-1} H. The method is described in siconos
  `docs/devel/GFC3D_NSGS_VELOCITY.md`.

The program generates three kinds of problem, with M and H in `NM_SPARSE` storage:

| kind | bodies / nodes | M | contacts |
|---|---|---|---|
| `granular nx ny nz` | spheres on a cubic lattice, 6 dofs | block diagonal | +x, +y, +z neighbours and the floor |
| `lid nx ny nz` | the same plus a heavy plate on the top layer | block diagonal | the plate has nx·ny contacts, so W fills in |
| `fem nx ny nz` | grid nodes, 3 dofs | m I + k (graph Laplacian ⊗ I3), sparse, not block diagonal | nodes of the bottom face |

Both solvers start from r = 0 and run the same fixed number of sweeps. The program prints:

- nnz(H), nnz(Z), nnz(W);
- the time to form W;
- the total time of each solver;
- the setup time and the time per sweep of `GFC3D_NSGS`;
- the final errors;
- the gap between the two reactions, which should be at the round-off level.

### Build and run

The program needs a Siconos that has the velocity-update `GFC3D_NSGS`, with the
`SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V` option. It is not built by the examples
CMake (only `*.cpp` files are), and it is not a test. Build it against the installed numerics:

```bash
PREFIX=<siconos install prefix>   # e.g. $CONDA_PREFIX or $VIRTUAL_ENV
cc -O2 gfc3d_nsgs_benchmark.c -o gfc3d_nsgs_benchmark \
   -I$PREFIX/include/siconos/numerics -I$PREFIX/include/siconos -I$PREFIX/include/suitesparse \
   -L$PREFIX/lib -lsiconos_numerics -Wl,-rpath,$PREFIX/lib
```

Then run it:

```bash
./gfc3d_nsgs_benchmark granular|lid|fem nx ny nz sweeps [recompute_v [skip_wr]]
```

- `recompute_v`: v = v_free + Z r is recomputed every `recompute_v` sweeps. The default is 1;
  0 means never.
- `skip_wr`: 1 to time `GFC3D_NSGS` alone, for meshes where WR is too expensive. WR inverts M
  with n solves and stores a dense M^{-1}.

Example (macOS: `VECLIB_MAXIMUM_THREADS=1` for single-threaded BLAS):

```bash
VECLIB_MAXIMUM_THREADS=1 ./gfc3d_nsgs_benchmark lid 40 40 2 500
VECLIB_MAXIMUM_THREADS=1 ./gfc3d_nsgs_benchmark fem 20 20 6 500 10
```

### Results (arm64 Mac, Accelerate, 1 thread)

The full table and its analysis are in `docs/devel/GFC3D_NSGS_VELOCITY.md` §6. In short:

| case | nnz W | nnz Z | sweeps | WR total | GFC3D_NSGS total, k = 1 / 10 |
|---|---|---|---|---|---|
| granular 20³ | 0.91 M | 0.23 M | 500 | 2.35 s | 2.31 / 2.26 s |
| lid 40×40×2 | 23.4 M | 0.11 M | 500 | 16.2 s | 1.34 / 1.24 s |
| fem 20×20×6 | 1.44 M | 2.88 M | 500 | 4.78 s | 2.03 / 1.34 s |
| fem 10×10×30 | 90 k | 0.90 M | 500 | 6.29 s | 0.74 / 0.47 s |

- `GFC3D_NSGS` is much faster when a body carries many contacts, because W fills in and Z does
  not.
- It is about as fast as WR for rigid bodies with few contacts each.
- For a FEM-like M, it gains in setup: 3nc solves instead of n for the current WR reduction.
  Z is then dense and larger than W, so a sweep costs more with k = 1 and the same with k = 10.
