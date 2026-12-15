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
  `docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity`.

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

The full table and its analysis are in `docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity` §6. In short:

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

## `lma_benchmark.c`: the LMA benchmark (elastic block pressed and sheared on a rigid plane)

Benchmark of the LMA (Laboratoire de Mécanique et d'Acoustique, Marseille), published in
M. Raous, P. Chabrand, F. Lebon, *Numerical methods for frictional contact problems and
applications*, Journal de Mécanique Théorique et Appliquée 7(1), 111–128, 1988, §7.1 "Contact
of a long bar on a plane surface" (hal-04685568):

- **Geometry and material:** half block ADEG, h = 40 mm (full width 2h), plane strain,
  E = 13000 daN/mm², ν = 0.2.
- **Boundary conditions:** u_x = 0 on DE (symmetry), u_x = u_y = 0 at D.
- **Loads:** force density F on GA (along x) and f on EG (along y), in daN/mm².
- **Contact:** Coulomb friction μ on AD against a rigid plane.

The program writes the static problem as a global friction-contact problem:
K u = f_ext + H r, u_c = Hᵀ u, with M = K (Dirichlet dofs removed), q = f_ext and b = 0.

- **2D:** the mesh is crossed P1 triangles (4 per cell, with a centre node, as in the paper).
  There are `--nx` columns along AD, and `--ny` rows that can be graded toward AD with
  `--grade`.
- **3D** (`--3d nz`): the same mesh is extruded into nz layers, each prism split into 3
  tetrahedra. u_z = 0 is imposed on the two side faces (plane strain), except on the contact
  line. The paper's values are then compared on the mid plane.

For the 5 cases of Table 1, the program prints the separated (AB), sliding (BC) and stuck
(CD) parts of AD next to the paper's values. `--table2` prints the nodal values next to
Table 2 (μ = 1, F = 10, f = −5).

| μ | F | f | AB / BC / CD (mm), paper | this program, nx = 32 |
|---|---|---|---|---|
| 1 | 10 | −5 | 3.75 / 18.75 / 17.5 | 3.75 / 18.75 / 17.50 |
| 1 | 15 | −5 | 3.75 / 26.25 / 10 | 3.75 / 26.25 / 10.00 |
| 0.2 | 10 | −5 | 0 / 40 / 0 | 0 / 40 / 0 |
| 0.2 | 10 | −15 | 0 / 23.75 / 16.25 | 0 / 23.75 / 16.25 |
| 0.2 | 10 | −25 | 0 / 3.75 / 36.25 | 0 / 3.75 / 36.25 |

- The paper's node counts include D in the stuck part; D is fixed and is not a contact node
  here.
- With nx = 32 (uniform, or `--ny 8 --grade 1.38`, 1 096 dofs) the lengths are the paper's.
  On finer meshes they converge to about 3.1 / 19.4 / 17.5 mm for the first case.
- Table 2 (nx = 32): same contact states node by node.
  - Reactions: within 1 %, except 6 % at the first contact node after the separated part.
  - Tangential displacements: within 1 % near A; up to 15 % next to the stuck part, where they
    are small.
  - Gaps of the 3 separated nodes: about 12 %.

  The paper's mesh (230 nodes) is coarser away from AD.
- The 5 cases on the 1 096-dof mesh are the siconos test data
  `GFC2D_LMA_block_*.dat`, used by `test_gfc2d_lma_block`.

Build it as `gfc3d_nsgs_benchmark.c` above, then run:

```bash
./lma_benchmark                                     # Table 1, nx = ny = 32, GFC2D_NSN_AC
./lma_benchmark --table2                            # Table 2
./lma_benchmark --nx 128 --solver 723               # GFC2D_NSGS_WR on a finer mesh
./lma_benchmark --3d 2 --case 1 --solver 605        # 3D, GFC3D_NSGS
./lma_benchmark --nx 64 --factorize --case 3        # also time one LU of K
./lma_benchmark --nx 32 --ny 8 --grade 1.38 --case 1 --dump lma.dat
```

Other options: `--case 1..5`, `--mu x --F x --f x` (one load case), `--tol`, `--itermax`,
`--verbose`. The timings on refined meshes are in siconos `docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile`.

### Visualization (`lma_viz.py`, pyvista)

`--vtk prefix` writes one legacy VTK file per case (`prefix_case<k>.vtk`, or `prefix.vtk` with
`--mu`). It holds the mesh, the displacement, the nodal contact reactions in the global frame,
and the contact states (−1 not a contact node, 0 separated, 1 sliding, 2 stuck). Per simplex,
it also holds the stress (xx yy zz xy yz xz, with σ_zz of plane strain in 2D) and its von
Mises equivalent. `lma_viz.py` draws the deformed blocks, displacements amplified, colored
by the von Mises stress, with the contact nodes colored by state. In 2D it adds a panel with
the reactions along AD. In 3D the AB/BC/CD counts are those of the mid plane.

```bash
./lma_benchmark --vtk lma2d                         # the 5 cases of Table 1
python lma_viz.py lma2d_case*.vtk -o lma2d.png
./lma_benchmark --3d 4 --case 1 --vtk lma3d
python lma_viz.py lma3d_case1.vtk --show            # interactive window
```

The script is not run as a test: it needs the files written by the C program.

### FCLIB files (`--fclib dir`)

With siconos built with `WITH_FCLIB`, `--fclib dir` writes each solved case of Table 1 as an
FCLIB global problem `dir/LMA_block-ndof-<free dofs>-nc-<contacts>-<case>.hdf5`: M = K, H, f,
w = 0, μ, a description of the mesh and of the case (info group), a zero initial guess
(`/guesses/1`) and the computed solution (`/solution`: v, u, r). Use a tight tolerance, for
example:

```bash
./lma_benchmark --nx 32 --ny 4 --3d 16 --solver 606 --tol 1e-12 --fclib .
```

The 3D problems of the fclib-library (`Global/siconos/LMA_block`) were generated this way.
