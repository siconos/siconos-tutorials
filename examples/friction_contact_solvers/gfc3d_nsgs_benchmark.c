// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Benchmark of the two NSGS solvers of the global friction-contact problem
 *
 *   M v = q + H r,   u = H^T v + b,   K* ∋ u + mu |u_T| e_N ⊥ r ∈ K
 *
 * - GFC3D_NSGS_WR: reduction to W = H^T M^{-1} H, q_red = H^T M^{-1} q + b, then fc3d_nsgs;
 * - GFC3D_NSGS: velocity-update NSGS, same iterates without forming W (only M, H, the free
 *   velocity M^{-1} q and Z = M^{-1} H).
 *
 * Generated problems:
 * - granular nx ny nz: spheres on a cubic lattice (6 dofs, block-diagonal M), contacts with
 *   the +x, +y, +z neighbours and the floor;
 * - lid nx ny nz: the same with a heavy plate on the top layer (one body with nx*ny
 *   contacts: W fills in);
 * - fem nx ny nz: nodes of a grid (3 dofs), M = m I + k (graph Laplacian x I3), sparse and
 *   not block diagonal, contacts at the nodes of the bottom face.
 *
 * Both solvers start from r = 0 and run the same fixed number of sweeps (tolerance 1e-300).
 * Usage: gfc3d_nsgs_benchmark granular|lid|fem nx ny nz sweeps [recompute_v [skip_wr]]
 *   recompute_v: v = v_free + Z r every recompute_v sweeps in GFC3D_NSGS (default 1, 0: never)
 *   skip_wr: 1 to run GFC3D_NSGS only
 * See README.md. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "SolverOptions.h"
#include "gfc3d_Solvers.h"

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static void cross(const double* a, const double* b, double* c) {
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

/* columns 3c..3c+2 of H for a rigid body (6 dofs: velocity, angular velocity), contact frame
 * F = (n, t1, t2), lever arm r, sign s (+1 for the first body, -1 for the second) */
static void add_body(NumericsMatrix* H, int body, int c, double F[3][3], const double* r,
                     double s) {
  for (int k = 0; k < 3; k++) {
    double rf[3];
    cross(r, F[k], rf);
    for (int d = 0; d < 3; d++) {
      if (F[k][d] != 0.0) NM_entry(H, 6 * body + d, 3 * c + k, s * F[k][d]);
      if (rf[d] != 0.0) NM_entry(H, 6 * body + 3 + d, 3 * c + k, s * rf[d]);
    }
  }
}

#define ID(i, j, k) ((i) + nx * ((j) + ny * (k)))

static GlobalFrictionContactProblem* granular(int nx, int ny, int nz, int lid) {
  const double R = 0.5, m = 1.0, inertia = 0.4 * m * R * R, h = 1e-3, g = 9.81;
  const int nb = nx * ny * nz + (lid ? 1 : 0), lidb = nx * ny * nz;
  const int nc = nx * ny /* floor */ + (nx - 1) * ny * nz + nx * (ny - 1) * nz +
                 nx * ny * (nz - 1) + (lid ? nx * ny : 0);
  const int n = 6 * nb;
  const double mlid = 1000.0 * m * nx * ny, Ilid = mlid * (nx * nx + ny * ny) / 12.0;

  GlobalFrictionContactProblem* p = globalFrictionContactProblem_new();
  p->dimension = 3;
  p->numberOfContacts = nc;
  p->M = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(p->M, n);
  p->H = NM_create(NM_SPARSE, n, 3 * nc);
  NM_triplet_alloc(p->H, 36 * nc);
  p->q = (double*)calloc(n, sizeof(double));
  p->b = (double*)calloc(3 * nc, sizeof(double));
  p->mu = (double*)malloc(nc * sizeof(double));

  srand(1);
  for (int b = 0; b < nb; b++) {
    const double mb = (lid && b == lidb) ? mlid : m, Ib = (lid && b == lidb) ? Ilid : inertia;
    for (int d = 0; d < 3; d++) {
      NM_entry(p->M, 6 * b + d, 6 * b + d, mb);
      NM_entry(p->M, 6 * b + 3 + d, 6 * b + 3 + d, Ib);
    }
    /* weight and random lateral pushes (some contacts slide) */
    p->q[6 * b + 0] = h * mb * g * 0.6 * ((double)rand() / RAND_MAX - 0.5);
    p->q[6 * b + 1] = h * mb * g * 0.6 * ((double)rand() / RAND_MAX - 0.5);
    p->q[6 * b + 2] = -h * mb * g;
  }

  double Fz[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}};
  double Fx[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  double Fy[3][3] = {{0, 1, 0}, {0, 0, 1}, {1, 0, 0}};
  double rzm[3] = {0, 0, -R}, rzp[3] = {0, 0, R}, rxm[3] = {-R, 0, 0}, rxp[3] = {R, 0, 0},
         rym[3] = {0, -R, 0}, ryp[3] = {0, R, 0};
  int c = 0;
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nx; i++) add_body(p->H, ID(i, j, 0), c++, Fz, rzm, 1.0);
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        if (i + 1 < nx) {
          add_body(p->H, ID(i + 1, j, k), c, Fx, rxm, 1.0);
          add_body(p->H, ID(i, j, k), c++, Fx, rxp, -1.0);
        }
        if (j + 1 < ny) {
          add_body(p->H, ID(i, j + 1, k), c, Fy, rym, 1.0);
          add_body(p->H, ID(i, j, k), c++, Fy, ryp, -1.0);
        }
        if (k + 1 < nz) {
          add_body(p->H, ID(i, j, k + 1), c, Fz, rzm, 1.0);
          add_body(p->H, ID(i, j, k), c++, Fz, rzp, -1.0);
        }
      }
  if (lid)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        double r[3] = {i - 0.5 * (nx - 1), j - 0.5 * (ny - 1), -0.1};
        add_body(p->H, lidb, c, Fz, r, 1.0);
        add_body(p->H, ID(i, j, nz - 1), c++, Fz, rzp, -1.0);
      }
  for (int i = 0; i < nc; i++) p->mu[i] = 0.3;
  NM_csc(p->M);
  NM_csc(p->H);
  return p;
}

static GlobalFrictionContactProblem* fem(int nx, int ny, int nz) {
  const double m = 1.0, k = 50.0, h = 1e-3, g = 9.81;
  const int nn = nx * ny * nz, n = 3 * nn, nc = nx * ny;

  GlobalFrictionContactProblem* p = globalFrictionContactProblem_new();
  p->dimension = 3;
  p->numberOfContacts = nc;
  p->M = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(p->M, 7 * n);
  p->H = NM_create(NM_SPARSE, n, 3 * nc);
  NM_triplet_alloc(p->H, 3 * nc);
  p->q = (double*)calloc(n, sizeof(double));
  p->b = (double*)calloc(3 * nc, sizeof(double));
  p->mu = (double*)malloc(nc * sizeof(double));

  for (int kk = 0; kk < nz; kk++)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        const int a = ID(i, j, kk);
        int nb[6], nnb = 0;
        if (i > 0) nb[nnb++] = ID(i - 1, j, kk);
        if (i + 1 < nx) nb[nnb++] = ID(i + 1, j, kk);
        if (j > 0) nb[nnb++] = ID(i, j - 1, kk);
        if (j + 1 < ny) nb[nnb++] = ID(i, j + 1, kk);
        if (kk > 0) nb[nnb++] = ID(i, j, kk - 1);
        if (kk + 1 < nz) nb[nnb++] = ID(i, j, kk + 1);
        for (int d = 0; d < 3; d++) {
          NM_entry(p->M, 3 * a + d, 3 * a + d, m + k * nnb);
          for (int l = 0; l < nnb; l++) NM_entry(p->M, 3 * a + d, 3 * nb[l] + d, -k);
        }
      }
  srand(1);
  for (int a = 0; a < nn; a++) {
    p->q[3 * a + 0] = h * m * g * 0.6 * ((double)rand() / RAND_MAX - 0.5);
    p->q[3 * a + 1] = h * m * g * 0.6 * ((double)rand() / RAND_MAX - 0.5);
    p->q[3 * a + 2] = -h * m * g;
  }
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nx; i++) {
      const int c = i + nx * j, a = ID(i, j, 0);
      NM_entry(p->H, 3 * a + 2, 3 * c, 1.0);     /* normal: z */
      NM_entry(p->H, 3 * a + 0, 3 * c + 1, 1.0); /* tangents: x, y */
      NM_entry(p->H, 3 * a + 1, 3 * c + 2, 1.0);
    }
  for (int i = 0; i < nc; i++) p->mu[i] = 0.3;
  NM_csc(p->M);
  NM_csc(p->H);
  return p;
}

/* number of nonzeros of Z = M^{-1} H, counted as GFC3D_NSGS builds it (exact nonzeros of
 * 3 solves per contact) */
static long nnz_Z(GlobalFrictionContactProblem* p) {
  const int n = p->M->size0, nc = p->numberOfContacts;
  NumericsMatrix* Mc = NM_copy_to_sparse(p->M, 0.0);
  NM_preserve(Mc);
  CSparseMatrix* Hc = NM_csc(p->H);
  double* B = (double*)malloc((size_t)n * 3 * sizeof(double));
  long nnz = 0;
  for (int c = 0; c < nc; c++) {
    memset(B, 0, (size_t)n * 3 * sizeof(double));
    for (int k = 0; k < 3; k++)
      for (CS_INT pp = Hc->p[3 * c + k]; pp < Hc->p[3 * c + k + 1]; pp++)
        B[(size_t)k * n + Hc->i[pp]] = Hc->x[pp];
    NM_LU_solve(Mc, B, 3);
    for (size_t i = 0; i < (size_t)n * 3; i++) nnz += B[i] != 0.0;
  }
  free(B);
  NM_free(Mc);
  return nnz;
}

typedef struct {
  double time;
  int iter;
  double error;
} Result;

static Result run(GlobalFrictionContactProblem* p, int solver, int sweeps, int recompute_v,
                  double* r, double* v) {
  const int m = 3 * p->numberOfContacts, n = p->M->size0;
  int info;
  Result res;
  SolverOptions* o = solver_options_create(solver);
  o->iparam[SICONOS_IPARAM_MAX_ITER] = sweeps;
  o->dparam[SICONOS_DPARAM_TOL] = 1e-300; /* fixed number of sweeps */
  if (solver == SICONOS_GLOBAL_FRICTION_3D_NSGS)
    o->iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V] = recompute_v;
  double* u = (double*)calloc(m, sizeof(double));
  memset(r, 0, m * sizeof(double));
  memset(v, 0, n * sizeof(double));
  res.time = now();
  if (solver == SICONOS_GLOBAL_FRICTION_3D_NSGS_WR)
    gfc3d_nsgs_wr(p, r, u, v, &info, o);
  else
    gfc3d_nsgs(p, r, u, v, &info, o);
  res.time = now() - res.time;
  res.iter = o->iparam[SICONOS_IPARAM_ITER_DONE];
  res.error = o->dparam[SICONOS_DPARAM_RESIDU];
  free(u);
  solver_options_delete(o);
  return res;
}

int main(int argc, char** argv) {
  if (argc < 6 ||
      (strcmp(argv[1], "granular") && strcmp(argv[1], "lid") && strcmp(argv[1], "fem"))) {
    printf("usage: %s granular|lid|fem nx ny nz sweeps [recompute_v [skip_wr]]\n", argv[0]);
    return 1;
  }
  const int nx = atoi(argv[2]), ny = atoi(argv[3]), nz = atoi(argv[4]), sweeps = atoi(argv[5]);
  const int recompute_v = argc > 6 ? atoi(argv[6]) : 1;
  const int skip_wr = argc > 7 ? atoi(argv[7]) : 0;
  if (nx < 1 || ny < 1 || nz < 1 || sweeps < 1) {
    printf("nx, ny, nz and sweeps must be positive\n");
    return 1;
  }
  GlobalFrictionContactProblem* p =
      strcmp(argv[1], "fem") ? granular(nx, ny, nz, !strcmp(argv[1], "lid")) : fem(nx, ny, nz);
  const int n = p->M->size0, nc = p->numberOfContacts, m = 3 * nc;
  double* r_wr = (double*)malloc(m * sizeof(double));
  double* r_vu = (double*)malloc(m * sizeof(double));
  double* v_wr = (double*)malloc(n * sizeof(double));
  double* v_vu = (double*)malloc(n * sizeof(double));

  printf("%s %d x %d x %d: n = %d, nc = %d, nnz(H) = %ld, nnz(Z) = %ld\n", argv[1], nx, ny, nz,
         n, nc, (long)NM_nnz(p->H), nnz_Z(p));

  if (!skip_wr) {
    double t = now();
    FrictionContactProblem* reduced = globalFrictionContact_reduce_to_FrictionContact(p);
    t = now() - t;
    printf("  W = H^T M^-1 H: nnz(W) = %ld, formed in %.3f s\n", (long)NM_nnz(reduced->M), t);
    frictionContactProblem_free(reduced);
    Result wr = run(p, SICONOS_GLOBAL_FRICTION_3D_NSGS_WR, sweeps, 0, r_wr, v_wr);
    printf("  GFC3D_NSGS_WR: total %8.3f s, %d sweeps, error %.3e\n", wr.time, wr.iter,
           wr.error);
  }
  /* setup of GFC3D_NSGS (v_free, Z, W_ii, final velocities): a run with zero sweeps */
  Result setup = run(p, SICONOS_GLOBAL_FRICTION_3D_NSGS, 0, recompute_v, r_vu, v_vu);
  Result vu = run(p, SICONOS_GLOBAL_FRICTION_3D_NSGS, sweeps, recompute_v, r_vu, v_vu);
  printf(
      "  GFC3D_NSGS   : total %8.3f s (setup %.3f s, %.2f ms per sweep), %d sweeps, "
      "error %.3e, recompute_v %d\n",
      vu.time, setup.time, 1e3 * (vu.time - setup.time) / sweeps, vu.iter, vu.error,
      recompute_v);
  if (!skip_wr) {
    double dr = 0.0, sr = 1e-300;
    for (int i = 0; i < m; i++) {
      dr = fmax(dr, fabs(r_wr[i] - r_vu[i]));
      sr = fmax(sr, fabs(r_wr[i]));
    }
    printf("  max |r_WR - r| / max |r_WR| = %.2e\n", dr / sr);
  }
  free(r_wr);
  free(r_vu);
  free(v_wr);
  free(v_vu);
  globalFrictionContactProblem_free(p);
  return 0;
}
