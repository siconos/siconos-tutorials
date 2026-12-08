// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* LMA benchmark: "Contact of a long bar on a plane surface", M. Raous, P. Chabrand,
 * F. Lebon, Numerical methods for frictional contact problems and applications, Journal de
 * Mecanique Theorique et Appliquee 7(1), 111-128, 1988, section 7.1 (hal-04685568).
 *
 * Half block ADEG (h = 40 mm, full width 2h), plane strain, E = 13000 daN/mm2, nu = 0.2,
 *
 *        G ______________ E          F: force density (daN/mm2) on GA, along +x
 *   F -> |               |           f: force density (daN/mm2) on EG, along y
 *   F -> |               | u_x = 0   u_x = 0 on DE (symmetry), u_x = u_y = 0 at D
 *   F -> |_______________|           Coulomb friction (mu) on AD against a rigid plane
 *        A //////////// D
 *
 * Static problem written as a global friction-contact problem:
 *   K u = f_ext + H r,   u_c = H^T u (no initial gap),   Coulomb(mu) between u_c and r,
 * that is M = K (Dirichlet dofs removed), q = f_ext, b = 0. Contacts: the nodes of AD but D.
 *
 * 2D: P1 triangles, 4 per cell (crossed diagonals with a centre node, as the paper's mesh).
 * 3D (--3d nz): the same mesh extruded in z (nz layers of thickness 40/nx), 3 P1 tetrahedra
 * per prism, u_z = 0 on the two side faces (plane strain) except on the contact line, contacts
 * at the nodes of AD on every layer, local frame (e_y, e_x, e_z).
 *
 * The program solves the 5 cases of Table 1 of the paper (or one case) and prints the
 * separated (AB), sliding (BC) and stuck (CD) parts of AD next to the paper's values; with
 * --table2 the nodal values for mu = 1, F = 10, f = -5 next to Table 2. See README.md. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "NumericsVerbose.h"
#include "SiconosConfig.h"  // for WITH_FCLIB
#include "SolverOptions.h"
#ifdef WITH_FCLIB
#include "fclib_interface.h"
#endif

#define LBLOCK 40.0   /* h (mm) */
#define YOUNG 13000.0 /* daN/mm2 */
#define POISSON 0.2

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* Table 1 of the paper: mu, F, f, number of nodes of AB, BC, CD (32 contact nodes) */
static const double paper_case[5][3] = {{1.0, 10.0, -5.0},
                                        {1.0, 15.0, -5.0},
                                        {0.2, 10.0, -5.0},
                                        {0.2, 10.0, -15.0},
                                        {0.2, 10.0, -25.0}};
static const int paper_nodes[5][3] = {
    {3, 15, 15}, {3, 21, 9}, {0, 32, 0}, {0, 19, 14}, {0, 3, 30}};

/* Table 2 of the paper (mu = 1, F = 10, f = -5): u_N, u_T, F_N, F_T at the 32 contact nodes
 * from A to D (the paper's sign convention: compressive F_N < 0) */
static const double paper_table2[32][4] = {
    {-0.5698e-3, 0.1466e-1, 0., 0.}, {-0.2709e-3, 0.1375e-1, 0., 0.},
    {-0.4861e-4, 0.1282e-1, 0., 0.}, {0., 0.1180e-1, -1.157, -1.158},
    {0., 0.1073e-1, -2.157, -2.156}, {0., 0.9679e-2, -2.834, -2.832},
    {0., 0.8647e-2, -3.401, -3.399}, {0., 0.7647e-2, -3.871, -3.870},
    {0., 0.6683e-2, -4.291, -4.290}, {0., 0.5757e-2, -4.657, -4.657},
    {0., 0.4872e-2, -5.008, -5.008}, {0., 0.4031e-2, -5.329, -5.329},
    {0., 0.3239e-2, -5.644, -5.645}, {0., 0.2497e-2, -5.948, -5.950},
    {0., 0.1815e-2, -6.269, -6.270}, {0., 0.1199e-2, -6.608, -6.607},
    {0., 0.6662e-3, -6.994, -6.993}, {0., 0.2432e-3, -7.503, -7.503},
    {0., 0., -8.162, -7.602},        {0., 0., -8.595, -5.073},
    {0., 0., -8.676, -4.332},        {0., 0., -8.750, -3.728},
    {0., 0., -8.799, -3.226},        {0., 0., -8.865, -2.787},
    {0., 0., -8.903, -2.410},        {0., 0., -8.943, -2.060},
    {0., 0., -8.961, -1.727},        {0., 0., -8.995, -1.409},
    {0., 0., -9.011, -1.114},        {0., 0., -9.035, -0.8269},
    {0., 0., -9.044, -0.5424},       {0., 0., -9.074, -0.2599}};

typedef struct {
  int nx, ny, nz;  /* nz = 0: 2D */
  double grade;    /* ratio of the row heights from AD to EG (1: uniform) */
  int dim;         /* 2 or 3 */
  int n2;          /* nodes of the 2D mesh */
  int nnodes;      /* nodes (2D or 3D) */
  double* X;       /* coordinates, dim per node */
  int ndof;        /* dofs before the Dirichlet conditions */
  int* free_index; /* dof -> free dof index, or -1 */
  int nfree;
  NumericsMatrix* K;    /* free dofs */
  double* fext_unit[2]; /* load of F = 1 on GA, of f = 1 on EG (free dofs) */
  int ncontact;
  int* contact_node; /* contact -> node */
  int* contact_i;    /* contact -> column index along AD */
  int* contact_k;    /* contact -> layer (3D) */
  int ncell;         /* simplices (triangles or tetrahedra) */
  int* cell;         /* dim + 1 nodes per simplex */
} Mesh;

static int node2(const Mesh* m, int i, int j) { return i + (m->nx + 1) * j; }
static int centre2(const Mesh* m, int i, int j) {
  return (m->nx + 1) * (m->ny + 1) + i + m->nx * j;
}
static int node3(const Mesh* m, int a2, int k) { return a2 + m->n2 * k; }

#define LAME_LAMBDA (YOUNG * POISSON / ((1 + POISSON) * (1 - 2 * POISSON)))
#define LAME_MU (YOUNG / (2 * (1 + POISSON)))

/* gradients G[a] of the barycentric functions of a P1 simplex; returns its measure */
static double simplex_gradients(const Mesh* m, const int* nd, double G[4][3]) {
  const int d = m->dim, nv = d + 1;
  double J[3][3] = {{0}}, inv[3][3] = {{0}}, det;
  for (int r = 0; r < d; r++)
    for (int c = 0; c < d; c++) J[r][c] = m->X[d * nd[c + 1] + r] - m->X[d * nd[0] + r];
  if (d == 2) {
    det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
    inv[0][0] = J[1][1] / det;
    inv[0][1] = -J[0][1] / det;
    inv[1][0] = -J[1][0] / det;
    inv[1][1] = J[0][0] / det;
  } else {
    det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    inv[0][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
    inv[0][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
    inv[0][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
    inv[1][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
    inv[1][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
    inv[1][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
    inv[2][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
    inv[2][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
    inv[2][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
  }
  for (int a = 0; a < 4; a++)
    for (int c = 0; c < 3; c++) G[a][c] = 0.0;
  for (int c = 0; c < d; c++) { /* rows of J^{-T} */
    double s = 0.0;
    for (int a = 1; a < nv; a++) {
      G[a][c] = inv[a - 1][c];
      s += G[a][c];
    }
    G[0][c] = -s;
  }
  return fabs(det) / (d == 2 ? 2.0 : 6.0);
}

/* plane-strain (2D) or 3D isotropic stiffness of a P1 simplex, added to the triplet K; the
 * simplex is also recorded in m->cell */
static void add_simplex(Mesh* m, NumericsMatrix* Kt, const int* nd) {
  const int d = m->dim, nv = d + 1;
  const double lam = LAME_LAMBDA, mu = LAME_MU;
  double G[4][3];
  const double measure = simplex_gradients(m, nd, G);
  for (int a = 0; a < nv; a++) m->cell[nv * m->ncell + a] = nd[a];
  m->ncell++;
  /* K_ab,pq = |T| (lam G_ap G_bq + mu G_aq G_bp + mu delta_pq G_a.G_b) */
  for (int a = 0; a < nv; a++)
    for (int b = 0; b < nv; b++) {
      double gg = 0.0;
      for (int c = 0; c < d; c++) gg += G[a][c] * G[b][c];
      for (int p = 0; p < d; p++)
        for (int q = 0; q < d; q++) {
          const int I = m->free_index[d * nd[a] + p], Jf = m->free_index[d * nd[b] + q];
          if (I < 0 || Jf < 0) continue;
          const double k = measure * (lam * G[a][p] * G[b][q] + mu * G[a][q] * G[b][p] +
                                      (p == q ? mu * gg : 0.0));
          NM_entry(Kt, I, Jf, k);
        }
    }
}

/* consistent load of a uniform traction t (direction dir) on a P1 boundary facet */
static void add_facet_load(Mesh* m, double* fe, const int* nd, int nnd, double measure,
                           int dir, double t) {
  for (int a = 0; a < nnd; a++) {
    const int I = m->free_index[m->dim * nd[a] + dir];
    if (I >= 0) fe[I] += t * measure / nnd;
  }
}

static Mesh* mesh_build(int nx, int ny, double grade, int nz) {
  Mesh* m = calloc(1, sizeof(Mesh));
  m->nx = nx;
  m->ny = ny;
  m->nz = nz;
  m->grade = grade;
  m->dim = nz > 0 ? 3 : 2;
  const int d = m->dim;
  m->n2 = (nx + 1) * (ny + 1) + nx * ny;
  m->nnodes = nz > 0 ? m->n2 * (nz + 1) : m->n2;
  m->ndof = d * m->nnodes;
  /* 2D coordinates: x uniform, rows graded (height ratio grade between consecutive rows) */
  double* x2 = malloc(2 * m->n2 * sizeof(double));
  double* yrow = malloc((ny + 1) * sizeof(double));
  {
    double s = 0.0, hrow = 1.0;
    yrow[0] = 0.0;
    for (int j = 0; j < ny; j++) {
      s += hrow;
      yrow[j + 1] = s;
      hrow *= grade;
    }
    for (int j = 0; j <= ny; j++) yrow[j] *= LBLOCK / s;
  }
  for (int j = 0; j <= ny; j++)
    for (int i = 0; i <= nx; i++) {
      const int a = node2(m, i, j);
      x2[2 * a] = LBLOCK * i / nx;
      x2[2 * a + 1] = yrow[j];
    }
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nx; i++) {
      const int a = centre2(m, i, j);
      x2[2 * a] = LBLOCK * (i + 0.5) / nx;
      x2[2 * a + 1] = 0.5 * (yrow[j] + yrow[j + 1]);
    }
  const double dz = LBLOCK / nx, Lz = dz * nz;
  m->X = malloc(d * m->nnodes * sizeof(double));
  for (int a2 = 0; a2 < m->n2; a2++)
    for (int k = 0; k <= (nz > 0 ? nz : 0); k++) {
      const int a = nz > 0 ? node3(m, a2, k) : a2;
      m->X[d * a] = x2[2 * a2];
      m->X[d * a + 1] = x2[2 * a2 + 1];
      if (d == 3) m->X[d * a + 2] = dz * k;
    }
  /* Dirichlet conditions and free dofs */
  m->free_index = malloc(m->ndof * sizeof(int));
  const double eps = 1e-9 * LBLOCK;
  for (int a = 0; a < m->nnodes; a++) {
    const double x = m->X[d * a], y = m->X[d * a + 1];
    const int on_DE = fabs(x - LBLOCK) < eps, on_AD = fabs(y) < eps;
    m->free_index[d * a] = on_DE ? -1 : 0;
    m->free_index[d * a + 1] = (on_DE && on_AD) ? -1 : 0; /* D (the line D x [0, Lz] in 3D) */
    if (d == 3) {
      const double z = m->X[d * a + 2];
      const int side = fabs(z) < eps || fabs(z - Lz) < eps;
      m->free_index[d * a + 2] = (side && !on_AD) ? -1 : 0;
    }
  }
  m->nfree = 0;
  for (int i = 0; i < m->ndof; i++)
    if (m->free_index[i] == 0) m->free_index[i] = m->nfree++;

  /* elements */
  const long nsimplex = nz > 0 ? 12L * nx * ny * nz : 4L * nx * ny;
  NumericsMatrix* Kt = NM_create(NM_SPARSE, m->nfree, m->nfree);
  NM_triplet_alloc(Kt, nsimplex * (d + 1) * (d + 1) * d * d);
  m->cell = malloc(nsimplex * (d + 1) * sizeof(int));
  m->ncell = 0;
  for (int c = 0; c < 2; c++) m->fext_unit[c] = calloc(m->nfree, sizeof(double));
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nx; i++) {
      const int p00 = node2(m, i, j), p10 = node2(m, i + 1, j), p11 = node2(m, i + 1, j + 1),
                p01 = node2(m, i, j + 1), c = centre2(m, i, j);
      const int tri[4][3] = {{p00, p10, c}, {p10, p11, c}, {p11, p01, c}, {p01, p00, c}};
      for (int t = 0; t < 4; t++) {
        if (nz == 0) {
          add_simplex(m, Kt, tri[t]);
          continue;
        }
        /* prism split into 3 tetrahedra: with v0 < v1 < v2 (global numbering), the
         * diagonal of each lateral face goes from its lower bottom vertex to its higher top
         * vertex, so that neighbouring prisms match */
        int v[3] = {tri[t][0], tri[t][1], tri[t][2]};
        for (int s = 0; s < 2; s++)
          for (int r = 0; r < 2 - s; r++)
            if (v[r] > v[r + 1]) {
              int tmp = v[r];
              v[r] = v[r + 1];
              v[r + 1] = tmp;
            }
        for (int k = 0; k < nz; k++) {
          const int b0 = node3(m, v[0], k), b1 = node3(m, v[1], k), b2 = node3(m, v[2], k);
          const int t0 = node3(m, v[0], k + 1), t1 = node3(m, v[1], k + 1),
                    t2 = node3(m, v[2], k + 1);
          const int tets[3][4] = {{b0, b1, b2, t2}, {b0, b1, t1, t2}, {b0, t0, t1, t2}};
          for (int e = 0; e < 3; e++) add_simplex(m, Kt, tets[e]);
        }
      }
    }
  /* loads: F on GA (x = 0), along x; f on EG (y = h), along y */
  for (int j = 0; j < ny; j++) {
    const int ga[2] = {node2(m, 0, j), node2(m, 0, j + 1)};
    const double len = yrow[j + 1] - yrow[j];
    for (int k = 0; k < (nz > 0 ? nz : 1); k++) {
      if (nz == 0) {
        add_facet_load(m, m->fext_unit[0], ga, 2, len, 0, 1.0);
      } else { /* rectangle split into two triangles, P1 consistent load */
        const int q[4] = {node3(m, ga[0], k), node3(m, ga[1], k), node3(m, ga[1], k + 1),
                          node3(m, ga[0], k + 1)};
        const int t1[3] = {q[0], q[1], q[2]}, t2[3] = {q[0], q[2], q[3]};
        add_facet_load(m, m->fext_unit[0], t1, 3, 0.5 * len * dz, 0, 1.0);
        add_facet_load(m, m->fext_unit[0], t2, 3, 0.5 * len * dz, 0, 1.0);
      }
    }
  }
  for (int i = 0; i < nx; i++) {
    const int eg[2] = {node2(m, i, ny), node2(m, i + 1, ny)};
    const double len = LBLOCK / nx;
    for (int k = 0; k < (nz > 0 ? nz : 1); k++) {
      if (nz == 0) {
        add_facet_load(m, m->fext_unit[1], eg, 2, len, 1, 1.0);
      } else {
        const int q[4] = {node3(m, eg[0], k), node3(m, eg[1], k), node3(m, eg[1], k + 1),
                          node3(m, eg[0], k + 1)};
        const int t1[3] = {q[0], q[1], q[2]}, t2[3] = {q[0], q[2], q[3]};
        add_facet_load(m, m->fext_unit[1], t1, 3, 0.5 * len * dz, 1, 1.0);
        add_facet_load(m, m->fext_unit[1], t2, 3, 0.5 * len * dz, 1, 1.0);
      }
    }
  }
  NM_csc(Kt);
  m->K = NM_add(1.0, Kt, 0.0, Kt); /* sums the duplicated entries of the assembly */
  NM_free(Kt);
  /* contacts: nodes of AD but D, every layer in 3D */
  const int nlayers = nz > 0 ? nz + 1 : 1;
  m->ncontact = nx * nlayers;
  m->contact_node = malloc(m->ncontact * sizeof(int));
  m->contact_i = malloc(m->ncontact * sizeof(int));
  m->contact_k = malloc(m->ncontact * sizeof(int));
  for (int k = 0, c = 0; k < nlayers; k++)
    for (int i = 0; i < nx; i++, c++) {
      m->contact_node[c] = nz > 0 ? node3(m, node2(m, i, 0), k) : node2(m, i, 0);
      m->contact_i[c] = i;
      m->contact_k[c] = k;
    }
  free(x2);
  free(yrow);
  return m;
}

static GlobalFrictionContactProblem* problem_build(const Mesh* m, double mu, double F,
                                                   double f) {
  const int d = m->dim, nc = m->ncontact;
  GlobalFrictionContactProblem* p = globalFrictionContactProblem_new();
  p->dimension = d;
  p->numberOfContacts = nc;
  p->M = NM_copy(m->K);
  p->q = malloc(m->nfree * sizeof(double));
  for (int i = 0; i < m->nfree; i++) p->q[i] = F * m->fext_unit[0][i] + f * m->fext_unit[1][i];
  p->H = NM_create(NM_SPARSE, m->nfree, d * nc);
  NM_triplet_alloc(p->H, d * nc);
  for (int c = 0; c < nc; c++) {
    const int a = m->contact_node[c];
    /* local frame: normal e_y, tangents e_x (and e_z) */
    const int comp[3] = {1, 0, 2};
    for (int l = 0; l < d; l++) {
      const int I = m->free_index[d * a + comp[l]];
      if (I >= 0) NM_entry(p->H, I, d * c + l, 1.0);
    }
  }
  NM_csc(p->H);
  p->b = calloc(d * nc, sizeof(double));
  p->mu = malloc(nc * sizeof(double));
  for (int c = 0; c < nc; c++) p->mu[c] = mu;
  return p;
}

typedef struct {
  int info, iter;
  double error, time;
  double *r, *u, *v;
} Solution;

static Solution solve(GlobalFrictionContactProblem* p, int solver, double tol, int itermax) {
  Solution s;
  const int m = p->dimension * p->numberOfContacts, n = p->M->size0;
  s.r = calloc(m, sizeof(double));
  s.u = calloc(m, sizeof(double));
  s.v = calloc(n, sizeof(double));
  SolverOptions* o = solver_options_create(solver);
  o->iparam[SICONOS_IPARAM_MAX_ITER] = itermax;
  o->dparam[SICONOS_DPARAM_TOL] = tol;
  s.time = now();
  s.info = p->dimension == 2 ? gfc2d_driver(p, s.r, s.u, s.v, o)
                             : gfc3d_driver(p, s.r, s.u, s.v, o);
  s.time = now() - s.time;
  s.iter = o->iparam[SICONOS_IPARAM_ITER_DONE];
  s.error = o->dparam[SICONOS_DPARAM_RESIDU];
  solver_options_delete(o);
  return s;
}

/* contact states along AD on the layer k: 0 separated, 1 sliding, 2 stuck */
static void contact_states(const Mesh* m, const GlobalFrictionContactProblem* p,
                           const Solution* s, int layer, int* state, int* count) {
  const int d = m->dim;
  double rmax = 0.0, umax = 0.0;
  for (int c = 0; c < m->ncontact; c++) {
    rmax = fmax(rmax, fabs(s->r[d * c]));
    umax = fmax(umax, fabs(s->u[d * c + 1]));
  }
  count[0] = count[1] = count[2] = 0;
  for (int c = 0; c < m->ncontact; c++) {
    if (m->contact_k[c] != layer) continue;
    const double rn = s->r[d * c];
    double ut = s->u[d * c + 1] * s->u[d * c + 1];
    if (d == 3) ut += s->u[d * c + 2] * s->u[d * c + 2];
    ut = sqrt(ut);
    int st;
    if (rn <= 1e-8 * rmax)
      st = 0;
    else if (ut > 1e-8 * umax)
      st = 1;
    else
      st = 2;
    state[m->contact_i[c]] = st;
    count[st]++;
  }
  (void)p;
}

/* Legacy VTK file of the solution: mesh, displacement, nodal contact reaction (global
 * frame), contact state (-1 not a contact node, 0 separated, 1 sliding, 2 stuck), and per
 * simplex the stress (Voigt xx yy zz xy yz xz, sigma_zz of plane strain in 2D) and its von
 * Mises equivalent. See lma_viz.py. */
static void write_vtk(const Mesh* m, const Solution* s, double mu, double F, double f,
                      const char* filename) {
  FILE* out = fopen(filename, "w");
  if (!out) {
    printf("cannot write %s\n", filename);
    return;
  }
  const int d = m->dim, nv = d + 1;
  fprintf(out, "# vtk DataFile Version 3.0\nLMA benchmark mu %g F %g f %g\nASCII\n", mu, F, f);
  fprintf(out, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", m->nnodes);
  for (int a = 0; a < m->nnodes; a++)
    fprintf(out, "%.10g %.10g %.10g\n", m->X[d * a], m->X[d * a + 1],
            d == 3 ? m->X[d * a + 2] : 0.0);
  fprintf(out, "CELLS %d %d\n", m->ncell, m->ncell * (nv + 1));
  for (int e = 0; e < m->ncell; e++) {
    fprintf(out, "%d", nv);
    for (int a = 0; a < nv; a++) fprintf(out, " %d", m->cell[nv * e + a]);
    fprintf(out, "\n");
  }
  fprintf(out, "CELL_TYPES %d\n", m->ncell);
  for (int e = 0; e < m->ncell; e++) fprintf(out, "%d\n", d == 2 ? 5 : 10);

  /* nodal displacement (Dirichlet dofs: 0) */
  double* U = calloc(3 * m->nnodes, sizeof(double));
  for (int a = 0; a < m->nnodes; a++)
    for (int p = 0; p < d; p++) {
      const int I = m->free_index[d * a + p];
      if (I >= 0) U[3 * a + p] = s->v[I];
    }
  /* contact reactions and states */
  double* R = calloc(3 * m->nnodes, sizeof(double));
  int* state = malloc(m->nnodes * sizeof(int));
  for (int a = 0; a < m->nnodes; a++) state[a] = -1;
  double rmax = 0.0, umax = 0.0;
  for (int c = 0; c < m->ncontact; c++) {
    rmax = fmax(rmax, fabs(s->r[d * c]));
    umax = fmax(umax, fabs(s->u[d * c + 1]));
  }
  for (int c = 0; c < m->ncontact; c++) {
    const int a = m->contact_node[c];
    const double rn = s->r[d * c];
    double ut = s->u[d * c + 1] * s->u[d * c + 1];
    if (d == 3) ut += s->u[d * c + 2] * s->u[d * c + 2];
    R[3 * a + 1] = rn; /* local frame (e_y, e_x, e_z) */
    R[3 * a] = s->r[d * c + 1];
    if (d == 3) R[3 * a + 2] = s->r[d * c + 2];
    state[a] = rn <= 1e-8 * rmax ? 0 : (sqrt(ut) > 1e-8 * umax ? 1 : 2);
  }
  fprintf(out, "POINT_DATA %d\nVECTORS displacement double\n", m->nnodes);
  for (int a = 0; a < m->nnodes; a++)
    fprintf(out, "%.10g %.10g %.10g\n", U[3 * a], U[3 * a + 1], U[3 * a + 2]);
  fprintf(out, "VECTORS reaction double\n");
  for (int a = 0; a < m->nnodes; a++)
    fprintf(out, "%.10g %.10g %.10g\n", R[3 * a], R[3 * a + 1], R[3 * a + 2]);
  fprintf(out, "SCALARS contact_state int 1\nLOOKUP_TABLE default\n");
  for (int a = 0; a < m->nnodes; a++) fprintf(out, "%d\n", state[a]);

  /* constant strain and stress per simplex */
  const double lam = LAME_LAMBDA, mu_l = LAME_MU;
  fprintf(out, "CELL_DATA %d\nSCALARS stress double 6\nLOOKUP_TABLE default\n", m->ncell);
  double* vm = malloc(m->ncell * sizeof(double));
  for (int e = 0; e < m->ncell; e++) {
    double G[4][3], eps[3][3] = {{0}};
    simplex_gradients(m, &m->cell[nv * e], G);
    for (int a = 0; a < nv; a++) {
      const double* u = &U[3 * m->cell[nv * e + a]];
      for (int p = 0; p < 3; p++)
        for (int q = 0; q < 3; q++) eps[p][q] += 0.5 * (u[p] * G[a][q] + u[q] * G[a][p]);
    }
    const double tr = eps[0][0] + eps[1][1] + eps[2][2];
    double sig[3][3];
    for (int p = 0; p < 3; p++)
      for (int q = 0; q < 3; q++) sig[p][q] = 2 * mu_l * eps[p][q] + (p == q ? lam * tr : 0.0);
    const double sxx = sig[0][0], syy = sig[1][1], szz = sig[2][2];
    vm[e] = sqrt(0.5 * ((sxx - syy) * (sxx - syy) + (syy - szz) * (syy - szz) +
                        (szz - sxx) * (szz - sxx)) +
                 3 * (sig[0][1] * sig[0][1] + sig[1][2] * sig[1][2] + sig[0][2] * sig[0][2]));
    fprintf(out, "%.10g %.10g %.10g %.10g %.10g %.10g\n", sxx, syy, szz, sig[0][1], sig[1][2],
            sig[0][2]);
  }
  fprintf(out, "SCALARS von_mises double 1\nLOOKUP_TABLE default\n");
  for (int e = 0; e < m->ncell; e++) fprintf(out, "%.10g\n", vm[e]);
  fclose(out);
  free(vm);
  free(U);
  free(R);
  free(state);
}

#ifdef WITH_FCLIB
/* FCLIB (hdf5) file of the global problem of case k, with the zero initial guess and the
 * computed solution: dir/LMA_block-ndof-<free dofs>-nc-<contacts>-<k>.hdf5 */
static int write_fclib(const char* dir, const Mesh* m, GlobalFrictionContactProblem* p,
                       const Solution* s, int k, double mu, double F, double f, int solver,
                       double tol) {
  char path[1024], description[4096], math_info[1024];
  snprintf(path, sizeof(path), "%s/LMA_block-ndof-%d-nc-%d-%d.hdf5", dir, m->nfree,
           m->ncontact, k);
  remove(path); /* FCLIB does not overwrite */
  const int is3d = m->nz > 0;
  char geometry[512], layers[32] = "";
  if (is3d) snprintf(layers, sizeof(layers), " --3d %d", m->nz);
  if (is3d)
    snprintf(geometry, sizeof(geometry),
             "3D extrusion of the half block ADEG (40 x 40 mm) over a thickness of %g mm, "
             "u_z = 0 on both side faces (plane strain) except on the contact line, P1 "
             "tetrahedra (crossed squares extruded, 3 per prism, nx %d, ny %d, grade %g, %d "
             "layers): the contacts of the two side faces may slide along z",
             LBLOCK / m->nx * m->nz, m->nx, m->ny, m->grade, m->nz);
  else
    snprintf(
        geometry, sizeof(geometry),
        "Half block ADEG (40 x 40 mm), plane strain, P1 triangles (crossed squares, nx %d, "
        "ny %d, grade %g)",
        m->nx, m->ny, m->grade);
  snprintf(
      description, sizeof(description),
      "LMA benchmark (Laboratoire de Mecanique et d'Acoustique, Marseille): elastic block "
      "pressed and sheared on a rigid plane, published in M. Raous, P. Chabrand, F. Lebon, "
      "Numerical methods for frictional contact problems and applications, J. Mec. Theor. "
      "Appl. 7(1), 111-128, 1988, section 7.1, case %d of Table 1.\n"
      "%s. E = 13000 daN/mm2, nu = 0.2, u_x = 0 on DE (symmetry), D fixed.\n"
      "Loads: F = %g daN/mm2 on GA (along x), f = %g daN/mm2 on EG (along y). Coulomb "
      "friction mu = %g on AD against a rigid plane: %d contacts at the nodes of AD%s, "
      "local frame (normal e_y, tangent e_x%s).\n"
      "Static problem: M = K, stiffness on the %d free dofs; f = external loads; w = 0 "
      "(initial contact, no gap).\n"
      "Generated by siconos-tutorials examples/friction_contact_solvers/lma_benchmark.c "
      "(--nx %d --ny %d --grade %g%s --case %d).\n"
      "Solution: %s, tolerance %g, error %.2e, %d iterations.",
      k, geometry, F, f, mu, m->ncontact, is3d ? " x [0, t]" : "", is3d ? ", e_z" : "",
      m->nfree, m->nx, m->ny, m->grade, layers, k, solver_options_id_to_name(solver), tol,
      s->error, s->iter);
  snprintf(
      math_info, sizeof(math_info),
      "Global problem M v = f + H r, u = H^T v + w, (u, r) in the Coulomb complementarity "
      "set: v is the displacement (mm), r the nodal contact forces (daN), u = H^T v the "
      "contact displacements (normal first). Units: mm, daN.");
  int ok = globalFrictionContact_fclib_write(p, "LMA_block", description, math_info, path);
  const int n = p->M->size0, md = p->dimension * p->numberOfContacts;
  double* zero = calloc(n > md ? n : md, sizeof(double));
  ok = ok && globalFrictionContact_fclib_write_guess(zero, zero, zero, path);
  ok = ok && globalFrictionContact_fclib_write_solution(s->v, s->u, s->r, path);
  free(zero);
  printf("       %s %s\n", ok ? "wrote" : "FAILED to write", path);
  return ok;
}
#endif

static void usage(const char* prog) {
  printf(
      "usage: %s [--case 1..5 | --mu x --F x --f x] [--nx n] [--ny n] [--grade r] [--3d nz]\n"
      "          [--solver id] [--tol t] [--itermax n] [--dump file] [--table2] [--verbose "
      "v]\n"
      "          [--factorize] (time one LU of K) [--vtk prefix] (prefix_case<k>.vtk, see\n"
      "          lma_viz.py) [--fclib dir] (FCLIB files of the problems, guess and solution:\n"
      "          dir/LMA_block-ndof-<n>-nc-<contacts>-<case>.hdf5)\n"
      "  default: the 5 cases of Table 1, nx = ny = 32 (uniform), GFC2D_NSN_AC (2D) or\n"
      "  GFC3D_NSN_AC (3D), tol 1e-10\n",
      prog);
}

int main(int argc, char** argv) {
  int nx = 32, ny = -1, nz = 0, solver = -1, itermax = 1000, the_case = 0, table2 = 0;
  int factorize = 0;
  double grade = 1.0, tol = 1e-10, mu = -1.0, F = 0.0, f = 0.0;
  const char* dump = NULL;
  const char* vtk = NULL;
  const char* fclib_dir = NULL;
  for (int a = 1; a < argc; a++) {
    const int more = a + 1 < argc;
    if (!strcmp(argv[a], "--case") && more)
      the_case = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--mu") && more)
      mu = atof(argv[++a]);
    else if (!strcmp(argv[a], "--F") && more)
      F = atof(argv[++a]);
    else if (!strcmp(argv[a], "--f") && more)
      f = atof(argv[++a]);
    else if (!strcmp(argv[a], "--nx") && more)
      nx = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--ny") && more)
      ny = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--grade") && more)
      grade = atof(argv[++a]);
    else if (!strcmp(argv[a], "--3d") && more)
      nz = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--solver") && more)
      solver = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--tol") && more)
      tol = atof(argv[++a]);
    else if (!strcmp(argv[a], "--itermax") && more)
      itermax = atoi(argv[++a]);
    else if (!strcmp(argv[a], "--dump") && more)
      dump = argv[++a];
    else if (!strcmp(argv[a], "--vtk") && more)
      vtk = argv[++a];
    else if (!strcmp(argv[a], "--fclib") && more)
      fclib_dir = argv[++a];
    else if (!strcmp(argv[a], "--table2"))
      table2 = 1;
    else if (!strcmp(argv[a], "--factorize"))
      factorize = 1;
    else if (!strcmp(argv[a], "--verbose") && more)
      numerics_set_verbose(atoi(argv[++a]));
    else {
      usage(argv[0]);
      return 1;
    }
  }
  if (ny < 0) ny = nx;
  if (nx < 1 || ny < 1 || nz < 0 || grade <= 0.0 || the_case < 0 || the_case > 5) {
    usage(argv[0]);
    return 1;
  }
  if (solver < 0)
    solver = nz > 0 ? SICONOS_GLOBAL_FRICTION_3D_NSN_AC : SICONOS_GLOBAL_FRICTION_2D_NSN_AC;
  if (table2) the_case = 1;
#ifndef WITH_FCLIB
  if (fclib_dir) {
    printf("--fclib: siconos was built without FCLIB\n");
    return 1;
  }
#endif

  double t = now();
  Mesh* m = mesh_build(nx, ny, grade, nz);
  t = now() - t;
  printf(
      "LMA benchmark, %s, nx %d ny %d grade %g%s: %d free dofs, nnz(K) %ld, %d contacts "
      "(assembly %.3f s), solver %s\n",
      nz > 0 ? "3D" : "2D plane strain", nx, ny, grade, nz > 0 ? "" : "", m->nfree,
      (long)NM_nnz(m->K), m->ncontact, t, solver_options_id_to_name(solver));
  if (nz > 0) printf("  3D: %d layers, contacts on %d lines\n", nz, nz + 1);
  if (factorize) { /* reference cost: one sparse LU of K (run-time sparse linear solver) */
    NumericsMatrix* Kc = NM_copy(m->K);
    t = now();
    int info = NM_LU_factorize(Kc);
    printf("  one LU factorization of K: %.3f s (info %d)\n", now() - t, info);
    NM_free(Kc);
  }

  int first = 0, last = 4;
  double cases[5][3];
  memcpy(cases, paper_case, sizeof(cases));
  if (mu >= 0.0) {
    cases[0][0] = mu;
    cases[0][1] = F;
    cases[0][2] = f;
    last = 0;
  } else if (the_case > 0) {
    first = last = the_case - 1;
  }
  const int layer = nz / 2; /* mid plane in 3D */
  int* state = malloc(nx * sizeof(int));
  int failures = 0;
  printf("  %-4s %5s %5s | %-28s | %-24s | %s\n", "mu", "F", "f", "nodes AB / BC / CD (paper)",
         "lengths AB / BC / CD mm", "info iter error time");
  for (int c = first; c <= last; c++) {
    GlobalFrictionContactProblem* p = problem_build(m, cases[c][0], cases[c][1], cases[c][2]);
    if (dump) globalFrictionContactProblem_printInFilename(p, dump);
    Solution s = solve(p, solver, tol, itermax);
    int count[3];
    contact_states(m, p, &s, layer, state, count);
    const double dx = LBLOCK / nx;
    char paper[32] = "";
    if (mu < 0.0)
      snprintf(paper, sizeof(paper), "(%d / %d / %d)", paper_nodes[c][0], paper_nodes[c][1],
               paper_nodes[c][2]);
    printf(
        "  %-4g %5g %5g | %3d / %3d / %3d %-14s | %6.2f / %6.2f / %6.2f | %d %d %.2e %.3f s\n",
        cases[c][0], cases[c][1], cases[c][2], count[0], count[1], count[2], paper,
        dx * count[0], dx * count[1], dx * count[2], s.info, s.iter, s.error, s.time);
    if (s.info) failures++;
#ifdef WITH_FCLIB
    if (fclib_dir && mu < 0.0 && s.info == 0 &&
        !write_fclib(fclib_dir, m, p, &s, c + 1, cases[c][0], cases[c][1], cases[c][2], solver,
                     tol))
      failures++;
#endif
    if (vtk) {
      char name[1024];
      if (mu < 0.0)
        snprintf(name, sizeof(name), "%s_case%d.vtk", vtk, c + 1);
      else
        snprintf(name, sizeof(name), "%s.vtk", vtk);
      write_vtk(m, &s, cases[c][0], cases[c][1], cases[c][2], name);
    }
    /* equilibrium: sum of the normal reactions = -f h (+ reaction at D), tangential = -F h
     * (+ reactions on DE) */
    double srn = 0.0, srt = 0.0;
    for (int k = 0; k < m->ncontact; k++) {
      srn += s.r[m->dim * k];
      srt += s.r[m->dim * k + 1];
    }
    const double thick = nz > 0 ? LBLOCK / nx * nz : 1.0;
    printf("       sum r_N = %.4f (load -f h t = %.4f), sum r_T = %.4f (load F h t = %.4f)\n",
           srn, -cases[c][2] * LBLOCK * thick, srt, cases[c][1] * LBLOCK * thick);
    if (table2 && nx == 32) {
      printf("  Table 2 (mu = 1, F = 10, f = -5), node values from A to D, paper in []:\n");
      printf("  %3s %12s %12s %10s %10s   [%11s %11s %8s %8s]\n", "i", "u_N", "u_T", "r_N",
             "r_T", "u_N", "u_T", "F_N", "F_T");
      for (int k = 0; k < m->ncontact; k++) {
        if (m->contact_k[k] != layer) continue;
        const int i = m->contact_i[k], d = m->dim;
        const double* pr = paper_table2[i];
        /* paper: F_N < 0 in compression, F_T < 0 against the sliding */
        printf("  %3d %12.4e %12.4e %10.4f %10.4f   [%11.4e %11.4e %8.3f %8.3f]\n", i,
               s.u[d * k], s.u[d * k + 1], s.r[d * k], s.r[d * k + 1], pr[0], pr[1], pr[2],
               pr[3]);
      }
    }
    free(s.r);
    free(s.u);
    free(s.v);
    globalFrictionContactProblem_free(p);
  }
  free(state);
  return failures ? 1 : 0;
}
