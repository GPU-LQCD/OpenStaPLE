#ifndef STAG_EIGENSOLVER_H
#define STAG_EIGENSOLVER_H

// Lowest eigenvalues of the massless staggered operator, for the would-be
// zero modes of eigenvalue reweighting (see doc/topo_chiral_meas.md).
//
// The massless operator of the code is anti-Hermitian,
//   (D chi)(x) = 1/2 sum_mu [ Utilde_mu(x) chi(x+mu) - Utilde_mu(x-mu)^dag chi(x-mu) ],
// (acc_Deo / acc_Doe, Utilde = link times the U(1) phases of the flavour), with
// eigenvalues +- i lambda. Each pair corresponds to one eigenvalue lambda^2 of
//   A = - Deo Doe     (Hermitian, positive semi-definite, on the parity-0 sites,
//                      i.e. the sites where (m^2 - Deo Doe) acts in the CG).
// The solver returns the nev lowest lambda^2. It does not depend on the mass.
//
// Method: thick-restart Lanczos (Wu and Simon) with full reorthogonalisation,
// on the Chebyshev polynomial T_d((A - c)/h), c = (a_max+a_min)/2,
// h = (a_max-a_min)/2. The polynomial maps [a_min, a_max] to [-1, 1] and
// amplifies the eigenvalues of A below a_min, the lowest ones most. Convergence
// is tested on the true residual ||A x - mu x|| of the Ritz vectors, with
// mu = x^dag A x the eigenvalue estimate that is returned.
//
// a_max, a_min and d are chosen automatically when not given:
//  - a_max: 5% above the largest Ritz value of a short Lanczos run on A;
//    raised if a vector from the top of the spectrum shows up.
//  - a_min: a_max/1000 the first time, then 2 x the largest wanted eigenvalue
//    of the previous call with the same cache slot. After the second restart
//    of each attempt, the Rayleigh-Ritz values of A on the kept vectors give an
//    upper bound rho for lambda^2_{nev-1}; if fewer than nev eigenvalues are
//    clearly below a_min, a_min is raised to the smaller of 1.5 rho and
//    1.5 a_min (nev/n_found)^2 (constant spectral density near zero); if
//    a_min > 4.5 rho, it is lowered to 1.5 rho. The Lanczos run then restarts
//    from a combination of the current Ritz vectors.
//  - d: such that T_d is about 20 at a_min/2 (even, in [8, poly_deg_max]).
//
// All vectors are vec3_soa on the device. Only the local sites enter scalar
// products; borders are exchanged by acc_Deo/acc_Doe.

#include "./struct_c_def.h"
#include "../Include/fermion_parameters.h"

#define STAG_EIG_NKR_MAX 256

typedef struct stag_eig_params_t {
    int    nev;          // number of wanted eigenvalues (>= 1)
    int    nkr;          // Krylov space size; 0: max(2*nev+16, nev+32), at most STAG_EIG_NKR_MAX
    int    max_restarts; // maximum number of restarts, summed over all attempts
    double tol;          // convergence: ||A x - mu x|| <= tol (x normalised)
    int    poly_deg;     // Chebyshev degree d; 0: automatic; < 0: no polynomial (Lanczos on -A, slow, for tests)
    int    poly_deg_max; // upper bound for the automatic degree
    double a_min;        // lower edge of the damped interval; <= 0: automatic
    double a_max;        // upper bound of the spectrum of A; <= 0: automatic
    int    verbosity;    // 0 silent, 1 summary, 2 per restart
} stag_eig_params;

typedef struct stag_eig_info_t {
    int    nconv;        // converged eigenvalues (nev on success)
    int    restarts;     // restarts, all attempts
    int    attempts;     // Lanczos runs from a new starting vector (window changes)
    long   n_op;         // applications of A (= 2 x Dslash on half the lattice)
    int    poly_deg;     // degree used in the last attempt
    double a_min, a_max; // window used in the last attempt
    double a_min_next;   // suggested a_min for a similar call (2 x lambda^2_{nev-1})
    double time_s;       // wall time
} stag_eig_info;

void stag_eig_default_params(stag_eig_params *p);

// out = A in = -Deo Doe in; tmp is a work vector of the opposite parity.
void stag_eig_apply_A(su3_soa *u, ferm_param *pars, vec3_soa *out, vec3_soa *in, vec3_soa *tmp);

// Lowest nev eigenvalues lambda2[0..nev-1] (ascending) of A for links u and
// the phases of pars, with residuals resid[0..nev-1] (both host arrays).
// If evecs != NULL (nev device vectors), the normalised eigenvectors are
// copied there. If a_min_cache != NULL and p->a_min <= 0, *a_min_cache is
// used as starting a_min when > 0, and is updated on return.
// Returns 0 on success, 1 if not all nev eigenvalues converged (lambda2 and
// resid then hold the best estimates), 2 on bad parameters or allocation failure.
int stag_eig_lowest(su3_soa *u, ferm_param *pars, const stag_eig_params *p,
                    double *lambda2, double *resid, vec3_soa *evecs,
                    double *a_min_cache, stag_eig_info *info);

// Frees the work space kept between calls of stag_eig_lowest.
void stag_eig_free_workspace(void);

// Global scalar product a^dag b and squared norm over the local sites.
d_complex stag_eig_dot(const vec3_soa *a, const vec3_soa *b);
double    stag_eig_norm2(const vec3_soa *a);

// v <- v - sum_i basis_i (basis_i^dag v), i < n, twice (classical Gram-Schmidt
// with reorthogonalisation). basis must be orthonormal; local sites only.
void stag_eig_project_out(vec3_soa *v, const vec3_soa *basis, int n);

// Eigen-decomposition of a real symmetric n x n matrix (cyclic Jacobi, host).
// a (row major) is destroyed; d[k] are the eigenvalues, v[i*n+k] the i-th
// component of the k-th eigenvector. No ordering.
void stag_eig_jacobi(int n, double *a, double *d, double *v);

#endif
