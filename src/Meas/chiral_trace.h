#ifndef CHIRAL_TRACE_H
#define CHIRAL_TRACE_H

// Stochastic estimators of Tr M^-1 and Tr M^-2 for one staggered flavour,
// M = D + m, with the trace over the whole lattice, colour included (no
// degeneracy or rooting factor, no division by the volume). See
// doc/topo_chiral_meas.md.
//
// Since D maps even <-> odd and A = -Deo Doe has the same spectrum on the two
// parities,
//   Tr M^-1 = 2 m   Tr_e[(m^2 + A)^-1],
//   Tr M^-2 = 2 Tr_e[(m^2 - A)(m^2 + A)^-2] = 2 [ 2 m^2 Tr_e (m^2+A)^-2 - Tr_e (m^2+A)^-1 ],
// so one CG on the even kernel per noise vector gives both: with
// chi = (m^2+A)^-1 eta, eta^dag chi and chi^dag chi are unbiased for the two
// even traces (real Z2 noise on the even sites).
//
// Low-mode deflation: with orthonormal eigenvectors v_i of A (eigenvalues
// lambda2_i), the noise is projected on their complement and the low modes are
// added exactly,
//   Tr_e X = sum_i 1/(m^2 + lambda2_i)^k + E[eta_perp^dag X eta_perp].

#include "../OpenAcc/struct_c_def.h"
#include "../OpenAcc/inverter_package.h"
#include "../Include/fermion_parameters.h"

typedef struct chiral_trace_sample_t {
    d_complex tr1;     // estimate of Tr M^-1 (low-mode part included)
    d_complex tr2;     // estimate of Tr M^-2 (low-mode part included)
    double tr1_low;    // exact low-mode part of tr1: 2 m sum_i 1/(m^2+lambda2_i)
    double tr2_low;    // exact low-mode part of tr2: 2 sum_i (m^2-lambda2_i)/(m^2+lambda2_i)^2
    int cg_iters;
} chiral_trace_sample;

// One noise sample. eta, chi: work vectors on the device (eta is drawn here,
// from the host generator). evecs/lambda2/ndefl: deflation, ndefl = 0 for none.
// ip must be set up on the links of the action. Returns the CG iterations.
int chiral_trace_sample_even(inverter_package ip, ferm_param *pars, double res, int max_cg,
                             const vec3_soa *evecs, const double *lambda2, int ndefl,
                             vec3_soa *eta, vec3_soa *chi, chiral_trace_sample *out);

#endif
