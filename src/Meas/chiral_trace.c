#ifndef CHIRAL_TRACE_C
#define CHIRAL_TRACE_C

#include <stdio.h>
#include <string.h>

#include "../Include/common_defines.h"
#include "../OpenAcc/geometry.h"
#include "../OpenAcc/struct_c_def.h"
#include "../OpenAcc/fermionic_utilities.h"
#include "../OpenAcc/inverter_wrappers.h"
#include "../OpenAcc/random_assignement.h"
#include "../OpenAcc/stag_eigensolver.h"
#include "../Mpi/multidev.h"
#include "./chiral_trace.h"

#if NRANKS_D3 > 1
#include "../Mpi/communications.h"
#endif

int chiral_trace_sample_even(inverter_package ip, ferm_param *pars, double res, int max_cg,
                             const vec3_soa *evecs, const double *lambda2, int ndefl,
                             vec3_soa *eta, vec3_soa *chi, chiral_trace_sample *out)
{
	const double m = pars->ferm_mass, m2 = m*m;

	// real Z2 noise on the local even sites, zero halos before the border exchange
	memset(eta, 0, sizeof(vec3_soa));
	generate_vec3_soa_z2noise(eta);
	#pragma acc update device(eta[0:1])
#if NRANKS_D3 > 1
	communicate_fermion_borders(eta);
#endif
	if(ndefl > 0) stag_eig_project_out(eta, evecs, ndefl);

	// chi = (m^2 - Deo Doe)^-1 eta
	set_vec3_soa_to_zero(chi);
	const int iters = inverter_wrapper(ip, pars, chi, eta, res, max_cg, 0.0, CONVERGENCE_CRITICAL);

	const d_complex s1 = stag_eig_dot(eta, chi);   // -> Tr_e (m^2+A)^-1
	const double    s2 = stag_eig_norm2(chi);      // -> Tr_e (m^2+A)^-2

	double low1 = 0.0, low2 = 0.0;                 // even traces of the deflated modes
	for(int i = 0; i < ndefl; i++){
		const double g = 1.0/(m2 + lambda2[i]);
		low1 += g;
		low2 += g*g;
	}
	out->tr1 = 2.0*m*(s1 + low1);
	out->tr2 = 2.0*(2.0*m2*(s2 + low2) - (s1 + low1));
	out->tr1_low = 2.0*m*low1;
	out->tr2_low = 2.0*(2.0*m2*low2 - low1);
	out->cg_iters = iters;
	return iters;
}

#endif
