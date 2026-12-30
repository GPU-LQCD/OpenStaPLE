#ifndef TOPO_IMPROVED_C
#define TOPO_IMPROVED_C

#include <math.h>
#include <string.h>

#include "../Include/common_defines.h"
#include "../OpenAcc/geometry.h"
#include "../OpenAcc/struct_c_def.h"
#include "../Mpi/multidev.h"
#include "./topo_improved.h"

#if NRANKS_D3 > 1
#include <mpi.h>
#include "../Mpi/communications.h"
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const char *topo_def_names[TOPO_NDEF] = {"clover", "imp2", "imp3"};
static int topo_traceless = 1;

void topo_imp_set_traceless(int on) { topo_traceless = on ? 1 : 0; }
static const int topo_def_ext[TOPO_NDEF] = {1, 2, 3};

const char *topo_def_name(int def)
{
	return (def >= 0 && def < TOPO_NDEF) ? topo_def_names[def] : "unknown";
}

int topo_def_from_name(const char *name)
{
	for(int d = 0; d < TOPO_NDEF; d++) if(!strcmp(name, topo_def_names[d])) return d;
	return -1;
}

int topo_def_extent(int def)
{
	return (def >= 0 && def < TOPO_NDEF) ? topo_def_ext[def] : 99;
}

int topo_def_available(int def)
{
	if(def < 0 || def >= TOPO_NDEF) return 0;
#if NRANKS_D3 > 1
	return topo_def_ext[def] <= D3_HALO;
#else
	return 1;
#endif
}

// P <- P * U_dir(idx, par) (dag = 0) or P * U_dir(idx, par)^dag (dag = 1); third row rebuilt
#pragma acc routine seq
static inline void tq_mul_link(d_complex P[3][3], const su3_soa * const u, int dir, int par, int idx, int dag)
{
	const su3_soa * const m = &u[2*dir+par];
	const d_complex a00 = m->r0.c0[idx], a01 = m->r0.c1[idx], a02 = m->r0.c2[idx];
	const d_complex a10 = m->r1.c0[idx], a11 = m->r1.c1[idx], a12 = m->r1.c2[idx];
	const d_complex a20 = conj(a01*a12 - a02*a11);
	const d_complex a21 = conj(a02*a10 - a00*a12);
	const d_complex a22 = conj(a00*a11 - a01*a10);
	d_complex L[3][3];
	if(!dag){
		L[0][0] = a00; L[0][1] = a01; L[0][2] = a02;
		L[1][0] = a10; L[1][1] = a11; L[1][2] = a12;
		L[2][0] = a20; L[2][1] = a21; L[2][2] = a22;
	}else{
		L[0][0] = conj(a00); L[0][1] = conj(a10); L[0][2] = conj(a20);
		L[1][0] = conj(a01); L[1][1] = conj(a11); L[1][2] = conj(a21);
		L[2][0] = conj(a02); L[2][1] = conj(a12); L[2][2] = conj(a22);
	}
	d_complex R[3][3];
	for(int i = 0; i < 3; i++)
		for(int j = 0; j < 3; j++)
			R[i][j] = P[i][0]*L[0][j] + P[i][1]*L[1][j] + P[i][2]*L[2][j];
	for(int i = 0; i < 3; i++)
		for(int j = 0; j < 3; j++) P[i][j] = R[i][j];
}

// C += k * (path from (idx,par): l1 steps along s1*d1, l2 along s2*d2, l1 along -s1*d1, l2 along -s2*d2)
#pragma acc routine seq
static inline void tq_add_leaf(d_complex C[3][3], double k, const su3_soa * const u,
                               int (*nnp)[4][2], int (*nnm)[4][2], int idx, int par,
                               int d1, int s1, int l1, int d2, int s2, int l2)
{
	d_complex P[3][3];
	for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) P[i][j] = (i == j) ? 1.0 : 0.0;
	const int dirs[4] = {d1, d2, d1, d2};
	const int sgn[4]  = {s1, s2, -s1, -s2};
	const int len[4]  = {l1, l2, l1, l2};
	for(int seg = 0; seg < 4; seg++){
		const int d = dirs[seg];
		for(int st = 0; st < len[seg]; st++){
			if(sgn[seg] > 0){
				tq_mul_link(P, u, d, par, idx, 0);
				idx = nnp[idx][d][par];
				par = 1 - par;
			}else{
				idx = nnm[idx][d][par];
				par = 1 - par;
				tq_mul_link(P, u, d, par, idx, 1);
			}
		}
	}
	for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) C[i][j] += k*P[i][j];
}

// C += k * (the four counterclockwise m x n leaves at the site, m along mu, n along nu)
#pragma acc routine seq
static inline void tq_add_clover(d_complex C[3][3], double k, const su3_soa * const u,
                                 int (*nnp)[4][2], int (*nnm)[4][2], int idx, int par,
                                 int mu, int nu, int m, int n)
{
	tq_add_leaf(C, k, u, nnp, nnm, idx, par, mu, +1, m, nu, +1, n);
	tq_add_leaf(C, k, u, nnp, nnm, idx, par, nu, +1, n, mu, -1, m);
	tq_add_leaf(C, k, u, nnp, nnm, idx, par, mu, -1, m, nu, -1, n);
	tq_add_leaf(C, k, u, nnp, nnm, idx, par, nu, -1, n, mu, +1, m);
}

// F = [sum_i k_i C_i - h.c.]_traceless; the k_i include the normalisation 1/(8 x m n x orientations)
#pragma acc routine seq
static inline void tq_field(d_complex F[3][3], const su3_soa * const u,
                            int (*nnp)[4][2], int (*nnm)[4][2], int idx, int par,
                            int mu, int nu, int def, int traceless)
{
	d_complex C[3][3];
	for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) C[i][j] = 0.0;
	if(def == TOPO_DEF_CLOVER){
		tq_add_clover(C, 1.0/8.0, u, nnp, nnm, idx, par, mu, nu, 1, 1);
	}else if(def == TOPO_DEF_IMP2){
		tq_add_clover(C, (5.0/3.0)/8.0, u, nnp, nnm, idx, par, mu, nu, 1, 1);
		tq_add_clover(C, (-2.0/3.0)/32.0, u, nnp, nnm, idx, par, mu, nu, 1, 2);
		tq_add_clover(C, (-2.0/3.0)/32.0, u, nnp, nnm, idx, par, mu, nu, 2, 1);
	}else{
		tq_add_clover(C, 1.5/8.0, u, nnp, nnm, idx, par, mu, nu, 1, 1);
		tq_add_clover(C, -0.6/32.0, u, nnp, nnm, idx, par, mu, nu, 2, 2);
		tq_add_clover(C, 0.1/72.0, u, nnp, nnm, idx, par, mu, nu, 3, 3);
	}
	for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) F[i][j] = C[i][j] - conj(C[j][i]);
	if(traceless){
		const d_complex tr = (F[0][0] + F[1][1] + F[2][2])/3.0;
		for(int i = 0; i < 3; i++) F[i][i] -= tr;
	}
}

#pragma acc routine seq
static inline double tq_retrace_prod(d_complex A[3][3], d_complex B[3][3])
{
	d_complex s = 0.0;
	for(int i = 0; i < 3; i++) for(int k = 0; k < 3; k++) s += A[i][k]*B[k][i];
	return creal(s);
}

double topo_imp_charge(su3_soa *u, int def, double *E)
{
#if NRANKS_D3 > 1
	communicate_su3_borders(u, GAUGE_HALO);
#endif
	double qsum = 0.0, esum = 0.0;
	const int traceless = topo_traceless;
	#pragma acc parallel loop collapse(4) reduction(+:qsum) reduction(+:esum) \
		present(u[0:8]) present(nnp_openacc) present(nnm_openacc)
	for(int d3 = D3_HALO; d3 < nd3 - D3_HALO; d3++)
	for(int d2 = 0; d2 < nd2; d2++)
	for(int d1 = 0; d1 < nd1; d1++)
	for(int d0 = 0; d0 < nd0; d0++){
		const int idx = snum_acc(d0, d1, d2, d3);
		const int par = (d0 + d1 + d2 + d3) & 1;
		double ql = 0.0, el = 0.0;
		#pragma acc loop seq
		for(int pr = 0; pr < 3; pr++){
			// (01|23) +1, (02|13) -1, (03|12) +1
			const int mu = 0, nu = pr + 1;
			const int rho = (pr == 0) ? 2 : 1;
			const int sigma = (pr == 2) ? 2 : 3;
			const double eps = (pr == 1) ? -1.0 : 1.0;
			d_complex F1[3][3], F2[3][3];
			tq_field(F1, u, nnp_openacc, nnm_openacc, idx, par, mu, nu, def, traceless);
			tq_field(F2, u, nnp_openacc, nnm_openacc, idx, par, rho, sigma, def, traceless);
			ql += eps*tq_retrace_prod(F1, F2);
			el -= tq_retrace_prod(F1, F1) + tq_retrace_prod(F2, F2);
		}
		qsum += ql;
		esum += el;
	}
	double buf[2] = {qsum, esum};
#if NRANKS_D3 > 1
	MPI_Allreduce(MPI_IN_PLACE, buf, 2, MPI_DOUBLE, MPI_SUM, devinfo.mpi_comm);
#endif
	if(E) *E = buf[1]/GL_SIZE;
	return buf[0]/(4.0*M_PI*M_PI);
}

double topo_imp_leaf_retrace_sum(su3_soa *u, int m, int n)
{
#if NRANKS_D3 > 1
	if(m > D3_HALO || n > D3_HALO) return NAN;
	communicate_su3_borders(u, GAUGE_HALO);
#endif
	double s = 0.0;
	#pragma acc parallel loop collapse(4) reduction(+:s) present(u[0:8]) present(nnp_openacc) present(nnm_openacc)
	for(int d3 = D3_HALO; d3 < nd3 - D3_HALO; d3++)
	for(int d2 = 0; d2 < nd2; d2++)
	for(int d1 = 0; d1 < nd1; d1++)
	for(int d0 = 0; d0 < nd0; d0++){
		const int idx = snum_acc(d0, d1, d2, d3);
		const int par = (d0 + d1 + d2 + d3) & 1;
		double sl = 0.0;
		#pragma acc loop seq
		for(int mu = 0; mu < 3; mu++){
			#pragma acc loop seq
			for(int nu = mu + 1; nu < 4; nu++){
				d_complex C[3][3];
				for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) C[i][j] = 0.0;
				tq_add_clover(C, 1.0, u, nnp_openacc, nnm_openacc, idx, par, mu, nu, m, n);
				sl += creal(C[0][0] + C[1][1] + C[2][2]);
			}
		}
		s += sl;
	}
#if NRANKS_D3 > 1
	MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_SUM, devinfo.mpi_comm);
#endif
	return s;
}

#endif
