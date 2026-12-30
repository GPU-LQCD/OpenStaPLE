#ifndef STAG_EIGENSOLVER_C
#define STAG_EIGENSOLVER_C

#ifdef __GNUC__
#define _POSIX_C_SOURCE 200809L // not to have warning on posix memalign
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/time.h>

#include "../Include/common_defines.h"
#include "./geometry.h"
#include "./struct_c_def.h"
#include "./fermion_matrix.h"
#include "./fermionic_utilities.h"
#include "./random_assignement.h"
#include "../Rand/random.h"
#include "./stag_eigensolver.h"
#include "../Mpi/multidev.h"

#if NRANKS_D3 > 1
#include <mpi.h>
#include "../Mpi/communications.h"
#endif

#ifndef ALIGN
#define ALIGN 128
#endif

extern int verbosity_lv;

// local sites of a vec3_soa (both parities use the same half-index range)
#define EIG_T0 ((LNH_SIZEH-LOC_SIZEH)/2)
#define EIG_T1 ((LNH_SIZEH+LOC_SIZEH)/2)

/* ---------------------------------------------------------------------------
   Vector helpers. Updates run over all sizeh entries, halos included, so that
   linear combinations of vectors with valid borders keep valid borders;
   scalar products run over the local sites only.
   ------------------------------------------------------------------------ */

static void eig_allreduce(double *buf, int n)
{
#if NRANKS_D3 > 1
	MPI_Allreduce(MPI_IN_PLACE, buf, n, MPI_DOUBLE, MPI_SUM, devinfo.mpi_comm);
#else
	(void) buf; (void) n;
#endif
}

static void eig_borders(vec3_soa *v)
{
#if NRANKS_D3 > 1
	communicate_fermion_borders(v);
#else
	(void) v;
#endif
}

static void eig_copy(vec3_soa *dst, const vec3_soa *src)
{
	#pragma acc kernels present(dst[0:1]) present(src[0:1])
	#pragma acc loop independent
	for(int t = 0; t < sizeh; t++){
		dst->c0[t] = src->c0[t];
		dst->c1[t] = src->c1[t];
		dst->c2[t] = src->c2[t];
	}
}

// out = a*x + b*y (out may alias x or y)
static void eig_axpby(vec3_soa *out, double a, const vec3_soa *x, double b, const vec3_soa *y)
{
	#pragma acc kernels present(out[0:1]) present(x[0:1]) present(y[0:1])
	#pragma acc loop independent
	for(int t = 0; t < sizeh; t++){
		out->c0[t] = a*x->c0[t] + b*y->c0[t];
		out->c1[t] = a*x->c1[t] + b*y->c1[t];
		out->c2[t] = a*x->c2[t] + b*y->c2[t];
	}
}

// out = a*x + b*y + c*z (out may alias x, y or z)
static void eig_lin3(vec3_soa *out, double a, const vec3_soa *x, double b, const vec3_soa *y,
                     double c, const vec3_soa *z)
{
	#pragma acc kernels present(out[0:1]) present(x[0:1]) present(y[0:1]) present(z[0:1])
	#pragma acc loop independent
	for(int t = 0; t < sizeh; t++){
		out->c0[t] = a*x->c0[t] + b*y->c0[t] + c*z->c0[t];
		out->c1[t] = a*x->c1[t] + b*y->c1[t] + c*z->c1[t];
		out->c2[t] = a*x->c2[t] + b*y->c2[t] + c*z->c2[t];
	}
}

static d_complex eig_dot_loc(const vec3_soa *a, const vec3_soa *b)
{
	double re = 0.0, im = 0.0;
	#pragma acc parallel loop reduction(+:re) reduction(+:im) present(a[0:1]) present(b[0:1])
	for(int t = EIG_T0; t < EIG_T1; t++){
		const d_complex s = conj(a->c0[t])*b->c0[t] + conj(a->c1[t])*b->c1[t]
		                  + conj(a->c2[t])*b->c2[t];
		re += creal(s);
		im += cimag(s);
	}
	return re + im*I;
}

d_complex stag_eig_dot(const vec3_soa *a, const vec3_soa *b)
{
	const d_complex z = eig_dot_loc(a, b);
	double buf[2] = {creal(z), cimag(z)};
	eig_allreduce(buf, 2);
	return buf[0] + buf[1]*I;
}

double stag_eig_norm2(const vec3_soa *a)
{
	double buf[1] = {creal(eig_dot_loc(a, a))};
	eig_allreduce(buf, 1);
	return buf[0];
}

// h[i] = V[i]^dag w, i < k (global)
static void eig_multidot(const vec3_soa *V, int k, const vec3_soa *w, double *hr, double *hi)
{
	static double buf[2*STAG_EIG_NKR_MAX+2];
	for(int i = 0; i < k; i++){
		const d_complex z = eig_dot_loc(&V[i], w);
		buf[2*i] = creal(z);
		buf[2*i+1] = cimag(z);
	}
	eig_allreduce(buf, 2*k);
	for(int i = 0; i < k; i++){ hr[i] = buf[2*i]; hi[i] = buf[2*i+1]; }
}

// w <- w - sum_{i<k} h[i] V[i]
static void eig_multi_sub(vec3_soa *w, const vec3_soa *V, int k, const double *hr, const double *hi)
{
	#pragma acc parallel loop present(w[0:1]) present(V[0:k]) copyin(hr[0:k]) copyin(hi[0:k])
	for(int t = 0; t < sizeh; t++){
		d_complex s0 = 0.0, s1 = 0.0, s2 = 0.0;
		#pragma acc loop seq
		for(int i = 0; i < k; i++){
			const d_complex c = hr[i] + hi[i]*I;
			s0 += c*V[i].c0[t];
			s1 += c*V[i].c1[t];
			s2 += c*V[i].c2[t];
		}
		w->c0[t] -= s0;
		w->c1[t] -= s1;
		w->c2[t] -= s2;
	}
}

// classical Gram-Schmidt against V[0..k-1], twice; returns sum of the two real projections on V[k-1]
static double eig_cgs2(vec3_soa *w, const vec3_soa *V, int k)
{
	static double hr[STAG_EIG_NKR_MAX+1], hi[STAG_EIG_NKR_MAX+1];
	double last = 0.0;
	if(k <= 0) return 0.0;
	for(int pass = 0; pass < 2; pass++){
		eig_multidot(V, k, w, hr, hi);
		eig_multi_sub(w, V, k, hr, hi);
		last += hr[k-1];
	}
	return last;
}

void stag_eig_project_out(vec3_soa *v, const vec3_soa *basis, int n)
{
	if(n > STAG_EIG_NKR_MAX){
		// in chunks (the coefficient buffers are bounded)
		for(int i0 = 0; i0 < n; i0 += STAG_EIG_NKR_MAX){
			const int k = (n - i0 < STAG_EIG_NKR_MAX) ? n - i0 : STAG_EIG_NKR_MAX;
			eig_cgs2(v, &basis[i0], k);
		}
		return;
	}
	eig_cgs2(v, basis, n);
}

// V[i] <- sum_{j<m} V[j] Y[j*nkeep+i], i < nkeep <= m, in place
static void eig_rotate(vec3_soa *V, int m, int nkeep, const double *Y)
{
	#pragma acc parallel loop present(V[0:m]) copyin(Y[0:m*nkeep])
	for(int t = 0; t < sizeh; t++){
		d_complex tmp[STAG_EIG_NKR_MAX];
		#pragma acc loop seq
		for(int j = 0; j < m; j++) tmp[j] = V[j].c0[t];
		#pragma acc loop seq
		for(int i = 0; i < nkeep; i++){
			d_complex s = 0.0;
			#pragma acc loop seq
			for(int j = 0; j < m; j++) s += Y[j*nkeep+i]*tmp[j];
			V[i].c0[t] = s;
		}
		#pragma acc loop seq
		for(int j = 0; j < m; j++) tmp[j] = V[j].c1[t];
		#pragma acc loop seq
		for(int i = 0; i < nkeep; i++){
			d_complex s = 0.0;
			#pragma acc loop seq
			for(int j = 0; j < m; j++) s += Y[j*nkeep+i]*tmp[j];
			V[i].c1[t] = s;
		}
		#pragma acc loop seq
		for(int j = 0; j < m; j++) tmp[j] = V[j].c2[t];
		#pragma acc loop seq
		for(int i = 0; i < nkeep; i++){
			d_complex s = 0.0;
			#pragma acc loop seq
			for(int j = 0; j < m; j++) s += Y[j*nkeep+i]*tmp[j];
			V[i].c2[t] = s;
		}
	}
}

// gaussian vector on the local sites, zero halos before the border exchange
static void eig_random_vector(vec3_soa *v)
{
	memset(v, 0, sizeof(vec3_soa));
	generate_vec3_soa_gauss(v);
	#pragma acc update device(v[0:1])
	eig_borders(v);
}

/* ---------------------------------------------------------------------------
   Operator
   ------------------------------------------------------------------------ */

void stag_eig_apply_A(su3_soa *u, ferm_param *pars, vec3_soa *out, vec3_soa *in, vec3_soa *tmp)
{
	acc_Doe(u, tmp, in, pars->phases);
	acc_Deo(u, out, tmp, pars->phases);
	eig_axpby(out, -1.0, out, 0.0, out);
}

typedef struct eig_op_t {
	su3_soa *u;
	ferm_param *pars;
	int deg;          // > 0: T_deg((A-c)/h); 0: A; < 0: -A
	double c, h;
	vec3_soa *tmp, *y1, *y2;
	long *n_op;
} eig_op;

// out = Deo Doe in (= -A in)
static void eig_DeoDoe(eig_op *op, vec3_soa *out, vec3_soa *in)
{
	acc_Doe(op->u, op->tmp, in, op->pars->phases);
	acc_Deo(op->u, out, op->tmp, op->pars->phases);
	(*op->n_op)++;
}

// w = Op v (v unchanged, w != v)
static void eig_apply_op(eig_op *op, vec3_soa *w, vec3_soa *v)
{
	if(op->deg == 0){
		eig_DeoDoe(op, w, v);
		eig_axpby(w, -1.0, w, 0.0, w);
		return;
	}
	if(op->deg < 0){
		eig_DeoDoe(op, w, v);
		return;
	}
	// Chebyshev recurrence y_k = 2 B y_{k-1} - y_{k-2}, B = (A - c)/h, y_0 = v;
	// the buffers alternate so that y_deg ends in w.
	const double c = op->c, h = op->h;
	vec3_soa *P = (op->deg & 1) ? w : op->y1;
	vec3_soa *Q = (op->deg & 1) ? op->y1 : w;
	vec3_soa *S = op->y2;
	eig_DeoDoe(op, S, v);
	eig_axpby(P, -1.0/h, S, -c/h, v);                  // y1 = (A v - c v)/h
	if(op->deg == 1) return;
	eig_DeoDoe(op, S, P);
	eig_lin3(Q, -2.0/h, S, -2.0*c/h, P, -1.0, v);      // y2 = 2 B y1 - v
	vec3_soa *yprev = P, *ycur = Q;
	for(int k = 3; k <= op->deg; k++){
		eig_DeoDoe(op, S, ycur);
		eig_lin3(yprev, -2.0/h, S, -2.0*c/h, ycur, -1.0, yprev);
		vec3_soa *sw = yprev; yprev = ycur; ycur = sw;
	}
}

/* ---------------------------------------------------------------------------
   Dense symmetric eigensolver (host), cyclic Jacobi
   ------------------------------------------------------------------------ */

#define EIG_ROTATE(a, i, j, k, l) { g = a[(i)*n+(j)]; hh = a[(k)*n+(l)]; \
	a[(i)*n+(j)] = g - s*(hh + g*tau); a[(k)*n+(l)] = hh + s*(g - hh*tau); }

void stag_eig_jacobi(int n, double *a, double *d, double *v)
{
	double *b = (double *) malloc(n*sizeof(double));
	double *z = (double *) malloc(n*sizeof(double));
	for(int i = 0; i < n; i++){
		for(int j = 0; j < n; j++) v[i*n+j] = (i == j) ? 1.0 : 0.0;
		b[i] = d[i] = a[i*n+i];
		z[i] = 0.0;
	}
	for(int sweep = 0; sweep < 100; sweep++){
		double sm = 0.0;
		for(int p = 0; p < n-1; p++) for(int q = p+1; q < n; q++) sm += fabs(a[p*n+q]);
		if(sm == 0.0) break;
		const double tresh = (sweep < 3) ? 0.2*sm/((double) n*n) : 0.0;
		for(int p = 0; p < n-1; p++){
			for(int q = p+1; q < n; q++){
				const double g0 = 100.0*fabs(a[p*n+q]);
				if(sweep > 3 && fabs(d[p]) + g0 == fabs(d[p]) && fabs(d[q]) + g0 == fabs(d[q])){
					a[p*n+q] = 0.0;
				}else if(fabs(a[p*n+q]) > tresh){
					double g, hh, t, s, tau, c;
					hh = d[q] - d[p];
					if(fabs(hh) + g0 == fabs(hh)) t = a[p*n+q]/hh;
					else{
						const double theta = 0.5*hh/a[p*n+q];
						t = 1.0/(fabs(theta) + sqrt(1.0 + theta*theta));
						if(theta < 0.0) t = -t;
					}
					c = 1.0/sqrt(1.0 + t*t);
					s = t*c;
					tau = s/(1.0 + c);
					hh = t*a[p*n+q];
					z[p] -= hh; z[q] += hh;
					d[p] -= hh; d[q] += hh;
					a[p*n+q] = 0.0;
					for(int j = 0; j < p; j++)     EIG_ROTATE(a, j, p, j, q);
					for(int j = p+1; j < q; j++)   EIG_ROTATE(a, p, j, j, q);
					for(int j = q+1; j < n; j++)   EIG_ROTATE(a, p, j, q, j);
					for(int j = 0; j < n; j++)     EIG_ROTATE(v, j, p, j, q);
				}
			}
		}
		for(int p = 0; p < n; p++){ b[p] += z[p]; d[p] = b[p]; z[p] = 0.0; }
	}
	free(b);
	free(z);
}
#undef EIG_ROTATE

/* ---------------------------------------------------------------------------
   Lanczos
   ------------------------------------------------------------------------ */

static vec3_soa *eig_ws = NULL;
static int eig_ws_n = 0;

static int eig_ws_get(int n)
{
	if(n <= eig_ws_n) return 0;
	stag_eig_free_workspace();
	if(posix_memalign((void **)&eig_ws, ALIGN, (size_t) n*sizeof(vec3_soa))){
		eig_ws = NULL;
		return 1;
	}
	vec3_soa *b = eig_ws;
	#pragma acc enter data create(b[0:n])
	eig_ws_n = n;
	return 0;
}

void stag_eig_free_workspace(void)
{
	if(!eig_ws) return;
	vec3_soa *b = eig_ws;
	const int n = eig_ws_n;
	#pragma acc exit data delete(b[0:n])
	free(eig_ws);
	eig_ws = NULL;
	eig_ws_n = 0;
}

void stag_eig_default_params(stag_eig_params *p)
{
	p->nev = 0;
	p->nkr = 0;
	p->max_restarts = 500;
	p->tol = 1.0e-9;
	p->poly_deg = 0;
	p->poly_deg_max = 4000;
	p->a_min = 0.0;
	p->a_max = 0.0;
	p->verbosity = 1;
}

// Lanczos steps j = j0 .. m-1 with full reorthogonalisation. T has leading dimension ld.
// On return V[0..m] are orthonormal, T[0..m-1][0..m-1] is the projected matrix (the
// arrow part of a thick restart must be set by the caller) and *beta_last couples V[m].
static void eig_lanczos_extend(eig_op *op, vec3_soa *V, vec3_soa *w, int j0, int m,
                               double *T, int ld, double *beta_last)
{
	for(int j = j0; j < m; j++){
		eig_apply_op(op, w, &V[j]);
		const double alpha = eig_cgs2(w, V, j+1);
		double beta = sqrt(stag_eig_norm2(w));
		T[j*ld+j] = alpha;
		if(!(beta > 1.0e-13*fabs(alpha)) || beta == 0.0){
			// invariant subspace: continue with a random orthogonal direction
			eig_random_vector(w);
			eig_cgs2(w, V, j+1);
			const double nb = sqrt(stag_eig_norm2(w));
			eig_axpby(w, 1.0/nb, w, 0.0, w);
			beta = 0.0;
		}else{
			eig_axpby(w, 1.0/beta, w, 0.0, w);
		}
		if(j+1 < m) T[j*ld+j+1] = T[(j+1)*ld+j] = beta;
		else *beta_last = beta;
		eig_copy(&V[j+1], w);
	}
}

// indices of d[0..n-1] in decreasing order
static void eig_sort_desc(int n, const double *d, int *ord)
{
	for(int i = 0; i < n; i++) ord[i] = i;
	for(int i = 1; i < n; i++){
		const int k = ord[i];
		int j = i - 1;
		while(j >= 0 && d[ord[j]] < d[k]){ ord[j+1] = ord[j]; j--; }
		ord[j+1] = k;
	}
}

// largest eigenvalue of A: short Lanczos run, largest Ritz value plus its residual estimate
static double eig_estimate_amax(eig_op *op, vec3_soa *V, vec3_soa *w, int m)
{
	double *T = (double *) calloc(m*m, sizeof(double));
	double *Y = (double *) malloc(m*m*sizeof(double));
	double *th = (double *) malloc(m*sizeof(double));
	const int deg_save = op->deg;
	double beta_last = 0.0;
	op->deg = 0;
	eig_random_vector(&V[0]);
	const double n0 = sqrt(stag_eig_norm2(&V[0]));
	eig_axpby(&V[0], 1.0/n0, &V[0], 0.0, &V[0]);
	eig_lanczos_extend(op, V, w, 0, m, T, m, &beta_last);
	stag_eig_jacobi(m, T, th, Y);
	int imax = 0;
	for(int i = 1; i < m; i++) if(th[i] > th[imax]) imax = i;
	const double est = th[imax] + fabs(beta_last*Y[(m-1)*m+imax]);
	op->deg = deg_save;
	free(T); free(Y); free(th);
	return est;
}

// degree with T_d(at A = a_min/2) ~ 20
static int eig_auto_degree(double a_min, double a_max, int dmax)
{
	const double x = 1.0 + a_min/(a_max - a_min);
	int d = (int) ceil(acosh(20.0)/acosh(x));
	if(d & 1) d++;
	if(d < 8) d = 8;
	if(d > dmax) d = dmax - (dmax & 1);
	return d;
}

static void eig_set_window(eig_op *op, const stag_eig_params *p, double a_min, double a_max)
{
	op->c = 0.5*(a_max + a_min);
	op->h = 0.5*(a_max - a_min);
	if(p->poly_deg > 0) op->deg = p->poly_deg + (p->poly_deg & 1); // even: T_d > 0 below the window
	else if(p->poly_deg < 0) op->deg = -1;
	else op->deg = eig_auto_degree(a_min, a_max, p->poly_deg_max);
}

// Rayleigh-Ritz of A on the orthonormal V[0..k-1]: returns the n-th smallest Ritz value (n < k).
// By the min-max principle it is an upper bound for the n-th smallest eigenvalue of A.
static double eig_ritz_bound(eig_op *op, vec3_soa *V, int k, int n, vec3_soa *w)
{
	static double hr[STAG_EIG_NKR_MAX+1], hi[STAG_EIG_NKR_MAX+1];
	const int k2 = 2*k;
	double *R = (double *) malloc(k2*k2*sizeof(double));
	double *Rv = (double *) malloc(k2*k2*sizeof(double));
	double *d = (double *) malloc(k2*sizeof(double));
	int *ord = (int *) malloc(k2*sizeof(int));
	for(int i = 0; i < k; i++){
		stag_eig_apply_A(op->u, op->pars, w, &V[i], op->tmp);
		(*op->n_op)++;
		eig_multidot(V, i+1, w, hr, hi);
		for(int j = 0; j <= i; j++){
			// H[j][i] = hr + i hi, H[i][j] = conj; real embedding [[Re, -Im], [Im, Re]]
			R[j*k2+i] = R[i*k2+j] = R[(k+j)*k2+k+i] = R[(k+i)*k2+k+j] = hr[j];
			R[(k+j)*k2+i] = hi[j];  R[j*k2+k+i] = -hi[j];
			R[(k+i)*k2+j] = -hi[j]; R[i*k2+k+j] = hi[j];
		}
	}
	stag_eig_jacobi(k2, R, d, Rv);
	eig_sort_desc(k2, d, ord);
	const double rho = d[ord[k2-1-(2*n+1)]]; // eigenvalues come in pairs in the embedding
	free(R); free(Rv); free(d); free(ord);
	return rho;
}

static double eig_walltime(void)
{
	struct timeval tv;
	gettimeofday(&tv, NULL);
	return (double) tv.tv_sec + 1.0e-6*(double) tv.tv_usec;
}

int stag_eig_lowest(su3_soa *u, ferm_param *pars, const stag_eig_params *p,
                    double *lambda2, double *resid, vec3_soa *evecs,
                    double *a_min_cache, stag_eig_info *info)
{
	const double t_start = eig_walltime();
	stag_eig_info inf;
	memset(&inf, 0, sizeof(inf));
	const int nev = p->nev;
	int nkr = p->nkr;
	if(nkr <= 0){
		nkr = 2*nev + 16;
		if(nkr < nev + 32) nkr = nev + 32;
	}
	if(nkr > STAG_EIG_NKR_MAX) nkr = STAG_EIG_NKR_MAX;
	if(nev < 1 || nkr < nev + 4 || nkr > 3*GL_SIZEH){
		if(0 == devinfo.myrank)
			fprintf(stderr, "stag_eig_lowest: invalid nev = %d / nkr = %d (need nev >= 1, nev + 4 <= nkr <= %d)\n",
			        nev, nkr, STAG_EIG_NKR_MAX);
		return 2;
	}
	if(eig_ws_get(nkr + 5)) return 2;
	vec3_soa *V = eig_ws;             // V[0..nkr]
	vec3_soa *w = &eig_ws[nkr+1];
	eig_op op;
	op.u = u; op.pars = pars; op.deg = 0; op.c = 0.0; op.h = 1.0;
	op.tmp = &eig_ws[nkr+2]; op.y1 = &eig_ws[nkr+3]; op.y2 = &eig_ws[nkr+4];
	op.n_op = &inf.n_op;
	const int verb = (0 == devinfo.myrank) ? p->verbosity : 0;

	double *T  = (double *) calloc(nkr*nkr, sizeof(double));
	double *Tc = (double *) malloc(nkr*nkr*sizeof(double));
	double *Y  = (double *) malloc(nkr*nkr*sizeof(double));
	double *Yk = (double *) malloc(nkr*nkr*sizeof(double));
	double *theta = (double *) malloc(nkr*sizeof(double));
	double *mu = (double *) malloc(nkr*sizeof(double));
	double *rr = (double *) malloc(nkr*sizeof(double));
	int *ord = (int *) malloc(nkr*sizeof(int));
	double *gw = (double *) malloc(nkr*sizeof(double));

	// spectral window
	double a_max = p->a_max;
	if(a_max <= 0.0) a_max = 1.05*eig_estimate_amax(&op, V, w, (nkr < 40) ? nkr : 40);
	double a_min = p->a_min;
	const int auto_amin = (a_min <= 0.0);
	if(auto_amin) a_min = (a_min_cache && *a_min_cache > 0.0) ? *a_min_cache : 1.0e-3*a_max;
	if(a_min > 0.25*a_max) a_min = 0.25*a_max;

	int nkeep = nev + (nkr - nev)/2;
	if(nkeep > nkr - 2) nkeep = nkr - 2;

	int status = 1, have_ritz = 0, nconv = 0;
	while(inf.restarts <= p->max_restarts && inf.attempts < 10){
		eig_set_window(&op, p, a_min, a_max);
		inf.attempts++;
		if(verb > 0)
			printf("    stag_eig: attempt %d  nev %d nkr %d nkeep %d  window [%.4e, %.4e]  degree %d\n",
			       inf.attempts, nev, nkr, nkeep, a_min, a_max, op.deg);

		// starting vector: random, or a random combination of the Ritz vectors of the previous attempt
		if(!have_ritz){
			eig_random_vector(&V[0]);
		}else{
			// V[0] = sum_i g_i V[i] + small noise, with V[nkr] as scratch for the noise. The g_i must be
			// the same on all ranks: with different ones the halo copies would not match their owners.
			for(int i = 0; i < nkeep; i++) gw[i] = 1.0 + 0.5*(casuale() - 0.5);
#if NRANKS_D3 > 1
			MPI_Bcast(gw, nkeep, MPI_DOUBLE, 0, devinfo.mpi_comm);
#endif
			eig_random_vector(&V[nkr]);
			const double nn = sqrt(stag_eig_norm2(&V[nkr]));
			eig_axpby(&V[nkr], 1.0e-3/nn, &V[nkr], 0.0, &V[nkr]);
			for(int i = 0; i < nkeep; i++) eig_axpby(&V[nkr], 1.0, &V[nkr], gw[i], &V[i]);
			eig_copy(&V[0], &V[nkr]);
			eig_borders(&V[0]);
		}
		{
			const double n0 = sqrt(stag_eig_norm2(&V[0]));
			eig_axpby(&V[0], 1.0/n0, &V[0], 0.0, &V[0]);
		}
		memset(T, 0, nkr*nkr*sizeof(double));
		int j0 = 0, restart_in_attempt = 0, new_attempt = 0;
		double beta_last = 0.0;

		while(inf.restarts <= p->max_restarts){
			eig_lanczos_extend(&op, V, w, j0, nkr, T, nkr, &beta_last);
			memcpy(Tc, T, nkr*nkr*sizeof(double));
			stag_eig_jacobi(nkr, Tc, theta, Y);
			eig_sort_desc(nkr, theta, ord);
			for(int j = 0; j < nkr; j++)
				for(int i = 0; i < nkeep; i++) Yk[j*nkeep+i] = Y[j*nkr+ord[i]];
			eig_rotate(V, nkr, nkeep, Yk);
			eig_copy(&V[nkeep], &V[nkr]);
			have_ritz = 1;

			// true residuals of the wanted Ritz vectors
			nconv = 0;
			double rmax = 0.0, mumax = 0.0;
			for(int i = 0; i < nev; i++){
				stag_eig_apply_A(u, pars, w, &V[i], op.tmp);
				inf.n_op++;
				const double xx = stag_eig_norm2(&V[i]);
				mu[i] = creal(stag_eig_dot(&V[i], w))/xx;
				eig_axpby(w, 1.0, w, -mu[i], &V[i]);
				rr[i] = sqrt(stag_eig_norm2(w)/xx);
				if(rr[i] <= p->tol) nconv++;
				if(rr[i] > rmax) rmax = rr[i];
				if(mu[i] > mumax) mumax = mu[i];
			}
			inf.restarts++;
			restart_in_attempt++;
			if(verb > 1)
				printf("    stag_eig: restart %4d  conv %3d/%d  mu [%.6e .. %.6e]  max resid %.3e  n_op %ld\n",
				       inf.restarts, nconv, nev, mu[0], mumax, rmax, inf.n_op);
			if(nconv == nev){ status = 0; break; }

			if(op.deg > 0){
				// a vector from the top of the spectrum: a_max too small
				if(mumax > a_max){
					a_max = 1.05*mumax;
					if(verb > 0) printf("    stag_eig: eigenvalue above a_max found, a_max -> %.4e\n", a_max);
					have_ritz = 0;
					new_attempt = 1;
					break;
				}
				// window check, once per attempt: rho >= lambda2_{nev-1} from Rayleigh-Ritz on the kept vectors.
				// Fewer than nev eigenvalues clearly below a_min: raise a_min to 1.5 rho (at least 2 a_min);
				// a_min more than 4.5 x rho: lower it to 1.5 rho. Both keep the wanted eigenvalues below a_min.
				if(restart_in_attempt == 2 && p->a_min <= 0.0){
					int n_amp = 0;
					for(int i = 0; i < nkeep; i++) if(theta[ord[i]] > 2.0) n_amp++;
					const double rho = eig_ritz_bound(&op, V, nkeep, nev-1, w);
					double a_new = a_min;
					if(n_amp < nev && a_min < 0.25*a_max){
						// n_amp eigenvalues are below a_min: with a constant spectral density near zero
						// (N(lambda2) ~ lambda), lambda2_{nev-1} ~ a_min (nev/n_amp)^2
						const double na = (n_amp > 0) ? (double) n_amp : 1.0;
						const double extrap = 1.5*a_min*((double) nev/na)*((double) nev/na);
						a_new = (1.5*rho < extrap) ? 1.5*rho : extrap;
						if(!(a_new > 2.0*a_min)) a_new = 2.0*a_min;
						if(a_new > 0.25*a_max) a_new = 0.25*a_max;
					}else if(1.5*rho < a_min/3.0){
						a_new = 1.5*rho;
					}
					if(a_new != a_min){
						if(verb > 0)
							printf("    stag_eig: %d of %d eigenvalues below the window, Ritz bound %.4e: a_min %.4e -> %.4e\n",
							       n_amp, nev, rho, a_min, a_new);
						a_min = a_new;
						new_attempt = 1;
						break;
					}
				}
			}

			// thick restart: T = diag(theta) with the arrow coupling to V[nkeep]
			memset(T, 0, nkr*nkr*sizeof(double));
			for(int i = 0; i < nkeep; i++){
				T[i*nkr+i] = theta[ord[i]];
				const double s = beta_last*Y[(nkr-1)*nkr+ord[i]];
				T[i*nkr+nkeep] = T[nkeep*nkr+i] = s;
			}
			j0 = nkeep;
		}
		if(status == 0 || !new_attempt) break;
	}

	// results, ascending
	int *asc = (int *) malloc(nev*sizeof(int));
	for(int i = 0; i < nev; i++) asc[i] = i;
	for(int i = 1; i < nev; i++){
		const int k = asc[i];
		int j = i - 1;
		while(j >= 0 && mu[asc[j]] > mu[k]){ asc[j+1] = asc[j]; j--; }
		asc[j+1] = k;
	}
	for(int i = 0; i < nev; i++){
		lambda2[i] = mu[asc[i]];
		resid[i] = rr[asc[i]];
	}
	if(evecs){
		for(int i = 0; i < nev; i++){
			eig_copy(&evecs[i], &V[asc[i]]);
			const double xx = stag_eig_norm2(&evecs[i]);
			eig_axpby(&evecs[i], 1.0/sqrt(xx), &evecs[i], 0.0, &evecs[i]);
		}
	}

	inf.nconv = nconv;
	inf.poly_deg = op.deg;
	inf.a_min = a_min;
	inf.a_max = a_max;
	inf.a_min_next = 2.0*lambda2[nev-1];
	if(inf.a_min_next <= 0.0) inf.a_min_next = a_min;
	if(auto_amin && a_min_cache && status == 0) *a_min_cache = inf.a_min_next;
	inf.time_s = eig_walltime() - t_start;
	if(verb > 0)
		printf("    stag_eig: %s  nconv %d/%d  lambda2 [%.6e .. %.6e]  restarts %d  attempts %d  n_op %ld  %.2f s\n",
		       status == 0 ? "converged" : "NOT CONVERGED", nconv, nev, lambda2[0], lambda2[nev-1],
		       inf.restarts, inf.attempts, inf.n_op, inf.time_s);
	if(info) *info = inf;

	free(asc);
	free(T); free(Tc); free(Y); free(Yk); free(theta); free(mu); free(rr); free(ord); free(gw);
	return status;
}

#endif
