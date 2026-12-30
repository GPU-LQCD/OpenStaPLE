// Validation of the tools of doc/topo_chiral_meas.md:
//  1. stag_eig_lowest against a dense diagonalisation of A = -Deo Doe (small lattices, single rank);
//  2. chiral_trace_sample_even (plain and deflated) and the full-lattice estimator of
//     fermion_measures (eo_inversion) against the exact Tr M^-1, Tr M^-2 from the dense spectrum;
//  3. topo_imp_charge: clover charge against compute_topological_charge, loop sums against
//     plaquette and rectangle;
//  4. gauge invariance of the eigenvalues and of the three charges (single rank).
// It ends with "PASSED: 0 failure(s)" or "FAILED: n failure(s)".

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "../Include/common_defines.h"
#include "../Include/debug.h"
#include "../Include/fermion_parameters.h"
#include "../Include/inverter_tricks.h"
#include "../Include/montecarlo_parameters.h"
#include "../Include/setting_file_parser.h"
#include "../Meas/ferm_meas.h"
#include "../Meas/gauge_meas.h"
#include "../Meas/topo_improved.h"
#include "../Meas/chiral_trace.h"
#include "../OpenAcc/action.h"
#include "../OpenAcc/alloc_settings.h"
#include "../OpenAcc/alloc_vars.h"
#include "../OpenAcc/backfield_parameters.h"
#include "../OpenAcc/deviceinit.h"
#include "../OpenAcc/fermionic_utilities.h"
#include "../OpenAcc/float_double_conv.h"
#include "../OpenAcc/geometry.h"
#include "../OpenAcc/gradient_flow.h"
#include "../OpenAcc/inverter_package.h"
#include "../OpenAcc/io.h"
#include "../OpenAcc/md_parameters.h"
#include "../OpenAcc/random_assignement.h"
#include "../OpenAcc/rectangles.h"
#include "../OpenAcc/single_types.h"
#include "../OpenAcc/sp_alloc_vars.h"
#include "../OpenAcc/stag_eigensolver.h"
#include "../OpenAcc/stouting.h"
#include "../OpenAcc/hex_smearing.h"
#include "../OpenAcc/su3_measurements.h"
#include "../Rand/random.h"
#include "../Mpi/multidev.h"

#ifndef __GNUC__
#include "openacc.h"
#endif
#ifdef MULTIDEVICE
#include <mpi.h>
#include "../Mpi/communications.h"
#endif

#define ALIGN 128

int conf_id_iter;
int verbosity_lv;

static int nfail = 0;

static void check(int ok, const char *what, double val, double tol)
{
	if(0 == devinfo.myrank) printf("  [%s] %-60s %.3e (tol %.1e)\n", ok ? " ok " : "FAIL", what, val, tol);
	if(!ok) nfail++;
}

static void test_exit(int code)
{
#ifdef MULTIDEVICE
	if(code) MPI_Abort(MPI_COMM_WORLD, code);
	MPI_Finalize();
#endif
	exit(code);
}

static int cmp_double(const void *a, const void *b)
{
	const double x = *(const double *)a, y = *(const double *)b;
	return (x > y) - (x < y);
}

// U_c(x) -> G(x) U_c(x) G(x+c)^dag with random G, on the host (single rank)
static void random_gauge_transform(su3_soa *u, unsigned long gseed)
{
	static const int ldim[4] = {LOC_N0, LOC_N1, LOC_N2, LOC_N3};
	su3_soa *g = NULL;
	if(posix_memalign((void **)&g, ALIGN, 2*sizeof(su3_soa))){ fprintf(stderr, "allocation\n"); test_exit(1); }
	initrand(gseed);
	for(int d3 = 0; d3 < LOC_N3; d3++) for(int d2 = 0; d2 < LOC_N2; d2++)
	for(int d1 = 0; d1 < LOC_N1; d1++) for(int d0 = 0; d0 < LOC_N0; d0++){
		const int p = (d0 + d1 + d2 + d3) & 1, i = snum_acc(d0, d1, d2, d3);
		single_su3 m;
		generate_random_su3(&m, 1.0);
		single_su3_into_su3_soa(&g[p], i, &m);
	}
	for(int d3 = 0; d3 < LOC_N3; d3++) for(int d2 = 0; d2 < LOC_N2; d2++)
	for(int d1 = 0; d1 < LOC_N1; d1++) for(int d0 = 0; d0 < LOC_N0; d0++){
		const int d[4] = {d0, d1, d2, d3};
		const int p = (d0 + d1 + d2 + d3) & 1, i = snum_acc(d0, d1, d2, d3);
		for(int c = 0; c < 4; c++){
			int dn[4] = {d0, d1, d2, d3};
			dn[c] = (d[c] + 1) % ldim[c];
			const int in = snum_acc(dn[0], dn[1], dn[2], dn[3]);
			single_su3 gx, gy, uu, t, r;
			single_su3_from_su3_soa(&g[p], i, &gx);      rebuild3row(&gx);
			single_su3_from_su3_soa(&g[1-p], in, &gy);   rebuild3row(&gy);
			single_su3_from_su3_soa(&u[2*c+p], i, &uu);  rebuild3row(&uu);
			for(int a = 0; a < 3; a++) for(int b = 0; b < 3; b++){
				t.comp[a][b] = 0.0;
				for(int e = 0; e < 3; e++) t.comp[a][b] += gx.comp[a][e]*uu.comp[e][b];
			}
			for(int a = 0; a < 3; a++) for(int b = 0; b < 3; b++){
				r.comp[a][b] = 0.0;
				for(int e = 0; e < 3; e++) r.comp[a][b] += t.comp[a][e]*conj(gy.comp[b][e]);
			}
			single_su3_into_su3_soa(&u[2*c+p], i, &r);
		}
	}
	free(g);
}

// links of the fermion operator: smeared (stout or HEX) if StoutSteps > 0
static su3_soa *fermion_links(su3_soa *thin)
{
	su3_soa *uf = thin;
#ifdef MULTIDEVICE
	communicate_su3_borders(thin, GAUGE_HALO);
#endif
#ifdef STOUT_FERMIONS
	if(act_params.stout_steps > 0){
		fermion_smearing_wrapper(thin, gstout_conf_acc_arr);
		uf = &gstout_conf_acc_arr[8*(act_params.stout_steps-1)];
	}
#endif
	return uf;
}

int main(int argc, char **argv)
{
#ifdef MULTIDEVICE
	pre_init_multidev1D(&devinfo);
#else
	devinfo.myrank = 0; devinfo.nranks = 1; devinfo.myrank_world = 0; devinfo.replica_idx = 0;
#endif
	if(argc < 2){
		fprintf(stderr, "usage: %s <input.set> [--eps e] [--conf file --ildg 0|1] [--seed S] [--nev K] [--nkr N]\n"
		                "          [--tol t] [--deg d] [--nsrc N] [--dense-max N] [--res r] [--flavour f]\n", argv[0]);
		test_exit(1);
	}
	const char *setfile = argv[1];
	double eps = 1.0, tol = 1.0e-10, res = 1.0e-11;
	const char *conf_file = NULL;
	int use_ildg = -1, nev = 16, nkr = 0, deg = 0, nsrc = 200, dense_max = 800, flav = 0;
	long seed = 12345;
	for(int i = 2; i < argc; i++){
		if(!strcmp(argv[i], "--eps") && i+1 < argc) eps = atof(argv[++i]);
		else if(!strcmp(argv[i], "--conf") && i+1 < argc) conf_file = argv[++i];
		else if(!strcmp(argv[i], "--ildg") && i+1 < argc) use_ildg = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--seed") && i+1 < argc) seed = atol(argv[++i]);
		else if(!strcmp(argv[i], "--nev") && i+1 < argc) nev = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--nkr") && i+1 < argc) nkr = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--tol") && i+1 < argc) tol = atof(argv[++i]);
		else if(!strcmp(argv[i], "--deg") && i+1 < argc) deg = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--nsrc") && i+1 < argc) nsrc = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--dense-max") && i+1 < argc) dense_max = atoi(argv[++i]);
		else if(!strcmp(argv[i], "--res") && i+1 < argc) res = atof(argv[++i]);
		else if(!strcmp(argv[i], "--flavour") && i+1 < argc) flav = atoi(argv[++i]);
		else { fprintf(stderr, "unknown option %s\n", argv[i]); test_exit(1); }
	}

	if(set_global_vars_and_fermions_from_input_file(setfile)) test_exit(1);
#ifdef MULTIDEVICE
	init_multidev1D(&devinfo);
#endif
	verbosity_lv = debug_settings.input_vbl;
	if(geom_par.gnx == 0){
		geom_par.gnx = GL_N0; geom_par.gny = GL_N1; geom_par.gnz = GL_N2; geom_par.gnt = GL_N3;
		geom_par.xmap = 0; geom_par.ymap = 1; geom_par.zmap = 2; geom_par.tmap = 3;
	}
	if(use_ildg < 0) use_ildg = debug_settings.use_ildg;
	if(flav < 0 || flav >= alloc_info.NDiffFlavs){ fprintf(stderr, "bad flavour\n"); test_exit(1); }

#ifndef __GNUC__
	acc_device_t my_device_type = acc_device_nvidia;
#ifdef MULTIDEVICE
	select_init_acc_device(my_device_type, (devinfo.single_dev_choice + devinfo.myrank_world) % devinfo.proc_per_node);
#else
	select_init_acc_device(my_device_type, devinfo.single_dev_choice);
#endif
#endif
	set_geom_glv(&geom_par);
	#pragma acc enter data copyin(fermions_parameters[0:alloc_info.NDiffFlavs])
	mem_alloc_core();
	mem_alloc_extended();
	mem_alloc_core_f();
	gl_stout_rho = act_params.stout_rho;
	gl_topo_rho = act_params.topo_rho;
	#pragma acc enter data copyin(gl_stout_rho)
	#pragma acc enter data copyin(gl_topo_rho)
	compute_nnp_and_nnm_openacc();
	#pragma acc enter data copyin(nnp_openacc)
	#pragma acc enter data copyin(nnm_openacc)
	init_all_u1_phases(backfield_parameters, fermions_parameters);
	#pragma acc update device(u1_back_phases[0:8*alloc_info.NDiffFlavs])
	if(inverter_tricks.useMixedPrecision){
		#pragma acc update device(u1_back_phases_f[0:8*alloc_info.NDiffFlavs])
	}
	initrand((unsigned long) (seed + devinfo.myrank_world));

	ferm_param *fp = &fermions_parameters[flav];
	const double m = fp->ferm_mass, m2 = m*m;
	if(0 == devinfo.myrank)
		printf("stag_eig_test: lattice %d %d %d %d, NRANKS_D3 %d, flavour %s m = %g, StoutSteps %d, HEX %d\n",
		       GL_N0, GL_N1, GL_N2, GL_N3, NRANKS_D3, fp->name, m, act_params.stout_steps, act_params.hex_smearing);

	// gauge field
	if(conf_file){
		int id = 0;
		if(read_conf_wrapper(conf_acc, conf_file, &id, use_ildg)){ fprintf(stderr, "cannot read %s\n", conf_file); test_exit(1); }
	}else generate_Conf_cold(conf_acc, eps);
	#pragma acc update device(conf_acc[0:8])
#ifdef MULTIDEVICE
	communicate_su3_borders(conf_acc, GAUGE_HALO);
#endif

	/* ---------------- 3. topological charge and loops ---------------- */
	if(0 == devinfo.myrank) printf("\n== topological charge ==\n");
	{
		const double plaq = calc_plaquette_soloopenacc(conf_acc, aux_conf_acc, local_sums);
		const double l11 = topo_imp_leaf_retrace_sum(conf_acc, 1, 1);
		check(fabs(l11 - 4.0*plaq) <= 1e-11*fabs(4.0*plaq), "sum of 1x1 leaves = 4 x plaquette sum (rel)",
		      fabs(l11 - 4.0*plaq)/fabs(4.0*plaq), 1e-11);
#if NRANKS_D3 == 1 || HALO_WIDTH >= 2
		const double rect = calc_rettangolo_soloopenacc(conf_acc, aux_conf_acc, local_sums);
		const double l12 = topo_imp_leaf_retrace_sum(conf_acc, 1, 2) + topo_imp_leaf_retrace_sum(conf_acc, 2, 1);
		check(fabs(l12 - 4.0*rect) <= 1e-11*fabs(4.0*rect), "sum of 1x2 + 2x1 leaves = 4 x rectangle sum (rel)",
		      fabs(l12 - 4.0*rect)/fabs(4.0*rect), 1e-11);
#endif
		set_su3_soa_to_zero(auxbis_conf_acc);
		const double q_old = compute_topological_charge(conf_acc, auxbis_conf_acc, topo_loc);
		topo_imp_set_traceless(0);
		const double q_np = topo_imp_charge(conf_acc, TOPO_DEF_CLOVER, NULL);
		topo_imp_set_traceless(1);
		check(fabs(q_np - q_old) <= 1e-10*(1.0 + fabs(q_old)), "clover Q (no traceless proj.) = compute_topological_charge",
		      fabs(q_np - q_old), 1e-10*(1.0 + fabs(q_old)));
		if(0 == devinfo.myrank) printf("  Q_old = %.12f   Q_clover(no proj) = %.12f\n", q_old, q_np);
		for(int d = 0; d < TOPO_NDEF; d++){
			if(!topo_def_available(d)) continue;
			double E;
			const double q = topo_imp_charge(conf_acc, d, &E);
			if(0 == devinfo.myrank) printf("  Q_%-6s = %+.12f   E = %.12f\n", topo_def_name(d), q, E);
		}
	}

	/* ---------------- 1. eigenvalues ---------------- */
	if(0 == devinfo.myrank) printf("\n== eigenvalues of A = -Deo Doe ==\n");
	su3_soa *uf = fermion_links(conf_acc);
	vec3_soa *vb = NULL;   // [0..nev-1] eigenvectors, then 4 work vectors
	const int nvb = nev + 4;
	if(posix_memalign((void **)&vb, ALIGN, nvb*sizeof(vec3_soa))){ fprintf(stderr, "allocation\n"); test_exit(1); }
	memset(vb, 0, nvb*sizeof(vec3_soa));
	#pragma acc enter data copyin(vb[0:nvb])
	vec3_soa *evecs = vb, *wa = &vb[nev], *wb = &vb[nev+1], *wc = &vb[nev+2], *wd = &vb[nev+3];

	stag_eig_params ep;
	stag_eig_default_params(&ep);
	ep.nev = nev; ep.nkr = nkr; ep.tol = tol; ep.poly_deg = deg; ep.verbosity = 2;
	double *lam = (double *) malloc(nev*sizeof(double)), *rsd = (double *) malloc(nev*sizeof(double));
	stag_eig_info info;
	const int st = stag_eig_lowest(uf, fp, &ep, lam, rsd, evecs, NULL, &info);
	check(st == 0, "stag_eig_lowest converged", (double) info.nconv, (double) nev);
	double rmax = 0.0;
	for(int i = 0; i < nev; i++) if(rsd[i] > rmax) rmax = rsd[i];
	check(rmax <= tol, "max residual ||A x - mu x||", rmax, tol);
	// orthonormality
	double orth = 0.0;
	for(int i = 0; i < nev; i++) for(int j = 0; j <= i; j++){
		const double v = cabs(stag_eig_dot(&evecs[i], &evecs[j]) - (i == j ? 1.0 : 0.0));
		if(v > orth) orth = v;
	}
	check(orth < 1e-10, "orthonormality of the eigenvectors", orth, 1e-10);
	if(0 == devinfo.myrank){
		printf("  lambda2 :");
		for(int i = 0; i < nev; i++) printf(" %.10e", lam[i]);
		printf("\n");
	}

	/* ---------------- dense reference (single rank, small lattice) ---------------- */
	const int N = 3*GL_SIZEH;
	double *ev_dense = NULL;
	if(NRANKS_D3 == 1 && N <= dense_max){
		if(0 == devinfo.myrank) printf("\n== dense check, N = %d ==\n", N);
		d_complex *H = (d_complex *) malloc((size_t) N*N*sizeof(d_complex));
		for(int k = 0; k < N; k++){
			memset(wa, 0, sizeof(vec3_soa));
			const int t = k/3, c = k%3;
			if(c == 0) wa->c0[t] = 1.0;
			if(c == 1) wa->c1[t] = 1.0;
			if(c == 2) wa->c2[t] = 1.0;
			#pragma acc update device(wa[0:1])
			stag_eig_apply_A(uf, fp, wb, wa, wc);
			#pragma acc update self(wb[0:1])
			for(int tt = 0; tt < GL_SIZEH; tt++){
				H[(3*tt+0)*N+k] = wb->c0[tt];
				H[(3*tt+1)*N+k] = wb->c1[tt];
				H[(3*tt+2)*N+k] = wb->c2[tt];
			}
		}
		double herm = 0.0;
		for(int i = 0; i < N; i++) for(int k = 0; k < N; k++){
			const double v = cabs(H[i*N+k] - conj(H[k*N+i]));
			if(v > herm) herm = v;
		}
		check(herm < 1e-13, "A is Hermitian", herm, 1e-13);
		const int N2 = 2*N;
		double *R = (double *) malloc((size_t) N2*N2*sizeof(double));
		double *Rv = (double *) malloc((size_t) N2*N2*sizeof(double));
		double *d = (double *) malloc(N2*sizeof(double));
		for(int i = 0; i < N; i++) for(int k = 0; k < N; k++){
			const double re = creal(H[i*N+k]), im = cimag(H[i*N+k]);
			R[i*N2+k] = re;       R[i*N2+N+k] = -im;
			R[(N+i)*N2+k] = im;   R[(N+i)*N2+N+k] = re;
		}
		stag_eig_jacobi(N2, R, d, Rv);
		qsort(d, N2, sizeof(double), cmp_double);
		ev_dense = (double *) malloc(N*sizeof(double));
		double pairdiff = 0.0;
		for(int i = 0; i < N; i++){
			ev_dense[i] = 0.5*(d[2*i] + d[2*i+1]);
			if(fabs(d[2*i] - d[2*i+1]) > pairdiff) pairdiff = fabs(d[2*i] - d[2*i+1]);
		}
		check(pairdiff < 1e-11, "real embedding: eigenvalues in pairs", pairdiff, 1e-11);
		double maxdev = 0.0;
		for(int i = 0; i < nev; i++){
			const double v = fabs(lam[i] - ev_dense[i]);
			if(v > maxdev) maxdev = v;
		}
		if(0 == devinfo.myrank){
			printf("  dense   :");
			for(int i = 0; i < nev; i++) printf(" %.10e", ev_dense[i]);
			printf("\n  dense min/max: %.6e / %.6e (a_max used %.6e)\n", ev_dense[0], ev_dense[N-1], info.a_max);
		}
		check(maxdev < 10.0*tol, "lowest eigenvalues: Lanczos vs dense (abs)", maxdev, 10.0*tol);
		check(info.a_max >= ev_dense[N-1], "a_max >= largest eigenvalue", info.a_max - ev_dense[N-1], 0.0);
		free(H); free(R); free(Rv); free(d);
	}

	/* ---------------- 2. traces ---------------- */
	if(ev_dense){
		if(0 == devinfo.myrank) printf("\n== traces, %d noise vectors ==\n", nsrc);
		double ex1 = 0.0, ex2 = 0.0;
		for(int i = 0; i < N; i++){
			const double g = 1.0/(m2 + ev_dense[i]);
			ex1 += 2.0*m*g;
			ex2 += 2.0*(m2 - ev_dense[i])*g*g;
		}
		inverter_package ip;
		setup_inverter_package_dp(&ip, uf, ferm_shiftmulti_acc, 1, kloc_r, kloc_h, kloc_s, kloc_p);
		if(inverter_tricks.useMixedPrecision){
			convert_double_to_float_su3_soa(uf, conf_acc_f);
			setup_inverter_package_sp(&ip, conf_acc_f, ferm_shiftmulti_acc_f, 1, kloc_r_f, kloc_h_f, kloc_s_f, kloc_p_f, aux1_f);
		}
		for(int defl = 0; defl < 2; defl++){
			double s1 = 0, q1 = 0, s2 = 0, q2 = 0;
			chiral_trace_sample cs;
			for(int s = 0; s < nsrc; s++){
				chiral_trace_sample_even(ip, fp, res, md_parameters.max_cg_iterations, evecs, lam,
				                         defl ? nev : 0, wa, wb, &cs);
				s1 += creal(cs.tr1); q1 += creal(cs.tr1)*creal(cs.tr1);
				s2 += creal(cs.tr2); q2 += creal(cs.tr2)*creal(cs.tr2);
			}
			const double m1 = s1/nsrc, e1 = sqrt((q1/nsrc - m1*m1)/(nsrc-1));
			const double mm2 = s2/nsrc, e2 = sqrt((q2/nsrc - mm2*mm2)/(nsrc-1));
			if(0 == devinfo.myrank){
				printf("  %s: Tr M^-1 = %.8f +- %.8f  (exact %.8f, sigma_1 = %.4f)\n", defl ? "deflated" : "plain   ",
				       m1, e1, ex1, e1*sqrt((double) nsrc));
				printf("  %s: Tr M^-2 = %.8f +- %.8f  (exact %.8f)\n", defl ? "deflated" : "plain   ", mm2, e2, ex2);
			}
			check(fabs(m1 - ex1) < 4.0*e1 + 1e-9*fabs(ex1), defl ? "deflated Tr M^-1 within 4 sigma" : "plain Tr M^-1 within 4 sigma",
			      fabs(m1 - ex1)/e1, 4.0);
			check(fabs(mm2 - ex2) < 4.0*e2 + 1e-9*fabs(ex2), defl ? "deflated Tr M^-2 within 4 sigma" : "plain Tr M^-2 within 4 sigma",
			      fabs(mm2 - ex2)/e2, 4.0);
		}
		// full-lattice noise with eo_inversion (the estimator of fermion_measures)
		{
			double s1 = 0, q1 = 0;
			vec3_soa *ne = wa, *no = wb, *xe = wc, *xo = wd;
			vec3_soa *pe = &evecs[0], *po = &evecs[1]; // parking (eigenvectors no longer needed)
			for(int s = 0; s < nsrc; s++){
				memset(ne, 0, sizeof(vec3_soa)); memset(no, 0, sizeof(vec3_soa));
				generate_vec3_soa_z2noise(ne);
				generate_vec3_soa_z2noise(no);
				#pragma acc update device(ne[0:1]) device(no[0:1])
				eo_inversion(ip, fp, res, md_parameters.max_cg_iterations, ne, no, xe, xo, pe, po);
				const double v = creal(stag_eig_dot(ne, xe) + stag_eig_dot(no, xo));
				s1 += v; q1 += v*v;
			}
			const double m1 = s1/nsrc, e1 = sqrt((q1/nsrc - m1*m1)/(nsrc-1));
			if(0 == devinfo.myrank) printf("  eo_inversion full noise: Tr M^-1 = %.8f +- %.8f (sigma_1 = %.4f)\n",
			                               m1, e1, e1*sqrt((double) nsrc));
			check(fabs(m1 - ex1) < 4.0*e1, "eo_inversion (fermion_measures) Tr M^-1 within 4 sigma", fabs(m1 - ex1)/e1, 4.0);
		}
	}

	/* ---------------- 4. gauge invariance ---------------- */
	if(NRANKS_D3 == 1){
		if(0 == devinfo.myrank) printf("\n== gauge invariance ==\n");
		double q0[TOPO_NDEF];
		for(int d = 0; d < TOPO_NDEF; d++) q0[d] = topo_imp_charge(conf_acc, d, NULL);
		#pragma acc update self(conf_acc[0:8])
		random_gauge_transform(conf_acc, (unsigned long) seed + 999);
		#pragma acc update device(conf_acc[0:8])
		for(int d = 0; d < TOPO_NDEF; d++){
			const double q = topo_imp_charge(conf_acc, d, NULL);
			char what[80];
			sprintf(what, "Q_%s gauge invariant", topo_def_name(d));
			check(fabs(q - q0[d]) < 1e-10*(1.0 + fabs(q0[d])), what, fabs(q - q0[d]), 1e-10*(1.0 + fabs(q0[d])));
		}
		uf = fermion_links(conf_acc);
		double *lam2 = (double *) malloc(nev*sizeof(double)), *rsd2 = (double *) malloc(nev*sizeof(double));
		ep.verbosity = 1;
		stag_eig_lowest(uf, fp, &ep, lam2, rsd2, NULL, NULL, &info);
		double maxdev = 0.0;
		for(int i = 0; i < nev; i++) if(fabs(lam2[i] - lam[i]) > maxdev) maxdev = fabs(lam2[i] - lam[i]);
		check(maxdev < 10.0*tol, "eigenvalues gauge invariant", maxdev, 10.0*tol);
		free(lam2); free(rsd2);
	}

	if(0 == devinfo.myrank){
		if(nfail == 0) printf("\nPASSED: 0 failure(s)\n");
		else printf("\nFAILED: %d failure(s)\n", nfail);
	}
	#pragma acc exit data delete(vb[0:nvb])
	free(vb); free(lam); free(rsd); free(ev_dense);
	stag_eig_free_workspace();
#ifdef MULTIDEVICE
	MPI_Finalize();
#endif
	return nfail ? 1 : 0;
}
