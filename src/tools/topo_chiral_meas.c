// Offline measurements for the chiral response of the topological susceptibility
// (light-quark mass derivative of chi_top from a single ensemble, with eigenvalue
// reweighting of the would-be zero modes). For each configuration:
//   - Wilson flow (adaptive RK3) and the topological charge with several
//     field-strength definitions at a list of flow times     -> <out>.flow
//   - the lowest eigenvalues lambda^2 of A = -Deo Doe on the links of the action,
//     per flavour, at least 2|nu| of them, nu = round(Q_ref)  -> <out>.eig
//   - stochastic estimates of Tr M^-1 and Tr M^-2 per flavour,
//     optionally deflated with the eigenvectors              -> <out>.trace
// See doc/topo_chiral_meas.md for definitions and the analysis
// (scripts/topo_chiral_analysis.py).

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <dirent.h>
#include <unistd.h>
#include <sys/stat.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>

#include "../Include/common_defines.h"
#include "../Include/debug.h"
#include "../Include/fermion_parameters.h"
#include "../Include/inverter_tricks.h"
#include "../Include/montecarlo_parameters.h"
#include "../Include/setting_file_parser.h"
#include "../Meas/chiral_trace.h"
#include "../Meas/topo_improved.h"
#include "../Meas/gauge_meas.h"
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
#define TCM_MAXFLAV 16

int conf_id_iter;
int verbosity_lv;

static void tcm_exit(int code)
{
#ifdef MULTIDEVICE
	if(code) MPI_Abort(MPI_COMM_WORLD, code);
	MPI_Finalize();
#endif
	exit(code);
}

static double walltime_now_s(void)
{
	struct timeval tv;
	gettimeofday(&tv, NULL);
	return (double)tv.tv_sec + 1.0e-6 * (double)tv.tv_usec;
}

/* Configuration list, as in tools/fermion_flow_meas.c */
typedef struct conf_entry_t { long long id; char *name; } conf_entry;

static long long parse_conf_id_from_name(const char *fname)
{
	const char *dot = strrchr(fname, '.');
	if(!dot || !dot[1]) return -1;
	char *endp = NULL;
	errno = 0;
	long long v = strtoll(dot + 1, &endp, 10);
	if(errno != 0 || endp == dot + 1 || (endp && *endp != '\0')) return -1;
	return v;
}

static int starts_with(const char *s, const char *prefix)
{
	if(!prefix || !*prefix) return 1;
	return strncmp(s, prefix, strlen(prefix)) == 0;
}

static char *path_join2(const char *dir, const char *name)
{
	if(!dir || !*dir || strcmp(dir, ".") == 0) return strdup(name);
	const size_t dl = strlen(dir);
	const size_t nl = strlen(name);
	const int need_slash = (dl > 0 && dir[dl - 1] != '/');
	const size_t out_len = dl + (need_slash ? 1 : 0) + nl + 1;
	char *out = (char *)malloc(out_len);
	if(!out) return NULL;
	if(need_slash) snprintf(out, out_len, "%s/%s", dir, name);
	else           snprintf(out, out_len, "%s%s",  dir, name);
	return out;
}

static int path_is_regular_file(const char *path)
{
	struct stat st;
	if(stat(path, &st) != 0) return 0;
	return S_ISREG(st.st_mode);
}

static int path_is_dir(const char *path)
{
	struct stat st;
	if(stat(path, &st) != 0) return 0;
	return S_ISDIR(st.st_mode);
}

static int cmp_conf_entry_by_id(const void *a, const void *b)
{
	const conf_entry *A = (const conf_entry *)a;
	const conf_entry *B = (const conf_entry *)b;
	if(A->id < B->id) return -1;
	if(A->id > B->id) return  1;
	return strcmp(A->name, B->name);
}

static void free_conf_list(conf_entry *list, int n)
{
	if(!list) return;
	for(int i = 0; i < n; i++) free(list[i].name);
	free(list);
}

static int list_confs_in_dir(const char *dirpath, const char *prefix,
                             conf_entry **out_list, int *out_n)
{
	*out_list = NULL; *out_n = 0;
	DIR *dir = opendir(dirpath);
	if(!dir) return 1;
	int cap = 128, n = 0;
	conf_entry *list = (conf_entry *)calloc((size_t)cap, sizeof(*list));
	if(!list) { closedir(dir); return 1; }
	struct dirent *de = NULL;
	while((de = readdir(dir)) != NULL) {
		const char *name = de->d_name;
		if(name[0] == '.') continue;
		if(!starts_with(name, prefix)) continue;
		if(de->d_type != DT_REG && de->d_type != DT_LNK && de->d_type != DT_UNKNOWN) continue;
		char *fullpath = path_join2(dirpath, name);
		if(!fullpath) { free_conf_list(list, n); closedir(dir); return 1; }
		if(!path_is_regular_file(fullpath)) { free(fullpath); continue; }
		long long id = parse_conf_id_from_name(name);
		if(id < 0) { free(fullpath); continue; }
		if(n == cap) {
			cap *= 2;
			conf_entry *tmp = (conf_entry *)realloc(list, (size_t)cap * sizeof(*list));
			if(!tmp) { free(fullpath); free_conf_list(list, n); closedir(dir); return 1; }
			list = tmp;
		}
		list[n].id = id; list[n].name = fullpath; n++;
	}
	closedir(dir);
	if(n == 0) { free(list); list = NULL; }
	else qsort(list, (size_t)n, sizeof(*list), cmp_conf_entry_by_id);
	*out_list = list; *out_n = n;
	return 0;
}

// file, directory, or [dir/]prefix
static int build_conf_list(const char *what, conf_entry **list, int *nlist)
{
	*list = NULL; *nlist = 0;
	if(path_is_regular_file(what)) {
		*list = (conf_entry *)calloc(1, sizeof(conf_entry));
		if(!*list) return 1;
		(*list)[0].name = strdup(what);
		(*list)[0].id = parse_conf_id_from_name(what);
		*nlist = 1;
		return 0;
	}
	if(path_is_dir(what)) return list_confs_in_dir(what, "", list, nlist);

	const char *slash = strrchr(what, '/');
	if(!slash) return list_confs_in_dir(".", what, list, nlist);
	const size_t dir_len = (size_t)(slash - what);
	char *dir_buf = (char *)malloc(dir_len + 1);
	if(!dir_buf) return 1;
	memcpy(dir_buf, what, dir_len);
	dir_buf[dir_len] = '\0';
	int ret = list_confs_in_dir(dir_len == 0 ? "/" : dir_buf, slash + 1, list, nlist);
	free(dir_buf);
	return ret;
}

/* Options */
typedef struct tcm_opts_t {
	const char *setfile;
	const char *conf_what;
	double random_eps;     // >= 0: random configuration instead of files
	int use_ildg;
	int conf_stride;
	long long conf_first, conf_last;

	double flow_tmax, flow_every, flow_dt0, flow_delta, flow_dtmax;
	int qdef_on[TOPO_NDEF];
	int qref;
	double qref_t;

	int nev, nev_q, nev_max;
	int eig_flav[TCM_MAXFLAV];
	double eig_tol, eig_amin, eig_amax;
	int eig_nkr, eig_deg, eig_degmax, eig_restarts;

	int nsrc;
	int trace_flav[TCM_MAXFLAV];
	int deflate;
	double res;
	int max_cg;
	long seed;

	const char *topo_potential; // multicanonical runs: potential file (default TopoPath of the input)

	const char *out;
	int append;
	double max_time;
	int verbosity;
} tcm_opts;

static void print_usage(const char *prog)
{
	fprintf(stderr,
		"USAGE:\n"
		"  %s <input.set> (--conf <file|dir|prefix> | --random-conf <eps>) [options]\n"
		"\n"
		"Gauge field:\n"
		"  --conf <what>          conf file, directory, or [dir/]prefix (files named prefix.<id>)\n"
		"  --random-conf <eps>    one random configuration generate_Conf_cold(eps), conf_id 0 (tests)\n"
		"  --ildg <0|1>           file format (default UseILDG of the input file)\n"
		"  --conf-stride <N>      every N-th conf of the sorted list (default 1)\n"
		"  --conf-first <id>, --conf-last <id>   range of conf ids\n"
		"Flow and topological charge:\n"
		"  --flow-tmax <t>        flow time of the last measurement; 0 = unflowed field only (default 0)\n"
		"  --flow-every <dt>      measurement spacing (default flow-tmax); t = 0 is always measured\n"
		"  --flow-dt0 <dt>        first step of the adaptive RK3 integrator (default 0.01)\n"
		"  --flow-delta <d>       local error tolerance (default 1e-6)\n"
		"  --flow-dtmax <dt>      largest step (default 0.1)\n"
		"  --qdefs <list>         comma separated, among clover,imp2,imp3 (default clover,imp2 when available)\n"
		"  --qref <def>           definition for nu = round(Q) (default imp2 if measured, else clover)\n"
		"  --qref-t <t>           flow time for nu (default flow-tmax; the closest measured time is used)\n"
		"Eigenvalues of A = -Deo Doe (would-be zero modes):\n"
		"  --nev <N>              eigenvalues per flavour at least (default 0: none)\n"
		"  --nev-q <k>            at least 2|nu| + k eigenvalues (default: off)\n"
		"  --nev-max <N>          upper bound (default 200)\n"
		"  --eig-flavours <list>  flavour indices, comma separated (default all)\n"
		"  --eig-tol <t>          residual ||A x - lambda2 x|| (default 1e-9)\n"
		"  --eig-nkr <N>          Krylov space size (default max(2 nev + 16, nev + 32))\n"
		"  --eig-deg <d>          Chebyshev degree (default automatic), --eig-degmax <d> (default 4000)\n"
		"  --eig-amin <a>, --eig-amax <a>   Chebyshev window (default automatic)\n"
		"  --eig-restarts <N>     maximum restarts (default 500)\n"
		"Traces Tr M^-1, Tr M^-2:\n"
		"  --nsrc <N>             Z2 noise vectors (even sites) per flavour (default 0: none)\n"
		"  --trace-flavours <list>  flavour indices (default all)\n"
		"  --deflate              project out the eigenvectors and add the low modes exactly\n"
		"  --res <r>              CG residue (default residue_metro of the input file)\n"
		"  --maxcg <N>            max CG iterations (default MaxCGIterations of the input file)\n"
		"  --seed <S>             RNG seed, rank r uses S+r (default Seed of the input file)\n"
		"Multicanonical ensembles (TopoAct 1 in the input file):\n"
		"  --topo-potential <f>   bias potential file (default TopoPath of the input file); Q_mc and V(Q_mc)\n"
		"                         of every configuration go to <prefix>.bias, for the reweighting with exp(+V)\n"
		"Output and control:\n"
		"  --out <prefix>         <prefix>.flow, <prefix>.eig, <prefix>.trace, <prefix>.done (default topo_chiral)\n"
		"  --append               append to existing files and skip the conf ids listed in <prefix>.done\n"
		"  --max-time <s>         do not start a configuration that would end after s seconds\n"
		"  -v <lvl>               verbosity (default VerbosityLv of the input file)\n",
		prog);
}

static int parse_int_list(const char *s, int *flags, int n)
{
	for(int i = 0; i < n; i++) flags[i] = 0;
	char *buf = strdup(s), *save = NULL;
	for(char *tok = strtok_r(buf, ",", &save); tok; tok = strtok_r(NULL, ",", &save)){
		const int k = atoi(tok);
		if(k < 0 || k >= n){ free(buf); return 1; }
		flags[k] = 1;
	}
	free(buf);
	return 0;
}

static int parse_options(int argc, char **argv, tcm_opts *o)
{
	memset(o, 0, sizeof(*o));
	o->random_eps = -1.0;
	o->use_ildg = -1;
	o->conf_stride = 1;
	o->conf_first = -1; o->conf_last = -1;
	o->flow_dt0 = 0.01; o->flow_delta = 1e-6; o->flow_dtmax = 0.1;
	o->qdef_on[TOPO_DEF_CLOVER] = 1;
	o->qdef_on[TOPO_DEF_IMP2] = topo_def_available(TOPO_DEF_IMP2);
	o->qref = -1;
	o->qref_t = -1.0;
	o->nev_q = -1;
	o->nev_max = 200;
	for(int f = 0; f < TCM_MAXFLAV; f++) o->eig_flav[f] = o->trace_flav[f] = 1;
	o->eig_tol = 1e-9;
	o->eig_degmax = 4000;
	o->eig_restarts = 500;
	o->res = -1.0;
	o->max_cg = -1;
	o->seed = -1;
	o->out = "topo_chiral";
	o->verbosity = -1;

	if(argc < 2) return 1;
	o->setfile = argv[1];
	for(int i = 2; i < argc; i++){
#define NEED(n) if(i + (n) >= argc){ fprintf(stderr, "Missing argument for %s\n", argv[i]); return 1; }
		if(!strcmp(argv[i], "--conf"))               { NEED(1); o->conf_what = argv[++i]; }
		else if(!strcmp(argv[i], "--random-conf"))   { NEED(1); o->random_eps = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--ildg"))          { NEED(1); o->use_ildg = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--conf-stride"))   { NEED(1); o->conf_stride = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--conf-first"))    { NEED(1); o->conf_first = atoll(argv[++i]); }
		else if(!strcmp(argv[i], "--conf-last"))     { NEED(1); o->conf_last = atoll(argv[++i]); }
		else if(!strcmp(argv[i], "--flow-tmax"))     { NEED(1); o->flow_tmax = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--flow-every"))    { NEED(1); o->flow_every = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--flow-dt0"))      { NEED(1); o->flow_dt0 = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--flow-delta"))    { NEED(1); o->flow_delta = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--flow-dtmax"))    { NEED(1); o->flow_dtmax = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--qdefs"))         { NEED(1); i++;
			for(int d = 0; d < TOPO_NDEF; d++) o->qdef_on[d] = 0;
			char *buf = strdup(argv[i]), *save = NULL;
			for(char *tok = strtok_r(buf, ",", &save); tok; tok = strtok_r(NULL, ",", &save)){
				const int d = topo_def_from_name(tok);
				if(d < 0){ fprintf(stderr, "Unknown charge definition %s\n", tok); free(buf); return 1; }
				o->qdef_on[d] = 1;
			}
			free(buf); }
		else if(!strcmp(argv[i], "--qref"))          { NEED(1); o->qref = topo_def_from_name(argv[++i]);
			if(o->qref < 0){ fprintf(stderr, "Unknown charge definition %s\n", argv[i]); return 1; } }
		else if(!strcmp(argv[i], "--qref-t"))        { NEED(1); o->qref_t = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--nev"))           { NEED(1); o->nev = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--nev-q"))         { NEED(1); o->nev_q = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--nev-max"))       { NEED(1); o->nev_max = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-flavours"))  { NEED(1); if(parse_int_list(argv[++i], o->eig_flav, TCM_MAXFLAV)) return 1; }
		else if(!strcmp(argv[i], "--eig-tol"))       { NEED(1); o->eig_tol = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-nkr"))       { NEED(1); o->eig_nkr = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-deg"))       { NEED(1); o->eig_deg = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-degmax"))    { NEED(1); o->eig_degmax = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-amin"))      { NEED(1); o->eig_amin = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-amax"))      { NEED(1); o->eig_amax = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--eig-restarts"))  { NEED(1); o->eig_restarts = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--nsrc"))          { NEED(1); o->nsrc = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--trace-flavours")){ NEED(1); if(parse_int_list(argv[++i], o->trace_flav, TCM_MAXFLAV)) return 1; }
		else if(!strcmp(argv[i], "--deflate"))       { o->deflate = 1; }
		else if(!strcmp(argv[i], "--res"))           { NEED(1); o->res = atof(argv[++i]); }
		else if(!strcmp(argv[i], "--maxcg"))         { NEED(1); o->max_cg = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "--seed"))          { NEED(1); o->seed = atol(argv[++i]); }
		else if(!strcmp(argv[i], "--topo-potential")){ NEED(1); o->topo_potential = argv[++i]; }
		else if(!strcmp(argv[i], "--out"))           { NEED(1); o->out = argv[++i]; }
		else if(!strcmp(argv[i], "--append"))        { o->append = 1; }
		else if(!strcmp(argv[i], "--max-time"))      { NEED(1); o->max_time = atof(argv[++i]); }
		else if(!strcmp(argv[i], "-v"))              { NEED(1); o->verbosity = atoi(argv[++i]); }
		else if(!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) return 1;
		else { fprintf(stderr, "Unknown option: %s\n", argv[i]); return 1; }
#undef NEED
	}
	if(!o->conf_what && o->random_eps < 0.0){
		fprintf(stderr, "ERROR: one of --conf, --random-conf is required.\n");
		return 1;
	}
	if(o->flow_tmax < 0.0 || o->flow_every < 0.0 || o->conf_stride <= 0 || o->nsrc < 0 || o->nev < 0){
		fprintf(stderr, "ERROR: invalid negative parameter.\n");
		return 1;
	}
	if(o->flow_tmax > 0.0 && o->flow_every == 0.0) o->flow_every = o->flow_tmax;
	if(o->qref < 0) o->qref = o->qdef_on[TOPO_DEF_IMP2] ? TOPO_DEF_IMP2 : TOPO_DEF_CLOVER;
	o->qdef_on[o->qref] = 1;
	if(o->qref_t < 0.0) o->qref_t = o->flow_tmax;
	for(int d = 0; d < TOPO_NDEF; d++) if(o->qdef_on[d] && !topo_def_available(d)){
		fprintf(stderr, "ERROR: charge definition %s reaches %d sites, more than the gauge halo of this build (%d).\n",
		        topo_def_name(d), topo_def_extent(d), D3_HALO);
		return 1;
	}
	if(o->deflate && o->nev <= 0 && o->nev_q < 0){
		fprintf(stderr, "ERROR: --deflate needs eigenvectors (--nev or --nev-q).\n");
		return 1;
	}
	return 0;
}

/* Flow measurements */
typedef struct flow_row_t { double t, plaq, E; double q[TOPO_NDEF]; } flow_row;
typedef struct flow_ctx_t { const tcm_opts *o; flow_row *rows; int nrows; } flow_ctx;

static void measure_flow_point(flow_ctx *c, double t)
{
#ifdef MULTIDEVICE
	communicate_su3_borders(conf_acc, GAUGE_HALO);
#endif
	flow_row *r = &c->rows[c->nrows];
	r->t = t;
	r->plaq = calc_plaquette_soloopenacc(conf_acc, aux_conf_acc, local_sums)/GL_SIZE/6.0/3.0;
	r->E = NAN;
	for(int d = 0; d < TOPO_NDEF; d++){
		r->q[d] = NAN;
		if(!c->o->qdef_on[d]) continue;
		double E;
		r->q[d] = topo_imp_charge(conf_acc, d, (d == TOPO_DEF_CLOVER) ? &E : NULL);
		if(d == TOPO_DEF_CLOVER) r->E = E;
	}
	if(r->E != r->E) topo_imp_charge(conf_acc, TOPO_DEF_CLOVER, &r->E);
	if(0 == devinfo.myrank && verbosity_lv > 1){
		printf("  flow t = %9.5f  plaq = %.12f  t^2 E = %.8f", t, r->plaq, t*t*r->E);
		for(int d = 0; d < TOPO_NDEF; d++) if(c->o->qdef_on[d]) printf("  Q_%s = %+.6f", topo_def_name(d), r->q[d]);
		printf("\n");
	}
	c->nrows++;
}

static void flow_cb(int meas_idx, double t, void *user)
{
	(void) meas_idx;
	measure_flow_point((flow_ctx *) user, t);
}

/* Multicanonical bias of the HMC (topological_action.c): V(Q) on the grid x_i = -Barrier + i Width of the
   potential file, linear interpolation inside, constant outside. Q_mc is the clover charge (no traceless
   projection, as compute_topological_charge) after TopoStoutSteps stout steps with TopoRho of the thin links. */
typedef struct topo_bias_t { int n; double x0, dx; double *v; } topo_bias;

static int topo_bias_load(const char *path, topo_bias *b)
{
	FILE *fp = fopen(path, "r");
	if(!fp) return 1;
	int cap = 256;
	double x, v, *xs = (double *) malloc(cap*sizeof(double));
	b->v = (double *) malloc(cap*sizeof(double));
	b->n = 0;
	while(fscanf(fp, "%lf %lf", &x, &v) == 2){
		if(b->n == cap){
			cap *= 2;
			xs = (double *) realloc(xs, cap*sizeof(double));
			b->v = (double *) realloc(b->v, cap*sizeof(double));
		}
		xs[b->n] = x; b->v[b->n] = v; b->n++;
	}
	fclose(fp);
	int bad = (b->n < 2);
	if(!bad){
		b->x0 = xs[0];
		b->dx = (xs[b->n-1] - xs[0])/(b->n - 1);
		for(int i = 0; i < b->n; i++) if(fabs(xs[i] - (b->x0 + i*b->dx)) > 1e-6*b->dx) bad = 1;
		if(fabs(b->x0 + act_params.barrier) > 1e-6 || fabs(b->dx - act_params.width) > 1e-6*act_params.width) bad = 1;
	}
	free(xs);
	return bad ? 2 : 0;
}

static double topo_bias_value(const topo_bias *b, double q)
{
	const int i = (int) floor((q - b->x0)/b->dx);
	if(i < 0) return b->v[0];
	if(i >= b->n - 1) return b->v[b->n - 1];
	const double x0 = b->x0 + i*b->dx;
	return b->v[i] + (b->v[i+1] - b->v[i])*(q - x0)/b->dx;
}

static double topo_bias_charge(su3_soa *u)
{
	su3_soa *ut = u;
	if(act_params.topo_stout_steps > 0){
		stout_wrapper(u, gstout_conf_acc_arr, 1);
		ut = &gstout_conf_acc_arr[8*(act_params.topo_stout_steps-1)];
	}
	return compute_topological_charge(ut, auxbis_conf_acc, topo_loc);
}

static void write_common_header(FILE *fp, const char *kind, const tcm_opts *o, int nlist,
                                long seed, double res, int max_cg)
{
	fprintf(fp, "# topo_chiral_meas (OpenStaPLE): %s\n", kind);
	fprintf(fp, "# lattice (x y z t) = %d %d %d %d   map (x y z t -> d) = %d %d %d %d   NRANKS_D3 = %d   GL_SIZE = %d\n",
	        geom_par.gnx, geom_par.gny, geom_par.gnz, geom_par.gnt,
	        geom_par.xmap, geom_par.ymap, geom_par.zmap, geom_par.tmap, NRANKS_D3, GL_SIZE);
	fprintf(fp, "# gauge action %s  beta %.10g\n",
	        (ACTION_TYPE == TLSM) ? "TLSM" : (ACTION_TYPE == WILSON) ? "WILSON" : "DBW2", act_params.beta);
	fprintf(fp, "# fermion links: StoutSteps %d StoutRho %.10g HexSmearing %d HexRho %.10g %.10g %.10g\n",
	        act_params.stout_steps, act_params.stout_rho, act_params.hex_smearing,
	        act_params.hex_rho1, act_params.hex_rho2, act_params.hex_rho3);
	for(int f = 0; f < alloc_info.NDiffFlavs; f++)
		fprintf(fp, "# flavour %d: name %s mass %.12g degeneracy %d charge %g MuOverPiT %g\n",
		        f, fermions_parameters[f].name, fermions_parameters[f].ferm_mass,
		        fermions_parameters[f].degeneracy, fermions_parameters[f].ferm_charge,
		        fermions_parameters[f].ferm_im_chem_pot);
	if(o->conf_what) fprintf(fp, "# gauge field: %s (%d files, stride %d, ildg %d)\n", o->conf_what, nlist, o->conf_stride, o->use_ildg);
	else fprintf(fp, "# gauge field: random, generate_Conf_cold eps = %g\n", o->random_eps);
	fprintf(fp, "# flow: Wilson flow, adaptive RK3 (gradflow_wilson_RKstep_adaptive), dt0 %.6g delta %.3g dt_max %.6g,"
	            " measurements every %.10g up to %.10g\n", o->flow_dt0, o->flow_delta, o->flow_dtmax, o->flow_every, o->flow_tmax);
	fprintf(fp, "# nu = round(Q_%s) at flow time %.10g (closest measured)\n", topo_def_name(o->qref), o->qref_t);
	fprintf(fp, "# eig: nev %d nev_q %d nev_max %d tol %.3g  (eigenvalues lambda2 of A = -Deo Doe, D massless, links of the action)\n",
	        o->nev, o->nev_q, o->nev_max, o->eig_tol);
	fprintf(fp, "# trace: nsrc %d deflate %d res %.3g max_cg %d seed %ld (+rank), Z2 noise on the even sites\n",
	        o->nsrc, o->deflate, res, max_cg, seed);
}

static int read_done_list(const char *fname, long long **ids)
{
	*ids = NULL;
	FILE *fp = fopen(fname, "r");
	if(!fp) return 0;
	int n = 0, cap = 0;
	long long v;
	while(fscanf(fp, "%lld", &v) == 1){
		if(n == cap){ cap = cap ? 2*cap : 256; *ids = (long long *) realloc(*ids, cap*sizeof(long long)); }
		(*ids)[n++] = v;
	}
	fclose(fp);
	return n;
}

static FILE *open_out(const char *prefix, const char *ext, int append, int *was_empty)
{
	char name[1024];
	snprintf(name, sizeof(name), "%s.%s", prefix, ext);
	*was_empty = 1;
	if(append){
		struct stat st;
		if(stat(name, &st) == 0 && st.st_size > 0) *was_empty = 0;
	}
	FILE *fp = fopen(name, append ? "a" : "w");
	if(!fp){
		fprintf(stderr, "ERROR: cannot open %s: %s\n", name, strerror(errno));
		tcm_exit(2);
	}
	return fp;
}

int main(int argc, char **argv)
{
	tcm_opts o;
	const double t_prog_start = walltime_now_s();

#ifdef MULTIDEVICE
	pre_init_multidev1D(&devinfo);
#else
	devinfo.myrank = 0;
	devinfo.nranks = 1;
	devinfo.myrank_world = 0;
	devinfo.replica_idx = 0;
#endif

	if(parse_options(argc, argv, &o)){
		if(0 == devinfo.myrank_world) print_usage(argv[0]);
		tcm_exit(1);
	}

	if(set_global_vars_and_fermions_from_input_file(o.setfile)){
		if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: failed reading %s\n", o.setfile);
		tcm_exit(1);
	}
#ifdef MULTIDEVICE
	init_multidev1D(&devinfo);
#endif
	verbosity_lv = (o.verbosity >= 0) ? o.verbosity : debug_settings.input_vbl;

	if(geom_par.gnx == 0 || geom_par.gny == 0 || geom_par.gnz == 0 || geom_par.gnt == 0){
		if(0 == devinfo.myrank_world)
			fprintf(stderr, "WARNING: geometry not in input file, using compile-time sizes and default mapping.\n");
		geom_par.gnx = GL_N0; geom_par.gny = GL_N1;
		geom_par.gnz = GL_N2; geom_par.gnt = GL_N3;
		geom_par.xmap = 0; geom_par.ymap = 1;
		geom_par.zmap = 2; geom_par.tmap = 3;
	}

	if(o.use_ildg < 0) o.use_ildg = debug_settings.use_ildg;
	const long seed = (o.seed >= 0) ? o.seed : (long) mc_params.seed;
	const double res = (o.res > 0.0) ? o.res : md_parameters.residue_metro;
	const int max_cg = (o.max_cg > 0) ? o.max_cg : md_parameters.max_cg_iterations;
	const int nflav = alloc_info.NDiffFlavs;
	if(nflav <= 0 || nflav > TCM_MAXFLAV){
		if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: need 1..%d flavours in the input file.\n", TCM_MAXFLAV);
		tcm_exit(1);
	}
	for(int f = 0; f < nflav; f++) if(fermions_parameters[f].ferm_mass <= 0.0){
		if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: flavour %d has mass <= 0.\n", f);
		tcm_exit(1);
	}
	const int do_eig = (o.nev > 0 || o.nev_q >= 0);
	const int do_trace = (o.nsrc > 0);

#ifndef __GNUC__
	acc_device_t my_device_type = acc_device_nvidia;
#ifdef MULTIDEVICE
	select_init_acc_device(my_device_type,
	                       (devinfo.single_dev_choice + devinfo.myrank_world) % devinfo.proc_per_node);
#else
	select_init_acc_device(my_device_type, devinfo.single_dev_choice);
#endif
#endif

	set_geom_glv(&geom_par);

	// fermion sector as in main.c, without the rational approximations (as fermion_flow_meas)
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
	#pragma acc update device(mag_obs_re[0:8*alloc_info.NDiffFlavs])
	#pragma acc update device(mag_obs_im[0:8*alloc_info.NDiffFlavs])
	if(inverter_tricks.useMixedPrecision){
		#pragma acc update device(u1_back_phases_f[0:8*alloc_info.NDiffFlavs])
	}

	initrand((unsigned long) (seed + devinfo.myrank_world));

	topo_bias bias = {0, 0.0, 0.0, NULL};
	const int do_bias = (act_params.topo_action == 1);
	if(do_bias){
		const char *path = o.topo_potential ? o.topo_potential : act_params.topo_file_path;
		const int rc = topo_bias_load(path, &bias);
		if(rc){
			if(0 == devinfo.myrank_world)
				fprintf(stderr, "ERROR: %s potential file %s (needs x = -Barrier + i Width, Barrier %g, Width %g)\n",
				        rc == 1 ? "cannot open" : "unexpected grid in", path, act_params.barrier, act_params.width);
			tcm_exit(1);
		}
		if(0 == devinfo.myrank_world)
			printf("multicanonical input (TopoAct 1): potential %s, %d points, Q_mc after %d stout steps rho %g\n",
			       path, bias.n, act_params.topo_stout_steps, act_params.topo_rho);
	}

	// flavours with the same U(1) phases have the same operator A (it does not depend on the mass)
	int phase_class[TCM_MAXFLAV];
	for(int f = 0; f < nflav; f++){
		phase_class[f] = f;
		for(int g = 0; g < f; g++)
			if(!memcmp(fermions_parameters[f].phases, fermions_parameters[g].phases, 8*sizeof(double_soa))){
				phase_class[f] = phase_class[g];
				break;
			}
	}

	// conf list
	conf_entry *list = NULL;
	int nlist = 1;
	if(o.conf_what){
		if(build_conf_list(o.conf_what, &list, &nlist) || nlist == 0){
			if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: no conf files found for %s\n", o.conf_what);
			tcm_exit(2);
		}
	}
	long long *done_ids = NULL;
	int n_done_ids = 0;
	if(o.append){
		char name[1024];
		snprintf(name, sizeof(name), "%s.done", o.out);
		n_done_ids = read_done_list(name, &done_ids);
	}

	// work space
	gradflow_workspace ws;
	su3_soa *conf_backup = NULL;
	if(o.flow_tmax > 0.0){
		if(gradflow_ws_alloc(&ws)){
			if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: gradient flow workspace allocation failed.\n");
			tcm_exit(2);
		}
		if(posix_memalign((void **)&conf_backup, ALIGN, 8*sizeof(su3_soa))) tcm_exit(2);
		#pragma acc enter data create(conf_backup[0:8])
	}
	const int nmeas_flow = (o.flow_tmax > 0.0) ? (int) llround(o.flow_tmax/o.flow_every) : 0;
	if(o.flow_tmax > 0.0 && fabs(nmeas_flow*o.flow_every - o.flow_tmax) > 1e-9*o.flow_tmax){
		if(0 == devinfo.myrank_world) fprintf(stderr, "ERROR: flow-tmax must be a multiple of flow-every.\n");
		tcm_exit(1);
	}
	flow_row *rows = (flow_row *) malloc((nmeas_flow + 1)*sizeof(flow_row));

	const int nev_cap = (o.nev_max > 0) ? o.nev_max : 200;
	vec3_soa *evecs = NULL, *tw = NULL;   // eigenvectors (deflation only); trace work vectors eta, chi
	int evecs_class = -1, evecs_n = 0;
	if(do_eig && o.deflate){
		if(posix_memalign((void **)&evecs, ALIGN, nev_cap*sizeof(vec3_soa))) tcm_exit(2);
		#pragma acc enter data create(evecs[0:nev_cap])
	}
	if(do_trace){
		if(posix_memalign((void **)&tw, ALIGN, 2*sizeof(vec3_soa))) tcm_exit(2);
		memset(tw, 0, 2*sizeof(vec3_soa));
		#pragma acc enter data copyin(tw[0:2])
	}
	double *lam = (double *) malloc(TCM_MAXFLAV*nev_cap*sizeof(double));
	double *lres = (double *) malloc(TCM_MAXFLAV*nev_cap*sizeof(double));
	int lam_n[TCM_MAXFLAV];
	double amin_cache[TCM_MAXFLAV];
	for(int f = 0; f < TCM_MAXFLAV; f++) amin_cache[f] = 0.0;

	stag_eig_params ep;
	stag_eig_default_params(&ep);
	ep.tol = o.eig_tol;
	ep.nkr = o.eig_nkr;
	ep.poly_deg = o.eig_deg;
	ep.poly_deg_max = o.eig_degmax;
	ep.a_min = o.eig_amin;
	ep.a_max = o.eig_amax;
	ep.max_restarts = o.eig_restarts;
	ep.verbosity = (verbosity_lv > 2) ? 2 : 1;

	// output files
	FILE *fflow = NULL, *feig = NULL, *ftr = NULL, *fdone = NULL, *fbias = NULL;
	if(0 == devinfo.myrank){
		int empty;
		fflow = open_out(o.out, "flow", o.append, &empty);
		if(empty){
			write_common_header(fflow, "flowed plaquette, action density and topological charge", &o, nlist, seed, res, max_cg);
			fprintf(fflow, "# plaq = Re Tr U_P/(3 x 6 GL_SIZE); E = clover action density (lattice units); Q_<def> = topological charge\n");
			fprintf(fflow, "#conf_id t plaq E");
			for(int d = 0; d < TOPO_NDEF; d++) if(o.qdef_on[d]) fprintf(fflow, " Q_%s", topo_def_name(d));
			fprintf(fflow, "\n");
			fflush(fflow);
		}
		if(do_eig){
			feig = open_out(o.out, "eig", o.append, &empty);
			if(empty){
				write_common_header(feig, "lowest eigenvalues of A = -Deo Doe", &o, nlist, seed, res, max_cg);
				fprintf(feig, "# the massless staggered operator has eigenvalues +- i lambda; lambda2 = lambda^2; resid = ||A x - lambda2 x||\n");
				fprintf(feig, "#conf_id flav mass nu nev j lambda2 resid\n");
				fflush(feig);
			}
		}
		if(do_trace){
			ftr = open_out(o.out, "trace", o.append, &empty);
			if(empty){
				write_common_header(ftr, "stochastic traces of M^-1 and M^-2", &o, nlist, seed, res, max_cg);
				fprintf(ftr, "# Tr1 = estimate of Tr M^-1, Tr2 = estimate of Tr M^-2 over the whole lattice (colour included,\n");
				fprintf(ftr, "# no degeneracy or rooting factor, not divided by the volume), M = D + m on the links of the action.\n");
				fprintf(ftr, "# With ndefl > 0, Tr1low/Tr2low are the exact contributions of the ndefl lowest modes, included in Tr1/Tr2.\n");
				fprintf(ftr, "#conf_id flav mass src ndefl ReTr1 ImTr1 ReTr2 ImTr2 Tr1low Tr2low cg_iters\n");
				fflush(ftr);
			}
		}
		if(do_bias){
			fbias = open_out(o.out, "bias", o.append, &empty);
			if(empty){
				write_common_header(fbias, "multicanonical bias of the generation", &o, nlist, seed, res, max_cg);
				fprintf(fbias, "# Q_mc = clover charge after %d stout steps (rho %g) of the thin links; V = bias potential"
				               " (%s); reweight with exp(+V)\n", act_params.topo_stout_steps, act_params.topo_rho,
				        o.topo_potential ? o.topo_potential : act_params.topo_file_path);
				fprintf(fbias, "#conf_id Q_mc V\n");
				fflush(fbias);
			}
		}
		char name[1024];
		snprintf(name, sizeof(name), "%s.done", o.out);
		fdone = fopen(name, o.append ? "a" : "w");
		printf("topo_chiral_meas: %d configuration(s), %d flavour(s), flow up to t = %g (%d measurements),"
		       " eigenvalues %s, %d noise vectors%s\n",
		       nlist, nflav, o.flow_tmax, nmeas_flow, do_eig ? "on" : "off", o.nsrc, o.deflate ? " (deflated)" : "");
		for(int f = 0; f < nflav; f++)
			printf("  flavour %d (%s): m = %g, operator class %d\n", f, fermions_parameters[f].name,
			       fermions_parameters[f].ferm_mass, phase_class[f]);
	}

	int processed = 0;
	double t_conf_max = 0.0;
	for(int ic = 0; ic < nlist; ic += o.conf_stride){
		long long conf_id = 0;
		if(o.conf_what){
			conf_id = list[ic].id;
			if(o.conf_first >= 0 && conf_id < o.conf_first) continue;
			if(o.conf_last >= 0 && conf_id > o.conf_last) continue;
			int skip = 0;
			for(int k = 0; k < n_done_ids; k++) if(done_ids[k] == conf_id){ skip = 1; break; }
			if(skip) continue;
		}
		if(o.max_time > 0.0 && processed > 0 &&
		   walltime_now_s() - t_prog_start + 1.3*t_conf_max > o.max_time){
			if(0 == devinfo.myrank) printf("Time limit: stopping before conf_id %lld.\n", conf_id);
			break;
		}
		const double t_conf_start = walltime_now_s();

		if(o.conf_what){
			int file_conf_id = 0;
			if(0 == devinfo.myrank) printf("\n=== Processing conf: %s ===\n", list[ic].name);
			if(read_conf_wrapper(conf_acc, list[ic].name, &file_conf_id, o.use_ildg)){
				if(0 == devinfo.myrank) fprintf(stderr, "ERROR: failed to read %s, skipping\n", list[ic].name);
				continue;
			}
			if(file_conf_id != 0) conf_id = file_conf_id;
		}else{
			generate_Conf_cold(conf_acc, o.random_eps);
		}
		#pragma acc update device(conf_acc[0:8])
#ifdef MULTIDEVICE
		communicate_su3_borders(conf_acc, GAUGE_HALO);
#endif

		/* --- flow and topological charge --- */
		flow_ctx fc;
		fc.o = &o; fc.rows = rows; fc.nrows = 0;
		measure_flow_point(&fc, 0.0);
		if(o.flow_tmax > 0.0){
			gradflow_adaptive_meas_params gp;
			gp.dt0 = (o.flow_dt0 < o.flow_every) ? o.flow_dt0 : o.flow_every;
			gp.delta = o.flow_delta;
			gp.dt_max = o.flow_dtmax;
			gp.num_meas = nmeas_flow;
			gp.meas_each = o.flow_every;
			gp.time_bin = 1e-9*o.flow_every;
			gradflow_perform_measures_localobs_adaptive(conf_acc, &ws, &gp, flow_cb, &fc, conf_backup);
#ifdef MULTIDEVICE
			communicate_su3_borders(conf_acc, GAUGE_HALO);
#endif
		}
		int iref = 0;
		for(int k = 1; k < fc.nrows; k++)
			if(fabs(rows[k].t - o.qref_t) < fabs(rows[iref].t - o.qref_t)) iref = k;
		const double qref = rows[iref].q[o.qref];
		const int nu = (int) lround(qref);
		if(0 == devinfo.myrank){
			for(int k = 0; k < fc.nrows; k++){
				fprintf(fflow, "%lld %.10g %.16e %.16e", conf_id, rows[k].t, rows[k].plaq, rows[k].E);
				for(int d = 0; d < TOPO_NDEF; d++) if(o.qdef_on[d]) fprintf(fflow, " %.16e", rows[k].q[d]);
				fprintf(fflow, "\n");
			}
			fflush(fflow);
			printf("conf_id %lld: Q_%s(t = %g) = %+.6f -> nu = %d  (flow %.1f s)\n", conf_id, topo_def_name(o.qref),
			       rows[iref].t, qref, nu, walltime_now_s() - t_conf_start);
		}

		/* --- multicanonical bias (uses the smearing buffers, before the fermion smearing) --- */
		if(do_bias){
			const double qmc = topo_bias_charge(conf_acc);
			const double vmc = topo_bias_value(&bias, qmc);
			if(0 == devinfo.myrank){
				fprintf(fbias, "%lld %.16e %.16e\n", conf_id, qmc, vmc);
				fflush(fbias);
				printf("  Q_mc = %+.6f  V = %.6f\n", qmc, vmc);
			}
		}

		/* --- fermionic part on the links of the action --- */
		if(do_eig || do_trace){
			su3_soa *uf = conf_acc;
#ifdef STOUT_FERMIONS
			if(act_params.stout_steps > 0){
				fermion_smearing_wrapper(conf_acc, gstout_conf_acc_arr);
				uf = &gstout_conf_acc_arr[8*(act_params.stout_steps-1)];
			}
#endif
			inverter_package ip;
			if(do_trace){
				setup_inverter_package_dp(&ip, uf, ferm_shiftmulti_acc, 1, kloc_r, kloc_h, kloc_s, kloc_p);
				if(inverter_tricks.useMixedPrecision){
					convert_double_to_float_su3_soa(uf, conf_acc_f);
					setup_inverter_package_sp(&ip, conf_acc_f, ferm_shiftmulti_acc_f, 1,
					                          kloc_r_f, kloc_h_f, kloc_s_f, kloc_p_f, aux1_f);
				}
			}
			int nev_conf = o.nev;
			if(o.nev_q >= 0 && 2*abs(nu) + o.nev_q > nev_conf) nev_conf = 2*abs(nu) + o.nev_q;
			if(nev_conf > nev_cap){
				if(0 == devinfo.myrank) printf("WARNING: nev = %d capped to %d (--nev-max)\n", nev_conf, nev_cap);
				nev_conf = nev_cap;
			}
			evecs_class = -1;
			for(int f = 0; f < nflav; f++) lam_n[f] = 0;

			for(int f = 0; f < nflav; f++){
				ferm_param *fp = &fermions_parameters[f];
				const int want_eig = do_eig && o.eig_flav[f] && nev_conf > 0;
				const int want_tr = do_trace && o.trace_flav[f];
				if(!want_eig && !want_tr) continue;

				if(want_eig){
					int src = -1;
					for(int g = 0; g < f; g++) if(lam_n[g] >= nev_conf && phase_class[g] == phase_class[f]){ src = g; break; }
					const int need_vecs = o.deflate && want_tr && evecs_class != phase_class[f];
					if(src >= 0 && !need_vecs){
						memcpy(&lam[f*nev_cap], &lam[src*nev_cap], nev_conf*sizeof(double));
						memcpy(&lres[f*nev_cap], &lres[src*nev_cap], nev_conf*sizeof(double));
						if(0 == devinfo.myrank) printf("  flavour %d: eigenvalues of flavour %d reused (same operator)\n", f, src);
					}else{
						if(0 == devinfo.myrank) printf("  flavour %d (%s): %d lowest eigenvalues\n", f, fp->name, nev_conf);
						ep.nev = nev_conf;
						stag_eig_info info;
						const int st = stag_eig_lowest(uf, fp, &ep, &lam[f*nev_cap], &lres[f*nev_cap],
						                               o.deflate ? evecs : NULL, &amin_cache[f], &info);
						if(st == 2) tcm_exit(2);
						if(st != 0 && 0 == devinfo.myrank)
							printf("WARNING: conf_id %lld flavour %d: only %d of %d eigenvalues converged%s\n",
							       conf_id, f, info.nconv, nev_conf, o.deflate ? " (traces not deflated)" : "");
						// the exact low-mode part of a deflated trace needs converged eigenvectors
						if(o.deflate && st == 0){ evecs_class = phase_class[f]; evecs_n = nev_conf; }
						else evecs_class = -1;
						for(int g = f+1; g < nflav; g++) if(phase_class[g] == phase_class[f]) amin_cache[g] = amin_cache[f];
					}
					lam_n[f] = nev_conf;
					if(0 == devinfo.myrank){
						for(int j = 0; j < nev_conf; j++)
							fprintf(feig, "%lld %d %.12g %d %d %d %.16e %.3e\n", conf_id, f, fp->ferm_mass, nu, nev_conf, j,
							        lam[f*nev_cap+j], lres[f*nev_cap+j]);
						fflush(feig);
					}
				}

				if(want_tr){
					const int ndefl = (o.deflate && lam_n[f] > 0 && evecs_class == phase_class[f]) ? evecs_n : 0;
					const double tt0 = walltime_now_s();
					long iters = 0;
					double s1 = 0.0;
					for(int s = 0; s < o.nsrc; s++){
						chiral_trace_sample cs;
						chiral_trace_sample_even(ip, fp, res, max_cg, evecs, &lam[f*nev_cap], ndefl,
						                         &tw[0], &tw[1], &cs);
						iters += cs.cg_iters;
						s1 += creal(cs.tr1);
						if(0 == devinfo.myrank)
							fprintf(ftr, "%lld %d %.12g %d %d %.16e %.16e %.16e %.16e %.16e %.16e %d\n",
							        conf_id, f, fp->ferm_mass, s, ndefl, creal(cs.tr1), cimag(cs.tr1),
							        creal(cs.tr2), cimag(cs.tr2), cs.tr1_low, cs.tr2_low, cs.cg_iters);
					}
					if(0 == devinfo.myrank){
						fflush(ftr);
						printf("  flavour %d (%s): <Tr M^-1>/V = %.10f over %d sources (ndefl %d), %.1f CG iterations/source, %.1f s\n",
						       f, fp->name, s1/o.nsrc/GL_SIZE, o.nsrc, ndefl, (double) iters/o.nsrc, walltime_now_s() - tt0);
					}
				}
			}
		}

		processed++;
		const double t_conf = walltime_now_s() - t_conf_start;
		if(t_conf > t_conf_max) t_conf_max = t_conf;
		if(0 == devinfo.myrank){
			if(fdone){ fprintf(fdone, "%lld\n", conf_id); fflush(fdone); }
			printf("conf_id %lld done in %.2f s\n", conf_id, t_conf);
		}
	}

	if(0 == devinfo.myrank){
		if(fflow) fclose(fflow);
		if(feig) fclose(feig);
		if(ftr) fclose(ftr);
		if(fbias) fclose(fbias);
		if(fdone) fclose(fdone);
		printf("\nDone: processed %d configurations, output in %s.*\n", processed, o.out);
	}

	stag_eig_free_workspace();
	if(evecs){
		#pragma acc exit data delete(evecs[0:nev_cap])
		free(evecs);
	}
	if(tw){
		#pragma acc exit data delete(tw[0:2])
		free(tw);
	}
	if(conf_backup){
		#pragma acc exit data delete(conf_backup[0:8])
		free(conf_backup);
		gradflow_ws_free(&ws);
	}
	free(rows); free(lam); free(lres); free(done_ids); free(bias.v);
	free_conf_list(list, nlist);

#ifdef MULTIDEVICE
	MPI_Finalize();
#endif
	return 0;
}
