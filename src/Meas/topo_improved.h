#ifndef TOPO_IMPROVED_H
#define TOPO_IMPROVED_H

// Topological charge and action density from clover-averaged field strengths
// built with rectangular loops (Bilson-Thompson, Leinweber, Williams,
// Ann. Phys. 304 (2003) 1, hep-lat/0203008). See doc/topo_chiral_meas.md.
//
// C^{m,n}_{mu nu}(x) = sum of the four m x n leaves at x, counterclockwise in
// the (mu, nu) plane (m links along mu, n along nu). Each definition is
//   F_{mu nu} = [ sum_i k_i C_i - h.c. ]_traceless ,
// with every C_i normalised so that F_{mu nu} = i a^2 F^cont_{mu nu} + ...:
//   clover : 1x1                                     tree-level error O(a^2)
//   imp2   : 5/3 (1x1) - 2/3 (1x2 + 2x1)/2           tree-level error O(a^4)
//   imp3   : 3/2 (1x1) - 3/5 (2x2) + 1/10 (3x3)      tree-level error O(a^6)
// (imp3 is the 3-loop operator, k5 = 1/90 in the paper above.)
// Then
//   q(x) = 1/(4 pi^2) sum_{(mu nu|rho sigma)} eps Tr[F_{mu nu} F_{rho sigma}],
//   over (01|23) eps=+1, (02|13) eps=-1, (03|12) eps=+1 (logical directions),
// which is the normalisation and sign of compute_topological_charge in
// gauge_meas.c for the clover definition, and
//   E(x) = - sum_{mu<nu} Tr[F_{mu nu} F_{mu nu}]   (= 1/4 F^a F^a a^4).
//
// The loops reach topo_def_extent(def) sites from x. With NRANKS_D3 > 1 this
// must not exceed the gauge halo (TLSM/DBW2 builds: 2, Wilson builds: 1).

#include "../OpenAcc/struct_c_def.h"

enum { TOPO_DEF_CLOVER = 0, TOPO_DEF_IMP2 = 1, TOPO_DEF_IMP3 = 2, TOPO_NDEF = 3 };

const char *topo_def_name(int def);
int topo_def_from_name(const char *name);   // -1 if unknown
int topo_def_extent(int def);
int topo_def_available(int def);            // 1 if the halo is wide enough

// Q = sum_x q(x) for definition def; if E != NULL, *E = (1/GL_SIZE) sum_x E(x).
// Exchanges the borders of u first.
double topo_imp_charge(su3_soa *u, int def, double *E);

// Test switch: with on = 0 the traceless projection of F is skipped; the clover
// charge is then identical to compute_topological_charge (gauge_meas.c). Default 1.
void topo_imp_set_traceless(int on);

// Test helper: sum over x and planes mu < nu of Re Tr C^{m,n}_{mu nu}(x)
// (= 4 x sum of Re Tr over all m x n loops). NAN if the halo is too small.
double topo_imp_leaf_retrace_sum(su3_soa *u, int m, int n);

#endif
