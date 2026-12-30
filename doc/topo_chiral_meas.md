# `topo_chiral_meas`: chiral response of the topological susceptibility

Tools for the light-quark-mass derivative of the topological susceptibility from a
single ensemble, following Ding, Gu, Hernández Hernández, Li, Ni, *Chiral Response of
QCD Topology across the Thermal Crossover* (arXiv:2611.09150):

    d chi_top / d m_l = <Q^2 X1>_c / V,      C_top = d ln chi_top / d ln m_l = m_l <Q^2 X1>_c / <Q^2>,

with X1 = d ln(fermion weight)/d m_l the integrated light scalar insertion, and eigenvalue
reweighting of the would-be zero modes of the staggered operator.

| file | content |
|---|---|
| `src/tools/topo_chiral_meas.c` | the measurement program |
| `src/OpenAcc/stag_eigensolver.{h,c}` | lowest eigenvalues of `A = -Deo Doe` (thick-restart Lanczos, Chebyshev acceleration) |
| `src/Meas/topo_improved.{h,c}` | topological charge and action density with clover, 2-loop and 3-loop field strengths |
| `src/Meas/chiral_trace.{h,c}` | stochastic `Tr M^-1`, `Tr M^-2` (even-site noise, optional low-mode deflation) |
| `src/tests_and_benchmarks/stag_eig_test.c` | validation program |
| `scripts/topo_chiral_analysis.py` | analysis: reweighting, `chi_top`, `C_top`, `A_eff`, jackknife |
| `src/OpenAcc/gradient_flow.c` | fix: the error estimate of the adaptive flow is now the maximum over all ranks |
| `src/OpenAcc/topological_action.c` | fix: out-of-bounds access in the multicanonical potential |
| `src/OpenAcc/{stouting,alloc_vars,main}.c` | fix: the stouted-charge measurement of `main` (`MeasStout 1`) with `TopoAct 0` |

## What is measured

Per configuration the program writes three files:

1. `<out>.flow`: the Wilson flow (the existing adaptive RK3 integrator) up to `--flow-tmax`,
   with the plaquette, the clover action density `E` and the topological charge `Q` for each
   definition in `--qdefs`, at `t = 0` and every `--flow-every`.
2. `<out>.eig`: the lowest eigenvalues `lambda2 = lambda^2` of `A = -Deo Doe` per flavour, on the
   links of the action (stout or HEX smeared as in the input file), at least `2|nu|` of them
   with `nu = round(Q_ref)`. These are the would-be zero modes of eigenvalue reweighting.
3. `<out>.trace`: per flavour and noise vector, estimates of `Tr M^-1` and `Tr M^-2`.

A fourth file `<out>.done` lists the finished configurations, for `--append` restarts. For
multicanonical ensembles (`TopoAct 1` in the input file) a fifth file `<out>.bias` holds the bias of
the generation, see below.

The analysis script combines them into the estimator of the paper, eq. (A10).

## Build

The two targets are in `src/Makefile.am`; any build directory produces them, e.g.

    mkdir build_L32T8 && cd build_L32T8
    cp ../build/geom_defines.txt.example geom_defines.txt     # set ACTION_TYPE, LOC_N*, NRANKS_D3
    bash ../build/script_compile_Open_StaPLE_leo_nvhpc24.sh   # or: make -C src topo_chiral_meas stag_eig_test

after `autoreconf -f -i` in the source directory if `configure` is older than the change.
As for every OpenStaPLE program, the lattice size and `NRANKS_D3` are fixed at compile time.

## Usage

    topo_chiral_meas <input.set> --conf <file|dir|prefix> [options]

Run it like `main` (`srun -n NRANKS_D3 ...`). From the input file it reads geometry,
flavours (mass, degeneracy, charge, `MuOverPiT`), background field, smearing (`StoutSteps`,
`StoutRho`, `HexSmearing`, `HexRho*`), `residue_metro`, `MaxCGIterations`, `useMixedPrecision`,
`Seed`, `UseILDG`, `VerbosityLv`. No rational approximations are needed.

| option | meaning | default |
|---|---|---|
| `--conf <what>` | conf file, directory, or `[dir/]prefix` (files `prefix.<id>`) | |
| `--random-conf <eps>` | one random configuration (tests) | |
| `--ildg <0\|1>`, `--conf-stride <N>`, `--conf-first <id>`, `--conf-last <id>` | file format and selection | input, 1, all |
| `--flow-tmax <t>` | flow time of the last measurement, lattice units; `0` = no flow | 0 |
| `--flow-every <dt>` | spacing of the measurements (`flow-tmax` must be a multiple) | `flow-tmax` |
| `--flow-dt0`, `--flow-delta`, `--flow-dtmax` | adaptive RK3: first step, error tolerance, largest step | 0.01, 1e-6, 0.1 |
| `--qdefs <list>` | among `clover,imp2,imp3` | `clover,imp2` if available |
| `--qref <def>`, `--qref-t <t>` | definition and flow time for `nu = round(Q)` | `imp2`, `flow-tmax` |
| `--nev <N>` | at least N eigenvalues per flavour | 0 (none) |
| `--nev-q <k>` | at least `2|nu| + k` eigenvalues | off |
| `--nev-max <N>` | upper bound | 200 |
| `--eig-flavours <list>` | flavour indices | all |
| `--eig-tol <t>` | `||A x - lambda2 x|| <= t` | 1e-9 |
| `--eig-nkr`, `--eig-deg`, `--eig-degmax`, `--eig-amin`, `--eig-amax`, `--eig-restarts` | solver settings, see below | automatic |
| `--nsrc <N>` | Z2 noise vectors per flavour for the traces | 0 (none) |
| `--trace-flavours <list>` | flavour indices | all |
| `--deflate` | project the eigenvectors out of the noise, add the low modes exactly | off |
| `--res <r>`, `--maxcg <N>`, `--seed <S>` | CG residue, max iterations, seed (rank r uses S+r) | input file |
| `--topo-potential <f>` | multicanonical input: bias potential file | `TopoPath` of the input |
| `--out <prefix>` | output prefix | `topo_chiral` |
| `--append` | append, skip the ids in `<prefix>.done` | off |
| `--max-time <s>` | do not start a configuration that would end after s seconds | off |
| `-v <lvl>` | verbosity | input file |

The paper uses `tau_f T^2 = 1/10`, i.e. `t = Nt^2/10` in lattice units (6.4 at `Nt = 8`).
`build/job_topo_chiral_meas.sbatch` runs one stream per GPU. Example (T = 230 MeV, 32^3 x 8, one A100):

    srun -n 1 topo_chiral_meas input --conf /path/run3/stored_conf \
         --flow-tmax 6.4 --flow-every 0.4 --qdefs clover,imp2,imp3 \
         --nev 4 --nev-q 4 --nsrc 32 --deflate --out T230_L32T8 --append --max-time 85000

`--nev 4 --nev-q 4` gives `max(4, 2|nu| + 4)` eigenvalues: enough for reweighting with `nu`
from any nearby flow time or definition, and a few modes for deflation also at `nu = 0`.

## Output

All files start with the same `#` header: lattice and mapping, gauge action, smearing, one line
per flavour (`# flavour f: name .. mass .. degeneracy .. charge .. MuOverPiT ..`), flow, eigenvalue
and trace settings. The last header line names the columns.

`.flow`: `conf_id t plaq E Q_<def>...`

* `plaq = Re Tr U_P / (3 x 6 GL_SIZE)`; `E` = clover action density, lattice units (`t^2 E` is the
  usual scale-setting quantity).

`.eig`: `conf_id flav mass nu nev j lambda2 resid`, one row per eigenvalue, ascending in `j`.

* The massless operator `D` (`acc_Deo`, `acc_Doe`, factor 1/2 included) is anti-Hermitian with
  eigenvalues `+- i lambda`; each pair is one eigenvalue `lambda2` of `A = -Deo Doe` on the even
  sites. `A` does not depend on the mass; flavours with identical U(1) phases (no background
  field, same `MuOverPiT`) share it, and the program computes it once.
* `resid = ||A x - lambda2 x||` with `x` normalised.

`.trace`: `conf_id flav mass src ndefl ReTr1 ImTr1 ReTr2 ImTr2 Tr1low Tr2low cg_iters`

* `Tr1`, `Tr2` estimate `Tr M^-1` and `Tr M^-2`, `M = D + m`, traced over the whole lattice and
  colour: no degeneracy or rooting factor, not divided by the volume. With
  `A = -Deo Doe` and `chi = (m^2 + A)^-1 eta` (one CG, real Z2 noise `eta` on the even sites):

      Tr1 = 2 m eta^dag chi,      Tr2 = 2 [ 2 m^2 chi^dag chi - eta^dag chi ],

  which follow from `Tr M^-1 = 2 m Tr_e (m^2+A)^-1` and `Tr M^-2 = 2 Tr_e (m^2-A)(m^2+A)^-2`
  (`D` maps even to odd and `A` has the same spectrum on both parities).
* With `--deflate`, `eta` is projected on the complement of the `ndefl` eigenvectors and the
  low modes are added exactly: `Tr1low = 2 m sum_i 1/(m^2 + lambda2_i)`,
  `Tr2low = 2 sum_i (m^2 - lambda2_i)/(m^2 + lambda2_i)^2`, both already included in `Tr1`, `Tr2`.
* The chiral condensate column of `main` (`Reff_<name>` in the fermionic output) is
  `(deg/4) Tr M^-1 / GL_SIZE` from full-lattice noise; `stag_eig_test` checks that both
  estimators agree with the exact trace.

`.bias` (only with `TopoAct 1`): `conf_id Q_mc V`

* The HMC of a multicanonical run samples `exp(-S - V(Q_mc))` (`topological_action.c`): `Q_mc` is the
  clover charge (`compute_topological_charge`) after `TopoStoutSteps` stout steps with `TopoRho` of the
  thin links, `V` is linear on the grid `-Barrier + i Width` of the potential file and constant outside.
  The program recomputes both from the same input; the analysis multiplies every weight by `exp(+V)`.
* `Q_mc` depends on the orientation of the logical axes: an odd permutation of `xmap..tmap` flips its sign.
  Use the mapping of the generation run (the build must have the matching `LOC_N*`).
* `Q_mc` equals the step-`TopoStoutSteps` column of the `TopoStout` file written by `main` when the
  stout measurement uses the same settings (as in the T = 230 MeV runs).

## Analysis

    module load python/3.11.7
    python3 scripts/topo_chiral_analysis.py T230_L32T8 --tT2 0.1 --nbins 20 [--a 0.1073] [--scan] [--second-order]

Per configuration, with `nu = round(Q)` (charge `--qdef`, flow time `--tT2` or `--t`), `j < 2|nu|`,
`f` over the sea flavours (`--rw-flavours`, default all) and `l` over the light flavours (`--light`,
default the lightest):

    w     = prod_f prod_j [ m_f^2 / (lambda2_{j,f} + m_f^2) ]^(deg_f/4)               paper (A3)
    X1    = sum_l (deg_l/4) <Tr1_l>_noise                                              (deg 2: X1 = Tr M^-1 / 2)
    X1rw  = X1 + sum_l (deg_l/2) sum_j [ 1/m_l - m_l/(lambda2_{j,l} + m_l^2) ]         paper (A6), (A7)

and with `<O>_rw = <w O>/<w>` over the ensemble:

    chi_top = <Q^2>_rw / N4,   C_top = m_l (<Q^2 X1rw>_rw - <Q^2>_rw <X1rw>_rw) / <Q^2>_rw,   A_eff = chi_top H^-C_top

with `H = m_l/m_s` (`--strange`). `C_top` is also printed split into the part from `X1`
(`[Tr M^-1]`) and the part from `d ln w/d m_l` of the selected modes (`[modes]`). When the selected
modes have `lambda >> m_l`, `w ~ m_l^(2|nu|)` and the second part alone gives about 2 for a dilute
ensemble of `|nu| = 1` configurations. This is eq. (A10) of the paper with `d_l^rw = X1rw/(3 N4/2)`;
the script reproduces a direct implementation of (A10) to all digits. `Q^2` uses the rounded
charge (`--q-noround` for the flowed value). Separate `u` and `d` flavours (background field)
are handled by the same formulas: list both with `--light`.

`--second-order` adds `d^2 chi/dm_l^2 = [k(Q^2, X1rw, X1rw) + k(Q^2, X2rw)]/N4` (the `n = 2` term of
eq. (3) of the paper, `k` = joint cumulants), with `X2 = -sum_l (deg_l/4) Tr M_l^-2` plus the second
derivative of `ln w`, and `X1^2` from pairs of distinct noise vectors (unbiased), and
`dC_top/dln m_l = C_top + m_l^2 chi''/chi - C_top^2`. `--scan` prints `chi_top` and `C_top` at every
measured flow time. Configurations with fewer than `2|nu|` eigenvalues for the chosen charge are
dropped, with a warning. If `<prefix>.bias` exists, the weights include `exp(+V(Q_mc))`
(`--no-bias` to ignore it), also for the results without eigenvalue reweighting. Errors: jackknife over `--nbins` bins of consecutive configurations.

## Methods

**Eigenvalues.** Thick-restart Lanczos (Wu and Simon) with full reorthogonalisation (classical
Gram-Schmidt, twice) on `T_d((A - c)/h)`, `c = (a_max + a_min)/2`, `h = (a_max - a_min)/2`. The
Chebyshev polynomial maps `[a_min, a_max]` to `[-1, 1]` and amplifies the eigenvalues below `a_min`,
the smallest most, so the wanted eigenvalues of `A` are the largest of `T_d`. Convergence is tested
on the true residual `||A x - mu x||` of the Ritz vectors, and `mu = x^dag A x` is returned.
Defaults: Krylov space `max(2 nev + 16, nev + 32)`, keep `nev + (nkr - nev)/2` vectors at a restart.
Automatic window:

* `a_max`: 1.05 x (largest Ritz value + residual) of a 40-step Lanczos run on `A`; raised if a vector
  from the top of the spectrum appears.
* `a_min`: `a_max/1000` for the first configuration, then 2 x the largest wanted eigenvalue of the
  previous one. After the second restart, the Rayleigh-Ritz values of `A` on the kept vectors bound
  `lambda2_{nev-1}` from above (`rho`). If fewer than `nev` eigenvalues are clearly below `a_min`,
  `a_min` becomes `min(1.5 rho, 1.5 a_min (nev/n_found)^2)`; if `a_min > 4.5 rho` it becomes `1.5 rho`.
  The run then restarts from a combination of the Ritz vectors.
* degree `d`: even, with `T_d(a_min/2) ~ 20`, capped by `--eig-degmax`.

Single-vector Lanczos resolves exactly degenerate eigenvalues only slowly: the free field (taste
degeneracy 8) is not a good test case; gauge configurations have no exact degeneracies.

**Topological charge.** `F_{mu nu}` from clover averages of `m x n` loops (Bilson-Thompson,
Leinweber, Williams, hep-lat/0203008), traceless anti-Hermitian part:

| `--qdefs` | loops and coefficients | tree-level error |
|---|---|---|
| `clover` | 1x1 | O(a^2) |
| `imp2` | 5/3 (1x1) - 1/3 (1x2 + 2x1) | O(a^4) (as in the paper) |
| `imp3` | 3/2 (1x1) - 3/5 (2x2) + 1/10 (3x3) | O(a^6) |

with each loop normalised to `i a^2 F`. `q(x) = 1/(4 pi^2) sum eps Tr[F_{mu nu} F_{rho sigma}]` over
`(01|23)`, `(02|13)`, `(03|12)`, the sign and normalisation of `compute_topological_charge`
(`gauge_meas.c`). The loops reach 1, 2, 3 sites from `x`: with `NRANKS_D3 > 1`, `imp2` needs a gauge
halo of 2 (TLSM and DBW2 builds) and `imp3` is single-rank only. The program refuses unsupported
combinations.

## Validation

`stag_eig_test <input.set> [--eps e | --conf file] [--nev K] [--nsrc N] [--flavour f]` ends with
`PASSED: 0 failure(s)`. It checks:

* eigenvalues against a dense diagonalisation of `A` (single rank, `3 GL_SIZEH <= 800`, e.g. 4^4),
  residuals, orthonormality;
* the plain and deflated trace estimators and the `fermion_measures` estimator (`eo_inversion`,
  full-lattice noise) against the exact `Tr M^-1`, `Tr M^-2` from the dense spectrum (4 sigma);
* the clover charge without traceless projection against `compute_topological_charge`, the sum
  of 1x1 leaves against the plaquette, of 1x2 + 2x1 leaves against `calc_rettangolo_soloopenacc`;
* gauge invariance of the three charges and of the eigenvalues (random gauge transformation).

Results (A100, nvhpc 24.5):

* 4^4, random gauge field, 2 stout, 4 HEX steps (rho 0.22, 0.15, 0.12) or no smearing,
  light `m = 0.02` / strange `m = 0.2`, `nev` = 12 to 40:
  Lanczos agrees with the dense spectrum to 5e-16, all traces within 1.5 sigma; deflation reduces
  the noise of `Tr M^-1` by 35 at `m = 0.02`; charges and eigenvalues gauge invariant to 1e-16.
* 32^3 x 8, T = 230 MeV physical-point 2-stout configurations: all checks above except the dense one.
  `topo_chiral_meas` on 2 ranks (`NRANKS_D3 = 2`) and on 1 rank: plaquette, `E`, `Q_clover`, `Q_imp2`
  along the flow and all eigenvalues agree to 1.5e-15.
* The analysis script reproduces a direct implementation of eq. (A10) of the paper on these data,
  and recovers the exact `C_top` and `d^2 chi/dm^2` of synthetic data with a known dependence of
  `X1` on `Q^2`.

## Performance

32^3 x 8, physical masses (`m_l = 0.00152`, `m_s = 0.0427`), 2 stout, one A100, mixed-precision CG,
`--flow-tmax 6.4 --flow-every 0.4 --qdefs clover,imp2,imp3 --nev 4 --nev-q 4 --nsrc 16 --deflate`:
about 8 s per configuration: flow and charges 4 s, 6-12 eigenvalues 1 s (one restart),
16 deflated sources 1.2-1.6 s for the light and 1.0-1.2 s for the strange quark
(270-390 CG iterations per source). On three configurations, deflating 8-12 modes reduced the
light trace noise by 1.0-1.9 and the CG iterations by about 1.6.

With `--qdefs clover,imp2 --nsrc 24` and four independent 1-GPU streams on one node
(`build/job_topo_chiral_meas.sbatch`): 9.2 s per configuration and GPU, 701 configurations in 27 minutes.
Other lattices (A100, `--nev 4 --nev-q 4 --deflate`): 40^3 x 10, t = 10: 25 s per configuration on one GPU;
48^3 x 12 on 2 GPUs, t = 14.4: 30 s; 24^3 x 48 at T ~ 0 (larger `|nu|`, up to 40 eigenvalues): 45 s (4HEX)
and 75 s (4stout) on one GPU.

## Reference results

Physical-point 2+1 flavour, 2-stout (rho 0.15) tree-level Symanzik ensembles at T = 230 MeV (the ensembles
of Athenodorou et al., JHEP 10 (2022) 197), same physical volume, `Q_imp2` at `tau_f T^2 = 0.1`, 20 jackknife
bins (`--nev 4 --nev-q 4 --nsrc 24 --deflate`); N_t >= 12 are multicanonical, N_t = 14 and 16 every 3rd and
5th stored configuration:

| | 32^3 x 8 | 40^3 x 10 | 48^3 x 12 | 56^3 x 14 | 64^3 x 16 |
|---|---|---|---|---|---|
| a [fm] | 0.1073 | 0.0857 | 0.0715 | 0.0613 | 0.0536 |
| configurations | 701 | 512 | 675 | 313 | 340 |
| `chi_top` reweighted [fm^-4] | 0.000285(40) | 0.000411(86) | 0.000280(45) | 0.000312(76) | 0.000340(86) |
| `chi_top` not reweighted [fm^-4] | 0.121 | 0.088 | 0.044 | 0.026 | 0.017 |
| `C_top` reweighted | 2.0007(68) | 1.9905(96) | 2.036(18) | 1.981(12) | 1.981(13) |
| ... from `Tr M^-1` | 0.019(3) | 0.096(42) | 0.058(11) | 0.128(75) | 0.131(27) |
| `<w>` | 0.20 | 0.26 | 0.32 | 0.30 | 0.09 |
| selected modes: median `lambda/m_l` | 18.8 | 16.9 | 14.9 | 15.9 | 9.9 |
| median `lambda2` next / last selected | 1.22 | 1.37 | 1.66 | 1.93 | 3.14 |

* `C_top` is about 2 at every spacing (constant fit 1.996(5)), as expected at high temperature. The part
  from `Tr M^-1` grows toward the continuum (extrapolation linear in `a^2`: 0.11(2)) while the part from
  `d ln w/d m_l` shrinks: as the would-be zero modes approach zero, their contribution moves from the
  reweighting factor into `Tr M^-1`, with the sum unchanged.
* The reweighted susceptibility shows no cutoff effect: `chi_top = 0.00030(3) fm^-4`,
  `chi_top^(1/4) = 26.0(5) MeV` (statistical). The unreweighted one falls by 7 over the same range and is
  still 50 times larger at a = 0.054 fm: the selected modes stay far above `m_l`, with no clear gap on
  the coarser lattices.
* On the same ensembles Athenodorou et al. find `chi^(1/4) = 38(8) MeV` (gluonic) and `49(11) MeV`
  (spectral projectors) in the continuum. The reweighted value is 1.5-2 standard deviations lower, in
  line with their observation that spectral projectors give larger values than the zero-mode
  reweighting of Borsanyi et al. (Nature 539 (2016) 69).

Same 2-stout gauge fields (32^3 x 8, 174 configurations), lowest eigenvalues of other staggered operators:

| operator | selected modes: median `lambda/m_l` (10-90%) | median `lambda2` next / last selected | median `w` at `|nu| = 1` |
|---|---|---|---|
| 2-stout, rho 0.15 (the sea operator) | 18.5 (9.8-29) | 1.20 | 0.004 |
| 4-stout, rho 0.125 | 18.5 (8.0-35) | 1.54 | 0.006 |
| 4HEX, rho 0.22, 0.15, 0.12 | 6.7 (1.5-26) | 2.89 | 0.08 |

The 4HEX smearing brings the would-be zero modes about three times closer to zero and separates them from the
rest of the spectrum. In a short 4HEX 2+1+1 run at the same temperature and spacing (32^3 x 8, beta = 0.729,
LCP of `build/input_4HEX_2p1p1.example`, four streams from a cold start, 94 configurations from trajectory 40,
not thermalised enough for physics) the flowed charge is within 0.02 of an integer on most configurations,
`|nu| = 1` configurations show the would-be zero modes as a nearly degenerate pair well below the bulk, and
`<w> = 0.61`. One trajectory takes 20 s on one A100.

T ~ 0, n_f = 3 degenerate, 24^3 x 48, a = 0.112 fm, `am = 0.36 am_s` (ensembles of a 4HEX vs 4stout
taste-breaking comparison, MD age >= 100), `Q_imp2` at `t = 3.2`:

| | 4HEX (DBW2 + 4 HEX) | 4stout (TLSM + 4 stout) |
|---|---|---|
| configurations | 213 | 260 (every 2nd) |
| `chi_top^(1/4)` not reweighted / reweighted [MeV] | 128 / 125 | 165 / 152 |
| `C_top` not reweighted / reweighted | 1.7(13) / 1.7(12) | 0.98(75) / 1.29(55) |
| `<w>` | 0.96 | 0.86 |
| selected modes: median `lambda/m` | 0.057 | 0.099 |
| median `lambda2` next / last selected | 1.46 | 1.19 |

The unreweighted susceptibilities agree with the values from cooling on the same configurations
(124(5)/128(5) and 163(5)/168(5) MeV). At this heavier mass the modes are well below `m`, so
reweighting is mild; the 4HEX would-be zero modes are 1.7 times closer to zero than the 4stout ones at
the same lattice spacing. At T ~ 0 the response comes from the fluctuations of `Tr M^-1`, and a few hundred
configurations leave `C_top` (LO ChPT: 1) undetermined; the paper uses 4000-15000 per ensemble.

## Remarks

* **Mode selection.** The `2|nu|` lowest modes of each flavour are taken as the would-be zero
  modes, as in the paper. On the 32^3 x 8, `a = 0.107 fm`, 2-stout configurations the lowest
  eigenvalues show no gap at `2|nu|` and `lambda >> m_l`, so `w` is tiny for `nu != 0`: taste
  breaking matters, and the reweighting is much milder for actions with smaller taste splitting
  (HISQ in the paper, 4HEX here). A selection by the taste-singlet chirality is not implemented.
* **Adaptive flow on several ranks.** Before this change the local error estimate differed between
  ranks, so the ranks took different steps and deadlocked; `gradflow_test` was affected as well.
* **Multicanonical potential.** `topodynamical_pot` (`topological_action.c`) read the `ngrid + 1` points of the
  potential file into an array of `ngrid`, and for `Q` in `[Barrier, Barrier + Width)` interpolated with the
  element after the last one. Both are fixed; the potential is unchanged elsewhere, and equals the one the
  `.bias` file uses.
* **Stouted charge in `main`.** With `TopoAct 0`, `main` smeared only `StoutSteps` levels (and allocated only those)
  but measured `StoutMeasSteps` of them, reading past the buffer: garbage or a crash after the first
  trajectory (seen with 4HEX, `StoutSteps 4`, `StoutMeasSteps 10`). The measurement now smears `StoutMeasSteps`
  levels with `TopoRho` (`stout_wrapper_nlevels`) and the buffer has room for them. Inputs that worked before
  give the same numbers. The T = 230 MeV runs were generated with an older version that smeared
  `TopoStoutSteps` levels; their `TopoStout` files are consistent with the flowed charges.
* **Noise.** A new Z2 vector is drawn per flavour and source; noise vectors of different flavours are
  independent.
* **Restarts.** With `--append`, a configuration interrupted before it reached `<out>.done` is measured
  again and some of its rows appear twice; the analysis keeps the last row for each
  (configuration, flow time), (configuration, flavour, eigenvalue index) and
  (configuration, flavour, source).
