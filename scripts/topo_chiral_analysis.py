#!/usr/bin/env python3
"""Chiral response of the topological susceptibility from topo_chiral_meas output.

Reads <prefix>.flow, <prefix>.eig and <prefix>.trace (see doc/topo_chiral_meas.md) and
computes, with eigenvalue reweighting of the would-be zero modes,

    chi_top = <Q^2>_rw / N4                           (lattice units)
    C_top   = m_l <Q^2 X1rw>_rw,c / <Q^2>_rw          = d ln chi_top / d ln m_l
    A_eff   = chi_top H^(-C_top),  H = m_l / m_s

with, per configuration (nu = round(Q), j < 2|nu|, f over the sea flavours, l over
the light flavours whose common mass m_l is varied),

    w      = prod_f prod_j [ m_f^2 / (lambda2_{j,f} + m_f^2) ]^(deg_f/4)
    X1     = sum_l (deg_l/4) Tr M_l^-1
    X1rw   = X1 + sum_l (deg_l/2) sum_j [ 1/m_l - m_l/(lambda2_{j,l} + m_l^2) ]

and <O>_rw = <w O>/<w>. Errors: jackknife over bins of consecutive configurations.
With --second-order, also d^2 chi/dm_l^2 = [k(Q^2,X1rw,X1rw) + k(Q^2,X2rw)]/N4, using
pairs of distinct noise vectors for the product X1 X1.

Needs numpy (on Leonardo: module load python/3.11.7).
"""

import argparse
import math
import re
import sys
from collections import defaultdict

import numpy as np


# ----------------------------------------------------------------------------- input

def read_header(fname):
    info = {"flavours": {}}
    with open(fname) as fp:
        for line in fp:
            if not line.startswith("#"):
                break
            m = re.match(r"# lattice \(x y z t\) = (\d+) (\d+) (\d+) (\d+).*GL_SIZE = (\d+)", line)
            if m:
                info["dims"] = tuple(int(m.group(i)) for i in range(1, 5))
                info["N4"] = int(m.group(5))
            m = re.match(r"# flavour (\d+): name (\S+) mass (\S+) degeneracy (\d+) charge (\S+) MuOverPiT (\S+)", line)
            if m:
                info["flavours"][int(m.group(1))] = {
                    "name": m.group(2), "mass": float(m.group(3)), "deg": int(m.group(4)),
                    "charge": float(m.group(5)), "mu": float(m.group(6))}
            if line.startswith("#conf_id"):
                info["columns"] = line[1:].split()
    return info


def read_rows(fname):
    rows = []
    with open(fname) as fp:
        for line in fp:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.split())
    return rows


def load(prefix, need_trace=True):
    flow_info = read_header(prefix + ".flow")
    cols = flow_info["columns"]
    qcols = {c[2:]: i for i, c in enumerate(cols) if c.startswith("Q_")}
    # rows repeated by an interrupted --append run: the last row of each key is kept
    fl = {}
    for r in read_rows(prefix + ".flow"):
        fl[(int(r[0]), round(float(r[1]), 9))] = (float(r[1]), {d: float(r[i]) for d, i in qcols.items()})
    flow = defaultdict(list)                         # conf -> [(t, {def: Q})]
    for (conf, _), v in sorted(fl.items()):
        flow[conf].append(v)

    eig = defaultdict(dict)                          # conf -> flav -> sorted lambda2
    try:
        ev, nev = {}, {}
        for r in read_rows(prefix + ".eig"):
            conf, flav = int(r[0]), int(r[1])
            ev[(conf, flav, int(r[5]))] = float(r[6])
            nev[(conf, flav)] = int(r[4])
        for (conf, flav, j), v in ev.items():
            if j < nev[(conf, flav)]:
                eig[conf].setdefault(flav, []).append(v)
        for conf in eig:
            for flav in eig[conf]:
                eig[conf][flav] = np.array(sorted(eig[conf][flav]))
    except FileNotFoundError:
        eig = {}

    trace = defaultdict(dict)                        # conf -> flav -> (tr1[src], tr2[src])
    if need_trace:
        tr = {}
        for r in read_rows(prefix + ".trace"):
            tr[(int(r[0]), int(r[1]), int(r[3]))] = (float(r[5]), float(r[7]))
        tmp = defaultdict(lambda: defaultdict(list))
        for (conf, flav, src), v in sorted(tr.items()):
            tmp[conf][flav].append(v)
        for conf in tmp:
            for flav, lst in tmp[conf].items():
                trace[conf][flav] = (np.array([x[0] for x in lst]), np.array([x[1] for x in lst]))
    bias = {}                                        # conf -> V (multicanonical generation, reweight with exp(+V))
    try:
        for r in read_rows(prefix + ".bias"):
            bias[int(r[0])] = float(r[2])
    except FileNotFoundError:
        pass
    flow_info["bias"] = bias
    return flow_info, flow, eig, trace


# ----------------------------------------------------------------------------- statistics

def jackknife(func, data, nbins):
    """data: dict of per-configuration arrays (first axis = configuration)."""
    data = {k: v for k, v in data.items() if isinstance(v, np.ndarray)}
    n = len(next(iter(data.values())))
    nb = max(2, min(nbins, n))
    edges = np.linspace(0, n, nb + 1).astype(int)
    full = np.asarray(func(data), dtype=float)
    est = []
    for b in range(nb):
        mask = np.ones(n, bool)
        mask[edges[b]:edges[b + 1]] = False
        est.append(func({k: v[mask] for k, v in data.items()}))
    est = np.asarray(est, dtype=float)
    err = np.sqrt((nb - 1) / nb * ((est - est.mean(axis=0)) ** 2).sum(axis=0))
    return full, err


def fmt(v, e):
    if not np.isfinite(e) or e == 0:
        return "%.6g" % v
    digits = max(0, 1 - int(math.floor(math.log10(abs(e))))) if e > 0 else 6
    digits = min(digits, 12)
    return "%.*f(%d)" % (digits, v, round(e * 10 ** digits)) if abs(e * 10 ** digits) < 1e6 else "%.6g +- %.2g" % (v, e)


# ----------------------------------------------------------------------------- per-configuration quantities

def per_conf(confs, flow, eig, trace, info, args, t_target, light, rw_flav, bias=None):
    flav = info["flavours"]
    out = {k: [] for k in ("Q", "Q2", "w", "X1", "dlnw", "X1sq", "X2", "d2lnw", "nu", "t")}
    missing, used = [], []
    for conf in confs:
        nmiss = len(missing)
        pts = flow[conf]
        t, qd = min(pts, key=lambda p: abs(p[0] - t_target))
        qlat = qd[args.qdef]
        nu = int(round(qlat))
        n0 = 2 * abs(nu)
        # reweighting factor
        lnw, dlnw, d2lnw = 0.0, 0.0, 0.0
        if not args.no_rw and n0 > 0:
            for f in rw_flav:
                lam = eig.get(conf, {}).get(f)
                if lam is None or len(lam) < n0:
                    missing.append((conf, f, nu, 0 if lam is None else len(lam)))
                    continue
                m2 = flav[f]["mass"] ** 2
                lnw += flav[f]["deg"] / 4.0 * np.sum(np.log(m2 / (lam[:n0] + m2)))
            for f in light:
                lam = eig.get(conf, {}).get(f)
                if lam is None or len(lam) < n0:
                    continue
                m = flav[f]["mass"]
                m2 = m * m
                lj = lam[:n0]
                dlnw += flav[f]["deg"] / 2.0 * np.sum(1.0 / m - m / (lj + m2))
                d2lnw += flav[f]["deg"] / 2.0 * np.sum(-1.0 / m2 - (lj - m2) / (lj + m2) ** 2)
        # scalar insertions: X1 = sum_l deg/4 Tr M^-1, X2 = -sum_l deg/4 Tr M^-2
        x1, x2, x1sq = 0.0, 0.0, 0.0
        if trace:
            per_src = None
            for f in light:
                tr1, tr2 = trace[conf][f]
                c = flav[f]["deg"] / 4.0
                x1 += c * tr1.mean()
                x2 -= c * tr2.mean()
                per_src = c * tr1 if per_src is None else per_src[:len(tr1)] + c * tr1[:len(per_src)]
            ns = len(per_src)
            # unbiased X1^2 from distinct noise vectors
            x1sq = (per_src.sum() ** 2 - (per_src ** 2).sum()) / (ns * (ns - 1)) if ns > 1 else np.nan
        if len(missing) > nmiss:
            continue                                 # not enough eigenvalues for this nu: configuration dropped
        if bias is not None:
            if conf not in bias:
                missing.append((conf, -1, nu, 0))
                continue
            lnw += bias[conf]                        # undo the multicanonical bias: exp(+V(Q_mc))
        q_used = qlat if args.q_noround else float(nu)
        out["Q"].append(q_used)
        out["Q2"].append(q_used ** 2)
        out["w"].append(math.exp(lnw - (args.bias_ref if bias is not None else 0.0)))
        out["X1"].append(x1)
        out["dlnw"].append(dlnw)
        out["X1sq"].append(x1sq)
        out["X2"].append(x2)
        out["d2lnw"].append(d2lnw)
        out["nu"].append(nu)
        out["t"].append(t)
        used.append(conf)
    res = {k: np.array(v) for k, v in out.items()}
    res["conf"] = used
    return res, missing


def observables(d, ml, H, N4, second):
    w = d["w"]
    W = w.mean()
    q2 = d["Q2"]
    x1 = d["X1"] + d["dlnw"]
    E = lambda a: (w * a).mean() / W
    eq2, ex1, eq2x1 = E(q2), E(x1), E(q2 * x1)
    cov = eq2x1 - eq2 * ex1
    chi = eq2 / N4
    C = ml * cov / eq2
    # split of C_top: Tr M^-1 part and part of the selected modes (d ln w/d m_l)
    c_tr = ml * (E(q2 * d["X1"]) - eq2 * E(d["X1"])) / eq2
    res = [chi, cov / N4, C, c_tr, C - c_tr, chi * H ** (-C), W]
    if second:
        # X1rw^2 with the unbiased noise estimate of X1^2
        x1sq = d["X1sq"] + 2.0 * d["X1"] * d["dlnw"] + d["dlnw"] ** 2
        x2 = d["X2"] + d["d2lnw"]
        ex1sq = E(x1sq)
        k3 = E(q2 * x1sq) - 2.0 * eq2x1 * ex1 - ex1sq * eq2 + 2.0 * eq2 * ex1 ** 2
        k2 = E(q2 * x2) - eq2 * E(x2)
        d2chi = (k3 + k2) / N4
        dC = C + ml * ml * d2chi / chi - C * C        # d C_top / d ln m_l
        res += [d2chi, dC]
    return res


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix", nargs="+", help="output prefix(es) of topo_chiral_meas; several prefixes"
                    " (independent streams of the same ensemble) are analysed together")
    ap.add_argument("--tT2", type=float, default=0.1, help="flow time as t T^2 = t/Nt^2 (default 0.1)")
    ap.add_argument("--t", type=float, default=None, help="flow time in lattice units (overrides --tT2)")
    ap.add_argument("--qdef", default=None, help="charge definition (default imp2 if measured)")
    ap.add_argument("--light", default=None, help="comma separated light flavour indices (default: smallest mass)")
    ap.add_argument("--strange", type=int, default=None, help="flavour index for H = m_l/m_s (default: next mass)")
    ap.add_argument("--rw-flavours", default=None, help="flavours in the reweighting factor (default: all)")
    ap.add_argument("--no-rw", action="store_true", help="no eigenvalue reweighting")
    ap.add_argument("--no-bias", action="store_true",
                    help="ignore <prefix>.bias (multicanonical weight exp(+V)), which is used when present")
    ap.add_argument("--q-noround", action="store_true", help="use the unrounded flowed charge in Q^2")
    ap.add_argument("--nbins", type=int, default=20, help="jackknife bins (default 20)")
    ap.add_argument("--skip", type=int, default=0, help="skip the first N configurations")
    ap.add_argument("--a", type=float, default=None, help="lattice spacing in fm, for chi in fm^-4")
    ap.add_argument("--second-order", action="store_true", help="also d^2 chi/dm_l^2 and dC/dln m_l")
    ap.add_argument("--scan", action="store_true", help="table of chi and C_top against the flow time")
    args = ap.parse_args()

    # several streams: configuration keys become (stream, conf_id)
    flow, eig, trace, info, bias = {}, {}, {}, None, {}
    for k, pre in enumerate(args.prefix):
        inf, fl, ev, tr = load(pre)
        if info is None:
            info = inf
        elif inf["N4"] != info["N4"] or inf["flavours"] != info["flavours"]:
            sys.exit("%s: lattice or flavours differ from %s" % (pre, args.prefix[0]))
        flow.update({(k, c): v for c, v in fl.items()})
        eig.update({(k, c): v for c, v in ev.items()})
        trace.update({(k, c): v for c, v in tr.items()})
        bias.update({(k, c): v for c, v in inf["bias"].items()})
    flav = info["flavours"]
    nt = info["dims"][3]
    N4 = info["N4"]
    qdefs = list(next(iter(flow.values()))[0][1].keys())
    if args.qdef is None:
        args.qdef = "imp2" if "imp2" in qdefs else qdefs[0]
    if args.qdef not in qdefs:
        sys.exit("charge definition %s not in the .flow file (%s)" % (args.qdef, ",".join(qdefs)))
    masses = sorted(set(f["mass"] for f in flav.values()))
    light = [int(x) for x in args.light.split(",")] if args.light else [i for i, f in flav.items() if f["mass"] == masses[0]]
    ml = flav[light[0]]["mass"]
    if any(abs(flav[l]["mass"] - ml) > 1e-14 * ml for l in light):
        sys.exit("the light flavours must have the same mass")
    if args.strange is not None:
        ms = flav[args.strange]["mass"]
    else:
        ms = masses[1] if len(masses) > 1 else float("nan")
    H = ml / ms
    rw_flav = [int(x) for x in args.rw_flavours.split(",")] if args.rw_flavours else sorted(flav.keys())

    confs = sorted(c for c in flow if c in trace and all(l in trace[c] for l in light))
    confs = confs[args.skip:]
    if not confs:
        sys.exit("no configuration with both .flow and .trace data for the light flavours")
    t_target = args.t if args.t is not None else args.tT2 * nt * nt
    tmeas = sorted(set(round(p[0], 9) for p in flow[confs[0]]))

    print("# %s: lattice %s, N4 = %d, %d configurations" % (" ".join(args.prefix), "x".join(map(str, info["dims"])),
                                                            N4, len(confs)))
    for i, f in sorted(flav.items()):
        print("#   flavour %d %-8s m = %-12g deg = %d%s%s" % (i, f["name"], f["mass"], f["deg"],
              "  light" if i in light else "", "  in w" if (i in rw_flav and not args.no_rw) else ""))
    print("# H = m_l/m_s = %.6g ; charge %s ; noise vectors per conf: %s" %
          (H, args.qdef, sorted(set(len(trace[c][light[0]][0]) for c in confs))))

    use_bias = bool(bias) and not args.no_bias
    if use_bias:
        args.bias_ref = max(bias.values())
        print("# multicanonical ensemble: weights exp(+V(Q_mc)) from the .bias file(s), %d configurations" % len(bias))
    second = args.second_order
    names = ["chi_top", "dchi/dm_l", "C_top", "  [Tr M^-1]", "  [modes]", "A_eff", "<w>"] + \
            (["d2chi/dm_l2", "dC/dlnm_l"] if second else [])

    def analyse(t):
        d, missing = per_conf(confs, flow, eig, trace, info, args, t, light, rw_flav, bias if use_bias else None)
        if missing:
            nb = len(set(m[0] for m in missing if m[1] < 0))
            if nb:
                print("# WARNING: t = %g: %d configuration(s) without a .bias entry dropped" % (t, nb))
            missing = [m for m in missing if m[1] >= 0]
        if missing:
            nconf = len(set(m[0] for m in missing))
            print("# WARNING: t = %g: %d configuration(s) dropped, fewer than 2|nu| eigenvalues (e.g. conf %s flavour %d"
                  " nu %d has %d); measure with a larger --nev-q or use the --qref/--qref-t of the measurement"
                  % ((t, nconf, str(missing[0][0])) + missing[0][1:]))
        return d, jackknife(lambda x: observables(x, ml, H, N4, second), d, args.nbins)

    d, (val, err) = analyse(t_target)
    tused = d["t"][0]
    nz = np.mean(d["nu"] != 0)
    w = d["w"]
    ess = w.sum() ** 2 / (w ** 2).sum() / len(w)
    print("# flow time t = %.6g (t T^2 = %.5g); %d configurations used; fraction nu != 0: %.4f;"
          " reweighting effective sample fraction %.4f" % (tused, tused / nt ** 2, len(w), nz, ess))
    # selected modes of the first light flavour: distance from zero and gap to the next mode
    l0, ratio, gap = light[0], [], []
    for conf, nu in zip(d["conf"], d["nu"]):
        lam = eig.get(conf, {}).get(l0)
        k = 2 * abs(int(nu))
        if k and lam is not None and len(lam) > k:
            ratio += list(np.sqrt(lam[:k]) / ml)
            gap.append(lam[k] / lam[k - 1])
    if ratio:
        print("# selected modes (flavour %d): lambda/m_l median %.3g (10-90%%: %.3g-%.3g); next/last selected lambda^2:"
              " median %.3g (10-90%%: %.3g-%.3g)" % ((l0, np.median(ratio)) + tuple(np.percentile(ratio, [10, 90]))
                                                   + (np.median(gap),) + tuple(np.percentile(gap, [10, 90]))))
    an = np.abs(d["nu"])
    share = {k: w[an == k].sum() / w.sum() for k in range(int(an.max()) + 1)}
    print("# share of the weight by |nu|: " + "  ".join("%d: %.3g" % (k, v) for k, v in share.items() if v > 1e-4))
    print("# %s reweighting" % ("without" if args.no_rw else "with"))
    for n, v, e in zip(names, val, err):
        print("%-14s %s" % (n, fmt(v, e)))
    if args.a:
        conv = 1.0 / args.a ** 4
        print("%-14s %s fm^-4" % ("chi_top", fmt(val[0] * conv, err[0] * conv)))
        print("%-14s %s fm^-4" % ("A_eff", fmt(val[5] * conv, err[5] * conv)))
    if not args.no_rw:
        args.no_rw = True
        d0, (v0, e0) = analyse(t_target)
        args.no_rw = False
        print("# without reweighting (for comparison)")
        for n, v, e in zip(names[:6], v0[:6], e0[:6]):
            if n.startswith("  ["):
                continue
            print("%-14s %s" % (n, fmt(v, e)))

    if args.scan:
        print("\n# flow time scan\n#      t       t T^2   chi_top                C_top")
        for t in tmeas:
            _, (v, e) = analyse(t)
            print("%10.5f %8.5f   %-22s %s" % (t, t / nt ** 2, fmt(v[0], e[0]), fmt(v[2], e[2])))


if __name__ == "__main__":
    main()
