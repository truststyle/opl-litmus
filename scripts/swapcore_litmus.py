#!/usr/bin/env python3
"""SWAPCORE rev 2 (2026-12-11) - one computation core, two vocabulary packs.

The question this file answers by execution:
  "Power, comms and logistics ran the same computation. Can the computation
   logic itself be swapped?"

Two swap axes, kept strictly separate:

  AXIS 1  VOCABULARY SWAP. The pack sits ON THE RESULT PATH: each pack
          supplies its own instance numbers (graph, sources, sinks,
          capacities, split coefficients, normalization base, margin
          spec) plus its nouns and unit names. The pipeline reads ONLY
          pack data; nothing about the instance is hard-coded in the
          core. GATE 1 then compares the two pack-feds end to end and
          FAILS on any divergence: a mis-transcribed digit in either
          pack, or a leaked constant in the core, breaks it. (Rev 1
          tautology, flagged in peer review, removed: the pipeline no
          longer runs pack-blind on shared constants.)

  AXIS 2  ENGINE SWAP. The same pipeline can run different engines on the
          same pack instance: an exact-rational linear screen (node
          balance + split coefficients), a float linear screen
          (agreement check), and a nonlinear Newton engine (margin
          score). Engines MOVE the numbers; vocabulary packs do not.
          A readout at the end shows two engines side by side.

Honest scope of GATE 1: the logistics instance is a declared translation
of the power instance, so invariance is a consequence of the mapping, and
the gate is a regression check against transcription errors. It is NOT
evidence that real logistics obeys this model (synthetic translated
benchmark; NOT operational logistics data; assumed capacities
illustrative).

Boundary conventions (both archived in the standard-system logs):
  C6 classifier: max utilization >= 80% -> ALERT (exactly 80.0 warns).
  R1 relief: the exact-sensitivity recipe lands exactly on the 80% line
  by construction (target = 0.8 x capacity); landing at or below it is
  the protocol's success criterion (PASS at 80.0). A state sitting
  exactly at 80.0% would still read ALERT under the C6 classifier; R1 is
  the relief protocol's own verdict, not a re-classification.
  R2 relief: no OTHER edge over capacity (100%). The warn band 80-100%
  on other edges does not fail R2; the relief must merely create no new
  overload.

Margin score S: declared synthetic analogue (voltage-like), computed on
the normalized instance (flows divided by the pack's declared base,
score_norm; the auxiliary potentials then rescale by the same factor and
the score is unit-invariant). Ranking readout only; it feeds no gate.

Gates per closure (full single-failure enumeration, all 9 edges):
  C0 connectivity after closure
  C1 reduced split-matrix rank = N-1 (unique feasible routing)
  C2 exact-rational routing residual = 0
  C3 float engine vs exact < 1e-10
  C6 capacity gate (verdict classifier, boundary as above)
  S1 min margin score (readout, never a gate)

Engines carried from the user's public repo truststyle/opl-litmus (MIT):
powerflow/ieee9_n1_litmus.py, powerflow/ieee9_n1_stability.py,
powerflow/ieee9_c6_relief.py, scripts/logistics9_litmus.py.

Rev 2 changes (peer review 2026-12-11, reviewer: user):
  1. packs moved onto the result path; GATE 1 is now a real check.
  2. dead first Jr definition removed (leftover scaffolding; results
     were unaffected because the second definition overwrote it).
  3. R2 label sharpened: "over capacity (100%)", not "exceedance".
  4. boundary conventions documented explicitly (above).
  5. S-score role stated explicitly (above).

Scope: static screening only. Stdlib only (fractions, math). No em dashes.
"""
from fractions import Fraction as F
import math

# ================= CORE ENGINES (no domain nouns, no instance data) ============

def gauss_exact(A, rhs):
    n = len(rhs); A = [row[:] for row in A]; b = rhs[:]
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i][c] != 0), None)
        if piv is None: return None
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]; A[c] = [x / pv for x in A[c]]; b[c] /= pv
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * bb for a, bb in zip(A[i], A[c])]; b[i] -= f * b[c]
    return b

def gauss_float(A, b):
    n = len(b); A = [row[:] for row in A]; b = b[:]
    for c in range(n):
        piv = max(range(c, n), key=lambda i: abs(A[i][c]))
        if abs(A[piv][c]) == 0.0: return None
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]; A[c] = [x / pv for x in A[c]]; b[c] /= pv
        for i in range(n):
            if i != c and A[i][c] != 0.0:
                f = A[i][c]
                A[i] = [a - f * bb for a, bb in zip(A[i], A[c])]; b[i] -= f * b[c]
    return b

def rank_exact(M):
    M = [row[:] for row in M]; r = 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]; M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
        r += 1
    return r

def connected(net, edges):
    adj = {b: set() for b in range(1, net["nb"] + 1)}
    for i, j, cat, r, x, bt in edges:
        adj[i].add(j); adj[j].add(i)
    seen, stack = {net["slack"]}, [net["slack"]]
    while stack:
        t = stack.pop()
        for w in adj[t]:
            if w not in seen: seen.add(w); stack.append(w)
    return len(seen) == net["nb"]

def build_B(net, edges):
    nb = net["nb"]
    B = [[F(0)] * (nb + 1) for _ in range(nb + 1)]
    for i, j, cat, r, x, bt in edges:
        s = 1 / x
        B[i][i] += s; B[j][j] += s; B[i][j] -= s; B[j][i] -= s
    return B

def solve_linear_exact(net, edges):
    """C1 unique feasible routing: reduced split matrix, exact rationals."""
    nb, slack = net["nb"], net["slack"]
    B = build_B(net, edges)
    free = [b for b in range(1, nb + 1) if b != slack]
    red = [[B[i][j] for j in free] for i in free]
    if rank_exact([row[:] for row in red]) != nb - 1: return None
    sol = gauss_exact(red, [net["inj"][b] for b in free])
    if sol is None: return None
    th = [F(0)] * (nb + 1)
    for k, b in enumerate(free): th[b] = sol[k]
    return B, th, red, free

def residual_exact(net, B, th):
    return sum(abs(sum(B[i][j] * th[j] for j in range(1, net["nb"] + 1))
                   - net["inj"][i])
               for i in range(1, net["nb"] + 1) if i != net["slack"])

def float_agreement(net, edges):
    """C3: float engine vs exact engine on the same routing problem."""
    nb, slack = net["nb"], net["slack"]
    B = build_B(net, edges)
    free = [b for b in range(1, nb + 1) if b != slack]
    ex = gauss_exact([[B[i][j] for j in free] for i in free],
                     [net["inj"][b] for b in free])
    fl = gauss_float([[float(B[a][b]) for b in free] for a in free],
                     [float(net["inj"][b]) for b in free])
    if ex is None or fl is None: return False
    return max(abs(float(a) - b) for a, b in zip(ex, fl)) < 1e-10

def solve_nonlinear(net, edges, tol=1e-12, maxit=30):
    """Newton engine: margin score S (synthetic analogue, declared).
    Runs on the NORMALIZED instance (flows divided by score_norm), so the
    score is unit-invariant across packs. Ranking readout only."""
    nb, slack = net["nb"], net["slack"]
    norm = net["score_norm"]
    Y = [[complex(0)] * (nb + 1) for _ in range(nb + 1)]
    for i, j, cat, r, x, bt in edges:
        z = complex(float(r), float(x)); y = 1 / z
        yc = complex(0, float(bt) / 2)
        Y[i][i] += y + yc; Y[j][j] += y + yc; Y[i][j] -= y; Y[j][i] -= y
    Pspec = {b: float(net["inj"][b] / norm) for b in range(1, nb + 1)
             if net["inj"][b] is not None}
    pv = sorted(net["sources"])
    pq = sorted(b for b in range(1, nb + 1)
                if b != slack and b not in net["sources"])
    qspec = net["qspec"]; vmag = net["vmag"]
    ang = {b: 0.0 for b in range(1, nb + 1)}
    v = {b: float(vmag.get(b, 1)) for b in range(1, nb + 1)}
    def mismatch():
        dP, dQ = {}, {}
        for k in pv + pq:
            s = sum(v[k] * v[m] * complex(math.cos(ang[k] - ang[m]),
                    math.sin(ang[k] - ang[m])) * Y[k][m]
                    for m in range(1, nb + 1) if Y[k][m] != 0)
            dP[k] = Pspec[k] - s.real
            if k in pq: dQ[k] = float(qspec[k]) - s.imag
        return dP, dQ
    for it in range(1, maxit + 1):
        dP, dQ = mismatch()
        mx = max(max(abs(x) for x in dP.values()),
                 max(abs(x) for x in dQ.values()) if dQ else 0)
        if mx < tol: return it, mx, ang, v
        keysP, keysQ = sorted(dP), sorted(dQ)
        unknowns = [f"ang{k}" for k in keysP] + [f"v{k}" for k in keysQ]
        rhs = [dP[k] for k in keysP] + [dQ[k] for k in keysQ]
        J, eps = [], 1e-7
        for un in unknowns:
            if un.startswith("ang"): k = int(un[3:]); ang[k] += eps
            else: k = int(un[1:]); v[k] += eps
            dP2, dQ2 = mismatch()
            J.append([(dP2[k2] - dP[k2]) / eps for k2 in keysP]
                     + [(dQ2[k2] - dQ[k2]) / eps for k2 in keysQ])
            if un.startswith("ang"): ang[int(un[3:])] -= eps
            else: v[int(un[1:])] -= eps
        Jr = [[J[c][r_] for c in range(len(unknowns))] for r_ in range(len(rhs))]
        dx = gauss_float(Jr, rhs[:])
        if dx is None: return None, None, ang, v
        for un, d in zip(unknowns, dx):
            if un.startswith("ang"): ang[int(un[3:])] -= d
            else: v[int(un[1:])] -= d
    return maxit, mx, ang, v

def loadings_exact(net, edges, th):
    out = []
    for a, b, cat, r, x, bt in edges:
        f = abs((1 / x) * (th[a] - th[b]))
        out.append((100 * f / net["cap"][cat], (a, b), f, cat))
    out.sort(key=lambda t: -t[0])
    return out

def sensitivity(red, free, slack, gen_bus, a, b, x_line):
    """Exact shift factor: how the signed flow on (a,b) answers a unit
    production change at gen_bus (the balancer absorbs)."""
    e = [F(1) if bb == gen_bus else F(0) for bb in free]
    dth = gauss_exact([row[:] for row in red], e)
    dmap = {slack: F(0)}
    for k, bb in enumerate(free): dmap[bb] = dth[k]
    return (1 / x_line) * (dmap[a] - dmap[b])

def ac_real_flow(ang, v, i, j, r, x):
    """Nonlinear-engine flow on one edge (readout for the engine-swap axis)."""
    g = r / (r * r + x * x); b = -x / (r * r + x * x)
    dth = ang[i] - ang[j]
    return v[i] * v[i] * g - v[i] * v[j] * (g * math.cos(dth) + b * math.sin(dth))

# ================= VOCABULARY PACKS (nouns, units, AND instance data) ========
# Each pack is self-contained: graph, sources, sinks, capacities, split
# coefficients, normalization base, margin spec, labels, units. The declared
# mapping in the logistics pack states where its numbers come from; nothing
# is shared between the packs in code.

POWER = dict(
    title="POWER EDITION: IEEE 9-bus (Anderson-Fouad), the public standard test system",
    provenance="(a) observed source: public standard test system, engines from the "
               "public repo truststyle/opl-litmus (MIT). Ratings assumed, illustrative.",
    node={1: "B1", 2: "B2", 3: "B3", 4: "B4", 5: "B5", 6: "B6", 7: "B7", 8: "B8", 9: "B9"},
    unit_flow="MW",
    edge_cat={"A": "transformer", "T": "line"},
    prod_disp="generation P2/P3 = 157.5 MW each; the slack bus absorbs the rest",
    margin_name="min voltage magnitude V1 (readout, pu)",
    enum_title="N-1 contingency enumeration, all 9 branches",
    fail_note="islanding: the separated region has no supply (structurally infeasible)",
    shift_disp="redispatch",
    mapping=None,
    instance=dict(
        nb=9, slack=1,
        sources={2: F(1575, 10), 3: F(1575, 10)},          # MW
        sinks={5: F(125), 6: F(90), 8: F(100)},           # MW
        zero=[4, 7, 9],
        cap={"A": F(250), "T": F(200)},                    # MW, assumed
        score_norm=F(100),                                 # MVA base (per-unit)
        qspec={4: F(0), 5: F(1, 2), 6: F(3, 10),
               7: F(0), 8: F(7, 20), 9: F(0)},
        vmag={1: F(1), 2: F(1), 3: F(1)},
        edges=[  # (from, to, category, r, split coeff x, loop coeff b); x in pu
            (1, 4, "A", F(0),        F(576, 10000), F(0)),
            (2, 7, "A", F(0),        F(1, 16),      F(0)),
            (3, 9, "A", F(0),        F(293, 5000),  F(0)),
            (4, 5, "T", F(1, 100),   F(17, 200),    F(176, 1000)),
            (4, 6, "T", F(17, 1000), F(23, 250),    F(158, 1000)),
            (5, 7, "T", F(32, 1000), F(161, 1000),  F(306, 1000)),
            (6, 9, "T", F(39, 1000), F(119, 1000),  F(149, 1000)),
            (7, 8, "T", F(85, 10000), F(72, 1000),  F(149, 1000)),
            (8, 9, "T", F(11, 1000), F(1004, 10000), F(209, 1000)),
        ],
    ),
)

LOGISTICS = dict(
    title="LOGISTICS EDITION: LOGISTICS9, a declared translation of the SAME instance",
    provenance="(b) declared: numbers per the declared mapping below. "
               "NOT operational logistics data; assumed capacities illustrative.",
    node={1: "F1", 2: "F2", 3: "F3", 4: "R4", 5: "D5", 6: "D6", 7: "R7", 8: "D8", 9: "R9"},
    unit_flow="t/day",
    edge_cat={"A": "access road", "T": "trunk road"},
    prod_disp="production F2/F3 = 157.5 t/day each; F1 (balancer) absorbs the rest",
    margin_name="min service-margin score S (synthetic analogue; ranking only)",
    enum_title="単一障害の全列挙（全9枝）",
    fail_note="工場の孤立（構造的に成立しない）",
    shift_disp="production shift",
    mapping="""DECLARED MAPPING (宣言された対応; all conversions stated, none hidden):
  1 pu (100 MVA base)             -> 100 トン/日 (throughput unit)
  generator buses 1/2/3            -> factories F1 (balancer) / F2 / F3
  load buses 5/6/8                -> demand centers D5/D6/D8 (125/90/100 トン/日)
  no-load buses 4/7/9             -> relay nodes R4/R7/R9
  transformers (r = 0 branches)    -> access roads (capacity 250 トン/日, assumed)
  transmission lines              -> trunk roads (capacity 200 トン/日, assumed)
  branch reactance x (pu)         -> routing split coefficient (same numbers)
  AC voltage magnitude (pu)       -> service-margin score S (synthetic analogue)
  transport loss                  -> 0 by convention (conservation gate checks
                                     production == demand exactly)""",
    instance=dict(
        nb=9, slack=1,
        sources={2: F(1575, 10), 3: F(1575, 10)},          # t/day
        sinks={5: F(125), 6: F(90), 8: F(100)},           # t/day
        zero=[4, 7, 9],
        cap={"A": F(250), "T": F(200)},                    # t/day, assumed
        score_norm=F(100),                                 # declared score base
        qspec={4: F(0), 5: F(1, 2), 6: F(3, 10),
               7: F(0), 8: F(7, 20), 9: F(0)},
        vmag={1: F(1), 2: F(1), 3: F(1)},
        edges=[  # (from, to, category, r, split coeff, loop coeff); declared
            (1, 4, "A", F(0),        F(576, 10000), F(0)),
            (2, 7, "A", F(0),        F(1, 16),      F(0)),
            (3, 9, "A", F(0),        F(293, 5000),  F(0)),
            (4, 5, "T", F(1, 100),   F(17, 200),    F(176, 1000)),
            (4, 6, "T", F(17, 1000), F(23, 250),    F(158, 1000)),
            (5, 7, "T", F(32, 1000), F(161, 1000),  F(306, 1000)),
            (6, 9, "T", F(39, 1000), F(119, 1000),  F(149, 1000)),
            (7, 8, "T", F(85, 10000), F(72, 1000),  F(149, 1000)),
            (8, 9, "T", F(11, 1000), F(1004, 10000), F(209, 1000)),
        ],
    ),
)

# ================= PIPELINE (reads ONLY pack data) ============================

WARN = F(80)   # C6 warn line: at or above -> ALERT (exactly 80.0 warns)

def make_net(pack):
    inst = pack["instance"]
    nb = inst["nb"]
    inj = {b: F(0) for b in range(1, nb + 1)}
    inj[inst["slack"]] = None
    for b, p in inst["sources"].items(): inj[b] = inj[b] + p
    for b, d in inst["sinks"].items(): inj[b] = inj[b] - d
    return dict(nb=nb, slack=inst["slack"], inj=inj,
                cap=inst["cap"], score_norm=inst["score_norm"],
                qspec=inst["qspec"], vmag=inst["vmag"],
                sources=inst["sources"], edges=inst["edges"])

def run_battery(pack):
    """Full registered battery on the pack's own instance. Returns structured
    results. GATE 1 (in main) compares two calls with different packs."""
    net = make_net(pack)
    edges = net["edges"]
    res = {}
    tot_src = sum(net["inj"][b] for b in net["sources"])
    tot_snk = -sum(net["inj"][b] for b in range(1, net["nb"] + 1)
                   if net["inj"][b] is not None and net["inj"][b] < 0)
    res["conservation"] = (tot_src == tot_snk)
    res["connected_intact"] = connected(net, edges)
    base = solve_linear_exact(net, edges)
    res["c1_intact"] = base is not None
    B0, th0, _, _ = base
    res["c2_intact"] = (residual_exact(net, B0, th0) == 0)
    res["c3_intact"] = float_agreement(net, edges)
    _, _, _, v0 = solve_nonlinear(net, edges)
    res["min_margin_intact"] = min(v0[b] for b in range(1, net["nb"] + 1)
                                   if b not in (net["slack"],) + tuple(net["sources"]))

    rows = []
    for out_idx, edge in enumerate(edges, start=1):
        i, j, cat = edge[0], edge[1], edge[2]
        kept = [e for k, e in enumerate(edges, start=1) if k != out_idx]
        if not connected(net, kept):
            rows.append(dict(out=out_idx, i=i, j=j, cat=cat, conn=False,
                            verdict="FAIL(structure)"))
            continue
        B, th, red, free = solve_linear_exact(net, kept)
        c2 = residual_exact(net, B, th) == 0
        c3 = float_agreement(net, kept)
        ls = loadings_exact(net, kept, th)
        top_pct, top_edge, top_flow, top_cat = ls[0]
        it, mx, ang, v = solve_nonlinear(net, kept)
        minS = min(v[b] for b in range(1, net["nb"] + 1)
                   if b not in (net["slack"],) + tuple(net["sources"]))
        verdict = "PASS" if top_pct < WARN else "ALERT"
        rows.append(dict(out=out_idx, i=i, j=j, cat=cat, conn=True,
                         c2=c2, c3=c3, top_pct=top_pct, top_edge=top_edge,
                         top_flow=top_flow, top_cat=top_cat, minS=minS,
                         verdict=verdict, ac_it=it))

    relief = []
    for row in rows:
        if row["verdict"] != "ALERT": continue
        kept = [e for k, e in enumerate(edges, start=1) if k != row["out"]]
        a, b = row["top_edge"]
        xl = next(x for (aa, bb, cat, r, x, bt) in kept if (aa, bb) == (a, b))
        B, th, red, free = solve_linear_exact(net, kept)
        fs = (1 / xl) * (th[a] - th[b])
        cap = net["cap"][row["top_cat"]]
        target = F(8, 10) * cap
        f_target = target if fs > 0 else -target
        cands = []
        for g in net["sources"]:
            s = sensitivity(red, free, net["slack"], g, a, b, xl)
            if s == 0: continue
            d = (f_target - fs) / s
            pg = net["inj"][g] + d
            if 0 <= pg <= F(3) * net["score_norm"]: cands.append((abs(d), g, d, s))
        _, gen, d, s = min(cands)
        net2 = dict(net); inj2 = dict(net["inj"])
        inj2[gen] = net["inj"][gen] + d
        net2["inj"] = inj2
        B2, th2, _, _ = solve_linear_exact(net2, kept)
        ls2 = loadings_exact(net2, kept, th2)
        tgt = [t for t in ls2 if t[1] == (a, b)][0]
        others = [t for t in ls2 if t[1] != (a, b)]
        worst = max(others, key=lambda t: t[0])
        relief.append(dict(out=row["out"], gen=gen, d=d, sens=s,
                           r1=(tgt[0] <= WARN), r2=(worst[0] <= F(100)),
                           r3=(residual_exact(net2, B2, th2) == 0),
                           final=tgt[0], worst_edge=worst[1],
                           worst_pct=worst[0]))
    res["rows"] = rows
    res["relief"] = relief
    return res

# ================= RENDERERS ================================================

def edge_label(pack, i, j, cat):
    return f"{pack['node'][i]}-{pack['node'][j]} ({pack['edge_cat'][cat]})"

def render(pack, res):
    u = pack["unit_flow"]
    print("=" * 78)
    print(f"RENDER: {pack['title']}")
    print(pack["provenance"])
    if pack["mapping"]:
        print(pack["mapping"])
    print()
    print("[front stage, intact network]")
    print(f"  conservation (production == demand, loss = 0): "
          f"{'PASS' if res['conservation'] else 'FAIL'}")
    print(f"  C0 connectivity: {'PASS' if res['connected_intact'] else 'FAIL'}")
    print(f"  C1 unique feasible routing: {'PASS' if res['c1_intact'] else 'FAIL'}")
    print(f"  C2 exact residual = 0: {'PASS' if res['c2_intact'] else 'FAIL'}")
    print(f"  C3 float vs exact < 1e-10: {'PASS' if res['c3_intact'] else 'FAIL'}")
    print(f"  {pack['margin_name']}, intact: {res['min_margin_intact']:.5f}"
          " (new readout, not in the archived table)")
    print(f"  {pack['prod_disp']}")
    print()
    print(f"[{pack['enum_title']}]")
    print(f"{'closure':<22}{'C0':>4}{'C2':>5}{'C3':>5}"
          f"{'max util':>10}{'on edge':>10}{'minS':>9}  verdict")
    for r in res["rows"]:
        lab = edge_label(pack, r["i"], r["j"], r["cat"])
        if not r["conn"]:
            print(f"{lab:<22}{'F':>4}{'.':>5}{'.':>5}{'-':>10}{'-':>10}{'-':>9}"
                  f"  FAIL(構造)  {pack['fail_note']}")
            continue
        print(f"{lab:<22}{'P':>4}{'P' if r['c2'] else 'F':>5}"
              f"{'P' if r['c3'] else 'F':>5}"
              f"{float(r['top_pct']):>9.1f}%"
              f"{pack['node'][r['top_edge'][0]] + '-' + pack['node'][r['top_edge'][1]]:>10}"
              f"{r['minS']:>9.3f}  {r['verdict']}")
    print()
    print(f"[relief leg: {pack['shift_disp']}, exact sensitivity, then full re-verify]")
    for x in res["relief"]:
        row = next(r for r in res["rows"] if r["out"] == x["out"])
        print(f"  ALERT closure {pack['node'][row['i']]}-{pack['node'][row['j']]}:")
        print(f"    shift at {pack['node'][x['gen']]} by {float(x['d']):.1f} {u}"
              f" (sensitivity {float(x['sens']):+.4f}, exact), balancer absorbs")
        print(f"    R1 target back to <= 80%: {float(x['final']):.1f}% -> "
              f"{'PASS' if x['r1'] else 'FAIL'}")
        print(f"    R2 no other edge over capacity (worst other "
              f"{pack['node'][x['worst_edge'][0]]}-{pack['node'][x['worst_edge'][1]]}"
              f" {float(x['worst_pct']):.1f}%): {'PASS' if x['r2'] else 'FAIL'}")
        print(f"    R3 exact residual still 0: {'PASS' if x['r3'] else 'FAIL'}")
    print()

# ================= GATES ======================================================

EXPECTED = {  # archived anchor: standard-system N-1 stability + relief logs
    "5-7": (107.5, 0.86655), "6-9": (107.5, 0.88350),
    "7-8": (78.8, 0.93139),  "8-9": (78.8, 0.94026),
    "4-5": (63.0, 0.79177),  "4-6": (63.0, 0.90512),
}

def proj_rows(res):
    return [(r["out"], r["verdict"],
             None if not r["conn"] else
             (round(float(r["top_pct"]), 1), r["top_edge"], round(r["minS"], 5)))
            for r in res["rows"]]

def proj_relief(res):
    return [(x["out"], x["gen"], float(x["d"]), x["r1"], x["r2"], x["r3"],
             round(float(x["final"]), 1)) for x in res["relief"]]

def main():
    print("SWAPCORE rev 2 (2026-12-11): one computation core, two vocabulary packs")
    print("static screening; synthetic translated benchmark; stdlib only")
    print()
    res_p = run_battery(POWER)      # pack on the result path: no shared constants
    res_l = run_battery(LOGISTICS)  # independent instance data, same pipeline
    render(POWER, res_p)
    render(LOGISTICS, res_l)

    print("=" * 78)
    print("GATE 1: vocabulary-swap invariance (packs feed the pipeline; falsifiable)")
    same_rows = proj_rows(res_p) == proj_rows(res_l)
    same_relief = proj_relief(res_p) == proj_relief(res_l)
    n = len(res_p["rows"])
    print(f"  two battery runs, one per pack, each on its own instance data:")
    print(f"  closure rows identical: {'PASS' if same_rows else 'FAIL'} "
          f"({n} closures, verdicts and numbers bit-for-bit)")
    print(f"  relief rows identical:  {'PASS' if same_relief else 'FAIL'}")
    g1 = same_rows and same_relief
    print(f"  GATE 1: {'PASS' if g1 else 'FAIL'} (any mis-transcribed digit in")
    print(f"  either pack, or any hard-coded leak in the core, would fail here)")
    print(f"  honest scope: certified consistency of the declared translation,")
    print(f"  NOT domain equivalence (synthetic translated benchmark)")
    print()

    print("GATE 2: archived anchor (vs the standard-system logs)")
    g2 = True
    for r in res_l["rows"]:
        key = f"{r['i']}-{r['j']}"
        if not r["conn"]:
            print(f"  closure {key}: FAIL(構造) (islanding archived)")
            continue
        ep, es = EXPECTED[key]
        ok = abs(float(r["top_pct"]) - ep) <= 0.05 and abs(r["minS"] - es) <= 5e-4
        if not ok:
            g2 = False
            print(f"  MISMATCH at {key}: got ({float(r['top_pct']):.1f}, "
                  f"{r['minS']:.5f}) expected ({ep}, {es})")
    n_fail = sum(1 for r in res_l["rows"] if not r["conn"])
    g2 = g2 and n_fail == 3
    vc = [r["verdict"] for r in res_l["rows"]]
    print(f"  verdict census: ALERT {vc.count('ALERT')}, FAIL(構造) {n_fail}, "
          f"PASS {vc.count('PASS')} (archived: 2 / 3 / 4)")
    print(f"  GATE 2: {'PASS' if g2 else 'FAIL'}")
    print()

    print("GATE 3: relief re-verify (both ALERT closures)")
    g3 = all(x["r1"] and x["r2"] and x["r3"] and x["final"] == F(80)
             for x in res_l["relief"]) and len(res_l["relief"]) == 2
    print(f"  both ALERTs closed to exactly 80.0% with R1/R2/R3 PASS: "
          f"{'PASS' if g3 else 'FAIL'}")
    print(f"  (boundary note: exactly 80.0 still reads ALERT under C6;")
    print(f"   R1 is the relief protocol's own success verdict)")
    print()

    print("AXIS 2 readout: engine swap on the same closures (numbers move)")
    net = make_net(POWER)
    edges = net["edges"]
    for r in res_p["rows"]:
        if r["verdict"] != "ALERT": continue
        kept = [e for k, e in enumerate(edges, start=1) if k != r["out"]]
        it, mx, ang, v = solve_nonlinear(net, kept)
        a, b = r["top_edge"]
        er, exl = next((rr, xx) for (aa, bb, cat, rr, xx, bt) in kept
                       if (aa, bb) == (a, b))
        pac = ac_real_flow(ang, v, a, b, float(er), float(exl))
        # normalize flow to display units before dividing by display capacity
        pac_disp = pac * float(net["score_norm"])
        util_ac = 100 * abs(pac_disp) / float(net["cap"][r["top_cat"]])
        print(f"  closure {r['i']}-{r['j']}, edge {a}-{b}: "
              f"linear screen {float(r['top_pct']):.1f}% vs "
              f"nonlinear engine {util_ac:.1f}% (Newton {it} iters; readout only: "
              "C6 in the battery uses the linear screen)")
    print()
    print("reading of the two axes:")
    print("  vocabulary swap: zero digits moved (GATE 1). The five-gate grammar")
    print("  is part of the computation, so it travels with the numbers.")
    print("  engine swap: digits move (AXIS 2 readout). The gates still run;")
    print("  which engine feeds which gate is a declared convention, and the")
    print("  convention itself is checkable (C2/C3 compare two engines already).")
    print()
    print(f"OVERALL: GATE1 {'PASS' if g1 else 'FAIL'}, GATE2 {'PASS' if g2 else 'FAIL'}, "
          f"GATE3 {'PASS' if g3 else 'FAIL'}")

if __name__ == "__main__":
    main()
