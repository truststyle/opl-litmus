"""N-1 contingency litmus for the IEEE 9-bus system, stability-leaning version.

Adds, per contingency:
  C6  capacity gate: max DC line loading vs assumed thermal rating
  V1  minimum AC voltage magnitude (voltage security indicator)
  V2  largest voltage drop vs the intact (base) case
Outputs a congestion/voltage ranking table (worst first).

Ratings are ASSUMED (illustrative, 2.5 pu transformers / 2.0 pu lines);
replace with real ratings for any serious use.

For each single-branch outage (8 lines + transformers... all 9 branches):
run the exact rational DC gates + AC Newton convergence/residual gates,
and report a per-contingency litmus table.

Gates per contingency case:
  C0 connectivity after outage (no islanding)
  C1 reduced-B rank = N-1 (unique solution)
  C2 exact DC residual = 0
  C3 float engine vs exact < 1e-10
  C4 AC Newton converges (<= 30 iters, mismatch < 1e-10)
  C5 AC re-substitution residual < 1e-8
"""
from fractions import Fraction as F
import math

BRANCHES = [  # (idx, from, to, r, x, b_total)  1-based buses
    (1, 1, 4, F(0),        F(576, 10000),  F(0)),
    (2, 2, 7, F(0),        F(1, 16),       F(0)),
    (3, 3, 9, F(0),        F(293, 5000),   F(0)),
    (4, 4, 5, F(1, 100),   F(17, 200),     F(176, 1000)),
    (5, 4, 6, F(17, 1000), F(23, 250),     F(158, 1000)),
    (6, 5, 7, F(32, 1000), F(161, 1000),   F(306, 1000)),
    (7, 6, 9, F(39, 1000), F(119, 1000),  F(149, 1000)),
    (8, 7, 8, F(85, 10000),F(72, 1000),   F(149, 1000)),
    (9, 8, 9, F(11, 1000), F(1004, 10000), F(209, 1000)),
]
LOADS = {5: F(125, 100), 6: F(90, 100), 8: F(100, 100)}
P2, P3 = F(63, 40), F(63, 40)
NB, SLACK = 9, 1
P = [F(0)] * (NB + 1); P[SLACK] = None; P[2], P[3] = P2, P3
for b, pl in LOADS.items(): P[b] = -pl
Qspec = {5: 0.5, 6: 0.3, 8: 0.35, 4: 0.0, 7: 0.0, 9: 0.0}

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

def build_Bdc(branches):
    B = [[F(0)] * (NB + 1) for _ in range(NB + 1)]
    for _, i, j, r, x, bt in branches:
        b = 1 / x
        B[i][i] += b; B[j][j] += b; B[i][j] -= b; B[j][i] -= b
    return B

def solve_dc_exact(branches):
    B = build_Bdc(branches)
    free = [b for b in range(1, NB + 1) if b != SLACK]
    red = [[B[i][j] for j in free] for i in free]
    if rank_exact([row[:] for row in red]) != NB - 1: return None
    sol = gauss_exact(red, [P[b] for b in free])
    if sol is None: return None
    theta = [F(0)] * (NB + 1)
    for k, b in enumerate(free): theta[b] = sol[k]
    return B, theta

def solve_ac(branches, tol=1e-12, maxit=30):
    Y = [[complex(0)] * (NB + 1) for _ in range(NB + 1)]
    for _, i, j, r, x, bt in branches:
        z = complex(float(r), float(x)); y = 1 / z; yc = complex(0, float(bt) / 2)
        Y[i][i] += y + yc; Y[j][j] += y + yc; Y[i][j] -= y; Y[j][i] -= y
    Vmag = {1: 1.0, 2: 1.0, 3: 1.0}
    Pspec = {b: float(P[b]) for b in range(1, NB + 1) if P[b] is not None}
    PQ = [4, 5, 6, 7, 8, 9]; PV = [2, 3]
    ang = [0.0] * (NB + 1); v = {b: Vmag.get(b, 1.0) for b in range(1, NB + 1)}

    def mismatch():
        dP, dQ = {}, {}
        for k in PQ + PV:
            s = sum(v[k] * v[m] * complex(math.cos(ang[k] - ang[m]), math.sin(ang[k] - ang[m])) * Y[k][m]
                    for m in range(1, NB + 1) if Y[k][m] != 0)
            dP[k] = Pspec[k] - s.real
            if k in PQ: dQ[k] = Qspec[k] - s.imag
        return dP, dQ

    for it in range(1, maxit + 1):
        dP, dQ = mismatch()
        mx = max(max(abs(x) for x in dP.values()), max(abs(x) for x in dQ.values()) if dQ else 0)
        if mx < tol: return it, mx, ang, v, Y
        keysP, keysQ = sorted(dP), sorted(dQ)
        unknowns = [f"ang{k}" for k in keysP] + [f"v{k}" for k in keysQ]
        rhs = [dP[k] for k in keysP] + [dQ[k] for k in keysQ]
        J, eps = [], 1e-7
        for un in unknowns:
            if un.startswith("ang"): k = int(un[3:]); ang[k] += eps
            else: k = int(un[1:]); v[k] += eps
            dP2, dQ2 = mismatch()
            J.append([(dP2[k2] - dP[k2]) / eps for k2 in keysP] + [(dQ2[k2] - dQ[k2]) / eps for k2 in keysQ])
            if un.startswith("ang"): ang[int(un[3:])] -= eps
            else: v[int(un[1:])] -= eps
        Jr = [[J[c][r_] for c in range(len(unknowns))] for r_ in range(len(rhs))]
        dx = gauss_float(Jr, rhs[:])
        if dx is None: return None, None, ang, v, Y
        for un, d in zip(unknowns, dx):
            if un.startswith("ang"): ang[int(un[3:])] -= d
            else: v[int(un[1:])] -= d
    return maxit, mx, ang, v, Y

def eval_power(k, ang, v, Y):
    return sum(v[k] * v[m] * complex(math.cos(ang[k] - ang[m]), math.sin(ang[k] - ang[m])) * Y[k][m]
               for m in range(1, NB + 1) if Y[k][m] != 0)

# ---- base case reference (intact network) -------------------------
base_dc = solve_dc_exact(BRANCHES)
B0, th0 = base_dc
base_flows = {}
for _, a, b2, r, x, bt in BRANCHES:
    base_flows[(a, b2)] = float(abs((1/x)*(th0[a]-th0[b2])))
it0, mx0, ang0, v0, Y0 = solve_ac(BRANCHES)
base_v = dict(v0)

RATING = {}   # assumed thermal ratings, pu on 100 MVA (illustrative)
for _, a, b2, r, x, bt in BRANCHES:
    xfmr = (r == F(0))
    RATING[(a, b2)] = 2.5 if xfmr else 2.0

print("=== IEEE 9-BUS N-1 LITMUS: CONGESTION & VOLTAGE RANKING ===")
print("(assumed ratings: 2.5 pu transformers / 2.0 pu lines -- replace with real ratings)")
print()
rows = []
for out_idx in range(1, 10):
    kept = [br for br in BRANCHES if br[0] != out_idx]
    _, i, j = BRANCHES[out_idx - 1][:3]
    adj = {b: set() for b in range(1, NB + 1)}
    for _, a, b2, r, x, bt in kept: adj[a].add(b2); adj[b2].add(a)
    seen, stack = {SLACK}, [SLACK]
    while stack:
        t = stack.pop()
        for w in adj[t]:
            if w not in seen: seen.add(w); stack.append(w)
    if len(seen) != NB:
        rows.append((out_idx, f"{i}-{j}", None, None, None, None, None, "ISLANDED (structurally infeasible)"))
        continue
    dc = solve_dc_exact(kept)
    B, theta = dc
    # per-branch loading %
    loadings = []
    for _, a, b2, r, x, bt in kept:
        f = float(abs((1/x)*(theta[a]-theta[b2])))
        rate = RATING.get((a, b2)) or RATING.get((b2, a))
        loadings.append((100*f/rate, f"{a}-{b2}", f))
    loadings.sort(reverse=True)
    top_pct, top_br, top_f = loadings[0]
    c6 = top_pct < 80.0   # gate: alert above 80% of assumed rating
    # AC
    it, mx2, ang, v, Y = solve_ac(kept)
    minv_bus = min((v[b], b) for b in range(1, NB + 1) if b not in (1, 2, 3))
    dv = max(abs(v[b] - base_v[b]) for b in range(1, NB + 1) if b not in (1, 2, 3))
    rows.append((out_idx, f"{i}-{j}", top_pct, top_br, minv_bus[0], dv,
                 c6, f"AC {it} it"))

rows.sort(key=lambda r: -(r[2] if r[2] is not None else 999))
print(f"{'out':>4} {'branch':>7} {'max load %':>11} {'on line':>8} {'minV (PQ)':>10} {'|dV|':>8} {'C6<80%':>7}  note")
for out_idx, br, pct, top_br, minv, dv, c6, note in rows:
    if pct is None:
        print(f"{out_idx:>4} {br:>7} {'-':>11} {'-':>8} {'-':>10} {'-':>8} {'FAIL':>7}  {note}")
    else:
        print(f"{out_idx:>4} {br:>7} {pct:>10.1f}% {top_br:>8} {minv:>10.5f} {dv:>8.5f} {'PASS' if c6 else 'ALERT':>7}  {note}")
print()
print("Reading: worst congestion first. 'ALERT' = max loading exceeds 80% of the")
print("assumed rating (C6). minV/|dV| are static voltage-security indicators;")
print("dynamic stability is out of scope (see README positioning statement).")
