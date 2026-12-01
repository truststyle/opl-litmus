"""IEEE 9-bus (WSCC/Anderson-Fouad) precondition litmus tester.
Part 1: exact rational DC power flow gates (G0-G6).
Part 2: AC Newton power flow in floats + residual gate (G7-G8).
All data rational by construction (per-unit on 100 MVA base).
"""
from fractions import Fraction as F

# ---------- IEEE 9-bus data (Anderson & Fouad), pu on 100 MVA ----------
BRANCHES = [  # (from, to, r, x, b_total)  1-based bus numbers
    (1, 4, F(0),       F(576, 10000), F(0)),       # transformer
    (2, 7, F(0),       F(625, 10000), F(0)),       # transformer (x=1/16)
    (3, 9, F(0),       F(293, 5000),  F(0)),       # transformer
    (4, 5, F(1, 100),  F(17, 200),    F(176, 1000)),
    (4, 6, F(17, 1000),F(23, 250),    F(158, 1000)),
    (5, 7, F(32, 1000),F(161, 1000),  F(306, 1000)),
    (6, 9, F(39, 1000),F(119, 1000),  F(149, 1000)),
    (7, 8, F(85, 10000),F(72, 1000),  F(149, 1000)),
    (8, 9, F(11, 1000), F(1004, 10000),F(209, 1000)),
]
LOADS = {5: F(125, 100) + 0, 6: F(90, 100), 8: F(100, 100)}   # P loads (pu) -> 1.25, 0.9, 1.0
P2, P3 = F(63, 40), F(63, 40)          # gen2 = gen3 = 1.575 pu (sum balances loads)
NB = 9
SLACK = 1
P = [F(0)] * (NB + 1)                  # 1-based
P[SLACK] = None                        # unknown
P[2], P[3] = P2, P3
for b, pl in LOADS.items(): P[b] = -pl

GATES = []
def gate(name, ok, detail=""): GATES.append((name, bool(ok), detail))

def gauss_exact(A, rhs):
    n = len(rhs); A = [row[:] for row in A]; b = rhs[:]
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i][c] != 0), None)
        assert piv is not None, "singular"
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]; A[c] = [x / pv for x in A[c]]; b[c] /= pv
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * bb for a, bb in zip(A[i], A[c])]; b[i] -= f * b[c]
    return b

def build_Bdc(branches, nb=NB):
    B = [[F(0)] * (nb + 1) for _ in range(nb + 1)]
    for i, j, r, x, bt in branches:
        b = 1 / x
        B[i][i] += b; B[j][j] += b; B[i][j] -= b; B[j][i] -= b
    return B

# ================= Part 1: exact DC gates =================
# G0: known injections balance (slack absorbs the rest)
known = [-P[b] if b != SLACK and P[b] is not None else 0 for b in range(1, NB + 1)]
total_load = sum(LOADS.values())
gate("G0 gen dispatch equals load", P2 + P3 == total_load, f"gen={P2+P3} load={total_load}")

# G1: connectivity
adj = {i: set() for i in range(1, NB + 1)}
for i, j, *_ in BRANCHES: adj[i].add(j); adj[j].add(i)
seen, stack = {SLACK}, [SLACK]
while stack:
    v = stack.pop()
    for w in adj[v]:
        if w not in seen: seen.add(w); stack.append(w)
gate("G1 network connectivity", len(seen) == NB, f"{len(seen)}/{NB} buses")

# G2: B' symmetric, no self-loops, diagonal positive
Bdc = build_Bdc(BRANCHES)
sym = all(Bdc[i][j] == Bdc[j][i] for i in range(1, NB + 1) for j in range(1, NB + 1))
posd = all(Bdc[i][i] > 0 for i in range(1, NB + 1))
gate("G2 Bdc symmetric + positive diagonal", sym and posd, f"sym={sym}, posdiag={posd}")

# G3: rank of reduced Bdc = N-1 (unique solution)
def rank_exact(M):
    M = [row[:] for row in M]; r = 0
    cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]; M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
        r += 1
    return r
free = [b for b in range(1, NB + 1) if b != SLACK]
red = [[Bdc[i][j] for j in free] for i in free]
rk = rank_exact(red)
gate("G3 reduced-Bdc rank = N-1", rk == NB - 1, f"rank={rk}, N-1={NB-1}")

# exact DC solve
rhs = [P[b] for b in free]
sol = gauss_exact(red, rhs)
theta = [F(0)] * (NB + 1)
for k, b in enumerate(free): theta[b] = sol[k]

# G4: exact residual
res = sum(abs(sum(Bdc[i][j] * theta[j] for j in range(1, NB + 1)) - P[i])
          for i in range(1, NB + 1) if i != SLACK)
gate("G4 exact DC residual = 0", res == 0, f"residual={res}")

# G5: float engine cross-check
def gauss_float(A, b):
    n = len(b); A = [row[:] for row in A]; b = b[:]
    for c in range(n):
        piv = max(range(c, n), key=lambda i: abs(A[i][c]))
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]; A[c] = [x / pv for x in A[c]]; b[c] /= pv
        for i in range(n):
            if i != c and A[i][c] != 0.0:
                f = A[i][c]
                A[i] = [a - f * bb for a, bb in zip(A[i], A[c])]; b[i] -= f * b[c]
    return b
redf = [[float(Bdc[i][j]) for j in free] for i in free]
thf = [0.0] * (NB + 1)
for k, v in enumerate(gauss_float(redf, [float(P[b]) for b in free])): thf[free[k]] = v
err = max(abs(float(theta[b]) - thf[b]) for b in range(1, NB + 1))
gate("G5 float engine vs exact < 1e-10", err < 1e-10, f"max diff={err:.2e}")

# G6: rule independence - flows invariant under bus relabeling
def flows_of(branches, th):
    return {(i, j): (1 / x) * (th[i] - th[j]) for i, j, r, x, bt in branches}
fl = flows_of(BRANCHES, theta)
perm = {1:9,2:8,3:7,4:6,5:5,6:4,7:3,8:2,9:1}   # reversal
inv = {v: k for k, v in perm.items()}
def relabel(branches):
    return [(perm[i], perm[j], r, x, bt) for i, j, r, x, bt in branches]
B2 = build_Bdc(relabel(BRANCHES))
free2 = [b for b in range(1, NB + 1) if b != perm[SLACK]]
red2 = [[B2[i][j] for j in free2] for i in free2]
P2v = [F(0)] * (NB + 1)
P2v[perm[2]], P2v[perm[3]] = P2, P3
for b, pl in LOADS.items(): P2v[perm[b]] = -pl
sol2 = gauss_exact(red2, [P2v[b] for b in free2])
th2 = [F(0)] * (NB + 1)
for k, b in enumerate(free2): th2[b] = sol2[k]
fl2 = flows_of(relabel(BRANCHES), th2)
inv_ok = all(fl2[(perm[i], perm[j])] == fl[(i, j)] for i, j, r, x, bt in BRANCHES)
gate("G6 flows invariant under relabeling", inv_ok, f"invariant={inv_ok}")

# ================= Part 2: AC Newton (floats) =================
# Ybus with pi-model; PQ buses 4,5,6,7,8,9; PV 2,3; slack 1. Vmag: gens 1.0
import cmath
Y = [[complex(0)] * (NB + 1) for _ in range(NB + 1)]
for i, j, r, x, bt in BRANCHES:
    z = complex(float(r), float(x)); y = 1 / z; yc = complex(0, float(bt) / 2)
    Y[i][i] += y + yc; Y[j][j] += y + yc; Y[i][j] -= y; Y[j][i] -= y
Vmag = {1: 1.0, 2: 1.0, 3: 1.0}
Pspec = {b: float(P[b]) for b in range(1, NB + 1) if P[b] is not None}
Qspec = {5: 0.5, 6: 0.3, 8: 0.35, 4: 0.0, 7: 0.0, 9: 0.0}
PQ = [4, 5, 6, 7, 8, 9]; PV = [2, 3]
ang = [0.0] * (NB + 1)
for b in range(1, NB + 1): ang[b] = 0.0
v = {b: Vmag.get(b, 1.0) for b in range(1, NB + 1)}

def mismatch():
    dP = {}; dQ = {}
    for k in PQ + PV:
        s = sum(v[k] * v[m] * complex(
            __import__('math').cos(ang[k] - ang[m]), __import__('math').sin(ang[k] - ang[m])
        ) * Y[k][m] for m in range(1, NB + 1) if Y[k][m] != 0)
        dP[k] = Pspec[k] - s.real
        if k in PQ: dQ[k] = Qspec[k] - s.imag
    return dP, dQ

import math
def solve_newton(tol=1e-12, maxit=30):
    for it in range(maxit):
        dP, dQ = mismatch()
        mx = max(max(abs(x) for x in dP.values()), max(abs(x) for x in dQ.values()) if dQ else 0)
        if mx < tol: return it, mx
        # build Jacobian numerically (finite difference, simple & robust at 9 buses)
        keysP = sorted(dP); keysQ = sorted(dQ)
        unknowns = [f"ang{k}" for k in keysP] + [f"v{k}" for k in keysQ]
        rhs = [dP[k] for k in keysP] + [dQ[k] for k in keysQ]
        J = []
        eps = 1e-7
        for col, un in enumerate(unknowns):
            if un.startswith("ang"): k = int(un[3:]); ang[k] += eps
            else: k = int(un[1:]); v[k] += eps
            dP2, dQ2 = mismatch()
            colvec = [ (dP2[k2] - dP[k2]) / eps for k2 in keysP ] + [ (dQ2[k2] - dQ[k2]) / eps for k2 in keysQ ]
            J.append(colvec)
            if un.startswith("ang"): k = int(un[3:]); ang[k] -= eps
            else: k = int(un[1:]); v[k] -= eps
        # J stored column-wise -> transpose to row-wise
        Jr = [[J[c][r_] for c in range(len(unknowns))] for r_ in range(len(rhs))]
        dx = [-t for t in gauss_float(Jr, rhs[:])]   # sign: x += -J^-1 F
        for un, d in zip(unknowns, dx):
            if un.startswith("ang"): ang[int(un[3:])] += d
            else: v[int(un[1:])] += d
    return maxit, mx

iters, mx = solve_newton()
gate("G7 AC Newton converges < 30 iters, mismatch < 1e-10", iters < 30 and mx < 1e-10,
     f"iters={iters}, final mismatch={mx:.2e}")

# G8: AC solution residual re-substitution (independent re-evaluation)
def eval_power(k):
    s = sum(v[k] * v[m] * complex(math.cos(ang[k] - ang[m]), math.sin(ang[k] - ang[m])) * Y[k][m]
            for m in range(1, NB + 1) if Y[k][m] != 0)
    return s
resP = max(abs(eval_power(k).real - Pspec[k]) for k in PQ + PV)
resQ = max(abs(eval_power(k).imag - Qspec[k]) for k in PQ)
gate("G8 AC residual (re-substitution) < 1e-8", max(resP, resQ) < 1e-8,
     f"maxP={resP:.2e}, maxQ={resQ:.2e}")

# descriptive: DC vs AC angle agreement (not a gate - r is ignored in DC)
dcac = max(abs(float(theta[b]) - ang[b]) for b in range(1, NB + 1))

print("=== IEEE 9-BUS PRECONDITION LITMUS REPORT ===")
for name, ok, d in GATES:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}   ({d})")
print()
print("DC exact angles (deg):", {b: round(float(theta[b]) * 180 / math.pi, 4) for b in range(1, NB + 1)})
print("AC final angles (deg):", {b: round(ang[b] * 180 / math.pi, 4) for b in range(1, NB + 1)})
print("max |DC-AC| angle diff (rad): %.4f" % dcac)
print("AC voltages:", {b: round(v[b], 5) for b in [5, 6, 7, 8, 9]})
print("slack P (pu): %.4f, gen Q2/Q3 (pu): %.4f / %.4f" % (
    eval_power(1).real,
    eval_power(2).imag - Qspec.get(2, 0), eval_power(3).imag - Qspec.get(3, 0)))
