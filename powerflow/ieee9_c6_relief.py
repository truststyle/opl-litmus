"""C6 congestion relief: from ALERT to a verified response (IEEE 9-bus).

For each N-1 case that trips the C6 capacity gate, compute an exact
rational redispatch (generation shift at bus 2 or 3, absorbed by the slack)
that brings the overloaded line back to <= 80% of its assumed rating, then
VERIFY the response by full exact re-solve:
  R1  target line loading <= 80% after redispatch
  R2  no other line exceeds 100% (no new overload created)
  R3  exact residual still zero (the solution is still exact)

Sensitivities (generation shift factors) are computed exactly with
Fractions: dtheta = B_red^{-1} e_bus, so the relief is not a heuristic.
"""
from fractions import Fraction as F
import math

BRANCHES = [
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
NB, SLACK = 9, 1
P2, P3 = F(63, 40), F(63, 40)
RATING = {}
for _, a, b, r, x, bt in BRANCHES:
    RATING[(a, b)] = F(25, 10) if r == F(0) else F(2)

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
                A[i] = [aa - f * bb for aa, bb in zip(A[i], A[c])]; b[i] -= f * b[c]
    return b

def build_Bdc(branches):
    B = [[F(0)] * (NB + 1) for _ in range(NB + 1)]
    for _, i, j, r, x, bt in branches:
        b = 1 / x
        B[i][i] += b; B[j][j] += b; B[i][j] -= b; B[j][i] -= b
    return B

def solve_dc(branches, p2=P2, p3=P3):
    B = build_Bdc(branches)
    free = [b for b in range(1, NB + 1) if b != SLACK]
    P = [F(0)] * (NB + 1)
    P[2], P[3] = p2, p3
    for b, pl in LOADS.items(): P[b] = -pl
    red = [[B[i][j] for j in free] for i in free]
    sol = gauss_exact([row[:] for row in red], [P[b] for b in free])
    theta = [F(0)] * (NB + 1)
    for k, b in enumerate(free): theta[b] = sol[k]
    return B, theta, red, free

def loadings(branches, theta):
    out = []
    for _, a, b, r, x, bt in branches:
        f = abs((1 / x) * (theta[a] - theta[b]))
        rate = RATING.get((a, b)) or RATING.get((b, a))
        out.append((f, rate, 100 * f / rate, f"{a}-{b}"))
    return out

def sensitivity(branches, red, free, gen_bus, a, b, x_line):
    # dflow(a,b) / dP_gen, slack absorbs. Exact via B_red^{-1} e_gen.
    e = [F(1) if bb == gen_bus else F(0) for bb in free]
    dth = gauss_exact([row[:] for row in red], e)
    dmap = {SLACK: F(0)}
    for k, bb in enumerate(free): dmap[bb] = dth[k]
    return (1 / x_line) * (dmap[a] - dmap[b])

print("=== C6 CONGESTION RELIEF: ALERT -> VERIFIED RESPONSE ===")
for out_idx, warn_line in [(6, "6-9"), (7, "5-7")]:
    kept = [br for br in BRANCHES if br[0] != out_idx]
    _, i, j = BRANCHES[out_idx - 1][:3]
    B, theta, red, free = solve_dc(kept)
    ls = loadings(kept, theta)
    tgt = max(ls, key=lambda t: t[2])
    f0, rate, pct0, name = tgt
    print(f"\n-- outage {i}-{j}: line {name} at {float(pct0):.1f}% of assumed rating {float(rate)} pu")
    a_l, b_l = int(name.split("-")[0]), int(name.split("-")[1])
    xl = next(x for _, aa, bb, r, x, bt in kept if f"{aa}-{bb}" == name)
    fs = (1 / xl) * (theta[a_l] - theta[b_l])          # signed flow
    print(f"   signed flow on {name}: {float(fs):+.4f} pu")
    s2 = sensitivity(kept, red, free, 2, a_l, b_l, xl)  # d(signed flow)/dP2
    s3 = sensitivity(kept, red, free, 3, a_l, b_l, xl)
    target = F(8, 10) * rate
    f_target = target if fs > 0 else -target           # move |flow| to 80%
    # want fs + s*d = f_target with d >= 0 (gen increase, slack absorbs)
    cands = [(2, s2), (3, s3)]
    print(f"   sensitivities: dflow/dP2 = {float(s2):+.4f}, dflow/dP3 = {float(s3):+.4f}")
    pick = []
    for g, s in cands:
        if s == 0: continue
        d = (f_target - fs) / s
        pg = (P2 if g == 2 else P3) + d
        if 0 <= pg <= F(3): pick.append((abs(d), g, d, s))
    if not pick:
        print("   no feasible single-gen redispatch in range [0, 3] pu"); continue
    _, gen, d, s = min(pick)
    print(f"   chosen: gen {gen}, sensitivity {float(s):+.4f} (exact {s})")
    arrow = "INCREASE" if d > 0 else "DECREASE"
    print(f"   relief: {arrow} P{gen} by {float(abs(d)):.4f} pu ({float(abs(d))*100:.1f} MW), slack absorbs")
    p2n, p3n = (P2 + d, P3) if gen == 2 else (P2, P3 + d)
    if p2n < 0 or p3n < 0 or p2n > 3 or p3n > 3:
        print("   infeasible: redispatch outside plausible gen range"); continue
    B2, th2, _, _ = solve_dc(kept, p2=p2n, p3=p3n)
    ls2 = loadings(kept, th2)
    tgt2 = [t for t in ls2 if t[3] == name][0]
    others = [t for t in ls2 if t[3] != name]
    worst_other = max(others, key=lambda t: t[2])
    res = sum(abs(sum(B2[i][j] * th2[j] for j in range(1, NB + 1)) -
                  (-LOADS.get(i, F(0)) if i in LOADS else (p2n if i == 2 else (p3n if i == 3 else F(0)))))
              for i in range(1, NB + 1) if i != SLACK)
    r1 = tgt2[2] <= 80
    r2 = worst_other[2] <= 100
    r3 = res == 0
    print(f"   R1 target line now {float(tgt2[2]):.1f}%  -> {'PASS' if r1 else 'FAIL'}")
    print(f"   R2 worst other line {worst_other[3]} at {float(worst_other[2]):.1f}%  -> {'PASS' if r2 else 'FAIL'}")
    print(f"   R3 exact residual = {res}  -> {'PASS' if r3 else 'FAIL'}")
    print(f"   slack absorbs {float(d):.4f} pu; new dispatch P2={float(p2n):.4f}, P3={float(p3n):.4f}")
print()
print("Note: ratings are assumed (illustrative); the relief protocol itself")
print("(exact sensitivity -> redispatch -> full re-verify) is the transferable part.")
