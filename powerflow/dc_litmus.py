"""DC power flow precondition litmus tester (prototype).
Exact rational solution vs float solution + precondition gates."""
from fractions import Fraction as F

# 4-bus example: line susceptances (b = 1/x), rational by construction
lines = [  # (from, to, susceptance as Fraction)
    (0, 1, F(10)), (0, 2, F(5)), (1, 2, F(4)), (1, 3, F(8)), (2, 3, F(6)),
]
P_inj = [F(2), F(-1), F(-2), F(1)]   # must sum to 0 (gate G0)
slack = 0

def build_B(lines, n=4):
    B = [[F(0)]*n for _ in range(n)]
    for i, j, b in lines:
        B[i][i] += b; B[j][j] += b
        B[i][j] -= b; B[j][i] -= b
    return B

GATES = []
def gate(name, ok, detail=""):
    GATES.append((name, bool(ok), detail))

# G0: injection balance (Kirchhoff precondition)
gate("G0 injection balance sum(P)=0", sum(P_inj) == 0, f"sum={sum(P_inj)}")

# G1: connectivity of the network graph
import itertools
adj = {i: set() for i in range(4)}
for i, j, _ in lines: adj[i].add(j); adj[j].add(i)
seen, stack = {slack}, [slack]
while stack:
    v = stack.pop()
    for w in adj[v]:
        if w not in seen: seen.add(w); stack.append(w)
gate("G1 network connectivity", len(seen) == 4, f"reached {len(seen)}/4 buses")

# G2: B matrix symmetric, weakly diagonally dominant (Gershgorin sanity)
B = build_B(lines)
sym = all(B[i][j] == B[j][i] for i in range(4) for j in range(4))
diag_ok = all(abs(B[i][i]) >= sum(abs(B[i][j]) for j in range(4) if j != i) for i in range(4))
gate("G2 B symmetric + diag dominant", sym and diag_ok, f"sym={sym}, diag_ok={diag_ok}")

# G3: rank of reduced B = n-1 (unique solution precondition)
def rank(M):
    M = [row[:] for row in M]; r = 0; cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f*b for a, b in zip(M[i], M[r])]
        r += 1
    return r
red = [[B[i][j] for j in range(1, 4)] for i in range(1, 4)]
gate("G3 reduced-B rank = n-1", rank(red) == 3, f"rank={rank(red)}")

# Exact solve (fraction Gaussian elimination on reduced system)
redB = [[B[i][j] for j in range(1, 4)] for i in range(1, 4)]
rhs = [P_inj[i] for i in range(1, 4)]
M = [row[:] + [rhs[k]] for k, row in enumerate(redB)]
for c in range(3):
    piv = next(i for i in range(c, 3) if M[i][c] != 0)
    M[c], M[piv] = M[piv], M[c]
    pv = M[c][c]; M[c] = [x/pv for x in M[c]]
    for i in range(3):
        if i != c and M[i][c] != 0:
            f = M[i][c]; M[i] = [a - f*b for a, b in zip(M[i], M[c])]
theta = [F(0)] + [M[i][3] for i in range(3)]   # theta[slack]=0

# G4: exact rational residual = 0 (algebraic identity check)
res = sum(abs(sum(B[i][j]*theta[j] for j in range(4)) - P_inj[i]) for i in range(4))
gate("G4 exact residual = 0", res == 0, f"|B*theta - P| = {res}")

# G5: float engine agrees with exact solution (dual-engine cross-check)
def gauss_float(A, b):
    n = len(b); A = [row[:] for row in A]; b = b[:]
    for c in range(n):
        piv = max(range(c, n), key=lambda i: abs(A[i][c]))
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]
        A[c] = [x/pv for x in A[c]]; b[c] /= pv
        for i in range(n):
            if i != c and A[i][c] != 0.0:
                f = A[i][c]
                A[i] = [a - f*bb for a, bb in zip(A[i], A[c])]; b[i] -= f*b[c]
    return b
idx = [1, 2, 3]
th_f = [0.0]*4
sol = gauss_float([[float(B[i][j]) for j in idx] for i in idx], [float(P_inj[i]) for i in idx])
for k, i in enumerate(idx): th_f[i] = sol[k]
err = max(abs(float(theta[i]) - th_f[i]) for i in range(4))
gate("G5 float engine vs exact: |diff| < 1e-10", err < 1e-10, f"max diff = {err:.2e}")

# G6: rule-independence: node relabeling (permutation) invariance
perm = [3, 2, 1, 0]  # reverse labels
inv = [0]*4
for new, old in enumerate(perm): inv[old] = new
lines2 = [(inv[i], inv[j], b) for i, j, b in lines]
P2 = [P_inj[perm[i]] for i in range(4)]
B2 = build_B(lines2)
redB2 = [[B2[i][j] for j in range(1, 4)] for i in range(1, 4)]
rhs2 = [P2[i] for i in range(1, 4)]
M2 = [row[:] + [rhs2[k]] for k, row in enumerate(redB2)]
for c in range(3):
    piv = next(i for i in range(c, 3) if M2[i][c] != 0)
    M2[c], M2[piv] = M2[piv], M2[c]
    pv = M2[c][c]; M2[c] = [x/pv for x in M2[c]]
    for i in range(3):
        if i != c and M2[i][c] != 0:
            f = M2[i][c]; M2[i] = [a - f*b for a, b in zip(M2[i], M2[c])]
th2 = [F(0)] + [M2[i][3] for i in range(3)]   # slack at relabeled bus 0 = old bus 3
# angles are slack-relative; the physical invariants are the line flows
flow = {(i, j): b*(theta[i]-theta[j]) for i, j, b in lines}
flow2 = {(i, j): b*(th2[inv[i]]-th2[inv[j]]) if False else None for i, j, b in []}
def flow_of(th, i, j, b): return b*(th[i]-th[j])
same = all(flow_of(th2, inv[i], inv[j], b) == flow_of(theta, i, j, b) for i, j, b in lines)
gate("G6 rule-independence (flows invariant under relabeling)", same, f"invariant={same}")

print("=== DC POWER FLOW LITMUS REPORT ===")
for name, ok, d in GATES:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}   ({d})")
print()
print("exact theta:", [f"{float(t):.6f} (= {t})" for t in theta])
print("flow 0->1 exact:", B[0][1]*(theta[0]-theta[1]))
