"""Lemma 4.1 and Theorem 4.2: explicit points of size 3, with exact arithmetic.
(1) B of size 3 with positive definite symmetric part and random commutators, random linear part and level.
(2) a X^2 + b Y^2 + P XY + lam [X,Z] = h I with P and lam nonzero over F_p for p=2,3,5,7."""
from fractions import Fraction as Q
import itertools, random
random.seed(7)
def mul(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]
def rref(M):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; x = M[r][c]; M[r] = [y/x for y in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                x = M[i][c]; M[i] = [a-x*b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M, piv
def inv(A):
    n = len(A); M, p = rref([A[i]+[Q(i == j) for j in range(n)] for i in range(n)]); assert p == list(range(n))
    return [r[n:] for r in M]
def null(M):
    n = len(M[0]); R, p = rref(M); out = []
    for c in range(n):
        if c in p: continue
        v = [Q(0)]*n; v[c] = Q(1)
        for i, q in enumerate(p): v[q] = -R[i][c]
        out.append(v)
    return out
def rank(M): return len(rref(M)[1])
def point(B, l, h):
    Bt = tr(B); S = mul(inv(B), Bt)
    al = [-sum(a*b for a, b in zip(r, l)) for r in inv(B)]
    phi = [sum(al[i]*(B[i][j]-B[j][i]) for i in range(3)) for j in range(3)]
    if any(phi): M = null([phi])
    else:
        for x in ([Q(1), Q(0), Q(0)], [Q(0), Q(1), Q(0)], [Q(0), Q(0), Q(1)], [Q(1), Q(1), Q(0)]):
            Sx = [sum(a*b for a, b in zip(r, x)) for r in S]
            if rank([x, Sx]) == 2: break
        for y in ([Q(1), Q(0), Q(0)], [Q(0), Q(1), Q(0)], [Q(0), Q(0), Q(1)]):
            if rank([x, y, Sx]) == 3: M = [x, y]; break
    R = tr(M); BR = mul(B, R)
    # C0 B R = h I
    G = inv(mul(tr(BR), BR)); C0 = [[h*x for x in r] for r in mul(G, tr(BR))]
    w = null(tr(BR))[0]; wBR = mul([w], mul(Bt, R))[0]; assert any(wBR)
    need = h-sum(mul(C0, mul(Bt, R))[i][i] for i in range(2)); k = 0 if wBR[0] else 1
    u = [Q(0), Q(0)]; u[k] = need/wBR[k]
    C = [[C0[i][j]+u[i]*w[j] for j in range(3)] for i in range(2)]
    return [[[al[i], R[i][0], R[i][1]], [C[0][i], Q(0), Q(0)], [C[1][i], Q(0), Q(0)]] for i in range(3)], bool(any(phi))
n = [0, 0]
for _ in range(600):
    A = [[Q(random.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
    if rank(A) < 3: continue
    P = mul(tr(A), A); a, b, c = [Q(random.randint(-4, 4)) for _ in range(3)]
    if not (a or b or c): continue
    K = [[0, a, b], [-a, 0, c], [-b, -c, 0]]; B = [[P[i][j]+K[i][j] for j in range(3)] for i in range(3)]
    l = [Q(random.randint(-3, 3)) for _ in range(3)] if random.random() < .7 else [Q(0)]*3; h = Q(random.randint(-9, 9))
    T, f = point(B, l, h)
    S = [[sum(B[i][j]*sum(T[i][r][k]*T[j][k][s] for k in range(3)) for i in range(3) for j in range(3))+sum(l[i]*T[i][r][s] for i in range(3)) for s in range(3)] for r in range(3)]
    assert S == [[h*(r == s) for s in range(3)] for r in range(3)]
    n[f] += 1
assert n == [159, 398]
print("Lemma 4.1 over Q: phi=0 in %d cases, phi nonzero in %d cases, all solved in size 3" % tuple(n))
m = 0
for p in (2, 3, 5, 7):
    for a, b, P, lam, h in itertools.product(range(p), repeat=5):
        if not P or not lam: continue
        mm = lambda A, B: [[x % p for x in r] for r in mul(A, B)]
        X = [[0, 1, 0], [0, 0, 1], [0, 0, 0]]; mu = 3*h*pow(P, -1, p) % p; Y = [[0, 0, 0], [mu, 0, 0], [0, 0, 0]]
        li = pow(lam, -1, p); d1, d3, e = (h-3*h)*li, h*li, -a*li        # residual diag(d1, *, d3), corner e
        z21, z32, z23 = d1, -d3, e
        Z = [[0, 0, 0], [z21 % p, 0, z23 % p], [0, z32 % p, 0]]
        XZ, ZX, XX, YY, XY = mm(X, Z), mm(Z, X), mm(X, X), mm(Y, Y), mm(X, Y)
        assert all((a*XX[r][s]+b*YY[r][s]+P*XY[r][s]+lam*(XZ[r][s]-ZX[r][s])-h*(r == s)) % p == 0 for r in range(3) for s in range(3)); m += 1
assert m == 14464
print("Theorem 4.2, x,y,z over F_p, p=2,3,5,7: all %d coefficient choices solved in size 3" % m)
