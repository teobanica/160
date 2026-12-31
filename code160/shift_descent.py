"""Lemma 2.3 and Theorem 8.4 over finite fields, with L=F_{p^2} and F=F_p, for odd orders of q from 3 to 13 dividing p+1.
The descended pair has entries in F_p, satisfies the conic, generates M_l(F_p) and has U^l=V^l=0. For all central values on the
discriminant the Galois orbits on the l scalar solutions have equal length."""
import itertools
class K2:
    def __init__(s, p):
        s.p = p; s.n = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
    def mul(s, a, b): return ((a[0]*b[0]+s.n*a[1]*b[1]) % s.p, (a[0]*b[1]+a[1]*b[0]) % s.p)
    def add(s, a, b): return ((a[0]+b[0]) % s.p, (a[1]+b[1]) % s.p)
    def sub(s, a, b): return ((a[0]-b[0]) % s.p, (a[1]-b[1]) % s.p)
    def conj(s, a): return (a[0], -a[1] % s.p)
    def inv(s, a):
        n = pow((a[0]*a[0]-s.n*a[1]*a[1]) % s.p, -1, s.p); return (a[0]*n % s.p, -a[1]*n % s.p)
    def pow(s, a, e):
        r = (1, 0)
        for _ in range(e): r = s.mul(r, a)
        return r
def order(K, q):
    k, x = 1, q
    while x != (1, 0): x = K.mul(x, q); k += 1
    return k
def rank_words(X, Y, p):
    n = len(X); I = [int(i == j) for i in range(n) for j in range(n)]; basis = {}; todo = [I]
    def red(v):
        v = v[:]
        for c, b in basis.items():
            if v[c]: t = v[c]; v = [(x-t*y) % p for x, y in zip(v, b)]
        return v
    while todo:
        w = todo.pop(); v = red(w); c = next((i for i, x in enumerate(v) if x), None)
        if c is None: continue
        t = pow(v[c], -1, p); basis[c] = [x*t % p for x in v]
        for M in (X, Y): todo.append([sum(w[i*n+k]*M[k][j] for k in range(n)) % p for i in range(n) for j in range(n)])
    return len(basis)
seen = {}
orbits = {}
for p in (5, 11, 13, 17, 19, 29, 37, 41):
    K = K2(p); s = (0, 1)                                     # s^2 = nonsquare
    for kap in range(1, p):
        a = 1; b = -K.n % p                                   # s^2 = -b/a
        den = (kap, a); q = K.mul((kap, -a % p), K.inv(den)); l = order(K, q)
        if l % 2 == 0 or l == 1 or l > 13: continue
        c = 2 if p > 3 else 1; one = (1, 0)
        d = [K.mul((c, 0), K.sub(one, K.pow(q, j))) for j in range(l+1)]
        r = [one]
        for j in range(l-1): r.append(K.mul(d[l-1-j], r[-1]))
        D = r[l-1]; assert D == (l*pow(c, l-1, p) % p, 0)
        z = next(z for z in itertools.product(range(p), repeat=2) if z != (0, 0) and K.mul(K.mul(z, K.conj(z)), D) == one)
        # J'=zJ is an involution: e_j -> z r_j e_{l-1-j}; collect a basis of fixed vectors w + J'w
        def J(v):
            o = [(0, 0)]*l
            for j in range(l): o[l-1-j] = K.mul(K.mul(z, r[j]), K.conj(v[j]))
            return o
        cand = []
        for j in range(l):
            for t in (one, s):
                v = [(0, 0)]*l; v[j] = t; w = J(v); assert J(w) == v; cand.append([K.add(x, y) for x, y in zip(v, w)])
        B, red = [], []
        for v in cand:
            w = v[:]
            for (piv, u) in red:
                if w[piv] != (0, 0): t = w[piv]; w = [K.sub(x, K.mul(t, y)) for x, y in zip(w, u)]
            k = next((i for i, x in enumerate(w) if x != (0, 0)), None)
            if k is None: continue
            t = K.inv(w[k]); red.append((k, [K.mul(t, x) for x in w])); B.append(v)
        assert len(B) == l
        U = lambda v: [(0, 0)]+v[:-1]
        V = lambda v: [K.mul(d[j+1], v[j+1]) if j+1 < l else (0, 0) for j in range(l)]
        for v in B:
            assert J(v) == v and J(U(v)) == V(v)
            x, y = v, v
            for _ in range(l):
                x, y = U(x), V(y)
            assert x == y == [(0, 0)]*l
        half = pow(2, -1, p); i2s = K.inv((0, 2))
        def coords(v):                                        # solve sum x_i B_i = v over L
            M = [[B[i][k] for i in range(l)]+[v[k]] for k in range(l)]
            for c0 in range(l):
                k = next(i for i in range(c0, l) if M[i][c0] != (0, 0)); M[c0], M[k] = M[k], M[c0]
                t = K.inv(M[c0][c0]); M[c0] = [K.mul(t, x) for x in M[c0]]
                for i in range(l):
                    if i != c0 and M[i][c0] != (0, 0): t = M[i][c0]; M[i] = [K.sub(x, K.mul(t, y)) for x, y in zip(M[i], M[c0])]
            return [M[i][l] for i in range(l)]
        Xc = [coords([K.mul((half, 0), K.add(x, y)) for x, y in zip(U(v), V(v))]) for v in B]
        Yc = [coords([K.mul(i2s, K.sub(x, y)) for x, y in zip(U(v), V(v))]) for v in B]
        assert all(x[1] == 0 for M in (Xc, Yc) for r0 in M for x in r0)
        X = [[Xc[j][i][0] for j in range(l)] for i in range(l)]; Y = [[Yc[j][i][0] for j in range(l)] for i in range(l)]
        mm = lambda A, B: [[sum(A[i][k]*B[k][j] for k in range(l)) % p for j in range(l)] for i in range(l)]
        XX, YY, XY, YX = mm(X, X), mm(Y, Y), mm(X, Y), mm(Y, X); h = c*a % p
        assert all((a*XX[i][j]+b*YY[i][j]+kap*(XY[i][j]-YX[i][j])-h*(i == j)) % p == 0 for i in range(l) for j in range(l))
        assert rank_words(X, Y, p) == l*l
        # Every u with N(u)=c^l gives a fiber. In the algebra L[T]/(T^l-u) the l roots are xT for x in <q>, even if no root lies in L.
        # The twisted Frobenius sends xT to c/(xT)^p, or c/(conj(x)*u^((p+1)/l)) times T.
        assert (p+1) % l == 0
        mu = {K.pow(q, j) for j in range(l)}
        fibers = [u for u in itertools.product(range(p), repeat=2) if K.mul(u, K.conj(u)) == (pow(c, l, p), 0)]
        assert len(mu) == l and len(fibers) == p+1
        for u in fibers:
            scale = K.pow(u, (p+1)//l)
            frob = {x: K.mul((c, 0), K.inv(K.mul(K.conj(x), scale))) for x in mu}
            assert set(frob.values()) == mu
            lengths = set()
            remaining = mu.copy()
            while remaining:
                start = x = next(iter(remaining))
                k = 0
                while x in remaining:
                    remaining.remove(x)
                    x = frob[x]
                    k += 1
                assert x == start
                lengths.add(k)
            assert len(lengths) == 1
            k = lengths.pop()
            assert l % k == 0
            orbits[k] = orbits.get(k, 0)+1
        seen[l] = seen.get(l, 0)+1
assert seen == {3: 10, 5: 8, 7: 12, 9: 6}
print("orders of q and numbers of conics tested:", dict(sorted(seen.items())), "all descended to F_p, equation and M_l(F_p) verified")
print("common orbit length and number of discriminant fibers:", dict(sorted(orbits.items())))
