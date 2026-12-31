"""Proposition 10.3: nonzero proper subspaces W of M_2(F_q) of leading parts, q=2,3,4,5. Rank one members over F_{q^2} are tested for being
scalar multiples of squares. If all are, W must be one of the types of the proof."""
import itertools
class GF:
    def __init__(s, p, n):
        s.p, s.n, s.q = p, n, p**n
        els = list(itertools.product(range(p), repeat=n)); s.els = els; ix = {e: i for i, e in enumerate(els)}
        def polymul(a, b, f):
            r = [0]*(2*n-1)
            for i, x in enumerate(a):
                for j, y in enumerate(b): r[i+j] = (r[i+j]+x*y) % p
            for k in range(2*n-2, n-1, -1):
                for j in range(n): r[k-n+j] = (r[k-n+j]-r[k]*f[j]) % p
            return tuple(r[:n])
        for f in itertools.product(range(p), repeat=n):
            one = tuple([1]+[0]*(n-1))
            ok = True
            for g in els:
                if not any(g): continue
                x, k = g, 1
                while x != one and k < s.q:
                    x = polymul(x, g, f); k += 1
                if k == s.q-1: s.f = f; s.g = g; break
            else: ok = False
            if ok: break
        s.mul = [[ix[polymul(a, b, s.f)] for b in els] for a in els]
        s.add = [[ix[tuple((x+y) % p for x, y in zip(a, b))] for b in els] for a in els]
        s.neg = [ix[tuple(-x % p for x in a)] for a in els]; s.one = ix[one]; s.zero = ix[tuple([0]*n)]
def run(p, n):
    K = GF(p, 2*n); q = p**n
    def pw(a, e):
        r = K.one
        for _ in range(e): r = K.mul[r][a]
        return r
    F = [a for a in range(K.q) if pw(a, q) == a]
    A, M, N = K.add, K.mul, K.neg
    def det(m): return A[M[m[0]][m[3]]][N[M[m[1]][m[2]]]]
    assert len(F) == q and all(K.one in M[x] for x in range(K.q) if x != K.zero)
    def bases(d):
        # Each subspace occurs once as the row space of a reduced echelon matrix.
        for piv in itertools.combinations(range(4), d):
            free = [(i, j) for i in range(d) for j in range(piv[i]+1, 4) if j not in piv]
            for entries in itertools.product(F, repeat=len(free)):
                B = [[K.zero]*4 for _ in range(d)]
                for i, j in enumerate(piv):
                    B[i][j] = K.one
                for (i, j), x in zip(free, entries):
                    B[i][j] = x
                yield B
    def lines(d):
        # Normalize the first nonzero coefficient over K. The echelon pivots recover these coefficients from the matrix.
        for i in range(d):
            for tail in itertools.product(range(K.q), repeat=d-i-1):
                yield (K.zero,)*i+(K.one,)+tail
    count = {}
    for d in (1, 2, 3):
        points = list(lines(d))
        assert len(points) == (K.q**d-1)//(K.q-1)
        spaces = 0
        for B in bases(d):
            spaces += 1
            rat = conj = 0
            for coeff in points:
                m = [K.zero]*4
                for c, row in zip(coeff, B):
                    if c != K.zero:
                        m = [A[x][M[c][y]] for x, y in zip(m, row)]
                if det(m) != K.zero:
                    continue
                if m[1] != m[2]:
                    t = "condition (*) possible"
                    break
                if all(c in F for c in coeff):
                    rat += 1
                else:
                    conj += 1
            else:
                if d == 3:
                    assert all(row[1] == row[2] for row in B)
                    t = "symmetric matrices"
                else:
                    allowed = {(0, 0), (1, 0)} if d == 1 else {(1, 0), (2, 0), (0, 2)}
                    assert (rat, conj) in allowed
                    t = "singular lines: %d rational, %d conjugate" % (rat, conj)
            count[d, t] = count.get((d, t), 0)+1
        assert spaces == ((q*q+1)*(q*q+q+1) if d == 2 else q**3+q*q+q+1)
    print("q=%d" % q)
    for k in sorted(count):
        print("   dim", k[0], k[1], count[k])
    return sum(count.values())

total = sum(run(p, n) for p, n in ((2, 1), (3, 1), (2, 2), (5, 1)))
assert total == 1920
