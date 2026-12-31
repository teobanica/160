"""First singular meander matrix, rotation and the sum of the cup coefficients for k up to 7."""
from functools import lru_cache

def nc(pts):
    if not pts: yield (); return
    for i in range(1, len(pts), 2):
        for a in nc(pts[1:i]):
            for b in nc(pts[i+1:]): yield ((pts[0], pts[i]),)+a+b
def loops(a, b, n):
    A, B = [0]*n, [0]*n
    for x, y in a: A[x], A[y] = y, x
    for x, y in b: B[x], B[y] = y, x
    seen, c = set(), 0
    for i in range(n):
        if i in seen: continue
        c += 1; j = i
        while j not in seen: seen.add(j); j = A[j]; seen.add(j); j = B[j]
    return c
data = {}
for k in range(1, 8):
    P = [tuple(sorted(x)) for x in nc(list(range(2*k)))]; ix = {p: i for i, p in enumerate(P)}
    L = [[loops(a, b, 2*k) for b in P] for a in P]
    R = [ix[tuple(sorted(tuple(sorted(((x+1) % (2*k), (y+1) % (2*k)))) for x, y in p))] for p in P]
    data[k] = (L, R)

@lru_cache(maxsize=None)
def kernel(k, p, delta):
    """Return a generator of a singular kernel, checking that its dimension is one."""
    loops_table, _ = data[k]
    weights = [pow(delta, i, p) for i in range(k+1)]
    M = [[weights[j] for j in row] for row in loops_table]
    n = len(M)
    pivots = []
    for c in range(n):
        r = len(pivots)
        i = next((i for i in range(r, n) if M[i][c]), None)
        if i is None:
            continue
        M[r], M[i] = M[i], M[r]
        t = pow(M[r][c], -1, p)
        M[r][c:] = pivot = [t*x % p for x in M[r][c:]]
        for row in M[r+1:]:
            a = row[c]
            if a:
                row[c:] = [(x-a*y) % p for x, y in zip(row[c:], pivot)]
        pivots.append(c)
    if len(pivots) == n:
        return None
    assert len(pivots) == n-1
    v = [0]*n
    v[next(j for j in range(n) if j not in pivots)] = 1
    for r in reversed(range(n-1)):
        c = pivots[r]
        v[c] = -sum(x*y for x, y in zip(M[r][c+1:], v[c+1:])) % p
    assert all(sum(weights[j]*x for j, x in zip(row, v)) % p == 0 for row in loops_table)
    return v

tot = {}
for p in (17, 29, 43):
    for q in range(2, p-1):
        e = next(i for i in range(1, p) if pow(q, i, p) == 1)
        d = next(i for i in range(1, p) if pow(q, 2*i, p) == 1)
        if d-1 > 7:
            continue
        delta = -(q+pow(q, -1, p)) % p
        for k in range(1, 8):
            v = kernel(k, p, delta)
            if v is not None:
                break
        assert k == d-1 and v is not None
        w = [0]*len(v)
        for i, j in enumerate(data[k][1]):
            w[j] = v[i]
        i = next(j for j, x in enumerate(v) if x)
        lam = w[i]*pow(v[i], -1, p) % p
        assert all((y-lam*x) % p == 0 for x, y in zip(v, w))
        assert lam == -pow(q, d, p) % p and (lam == p-1) == (e % 2 == 1)
        # Compare reversal of the cup coefficients with rotation on diagrams.
        denom = pow(q-pow(q, -1, p), -1, p)
        u = [(pow(q, i, p)-pow(q, -i, p))*denom % p for i in range(1, d)]
        assert u[::-1] == [lam*x % p for x in u]
        assert (sum(u) % p == 0) == (lam == p-1)
        key = k, "odd" if e % 2 else "even"
        tot[key] = tot.get(key, 0)+1
assert sum(tot.values()) == 44
print("first singular index k, parity of the order of q, cases:", dict(sorted(tot.items())), "rotation is -1 exactly for odd order")
print("Cup reversal has the same sign. The coefficient sum vanishes exactly for sign -1.")
