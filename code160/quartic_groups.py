"""Theorem F: a quartic field staying a non-field at every place has no 4-cycle in its Galois group, so the group is V_4 or A_4.
Example with group A_4: P = t^4-t^3-7t^2+2t+9, discriminant 163^2. Factorization types modulo all primes below 20000."""
import itertools
from fractions import Fraction
def group(g):
    e = (0, 1, 2, 3); S = {e}; t = [e]
    while t:
        a = t.pop()
        for h in g:
            b = tuple(h[i] for i in a)
            if b not in S: S.add(b); t.append(b)
    return frozenset(S)
S4 = list(itertools.permutations(range(4)))
# Start from the trivial group and adjoin every possible next generator.
G = {group([])}
queue = list(G)
while queue:
    H = queue.pop()
    for a in S4:
        if a not in H:
            K = group([*H, a])
            if K not in G:
                G.add(K)
                queue.append(K)
assert len(G) == 30
def four(p):
    i, k = p[0], 1
    while i: i = p[i]; k += 1
    return k == 4
transitive = [g for g in G if len({p[0] for p in g}) == 4]
A4 = frozenset(p for p in S4 if sum(x > y for i, x in enumerate(p) for y in p[i+1:]) % 2 == 0)
V4 = frozenset(p for p in A4 if all(p[p[i]] == i for i in range(4)))
admissible = {g for g in transitive if not any(four(p) for p in g)}
assert len(transitive) == 9 and admissible == {V4, A4}
ok = sorted(len(g) for g in admissible)
print("transitive subgroups of S_4 without 4-cycles, orders:", ok)
P = [9, 2, -7, -1, 1]                                          # constant term first
def resultant(f, g):
    n, m = len(f)-1, len(g)-1; M = []
    for i in range(m): M.append([0]*i+f[::-1]+[0]*(m-1-i))
    for i in range(n): M.append([0]*i+g[::-1]+[0]*(n-1-i))
    M = [[Fraction(x) for x in r] for r in M]; d = Fraction(1)
    for c in range(len(M)):
        k = next((r for r in range(c, len(M)) if M[r][c]), None)
        if k is None: return 0
        if k != c: M[c], M[k] = M[k], M[c]; d = -d
        d *= M[c][c]
        for r in range(c+1, len(M)):
            t = M[r][c]/M[c][c]; M[r] = [x-t*y for x, y in zip(M[r], M[c])]
    return d
D = resultant(P, [i*P[i] for i in range(1, 5)]); print("discriminant", D, "= 163^2:", D == 163**2)
assert D == 163**2
def f(t): return (((t-1)*t-7)*t+2)*t+9
# No rational roots and no quadratic factor modulo 2. The cubic factor t^3+t+1 is irreducible.
assert all(f(a) != 0 for a in (-9, -3, -1, 1, 3, 9))
assert [x % 2 for x in P] == [1, 0, 1, 1, 1]
assert all((x**3+x+1) % 2 for x in (0, 1))
def pmod(a, p):
    a = [x % p for x in a]
    for k in range(len(a)-1, 3, -1):
        t = a[k]
        for j in range(5): a[k-4+j] = (a[k-4+j]-t*P[j]) % p
    return a[:4]+[0]*(4-len(a[:4]))
def pm(a, b, p):
    r = [0]*7
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return pmod(r, p)
def nullity(p):                                                # number of irreducible factors, squarefree case (Berlekamp)
    x, r, e = [0, 1, 0, 0], [1, 0, 0, 0], p
    while e:
        if e & 1: r = pm(r, x, p)
        x = pm(x, x, p); e >>= 1
    M = []; c = [1, 0, 0, 0]
    for i in range(4): M.append([(c[j]-(i == j)) % p for j in range(4)]); c = pm(c, r, p)
    rk = 0
    for c in range(4):
        k = next((i for i in range(rk, 4) if M[i][c]), None)
        if k is None: continue
        M[rk], M[k] = M[k], M[rk]; t = pow(M[rk][c], -1, p); M[rk] = [v*t % p for v in M[rk]]
        for i in range(4):
            if i != rk and M[i][c]: t = M[i][c]; M[i] = [(v-t*w) % p for v, w in zip(M[i], M[rk])]
        rk += 1
    return 4-rk
sieve = bytearray([1])*20000; cnt = {}
for p in range(2, 20000):
    if sieve[p]:
        sieve[p*p::p] = bytes(len(sieve[p*p::p]))
        if p == 163: continue
        n = nullity(p)
        if n == 2:
            t = "1+3" if any(f(a) % p == 0 for a in range(p)) else "2+2"
        else:
            t = {1: "4", 3: "1+1+2", 4: "1+1+1+1"}[n]
        cnt[t] = cnt.get(t, 0)+1
print("factorization types, primes below 20000 except 163:", dict(sorted(cnt.items())))
r = [a for a in range(163) if sum(P[i]*a**i for i in range(5)) % 163 == 0]; dP = lambda a: sum(i*P[i]*a**(i-1) for i in range(1, 5)) % 163
print("modulo 163: roots", r, "simple:", [a for a in r if dP(a)])
assert cnt == {"1+1+1+1": 186, "1+3": 1506, "2+2": 569}
assert r == [36, 56] and [a for a in r if dP(a)] == [56]
values = [f(t) for t in (-2, Fraction(-3, 2), 0, 2, 4)]
assert all(a*b < 0 for a, b in zip(values, values[1:]))
print("real roots:", len(values)-1)
