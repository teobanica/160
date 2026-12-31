"""Noncrossing pairing Gram matrices and rotation of the first radical."""
from functools import cache


@cache
def pairings(n):
    # A pairing lists the partner of each point, numbered from zero.
    if not n:
        return [()]
    result = []
    for k in range(n):
        j = 2*k + 1
        for left in pairings(k):
            for right in pairings(n - 1 - k):
                result.append((j,) + tuple(x+1 for x in left) + (0,)
                              + tuple(x+j+1 for x in right))
    return result


def loops(a, b):
    unused = set(range(len(a)))
    count = 0
    while unused:
        count += 1
        i = min(unused)
        while i in unused:
            unused.remove(i)
            unused.remove(a[i])
            i = b[a[i]]
    return count


def diagrams(n):
    pairs = pairings(n)
    index = {a: i for i, a in enumerate(pairs)}
    rotation, signs = [], []
    for a in pairs:
        shifted = tuple((x+1) % (2*n) for x in a[-1:] + a[:-1])
        rotation.append(index[shifted])
        perm = [x//2 for x in a[::2]]
        signs.append((-1)**sum(x > y for i, x in enumerate(perm) for y in perm[i+1:]))
    powers = [[loops(a, b) for b in pairs] for a in pairs]
    for i, row in enumerate(powers):
        for j, k in enumerate(row):
            assert (-1)**k == (-1)**n * signs[i] * signs[j]
    return rotation, powers


def gram(n, delta):
    return [[delta**k for k in row] for row in data[n][1]]


@cache
def reduce_gram(n, delta, p):
    # Compute the rank by elimination, and a kernel vector in corank one.
    matrix = gram(n, delta)
    size = len(matrix)
    pivots = []
    for j in range(size):
        r = len(pivots)
        i = next((i for i in range(r, size) if matrix[i][j] % p), None)
        if i is None:
            continue
        matrix[r], matrix[i] = matrix[i], matrix[r]
        inverse = pow(matrix[r][j], -1, p)
        pivot = matrix[r] = [x*inverse % p for x in matrix[r]]
        for row in matrix[r+1:]:
            c = row[j] % p
            if c:
                row[j:] = [(x-c*y) % p for x, y in zip(row[j:], pivot[j:])]
        pivots.append(j)
    if len(pivots) != size-1:
        return len(pivots), None
    vector = [int(j not in pivots) for j in range(size)]
    for i in reversed(range(len(pivots))):
        vector[pivots[i]] = -sum(x*y for x, y in zip(matrix[i], vector)) % p
    return len(pivots), vector


data = {n: diagrams(n) for n in range(1, 7)}
assert [len(data[n][0]) for n in data] == [1, 2, 5, 14, 42, 132]
for delta in (1, -1):
    a = gram(2, delta)
    assert a == [[1, delta], [delta, 1]]
    v = [1, -delta]
    assert all(sum(x*y for x, y in zip(row, v)) == 0 for row in a)
    assert [v[j] for j in data[2][0]] == [-delta*x for x in v]
    print("Integer Gram matrix at delta =", delta, "has rotation sign", -delta)

cases = ranks = first = negative = 0
for p in (3, 5, 7, 11, 13, 31):
    for q in range(2, p):
        cases += 1
        delta = (-q-pow(q, -1, p)) % p
        d = p if q == p-1 else next(j for j in range(1, p) if pow(q, 2*j, p) == 1)
        for n, (rotation, _) in data.items():
            rank, v = reduce_gram(n, delta, p)
            assert rank == reduce_gram(n, -delta % p, p)[0]
            ranks += 1
            if n < d-1:
                assert rank == len(rotation)
            if n == d-1:
                assert rank == len(rotation)-1 and v and any(v)
                assert all(sum(x*y for x, y in zip(row, v)) % p == 0 for row in gram(n, delta))
                sign = -pow(q, d, p) % p
                assert sign in (1, p-1)
                assert all(v[j] == sign*v[i] % p for i, j in enumerate(rotation))
                first += 1
                negative += sign == p-1
print("Prime and parameter pairs:", cases, "rank comparisons:", ranks)
print("First singular matrices:", first, "negative signs:", negative, "positive signs:", first-negative)
