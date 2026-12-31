"""Exact symmetric square roots constructed in the quaternion norm space."""
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def test(x, u):
    delta = dot(u, u)
    a = x*x + delta
    i, j, k = u
    v = (-j, i, 0) if i or j else (1, 0, 0)
    r, s, t = v
    w = (j*t-k*s, k*r-i*t, i*s-j*r)
    basis = [(1, 0, 0, 0), (0, *u), (0, *v), (0, *w)]
    b = dot(v, v)
    assert [dot(p, p) for p in basis] == [1, delta, b, b*delta]
    assert all(dot(p, q) == 0 for p, q in product(basis, repeat=2) if p != q)
    cols = []
    for p, q in [(basis[0], basis[1]), (basis[2], basis[3])]:
        cols.extend([[x*z+y for z, y in zip(p, q)],
                     [delta*z-x*y for z, y in zip(p, q)]])
    den = b*delta
    matrix = [[sum((den//dot(p, p))*c[i]*p[j] for p, c in zip(basis, cols))
               for j in range(4)] for i in range(4)]
    for i, j in product(range(4), repeat=2):
        assert matrix[i][j] == matrix[j][i]
        assert dot(matrix[i], matrix[j]) == (i == j)*den*den*a


count = 0
for x, i, j, k in product(range(-3, 4), repeat=4):
    if i or j or k:
        test(x, (i, j, k))
        count += 1
print("Four-square constructions tested over the rationals:", count)
