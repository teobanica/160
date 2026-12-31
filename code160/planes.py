"""Exact checks of the symmetric constructions in Sections 6 and 7."""
from fractions import Fraction as Q
from itertools import product

I = range(3)


def transpose(A):
    return tuple(zip(*A))


def matrix(f):
    return tuple(tuple(f(i, j) for j in I) for i in I)


def diag(v):
    return matrix(lambda i, j: v[i] if i == j else 0)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in I)


def mul(A, B):
    return matrix(lambda i, j: dot(A[i], transpose(B)[j]))


def rational():
    count = 0
    vectors = [v for v in product(range(-1, 2), repeat=3) if any(v)]
    for index, (p, q) in enumerate(product(vectors, repeat=2)):
        r = dot(p, p)
        n = Q(dot(p, q), r)
        t = tuple(Q(a, r) for a in cross(p, q))
        s = dot(t, t)
        if not s:
            continue
        m = index % 5 - 2
        u, v = m*m+r, Q(dot(q, q), r)
        assert v == n*n+s
        L = transpose((tuple(r*a for a in t), cross(p, t), tuple(s*a for a in p)))
        G = (r*r*s, r*s, r*s*s)
        assert mul(transpose(L), L) == diag(G)
        inverse = matrix(lambda i, j: Q(L[j][i])/G[i])
        assert mul(L, inverse) == diag((1, 1, 1))
        x, z = index % 3, index % 4
        c = (-1)**index
        d, y, w = 1, 2, -3
        if x*x == u or z*z == v:
            continue
        a, b = Q(c*(y*y-d*d), u-x*x), Q(c*(w*w-d*d), v-z*z)
        h = a*u+b*v+c*d*d
        if not h:
            continue
        X = ((m, 1, 0), (r, -m, 0), (0, 0, x))
        Y = ((z, 0, 0), (0, n, s), (0, 1, -n))
        D = (w, d, y)
        Z = diag(D)
        XY, YX = mul(X, Y), mul(Y, X)
        W = matrix(lambda i, j: Q(XY[i][j]-YX[i][j], D[i]-D[j]) if i != j else 0)
        X, Y, Z, W = (mul(mul(L, A), inverse) for A in (X, Y, Z, W))
        assert all(A == transpose(A) for A in (X, Y, Z, W))
        XX, YY, ZZ = (mul(A, A) for A in (X, Y, Z))
        assert matrix(lambda i, j: a*XX[i][j]+b*YY[i][j]+c*ZZ[i][j]) == diag([h]*3)
        XY, YX, ZW, WZ = mul(X, Y), mul(Y, X), mul(Z, W), mul(W, Z)
        assert XY != YX
        assert matrix(lambda i, j: XY[i][j]-YX[i][j]) == matrix(lambda i, j: ZW[i][j]-WZ[i][j])
        count += 1
    print("Rational plane and radical corrections:", count)


# F_4 in the basis 1,t where t^2=t+1. Addition is bitwise xor.
F = range(4)
M = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))


def fm(A, B):
    return matrix(lambda i, j: M[A[i][0]][B[0][j]] ^ M[A[i][1]][B[1][j]] ^ M[A[i][2]][B[2][j]])


def ad(A, U):
    B, C = fm(A, U), fm(U, A)
    return matrix(lambda i, j: B[i][j] ^ C[i][j])


def correction(A, E):
    # Solve [A,U]=E on the symmetric matrices.
    pairs = [(i, j) for i in I for j in I if i <= j]
    basis = [matrix(lambda i, j: int((min(i, j), max(i, j)) == p)) for p in pairs]
    columns = [ad(A, B) for B in basis]
    rows = [[B[i][j] for B in columns]+[E[i][j]] for i, j in pairs if i < j]
    pivots = []
    for j in range(6):
        k = len(pivots)
        pivot = next((i for i in range(k, 3) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        t = rows[k][j]
        rows[k] = [M[M[t][t]][x] for x in rows[k]]
        for i in I:
            if i != k:
                t = rows[i][j]
                rows[i] = [x ^ M[t][y] for x, y in zip(rows[i], rows[k])]
        pivots.append(j)
    if len(pivots) != 3:
        return False
    values = {pairs[p]: rows[i][-1] for i, p in enumerate(pivots)}
    U = matrix(lambda i, j: values.get((min(i, j), max(i, j)), 0))
    assert ad(A, U) == E
    return True


def char_two():
    total = regular = cyclic = 0
    zero = diag([0]*3)
    for c, e, h in product(range(1, 4), repeat=3):
        X, Y = diag((1, 2, 3)), diag((0, h, h))
        for a, b in product(F, repeat=2):
            XX, XY, YY = fm(X, X), fm(X, Y), fm(Y, Y)
            g = [h ^ M[a][XX[i][i]] ^ XY[i][i] ^ M[b][YY[i][i]] for i in I]
            assert g[0] ^ g[1] ^ g[2] == 0
            for lam in F:
                def build(T):
                    t = (T, T, 0)
                    d = [M[M[e][e]][g[i] ^ M[c][M[t[i]][t[i]]]] for i in I]
                    k = M[lam][M[T][T]]
                    l, m = k ^ t[0] ^ d[0], k ^ t[1] ^ d[1]
                    Z = ((d[0], k, l), (k, d[1], m), (l, m, d[2]))
                    assert all(Z[i][0] ^ Z[i][1] ^ Z[i][2] == t[i] for i in I)
                    return Z

                A = build(0)
                Z2 = matrix(lambda i, j: build(1)[i][j] ^ A[i][j] ^ (1 if (i, j) in ((0, 2), (2, 0), (1, 2), (2, 1)) else 0))
                if lam == 0:
                    # In characteristic 2 the determinant of (e1, Z2 e1, Z2^2 e1) is the sum of two products.
                    square = fm(Z2, Z2)
                    det = M[Z2[1][0]][square[2][0]] ^ M[Z2[2][0]][square[1][0]]
                    a0 = M[c][M[e][e]]
                    assert det == M[a0][M[a0][a0]] != 0
                    cyclic += 1
                if correction(Z2, zero):
                    regular += 1
                for T in F:
                    Z = build(T)
                    ZZ = fm(Z, Z)
                    B, C = ad(X, Z), ad(Y, Z)
                    E = matrix(lambda i, j: (g[i] if i == j else 0) ^ M[c][ZZ[i][j]] ^ M[e][Z[i][j]] ^ B[i][j] ^ C[i][j])
                    assert transpose(E) == E and all(not E[i][i] for i in I)
                    assert correction(X, E)
                    if correction(matrix(lambda i, j: X[i][j] ^ Y[i][j] ^ Z[i][j]), E):
                        total += 1
    assert cyclic == 27*16
    print("Cyclic first vectors at zero free entry over F_4:", cyclic)
    assert regular == 3*27*16
    print("Regular leading coefficients over F_4:", regular)
    print("Diagonal commutator corrections over F_4:", 27*16*16)
    print("Mixed regular corrections over F_4:", total)


if __name__ == "__main__":
    rational()
    char_two()
