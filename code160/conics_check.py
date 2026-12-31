"""Exact verification of the rational free conic example, Python 3."""
from fractions import Fraction as Q

def scaled(a, x):
    return tuple(a*v for v in x)

def add(*xs):
    return tuple(sum(row) for row in zip(*xs))

def mul(x,y):
    return tuple(sum(x[3*i+k]*y[3*k+j] for k in range(3))
                 for i in range(3) for j in range(3))

def prod(x,y):
    """Quadratic extension with basis (1,s), s^2=-3."""
    a,b=x
    c,d=y
    return add(mul(a,c),scaled(-3,mul(b,d))), add(mul(a,d),mul(b,c))

def rank(rows):
    basis={}
    for row in rows:
        for i in range(9):
            if not row[i]:
                continue
            if i in basis:
                row=add(row,scaled(-row[i],basis[i]))
            else:
                basis[i]=scaled(Q(1)/row[i],row)
                break
    return len(basis)

x=scaled(Q(1,4),(0,0,-3,0,0,-1,4,0,0))
y=scaled(Q(1,4),(0,0,1,0,0,-1,0,4,0))
identity=(1,0,0,0,1,0,0,0,1)
zero=(0,)*9
assert add(scaled(-1,mul(x,x)),scaled(-3,mul(y,y)),scaled(-1,mul(x,y)),mul(y,x))==identity
for z in ((x,y),(x,scaled(-1,y))):
    assert prod(prod(z,z),z)==(zero,zero)
rows=[identity]
for i in range(4):
    rows += [mul(m,g) for m in rows for g in (x,y)]
assert rank(rows)==9
print("Rational 3x3 point verified. U^3=V^3=0. Generated algebra has dimension 9.")
