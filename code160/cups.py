"""Verify the cup map, the cap equations and multiplication in small odd orders."""
from functools import cache
from itertools import product


def check(p, q, m):
    # For p=2, work in F_4, encoding a+b*t by a+2*b with t^2=t+1.
    def add(a, b):
        return a ^ b if p == 2 else (a+b) % p

    def mul(a, b):
        if p != 2:
            return a*b % p
        r = (a & 1)*(b & 1)
        s = (a >> 1)*(b >> 1)
        u = ((a >> 1)*(b & 1)) ^ ((b >> 1)*(a & 1))
        return (r ^ s) + 2*(s ^ u)

    def neg(a):
        return a if p == 2 else -a % p

    def total(*xs):
        z = 0
        for x in xs:
            z = add(z, x)
        return z

    powers = [1]
    for j in range(m):
        powers.append(mul(q, powers[-1]))
    assert powers[m] == 1 and len(set(powers[:m])) == m
    inv = powers[m-1]
    delta = neg(add(q, inv))
    v = [0, 1]
    for j in range(1, m):
        v.append(neg(add(v[-2], mul(delta, v[-1]))))
    assert v[m] == 0 and all(v[1:m])
    assert all(v[m-i] == neg(v[i]) for i in range(1, m))

    def accumulate(poly, key, value):
        poly[key] = add(poly.get(key, 0), value)
        if not poly[key]:
            del poly[key]

    # Normal form for VU = q UV + (1-q), here at level c=1.
    @cache
    def normal(word):
        j = word.find("VU")
        if j < 0:
            return {word: 1}
        out = {}
        for pair, factor in (("UV", q), ("", add(1, neg(q)))):
            for key, value in normal(word[:j]+pair+word[j+2:]).items():
                accumulate(out, key, mul(value, factor))
        return out

    def multiply(vector):
        answer = {}
        for word, c in vector.items():
            for key, value in normal(word).items():
                accumulate(answer, key, mul(c, value))
        return answer

    def basis(j):
        result = [{} for r in range(j+1)]
        for letters in product("UV", repeat=j):
            word = "".join(letters)
            inversions = sum(word[:i].count("V") for i, x in enumerate(word) if x == "U")
            result[word.count("V")][word] = powers[inversions % m]
        for vector in result:
            for i in range(j-1):
                contraction = {}
                for word, c in vector.items():
                    cap = {"UV": neg(q), "VU": 1}.get(word[i:i+2], 0)
                    accumulate(contraction, word[:i]+word[i+2:], mul(c, cap))
                assert not contraction
        return result

    small, large = basis(m-2), basis(m)
    for r, vector in enumerate(small):
        image = {}
        for word, c in vector.items():
            for i in range(m-1):
                for pair, factor in (("UV", 1), ("VU", neg(inv))):
                    inserted = word[:i]+pair+word[i:]
                    accumulate(image, inserted, mul(mul(c, v[i+1]), factor))
        assert image == {w: mul(c, v[m-1-r]) for w, c in large[r+1].items()}
        assert not multiply(image)
    for letter, vector in (("U", large[0]), ("V", large[m])):
        assert multiply(vector) == {letter*m: 1}
        for other in "UV":
            assert normal(letter*m+other) == normal(other+letter*m)
    print("Field size", 4 if p == 2 else p, "q", q, "order", m,
          "cup images", m-1, "central words", 2)


for data in ((2, 2, 3), (7, 2, 3), (11, 3, 5), (29, 16, 7), (19, 4, 9)):
    check(*data)
