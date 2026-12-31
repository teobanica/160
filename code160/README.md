# Arithmetic easiness III: the Hasse principle for free quadrics

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected output of the runner and Section 12 of `160.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `gramcheck.py` | `gramcheck.txt` |
| `cups.py` | `cups.txt` |
| `conics_check.py` | `conics_check.txt` |
| `symmetric.py` | `symmetric.txt` |
| `planes.py` | `planes.txt` |
| `rotation.py` | `rotation.txt` |
| `shift_descent.py` | `shift_descent.txt` |
| `three_directions.py` | `three_directions.txt` |
| `pencils.py` | `pencils.txt` |
| `quartic_groups.py` | `quartic_groups.txt` |

The program gramcheck.py enumerates the noncrossing pairings of up to 12 points. It compares 348 ranks for opposite loop values, checks the first singular kernel and its rotation in the 39 cases in range, and verifies the 2 integer examples.

The program cups.py verifies the cup inclusion, cap equations and central multiplication at orders 3, 5, 7 and 9 over 5 finite fields. It uses q=2 in its binary encoding of the field of 4 elements, where 2 denotes a root of T^2+T+1.

The program conics_check.py verifies the rational point of size 3 in Section 8, the vanishing of the two cubes and generation of the full matrix algebra.

The symmetric test checks the rational quaternion construction after clearing denominators.

The program planes.py verifies 520 rational pairs of overlapping planes with their Gram matrices and radical commutator corrections. It also checks the row-sum construction over the field of four elements, with 1296 cyclic leading coefficients, 6912 diagonal and 6381 mixed regular commutator corrections. At zero free entry it also checks the cyclic determinant for all 432 choices. The last counts are finite examples, including only regular choices for the mixed correction. The infinitude of the ground field is used in the proof.

The five additional programs adapt Claude's independent checks of this paper.

The program rotation.py tests 44 pairs (p,q) with p in {17,29,43}, q different from 0,1,-1 and d = ord(q^2) at most 8. It computes the first singular kernel by elimination, checks the rotation sign and compares it with reversal and the sum of the cup coefficients.

The program shift_descent.py checks the semilinear involution, descended matrices, defining equation, nilpotent powers and generation of the full matrix algebra for 36 conics of orders 3, 5, 7 and 9. It checks all 860 discriminant fibers counted across those examples. Formal roots of T^l = u allow the computation of Frobenius orbits even when the polynomial has no root in the quadratic extension.

The program three_directions.py constructs points of size 3 over the rationals for 557 equations sampled with seed 7. It also checks all 14464 choices of (a,b,P,lam,h) with P and lam nonzero in the equation a X^2 + b Y^2 + P XY + lam [X,Z] = h I over the fields of orders 2, 3, 5 and 7.

The program pencils.py enumerates the 1920 nonzero proper subspaces of the 2 by 2 matrices over the fields of orders 2, 3, 4 and 5. It tests rank-one lines over the quadratic extension and classifies the leading spaces when every such line is symmetric. This test concerns leading terms only. The nonrational double line requires an imperfect field.

The program quartic_groups.py enumerates every subgroup of S_4 and identifies the transitive subgroups without 4-cycles. For the example with group A_4 it checks the discriminant, irreducibility, real roots, the simple root modulo 163 and the factorization types at the other primes below 20000.
