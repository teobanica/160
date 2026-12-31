# Arithmetic easiness III: the Hasse principle for free quadrics

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 42 pages)](160.pdf) | [LaTeX source](160.tex) | [Code and reference files](code160/)

## Which matrix sizes occur?

Consider $-X^2-3Y^2+\kappa[X,Y]=I$ over the rationals. At $\kappa=-1$ there is a solution of size $3$. At $\kappa=-3$ no odd size occurs. The Gram ranks agree in every degree, but rotation acts differently on the first kernel.

We prove the Hasse principle for a free quadratic equation at each matrix size over a global field. For free conics we use rotation of noncrossing pairings to detect the least odd size.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code160
python3 -B check.py
```

The [runner](code160/check.py) compares the output of 10 programs with their reference files, ignoring whitespace. See the [expected output](code160/checks.txt), the [program notes](code160/README.md) and [Section 12](160.pdf#page=40) for the scope of the calculations.
