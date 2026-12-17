# Möbius periods

Count the cycles of a fractional-linear permutation over a prime field without
enumerating its points. Pass coefficients `(a,b,c,d)` for
`x ↦ (ax+b)/(cx+d)`. Use `None` for infinity. The matrix must be invertible.

```python
>>> from mobius_periods import cycle_inventory, period_at
>>> cycle_inventory(7, (1, 3, 0, 1))
{1: 1, 7: 1}
>>> period_at(7, (1, 3, 0, 1), None)
1
>>> period_at(7, (1, 3, 0, 1), -9)
7
>>> cycle_inventory(11, (2, 0, 0, 1))
{10: 1, 1: 2}

```

A scalar matrix fixes every point. A non-scalar matrix with a repeated
eigenvalue fixes one point and permutes the others in one cycle. Otherwise
there are two fixed points if the eigenvalues lie in the base field, none if
they do not. In characteristic two over the prime field, an invertible matrix
of nonzero trace has characteristic polynomial X² + X + 1 and no fixed point.

All nonfixed points have the same period. Indeed, a nonscalar power is a
linear combination of the identity and the original matrix with nonzero
coefficient on the matrix, hence has exactly the original eigenlines.
The common period therefore divides the number of nonfixed points. We strip
prime factors from that number, testing scalar powers by binary powering in
the degree-two characteristic quotient. Memory does not grow with the number
of points. Trial division in the primality and factorization steps costs
O(√p) small integer operations; this is designed for modest primes, not
cryptographic sizes.

Requires Python 3.8+ and no third-party packages. Run:
`python -m unittest -q` and `python -m doctest README.md`. The tests use
direct orbit enumeration on every invertible matrix over the fields of
sizes 2, 3, 5 and 7, plus deterministic larger examples.
