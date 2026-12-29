# Hilbert modular forms in Sage

A Sage package for Hilbert modular forms over totally real number fields F. It
computes the spaces S_k(N) of cusp forms of level N and even weight k, the
Hecke operators T_n for ideals n, the Atkin-Lehner operators W_q, the old and
new subspaces, and the newforms with their eigenvalues. It uses the definite
(Brandt matrix) method of Dembélé, Dembélé–Donnelly and Dembélé–Voight, and
the method of Shimura curves of Greenberg–Voight: the methods behind Magma's
`HilbertCuspForms`.

The plan of the package and the history of its phases are in `PLAN.md`.

## Quick start

    sage: from hilbert_modular_forms import HilbertCuspForms
    sage: F.<w> = NumberField(x^2 - x - 1)        # Q(√5), w is the golden ratio
    sage: S = HilbertCuspForms(F, 5*w - 3); S       # weight 2, level of norm 31
    Hilbert cusp forms of weight 2 and level (5*w - 3) over Number Field in w with defining polynomial x^2 - x - 1
    sage: S.dimension()
    1
    sage: f, = S.newforms()
    sage: [(P.norm(), f.hecke_eigenvalue(P)) for P in F.primes_of_bounded_norm(20)]
    [(4, -3), (5, -2), (9, 2), (11, -4), (11, 4), (19, 4), (19, -4)]

## Contents

- [Install and test](#install-and-test)
- [Conventions](#conventions)
- [Spaces of cusp forms](#spaces-of-cusp-forms)
- [Hecke operators](#hecke-operators)
- [Atkin-Lehner operators and the primes of the level](#atkin-lehner-operators-and-the-primes-of-the-level)
- [Old and new forms](#old-and-new-forms)
- [Newforms](#newforms)
- [Class number larger than 1](#class-number-larger-than-1)
- [Higher weight](#higher-weight)
- [Fields of odd degree: Shimura curves](#fields-of-odd-degree-shimura-curves)
- [Forms new at some primes, and forms over Q](#forms-new-at-some-primes-and-forms-over-q)
- [Elliptic curves and the LMFDB](#elliptic-curves-and-the-lmfdb)
- [The building blocks](#the-building-blocks)
- [How the results were checked](#how-the-results-were-checked)
- [Limitations and speed](#limitations-and-speed)
- [Files](#files)
- [Main references](#main-references)

## Install and test

From this folder:

    sage -pip install --no-build-isolation -e .

The `-e` (editable) install makes Sage use the files in this folder, so a
change to the code needs no new install. To run the tests:

    sage -t --long hilbert_modular_forms

## Conventions

- **Field.** F is a totally real number field. For Q, use a field of degree 1,
  such as `NumberField(x - 1, 'b')`.
- **Level.** N is a nonzero integral ideal, or a generator of it. Equal input
  gives the same object.
- **Weight.** An integer (parallel weight), or a list with one even integer
  k_i ≥ 2 for each real embedding, in the order of `F.real_embeddings()`:

        sage: [phi(w) for phi in F.real_embeddings()]
        [-0.618033988749895, 1.61803398874989]

  So over Q(√5), the weight `[4, 2]` is weight 4 at w ↦ −0.618… and weight 2
  at w ↦ 1.618….
- **Nebentypus.** It is trivial (the group is Γ_0(N)). When the class number
  of F is larger than 1, a form can still have a nontrivial central character
  (see below).
- **Numbers.** In parallel weight the Hecke matrices are rational. In a
  non-parallel weight their entries lie in a number field K (K = F when F is
  quadratic), and an element c of K stands for a complex number: for K = F, the
  image of c under the first real embedding.
- **Matrices** act on row vectors, as for Sage's modular symbols. The basis of
  a space has no meaning of its own, so compare characteristic polynomials or
  eigenvalues, not the entries.
- **Normalizations.** Let w be the largest entry of the weight.
  - At a prime P that does not divide N, the eigenvalues satisfy
    |a(P)| ≤ 2 N(P)^((w−1)/2).
  - At a prime q that divides N, T_q is the operator U_q.
  - T_{P^e} = T_P T_{P^(e−1)} − N(P) S_P T_{P^(e−2)} for P not dividing N,
    where S_a is the central operator. For a principal ideal a,
    S_a = N(a)^(w−2).
  - W_q is normalized as in the LMFDB: it is an involution on the forms with
    trivial central character, and in general W_q² = χ(q) on a form with
    central character χ. Sage's classical `atkin_lehner_operator` in weight k
    is N(q)^((k−2)/2) times this one (see
    [over Q](#forms-new-at-some-primes-and-forms-over-q)).
  - a(q) = −N(q)^((w−2)/2) w_q when q divides N exactly once (and the central
    character is trivial), where w_q is the eigenvalue of W_q.

## Spaces of cusp forms

    HilbertCuspForms(F, N, k=2, trivial_central_character=False, new_at=None)

`trivial_central_character=True` keeps only the forms with trivial central
character. `new_at` keeps only the forms that are new at some primes of the
level (see [below](#forms-new-at-some-primes-and-forms-over-q)).

    sage: S = HilbertCuspForms(F, 99)
    sage: S.dimension()                          # as in Magma
    215
    sage: HilbertCuspForms(F, F.ideal(5*w - 3)) is HilbertCuspForms(F, 5*w - 3)
    True
    sage: S = HilbertCuspForms(F, 2*(5*w - 3))
    sage: S.dimension(), S.level().norm(), S.weight(), S.base_ring()
    (3, 124, (2, 2), Rational Field)

A space knows its data (`base_field()`, `level()`, `weight()`, `new_at()`,
`base_ring()`, `dimension()`, `free_module()`), and the whole space gives the
object it is computed from: `quaternionic_modular_forms()` for the definite
method, and `shimura_curve_homology()` for the method of Shimura curves. The
package chooses the method: the definite one when the degree of F minus the
number of primes in `new_at` is even, and Shimura curves when it is odd.

## Hecke operators

`S.hecke_matrix(n)` gives the matrix of T_n, for any nonzero ideal n (or a
generator of it). `S.hecke_operator(n)` gives T_n as an object, and
`S.hecke_polynomial(n)` its characteristic polynomial.

    sage: S = HilbertCuspForms(F, 3*w + 7)       # level of norm 61
    sage: S.level()                                # PARI chooses the generator
    Fractional ideal (7*w - 4)
    sage: T2 = S.hecke_operator(2); T2
    Hecke operator T_(2) on Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
    sage: T2.matrix()
    [ 0 -2]
    [-2 -2]
    sage: T2.charpoly()
    x^2 + 2*x - 4
    sage: S.hecke_polynomial(2)                     # the same polynomial
    x^2 + 2*x - 4
    sage: T2.eigenvalues()                          # −1 ± √5
    [-3.236067977499790?, 1.236067977499790?]

The operators form a commutative algebra, with sums, products and powers:

    sage: T3 = S.hecke_operator(3)
    sage: T2 * T3 == S.hecke_operator(6)
    True
    sage: T2^2 - 4 == S.hecke_operator(4)          # T_{P^2} = T_P^2 − N(P) for P = (2)
    True
    sage: (T2 + 2*T3).matrix()
    [-6  0]
    [ 0 -6]
    sage: T2.index(), T2.space() is S
    (Fractional ideal (2), True)

A `HilbertHeckeOperator` has `space()`, `index()` (the ideal n, or `None` for a
sum or a product), `matrix()`, `charpoly()` and `eigenvalues()`.

## Atkin-Lehner operators and the primes of the level

At a prime q that divides the level, T_q is U_q, and its eigenvalue on a
newform is the coefficient a(q). `S.atkin_lehner_operator(q)` gives W_q;
without q it gives W_N. The newform 2.2.5.1-45.1-a of the LMFDB has level
3(2w − 1), of norm 45:

    sage: S = HilbertCuspForms(F, 3*(2*w - 1))
    sage: S.dimension(), S.hecke_matrix(3), S.atkin_lehner_operator(3).matrix()
    (1, [1], [-1])
    sage: W = S.atkin_lehner_operator(3); W
    Atkin-Lehner operator W_(3) on Hilbert cusp forms of weight 2 and level (6*w - 3) over Number Field in w with defining polynomial x^2 - x - 1
    sage: S.atkin_lehner_operator().matrix()       # W_N = W_(3) W_(2w−1)
    [1]
    sage: f, = S.newforms()
    sage: [(f.hecke_eigenvalue(q), f.atkin_lehner_eigenvalue(q)) for q in [2*w - 1, 3]]
    [(1, -1), (1, -1)]
    sage: S = HilbertCuspForms(F, 5*w - 3)
    sage: S.hecke_matrix(5*w - 3), S.hecke_matrix((5*w - 3)^2)      # U_q and U_q^2
    ([-1], [1])

## Old and new forms

A newform of level M gives old forms of every level N that M divides. Here the
form of level 5w − 3 gives two old forms of level 2(5w − 3), and there is one
new form:

    sage: S = HilbertCuspForms(F, 2*(5*w - 3))        # level of norm 124
    sage: S.dimension(), S.old_subspace().dimension(), S.new_subspace().dimension()
    (3, 2, 1)
    sage: S.old_subspace(2).dimension(), S.old_subspace(5*w - 3).dimension()
    (2, 0)
    sage: [(U.dimension(), U.newform().level().norm()) for U in S.decomposition()]
    [(2, 31), (1, 124)]
    sage: V = S.new_subspace()
    sage: V.is_new(), V.is_irreducible(), V.is_subspace(S), V.ambient() is S
    (True, True, True, True)
    sage: V.intersection(S.old_subspace()).dimension()
    0
    sage: V.hecke_matrix(3)
    [-2]

`old_subspace(p)` and `new_subspace(p)` are the forms that are old or new at
the prime p (without p: at all primes of the level). `decomposition()` splits
a space into the pieces on which each T_P, for P not dividing N, has one
eigenvalue up to Galois conjugacy. `newforms()` gives the newforms: of level N
for the whole space, and those of its new pieces for a subspace. A piece that
comes from `decomposition()` has `newform()`. Subspaces have the Hecke and
Atkin-Lehner operators too, and `is_subspace`, `intersection`, `is_new`,
`is_irreducible`, `is_ambient`, `ambient` and `free_module`.

## Newforms

A newform is an orbit of eigenforms under Galois conjugation, given by its
eigenvalues. The two forms of level 3w + 7 make one newform:

    sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
    sage: f
    Hilbert newform of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1, with Hecke eigenvalue field of degree 2
    sage: f.dimension()                             # the number of conjugates
    2
    sage: f.hecke_eigenvalue_field()
    Number Field in e with defining polynomial x^2 - x - 1
    sage: f.hecke_eigenvalue(2), f.hecke_eigenvalue(3)     # at primes
    (2*e - 2, -e - 2)
    sage: f.coefficient(6) == f.hecke_eigenvalue(2) * f.hecke_eigenvalue(3)     # any ideal
    True
    sage: f.hecke_polynomial(3)                     # over all the conjugates
    x^2 + 5*x + 5
    sage: f.subspace().dimension()
    2

A `HilbertNewform` also has `space()`, `base_field()`, `level()`, `weight()`,
`coefficient(n)` (the eigenvalue of T_n) and `atkin_lehner_eigenvalue(q)`.

## Class number larger than 1

When the class group of F is not trivial, the space also contains forms whose
central character is a nontrivial character χ of the class group, as in Magma
and the LMFDB. The option `trivial_central_character=True` leaves them out.

    sage: L.<a> = NumberField(x^2 - 10)            # class number 2
    sage: S = HilbertCuspForms(L, 3)
    sage: S.dimension(), HilbertCuspForms(L, 3, trivial_central_character=True).dimension()
    (18, 14)
    sage: [g.dimension() for g in S.newforms()]    # as in the LMFDB
    [2, 2, 3, 3]

The primes above 2 and 3 are not principal. For the second newform, χ is not
trivial, and its eigenvalues at these primes are purely imaginary:

    sage: P2 = L.ideal(2, a); P3 = L.ideal(3, a + 1)
    sage: g = S.newforms()[1]
    sage: g.hecke_eigenvalue_field(), g.hecke_eigenvalue(P2), g.hecke_eigenvalue(P3)
    (Number Field in e with defining polynomial x^2 + 1, 2*e, e)
    sage: g.coefficient(2) == g.hecke_eigenvalue(P2)^2 + 2    # χ(P2) = −1 and (2) = P2^2
    True
    sage: g.atkin_lehner_eigenvalue(P3)          # its square is χ(P3) = −1
    -e

For the third one, χ is trivial:

    sage: f = S.newforms()[2]
    sage: f.hecke_eigenvalue_field()
    Number Field in e with defining polynomial x^3 - 4*x - 1
    sage: f.hecke_eigenvalue(P2), f.coefficient(2) == f.hecke_eigenvalue(P2)^2 - 2
    (e^2 - e - 3, True)
    sage: f.atkin_lehner_eigenvalue(P3), f.atkin_lehner_eigenvalue()
    (-1, 1)

## Higher weight

The first cusp form of level 1 over Q(√5) has parallel weight 6:

    sage: [HilbertCuspForms(F, 1, k).dimension() for k in [2, 4, 6]]
    [0, 0, 1]
    sage: HilbertCuspForms(F, 1, 6).hecke_matrix(2)
    [20]

A classical newform over Q has a base change to F, which is a Hilbert newform.
The base change of the form 5.4.a.a of the LMFDB (level 5, weight 4) has level
(√5) and weight (4, 4):

    sage: f, = HilbertCuspForms(F, 2*w - 1, 4).newforms()
    sage: g, = CuspForms(5, 4).newforms()
    sage: g
    q - 4*q^2 + 2*q^3 + 8*q^4 - 5*q^5 + O(q^6)
    sage: def base_change(P):                      # a(P) of the base change of g
    ....:     p, d = P.smallest_integer(), P.residue_class_degree()
    ....:     a = g.coefficient(p)
    ....:     return a if d == 1 else a^2 - 2*p^3
    sage: all(f.hecke_eigenvalue(P) == base_change(P)
    ....:     for P in F.primes_of_bounded_norm(50) if P.norm() != 5)
    True
    sage: f.hecke_eigenvalue(2*w - 1) == g.coefficient(5)     # the prime of the level
    True

In a non-parallel weight the eigenvalues lie in F. The form of level w + 3 and
weight (4, 2) is the one of Dembélé's Table 1, where the weight is written
(2, 4). The form of weight (2, 4) at the same level has the conjugate
eigenvalues:

    sage: f, = HilbertCuspForms(F, w + 3, [4, 2]).newforms()
    sage: [f.hecke_eigenvalue(p) for p in [2, 2*w - 1, 3]]
    [4*w - 12, -10*w, 12*w - 6]
    sage: g, = HilbertCuspForms(F, w + 3, [2, 4]).newforms()
    sage: [g.hecke_eigenvalue(p) for p in [2, 2*w - 1, 3]]
    [-4*w - 8, 10*w - 10, -12*w + 6]

The form of level 5 and weight (4, 2) is a CM form, from a Hecke character of
Q(ζ_5). So a(P) = 0 at the primes P that are inert in Q(ζ_5) (here those of
norm 4 mod 5), and here also at the prime √5 of the level:

    sage: f, = HilbertCuspForms(F, 5, [4, 2]).newforms()
    sage: [(P.norm(), f.hecke_eigenvalue(P)) for P in F.primes_of_bounded_norm(41)]
    [(4, 0), (5, 0), (9, 0), (11, -20*w - 8), (11, 20*w - 28), (19, 0), (19, 0),
     (29, 0), (29, 0), (31, -180*w + 232), (31, 180*w + 52), (41, 380*w - 118),
     (41, -380*w + 262)]

The higher weights also work over fields of odd degree and over Q (below).

## Fields of odd degree: Shimura curves

Over a field of odd degree there is no quaternion algebra that is ramified
exactly at the real places, so the definite method does not give all the forms
of a level. There is an algebra that is split at one real place and ramified
at the others, and the forms come from the homology of its Shimura curves
(Greenberg–Voight). Over the cubic field of discriminant 1101 the level 1 has
one form, with the eigenvalues of Greenberg–Voight's Table 7.2:

    sage: K1101.<t> = NumberField(x^3 - x^2 - 9*x + 12)
    sage: S = HilbertCuspForms(K1101, 1); S.dimension()
    1
    sage: [S.hecke_matrix(p)[0, 0] for p in [t - 2, t - 3, t - 1, t^2 + t - 7]]
    [0, -3, -1, -3]

In weight (k, 2, 2) the dimensions agree with the Riemann–Roch theorem: this
Shimura curve has genus 1 and elliptic points of orders 2, 2, 3, 3, 3, 3 and
3, so it has Σ ⌊k(e − 1)/(2e)⌋ forms of weight k ≥ 4, the sum running over
these orders e:

    sage: [HilbertCuspForms(K1101, 1, [k, 2, 2]).dimension() for k in [4, 6]]
    [7, 12]

When the narrow class number h⁺ is larger than 1, the Shimura curve has h⁺
pieces, one for each narrow ideal class, and the Hecke operators move from one
piece to another (Voight, ANTS IX). The cubic field of discriminant 2057 has
class number 1 and narrow class number 2. At level 1 it has two forms, as in
Voight's Table 1. The second is the twist of the first by the character of the
narrow class group, so their eigenvalues differ in sign at the prime u + 2 of
norm 3, which has no totally positive generator:

    sage: K2057.<u> = NumberField(x^3 - 11*x - 11)
    sage: S = HilbertCuspForms(K2057, 1); S.dimension()
    2
    sage: f, g = S.newforms()
    sage: [(h.hecke_eigenvalue(u + 2), h.hecke_eigenvalue(u + 3)) for h in [f, g]]
    [(2, 1), (-2, 1)]

The elliptic curves over a cubic field are modular. The curve
3.3.49.1-27.1-a2 of the LMFDB has conductor (3) and split multiplicative
reduction there (here v is a root of x³ − x² − 2x + 1; the LMFDB calls it w).
Its newform comes from a Shimura curve, and also from a definite algebra that
is ramified at (3) (`new_at=3`, see below):

    sage: K.<v> = NumberField(x^3 - x^2 - 2*x + 1)
    sage: E = EllipticCurve(K, [0, -v, v, -4 - v + 2*v^2, 4 + v - 2*v^2])
    sage: E.conductor()
    Fractional ideal (3)
    sage: f, = HilbertCuspForms(K, 3).newforms()
    sage: all(f.hecke_eigenvalue(P) == E.reduction(P).trace_of_frobenius()
    ....:     for P in K.primes_of_bounded_norm(50) if P != K.ideal(3))
    True
    sage: f.hecke_eigenvalue(3), f.atkin_lehner_eigenvalue(3)
    (1, -1)
    sage: g, = HilbertCuspForms(K, 3, new_at=3).newforms()
    sage: all(g.hecke_eigenvalue(P) == f.hecke_eigenvalue(P) for P in K.primes_of_bounded_norm(50))
    True

## Forms new at some primes, and forms over Q

Let D be a product of distinct primes that divide N exactly once. The option
`new_at=D` gives the forms of level N that are new at every prime of D. They
come from a quaternion algebra that is also ramified at the primes of D. At
such a prime p each ideal class has a single neighbour, which gives U_p, and
W_p = −U_p/N(p)^((w−2)/2). The other methods of the space are the same.

Over Q (a field of degree 1) `new_at` must be given; for all the forms of a
level use Sage's `ModularSymbols`. These spaces agree with Sage's. With three
primes in `new_at` they come from a definite algebra, with two from a Shimura
curve:

    sage: Q = NumberField(x - 1, 'b')
    sage: f, = HilbertCuspForms(Q, 30, new_at=30).newforms()
    sage: E = EllipticCurve('30a')
    sage: all(f.hecke_eigenvalue(p) == E.ap(p) for p in prime_range(50))
    True
    sage: g, = HilbertCuspForms(Q, 30, new_at=6).newforms()
    sage: all(g.hecke_eigenvalue(p) == E.ap(p) for p in prime_range(50))
    True

The newform of level 6 and weight 4, and the two normalizations of the
Atkin-Lehner operators (here Sage's operators are 2 and 3 times the package's
ones, as N(q)^((4−2)/2) = q):

    sage: S = HilbertCuspForms(Q, 6, 4, new_at=6)
    sage: f, = S.newforms()
    sage: h, = CuspForms(6, 4).newforms()
    sage: all(f.hecke_eigenvalue(p) == h.coefficient(p) for p in prime_range(30))
    True
    sage: S.atkin_lehner_operator(2).matrix(), S.atkin_lehner_operator(3).matrix()
    ([1], [1])
    sage: M = ModularSymbols(6, 4, sign=1).cuspidal_subspace().new_subspace()
    sage: M.atkin_lehner_operator(2).matrix(), M.atkin_lehner_operator(3).matrix()
    ([2], [3])

## Elliptic curves and the LMFDB

An elliptic curve E over F with conductor N has the Hecke eigenvalues of a
newform of level N: a(P) = N(P) + 1 − #E(Z_F/P) at the primes P of good
reduction. At a prime of bad reduction, a(P) is 1, −1 or 0 when the reduction
is split multiplicative, nonsplit multiplicative or additive, and the sign of
W is the local root number of E. The curve y² = x³ + x² − 36x − 140
(2.2.5.1-80.1-a1 in the LMFDB) has additive reduction at 2:

    sage: E = EllipticCurve(F, [0, 1, 0, -36, -140])
    sage: N = E.conductor(); N.norm()
    80
    sage: f, = HilbertCuspForms(F, N).newforms()
    sage: P = F.ideal(3)
    sage: f.hecke_eigenvalue(P) == P.norm() + 1 - E.reduction(P).cardinality()
    True
    sage: [(q, E.local_data(q).bad_reduction_type(), f.hecke_eigenvalue(q)) for q, _ in N.factor()]
    [(Fractional ideal (2), 0, 0), (Fractional ideal (-2*w + 1), -1, -1)]
    sage: [f.atkin_lehner_eigenvalue(q) for q, _ in N.factor()]      # the local root numbers
    [1, 1]
    sage: f.atkin_lehner_eigenvalue() == E.pari_curve().ellrootno()    # the global root number
    True

The module `hilbert_modular_forms.tests.lmfdb_curves` compares all curves of
a field in this way. Download the files `curves.<field>` and
`local_data.<field>` from the folder `RQF` (real quadratic fields) or `cubics`
of the repository JohnCremona/ecnf-data on GitHub (the data from which the
LMFDB makes its tables), and run, for example for the curves over Q(√2) with
conductor of norm up to 100:

    sage -python -m hilbert_modular_forms.tests.lmfdb_curves curves.2.2.8.1 local_data.2.2.8.1 100

It can also be used from Sage:

```python
from hilbert_modular_forms.tests.lmfdb_curves import read_curves, compare_with_curves
F, classes = read_curves('curves.2.2.8.1', 'local_data.2.2.8.1', max_norm=100)
counts, problems = compare_with_curves('curves.2.2.8.1', 'local_data.2.2.8.1', max_norm=100)
```

`lmfdb_field` gives the field of an LMFDB label (`lmfdb_quadratic_field` for
quadratic fields only), and `new_at_primes(F, N)` the `new_at` that the
comparison uses at the level N:

    sage: from hilbert_modular_forms.tests.lmfdb_curves import lmfdb_field
    sage: lmfdb_field('2.2.8.1')
    Number Field in w with defining polynomial x^2 - 2

## The building blocks

The layers under `HilbertCuspForms` can be used on their own. Their classes and
functions are imported from `hilbert_modular_forms`, except where a module is
shown.

### The totally real field

    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: D = TotallyRealFieldData(F)
    sage: D.zeta_minus_one()                        # ζ_F(−1)
    1/30
    sage: D.eichler_mass()                          # the mass of the icosian ring
    1/60
    sage: D.eichler_mass(N=F.ideal(5*w - 3))        # an Eichler order of level of norm 31
    8/15
    sage: D = TotallyRealFieldData(L)                # Q(√10)
    sage: D.discriminant(), D.different(), D.class_number(), D.narrow_class_number()
    (40, Fractional ideal (-2*a), 2, 2)
    sage: D.signs(a - 3), D.is_totally_positive(a + 4)
    ((-1, 1), True)
    sage: D.units(), D.totally_positive_units_mod_squares()
    ((-a - 3,), (1,))
    sage: D.narrow_class_log(P2), D.totally_positive_generator(L.ideal(3))
    ((1,), 3)
    sage: D.totally_positive_generator(P2) is None
    True
    sage: D.narrow_class_primes()                   # primes that generate the narrow class group
    [Fractional ideal (2, a)]
    sage: D.normalized_ideal(L.ideal(3*a - 9))       # the same ideal, a fixed generator
    Fractional ideal (3)

It also has `field()`, `degree()`, `real_places()` (in the order of the
weight), `class_group()` and `narrow_class_group()`.

### Quaternion algebras, orders and ideals

`definite_quaternion_algebra(F, primes)` is ramified at all real places and at
the given primes. `indefinite_quaternion_algebra(F, primes)` is split at the
first real place, and ramified at the other real places and at the given
primes. In both cases the number of ramified places must be even.
`maximal_order(B)` gives a maximal order.

    sage: from hilbert_modular_forms import definite_quaternion_algebra, maximal_order
    sage: B = definite_quaternion_algebra(F); B
    Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
    sage: O = maximal_order(B)                       # the icosian ring
    sage: O.is_maximal(), O.discriminant()
    (True, Fractional ideal (1))
    sage: B.<i,j,k> = B
    sage: len(O.basis()), B(1) in O, i/2 in O         # a Z-basis of 4·[F:Q] elements
    (8, True, False)
    sage: O.theta_series(2)                          # Σ q^Tr(nrd x): the 120 units of norm 1
    1 + 120*q^2 + O(q^3)
    sage: E = O.eichler_order(5*w - 3); E.eichler_level(), E.is_maximal()
    (Fractional ideal (5*w - 3), False)
    sage: E.is_contained_in(O), E.maximal_order().is_maximal()
    (True, True)
    sage: B2 = definite_quaternion_algebra(F, [F.ideal(2), F.ideal(2*w - 1)])
    sage: maximal_order(B2).discriminant()            # ramified also at 2 and √5
    Fractional ideal (-4*w + 2)

Ideals are `QuaternionIdealNF` objects:

    sage: C = E.right_ideal_classes()
    sage: I = C.representatives()[0]
    sage: P = F.primes_above(11)[0]
    sage: I.norm(), I.is_integral(), len(I.neighbours(P))     # N(P) + 1 neighbours
    (Fractional ideal (1), True, 12)
    sage: J = I.neighbours(P)[0]; J.norm()
    Fractional ideal (3*w - 2)
    sage: I.inverse() * I == E, I.conjugate().right_order() == I.left_order()
    (True, True)

A `QuaternionOrderNF` also has `left_order()`, `right_order()`,
`right_ideal(gens)`, `left_ideal(gens)`, `unit_ideal()`, `unit_group()`,
`local_splitting(N)` and `right_ideal_classes()`. Orders and ideals are
lattices: they have `algebra()`, `base_field()`, `basis()`, `basis_matrix()`,
`coordinates(x)`, `module_generators()` (over Z_F), `norm()`, `conjugate()`,
`is_contained_in()` and `short_vectors(bound)`. Ideals also have
`is_equivalent(J)`, which returns α with J = αI, or `None`.

### Unit groups, local splittings and the projective line

    sage: G = O.unit_group(); G.order()              # O^× / Z_F^×
    60
    sage: G.as_permutation_group().structure_description()
    'A5'
    sage: phi = O.local_splitting(F.ideal(11))        # O/11 ≅ M_2(Z_F/11)
    sage: phi.lift(matrix([[1, 2], [3, 4]])) in O      # an element with this image
    True
    sage: from hilbert_modular_forms import ProjectiveLineNF
    sage: P1 = ProjectiveLineNF(F.ideal(3)); P1.cardinality()    # N(3) + 1 points
    10

`QuaternionUnitGroup` has `list()`, `index(u)`, `gens()`, `order()`,
`permutation(u)` and `quaternion_order()`. `LocalSplitting` has
`matrix_units()`, `lift(M)`, `order()` and `level()`. `ProjectiveLineNF` has
`list()`, `index(c, d)`, `normalize(c, d)`, `apply(M, m)`, `permutation(M)`,
`orbits(matrices)`, `level()` and `base_field()`.

### Classes of right ideals and Brandt matrices

    sage: C.cardinality(), C.mass(), [U.order() for U in C.unit_groups()]    # mass 1/5 + 1/3
    (2, 8/15, [5, 3])
    sage: C.brandt_matrix(P)                          # the P-neighbours in each class
    [ 2 10]
    [ 6  6]
    sage: [sum(row) for row in C.brandt_matrix(P).rows()]    # N(P) + 1
    [12, 12]
    sage: maximal_order(definite_quaternion_algebra(L)).right_ideal_classes().cardinality()
    4

`RightIdealClasses` also has `representatives()`, `left_orders()`, `find(J)`
(the class of J and an element α with J = α I_i), `hecke_data(P)` (the
neighbours as elements of B), `central_operator(a)`, `primes()` and
`quaternion_order()`.

### Quaternionic modular forms

`QuaternionicModularForms(B, N, k)` is the space of forms on a totally
definite quaternion algebra B, of level N. When B is ramified at the primes D,
the cuspidal part has the eigenvalues of the cusp forms of level D N that are
new at D.

    sage: from hilbert_modular_forms import QuaternionicModularForms
    sage: M = QuaternionicModularForms(definite_quaternion_algebra(F), 5*w - 3); M
    Quaternionic modular forms of weight 2 and level Fractional ideal (5*w - 3) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 2
    sage: M.stabilizer_orders()
    (5, 3)
    sage: M.inner_product_matrix()
    [1/5   0]
    [  0 1/3]
    sage: M.hecke_matrix(2)                          # acts on row vectors
    [0 3]
    [5 2]
    sage: M.eisenstein_subspace()                    # constants: eigenvalue N(2) + 1 = 5
    Vector space of degree 2 and dimension 1 over Rational Field
    Basis matrix:
    [1 1]
    sage: M.cuspidal_subspace()                      # the cusp form: eigenvalue −3
    Vector space of degree 2 and dimension 1 over Rational Field
    Basis matrix:
    [   1 -3/5]

Over Q, the forms of level 1 on the algebra ramified at 11 are the classical
newforms of level 11:

    sage: M = QuaternionicModularForms(QuaternionAlgebra(Q, -1, -11), 1, 6)
    sage: M.hecke_matrix(2).charpoly() == CuspForms(11, 6).new_subspace().hecke_polynomial(2)
    True

A space also has `algebra()`, `base_field()`, `level()`, `weight()`,
`quaternion_order()`, `ideal_classes()`, `projective_line()`,
`weight_representation()`, `base_ring()`, `dimension()`, `points()`,
`basis()`, `free_module()`, `atkin_lehner_operator(q)`,
`central_operator(a)` and `trivial_character_subspace()`.

### The weight representation

The weight is carried by the representation
W_k = ⊗ Sym^(k_i − 2) ⊗ det^((w − k_i)/2) of B^×, of dimension ∏(k_i − 1). A
matrix of `action(g)` acts on row vectors.

    sage: from hilbert_modular_forms import WeightRepresentation
    sage: W = WeightRepresentation(B, [4, 2]); W
    Weight representation of weight (4, 2) and dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
    sage: W.action(i)
    [ 1  0  0]
    [ 0 -1  0]
    [ 0  0 -1]
    sage: W.action(i) * W.action(j) == W.action(i*j)
    True

It also has `invariants(elements)`, `dimension()`, `weight()`, `is_trivial()`,
`base_ring()`, `complex_embedding()` and `algebra()`. The function
`weight_tuple` checks a weight and writes it with one entry for each real
place:

    sage: from hilbert_modular_forms.weight import weight_tuple
    sage: weight_tuple(F, 4), weight_tuple(F, [4, 2])
    ((4, 4), (4, 2))

### Shimura curves and their groups

`ArithmeticFuchsianGroup(O)` is the group of units of reduced norm 1 modulo ±1
of a maximal order O of a division algebra that is split at the first real
place and ramified at the others, with its Dirichlet domain and presentation.
`ShimuraCurveHomology(B, N, k)` is the homology of the Shimura curve of level
N, with its Hecke operators.

    sage: from hilbert_modular_forms import indefinite_quaternion_algebra
    sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, ShimuraCurveHomology
    sage: B = indefinite_quaternion_algebra(K); B       # K of discriminant 49
    Quaternion Algebra (-v, -1) with base ring Number Field in v with defining polynomial x^3 - x^2 - 2*x + 1
    sage: G = ArithmeticFuchsianGroup(maximal_order(B))
    sage: G.signature()                             # the (2, 3, 7) triangle group
    (0, (2, 3, 7))
    sage: G.genus(), G.coarea()                      # coarea = area / 2π
    (0, 1/42)
    sage: G.presentation()
    Finitely presented group < x0, x1, x2 | x2*x1*x0, x0^-2, x1^-7, x2^-3 >
    sage: g = G.generators()[0]; G.word(g*g)          # g has order 2 modulo ±1
    []
    sage: len(G.fundamental_domain())                # the vertices of the domain
    6
    sage: picture = G.plot()                         # the domain in the unit disc

    sage: H = ShimuraCurveHomology(B, 3)             # the curve X_0(3), of genus 1
    sage: H.dimension(), H.plus_dimension()
    (2, 1)
    sage: P7 = K.primes_above(7)[0]; P13 = K.primes_above(13)[0]
    sage: H.hecke_matrix_plus(P7), H.hecke_matrix_plus(P13)   # as for the curve E above
    ([-5], [1])
    sage: H.atkin_lehner_matrix_plus(3), H.star_involution_matrix()^2 == 1
    ([-1], True)
    sage: C, = H.components()
    sage: C.dimension(), C.group().signature()
    (2, (0, (2, 3, 7)))

When h⁺ > 1 the homology has one component for each narrow ideal class:

    sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(K2057))
    sage: [c.narrow_class_ideal() for c in H.components()]
    [Fractional ideal (1), Fractional ideal (u + 2)]
    sage: H.dimension(), H.plus_dimension()
    (4, 2)

Over Q, the curve of discriminant 6 gives the newform 6.4.a.a:

    sage: B6 = indefinite_quaternion_algebra(Q, [2, 3])
    sage: H = ShimuraCurveHomology(B6, 1, 4)
    sage: H.plus_dimension(), [H.hecke_matrix_plus(p)[0, 0] for p in [2, 3, 5, 7, 11]]
    (1, [-2, -3, 6, -16, 12])

`ArithmeticFuchsianGroup` also has `order()`, `algebra()`, `base_field()`,
`relations()` and `word(gamma)` (a word in the generators for gamma).
`ShimuraCurveHomology` also has `hecke_matrix(P)`, `atkin_lehner_matrix(P)`,
`central_operator(a)` (on the whole homology; the `_plus` methods act on the
cusp forms), `group()`, `weight_representation()`, `level()`, `weight()`,
`base_ring()` and `algebra()`. A component has `narrow_class_ideal()`,
`ideal()`, `order()`, `group()`, `level()`, `algebra()` and `dimension()`.

### Short vectors

    sage: from hilbert_modular_forms.enumeration import short_vectors, vectors_with_values
    sage: short_vectors(matrix(ZZ, [[2, 1], [1, 2]]), 2)     # the A2 lattice: 6 roots, up to sign
    [(2, (0, 1)), (2, (1, -1)), (2, (1, 0))]
    sage: vectors_with_values([identity_matrix(2), matrix([[0, 1], [1, 0]])], [5, 4])   # x² + y² = 5, 2xy = 4
    [(1, 2), (2, 1)]

`short_vector_matrix(gram, bound)` gives the same vectors as the columns of a
matrix, with their norms.

### Saving the classes to a file

The classes of right ideals and their neighbours at each prime are the slow
part of the computation, and they are the same for every level and weight. So
they can be saved to a file, here over Q(√10) after the Hecke matrix at (7):

    sage: from hilbert_modular_forms import save_ideal_classes, load_ideal_classes
    sage: S = HilbertCuspForms(L, 3)
    sage: T = S.hecke_matrix(7)
    sage: O = S.quaternionic_modular_forms().quaternion_order()
    sage: filename = tmp_filename(ext='.json.gz')     # or a name such as 'sqrt10.json.gz'
    sage: save_ideal_classes(O, filename)
    sage: O2 = load_ideal_classes(filename)           # in another session, for example
    sage: O2.right_ideal_classes().cardinality(), O2 == O
    (4, True)

The spaces over Q(√10) made after loading use the classes and their neighbours
at (7) without computing them again. The file is in the JSON format, so loading
it cannot run any code.

## How the results were checked

**Published values.** The doctests compare with Dembélé's tables over Q(√5),
Greenberg–Voight, Voight's tables, the LMFDB and Magma's documentation.

**Elliptic curves of the LMFDB.** Over seven real quadratic fields, the curves
of small conductor give 532 isogeny classes at 295 levels, and all 991 values
a(P) and all 991 signs at the bad primes agree. Over the nine cubic fields of
discriminant less than 400, with all the forms of each level from Shimura
curves, there are 1352 classes at 591 levels, and all 2435 values and signs
agree (see `PLAN.md`; the one exception is a duplicate class in the LMFDB data
at the level 216.1 over 3.3.81.1).

**Checks against theory** (December 2026), which need no table of values:

- *Base change.* Classical newforms over Q of weights 4 to 12 are found over
  Q(√2), Q(√3), Q(√5), Q(√10) and the cubic field of discriminant 49, with the
  eigenvalues that theory predicts, also at primes of the level.
- *CM forms.* Eigenvalues computed from Hecke characters of Q(ζ_5) and Q(ζ_7)
  agree prime by prime, in the weights (4, 2), (2, 4), (8, 2) and (6, 6) over
  Q(√5) and (2, 2, 2) and (4, 4, 2) over the cubic field of discriminant 49.
- *Functional equations.* The L-functions of newforms of non-parallel and
  higher weight satisfy theirs, with the sign (−1)^(Σk_i/2) times the
  eigenvalue of W_N (checked with PARI's `lfuncheckfeq`).
- *Consistency.* The dimensions over Q(√5) at level 1 agree with Gundlach's
  formula up to weight 10, Galois conjugation permutes the entries of a weight,
  and the definite method and the Shimura curves give the same forms.
- *Degree 4.* The base changes of the elliptic curves 15a and 24a give
  newforms of the expected level over two quartic fields.

## Limitations and speed

- All entries of the weight must be even, and the nebentypus is trivial.
- Over Q, `new_at` must be given.
- A form is a vector of the computation, not a q-expansion.
- Higher weight over fields other than Q is slow: the representation W_k has
  dimension ∏(k_i − 1), and matrices of this size are multiplied over a number
  field. For example, the weight (12, 12) over Q(√5) takes several minutes
  even at level 1.
- The cost grows with the norm of the level and of the primes P, and for
  Shimura curves with the size of the fundamental domain.

## Files

- `PLAN.md`: the plan, with the classes, their functions and the phases of the
  work.
- `RESEARCH.md`: the research report behind the plan, with its sources.
- `hilbert_modular_forms/`: the package.
  - `field.py`: `TotallyRealFieldData`, the arithmetic of a totally real field.
  - `enumeration.py`: short vectors of positive definite quadratic forms (with
    PARI's `qfminim` and `forqfvec`).
  - `quaternion.py`: the quaternion algebras, orders and ideals.
  - `splitting.py`: `LocalSplitting`, the isomorphism O/NO ≅ M_2(Z_F/N).
  - `unit_group.py`: `QuaternionUnitGroup`, the group O^×/Z_F^×.
  - `ideal_classes.py`: `RightIdealClasses`, the classes of right ideals, their
    neighbours and Brandt matrices.
  - `storage.py`: saving and loading the classes.
  - `projective_line.py`: `ProjectiveLineNF`, the projective line over Z_F/N.
  - `quaternionic_forms.py`: `QuaternionicModularForms`.
  - `weight.py`: `WeightRepresentation`.
  - `fuchsian_group.py`: `ArithmeticFuchsianGroup`, with its fundamental domain,
    presentation and word problem.
  - `shimura_curve.py`: `ShimuraCurveHomology` and `ShimuraCurveComponent`.
  - `hilbert_cusp_forms.py`: `HilbertCuspForms`, the subspaces, newforms and
    Hecke operators.
  - `tests/known_values.py`: published values that the tests check, each with
    its source.
  - `tests/lmfdb_curves.py`: the comparison with the elliptic curves of the
    LMFDB.

## Main references

- L. Dembélé and J. Voight, *Explicit methods for Hilbert modular forms*,
  arXiv:1010.5727.
- L. Dembélé, *Quaternionic Manin symbols, Brandt matrices and Hilbert modular
  forms*, Math. Comp. 76 (2007).
- L. Dembélé and S. Donnelly, *Computing Hilbert modular forms over fields with
  nontrivial class group*, ANTS VIII (2008), arXiv:0711.3863.
- M. Kirschmer and J. Voight, *Algorithmic enumeration of ideal classes for
  quaternion orders*, arXiv:0808.3833.
- M. Greenberg and J. Voight, *Computing systems of Hecke eigenvalues
  associated to Hilbert modular forms*, Math. Comp. 80 (2011), arXiv:0904.3908.
- J. Voight, *Computing fundamental domains for Fuchsian groups*, J. Théor.
  Nombres Bordeaux 21 (2009), arXiv:0802.0196.
- J. Voight, *Computing automorphic forms on Shimura curves over fields with
  arbitrary class number*, ANTS IX (2010), arXiv:1004.5340.
- S. Donnelly and J. Voight, *A database of Hilbert modular forms*,
  arXiv:1605.02637.
