r"""
Hilbert cusp forms

Let `F` be a totally real number field and `\mathfrak N` a nonzero ideal of
`\ZZ_F`. This module gives the space `S_k(\mathfrak N)` of Hilbert cusp forms
of weight `k` and level `\mathfrak N` over `F`, with trivial nebentypus, the
Hecke operators `T_\mathfrak n` on it (at the primes `\mathfrak q` that
divide `\mathfrak N`, `T_\mathfrak q` is the operator `U_\mathfrak q`), the
Atkin--Lehner operators `W_\mathfrak q`, its new and old subspaces, and its
newforms.

When `F` has even degree, the space is computed with the definite method, as
in Magma: there is a quaternion algebra `B` over `F` that is ramified at the
real places and at no prime, and by the Jacquet--Langlands correspondence
the Hecke operators on `S_k(\mathfrak N)` have the same matrices as those on
the cuspidal quaternionic modular forms of weight `k` and level `\mathfrak
N` on `B` (see
:mod:`~hilbert_modular_forms.quaternionic_forms`). As in Sage's
``BrandtModule``, a form is a vector, not a `q`-expansion.

When `F` has odd degree, the space is computed with the method of Shimura
curves of [GV2011]_, as in Magma: there is a quaternion algebra `B` over `F`
that is split at one real place and ramified at the other real places and
at no prime, and the space is the `+1` part, for complex conjugation, of
the homology of the Shimura curve of `B` of level `\mathfrak N` (see
:mod:`~hilbert_modular_forms.shimura_curve`). In a weight other than
parallel weight 2, the homology has coefficients in the representation of
`B^\times` that carries the weight, as in the definite method. When the
narrow class number `h^+` of `F` is larger than 1, the Shimura curve is a
union of `h^+` curves, one for each narrow ideal class, and the Hecke
operators move between them [Voi2010]_.

**Forms that are new at some primes.** Let `\mathfrak D` be a product of
distinct primes that divide `\mathfrak N` exactly once. The option
``new_at`` gives the space `S_k(\mathfrak N)^{\mathfrak D\text{-new}}` of
the forms that are new at every prime of `\mathfrak D`. When the number of
these primes has the parity of the degree of `F`, there is a totally definite
quaternion algebra `B` that is ramified exactly at the real places and at the
primes of `\mathfrak D`. By the Jacquet--Langlands correspondence, this space
has the Hecke matrices of the cuspidal quaternionic modular forms of level
`\mathfrak N/\mathfrak D` on `B`. Over a field of odd degree, a totally
definite algebra ramified at no prime does not exist, so these spaces are
the ones that the definite method gives there. For example, over a cubic
field the forms of level `\mathfrak N` that are new at a prime `\mathfrak
p \| \mathfrak N` include the newforms of the elliptic curves of conductor
`\mathfrak N`. When the number of primes of `\mathfrak D` and the degree of
`F` have different parities, the space comes from the Shimura curve of
the algebra that is split at one real place and ramified at the other real
places and at the primes of `\mathfrak D`, of level `\mathfrak N/\mathfrak
D`; `\mathfrak D = (1)` over a field of odd degree gives all the forms of
level `\mathfrak N`. At a prime
`\mathfrak p \mid \mathfrak D`, the operator `U_\mathfrak p` comes from
the single neighbour of each ideal class in the definite method, and from
an element of `B` of reduced norm a generator of `\mathfrak p`, which
normalizes the maximal order, on a Shimura curve. In both cases
`W_\mathfrak p = -U_\mathfrak p / N(\mathfrak p)^{(w-2)/2}`, where `w` is
the largest entry of the weight.

When the class group of `F` is not trivial, the space contains forms whose
central character is a nontrivial character of the class group, as in Magma
and the LMFDB. The option ``trivial_central_character=True`` keeps only the
forms with trivial central character. When the central character `\chi` of
a newform has order 2, its eigenvalue at a prime `P` with `\chi(P) = -1` is
purely imaginary, so its Hecke eigenvalue field is a CM field. A newform is
an orbit under the Galois group over `\QQ`, so with this convention the
newforms over `\QQ(\sqrt{10})` have the dimensions given in the LMFDB. Over
`\QQ(\sqrt{-1})` such an orbit can split into two, as in the count of Voight
at one level (see :class:`HilbertCuspFormsAmbient`).

So far all the entries of the weight must be even. Over `\QQ`, as a field
of degree 1, the option ``new_at`` must be given; for all the forms of a
level, use Sage's ``ModularSymbols``. In parallel weight the Hecke matrices
are rational. In a
non-parallel weight `k` their entries lie in a number field `K`, the field
of definition of `k` (see :mod:`~hilbert_modular_forms.weight`); over a
quadratic field `F` this is `F` itself, and an element `c` of `F` stands for
the complex number `\tau_1(c)`, where `\tau_1` is the first of
``F.real_embeddings()``. The newforms are then found up to the Galois
conjugations over `K`.

**Old and new forms.** A newform `g` of level `\mathfrak M \mid \mathfrak N`
gives `\sigma_0(\mathfrak N/\mathfrak M)` independent old forms of level
`\mathfrak N`, where `\sigma_0` counts the divisors. So `\dim
S_2(\mathfrak N) = \sum_{\mathfrak M \mid \mathfrak N} \sigma_0(\mathfrak
N/\mathfrak M) \dim S_2(\mathfrak M)^{\mathrm{new}}`, and the new
dimension follows from the dimensions alone. The old forms of `g` have the
Hecke eigenvalues of `g`. So the space is split with the operators
`T_\mathfrak q`, for the primes `\mathfrak q` that do not divide the level,
into pieces on which each `T_\mathfrak q` has one eigenvalue up to Galois
conjugacy, and each piece is compared with the newforms of lower level,
computed first. This is a variant of the method of [DV2016]_, Section 2;
see :meth:`HilbertCuspFormsAmbient._pieces`. The new dimension from the
formula above serves as a check.

EXAMPLES:

Over `\QQ(\sqrt 5)` the first cusp form has level `(5w - 3)`, of norm 31.
Its Hecke eigenvalue at `(2)` is `-3` ([Dem2005]_, Example 3.4). At the
level `(3w + 7)` of norm 61 there are two forms, conjugate over
`\QQ(\sqrt 5)` ([DV2013]_, Example 4.4)::

    sage: from hilbert_modular_forms import HilbertCuspForms
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: S = HilbertCuspForms(F, 5*w - 3); S
    Hilbert cusp forms of weight 2 and level (5*w - 3) over Number Field in w with defining polynomial x^2 - x - 1
    sage: S.dimension()
    1
    sage: S.hecke_matrix(2)
    [-3]
    sage: S = HilbertCuspForms(F, 3*w + 7)
    sage: S.dimension()
    2
    sage: S.hecke_polynomial(2)
    x^2 + 2*x - 4

These two forms are one newform, with Hecke eigenvalues in `\QQ(\sqrt
5)`. The level is printed with the generator that PARI chooses: `(3w + 7) =
(7w - 4)`::

    sage: f, = S.newforms(); f
    Hilbert newform of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1, with Hecke eigenvalue field of degree 2
    sage: E = f.hecke_eigenvalue_field(); E
    Number Field in e with defining polynomial x^2 - x - 1
    sage: f.hecke_eigenvalue(2).minpoly()
    x^2 + 2*x - 4

At the level `(10)`, of norm 100, there are two newforms with rational
eigenvalues, as in the LMFDB (2.2.5.1-100.1-a and -b)::

    sage: [g.dimension() for g in HilbertCuspForms(F, 10).newforms()]
    [1, 1]

Higher weights. In weight `(4, 2)` (weight 4 at the first real place
`w \mapsto (1 - \sqrt 5)/2`, and 2 at the second) the level `(w + 3)` of
norm 11, printed as `(3w - 2)`, has one form. Its eigenvalues lie in `F`;
they are those of [Dem2005]_, Example 3.5 and Table 1, where the weight is
written `(2, 4)`::

    sage: S = HilbertCuspForms(F, w + 3, [4, 2]); S
    Hilbert cusp forms of weight (4, 2) and level (3*w - 2) over Number Field in w with defining polynomial x^2 - x - 1
    sage: S.base_ring() is F
    True
    sage: f, = S.newforms()
    sage: [f.hecke_eigenvalue(P) for P in [2, 2*w - 1, 3]]
    [4*w - 12, -10*w, 12*w - 6]

The eigenvalue `a` stands for the complex number `\tau_1(a)`, where
`\tau_1` is the first real embedding. The forms of weight `(2, 4)` at the
same level have the conjugate eigenvalues, read through the same
embedding::

    sage: g, = HilbertCuspForms(F, w + 3, [2, 4]).newforms()
    sage: g.hecke_eigenvalue(2)
    -4*w - 8

In parallel weight the eigenvalues of `T_P` are rational and satisfy the
Ramanujan bound `|a_P| \leq 2 N(P)^{(k-1)/2}`. The first cusp form of level
1 has parallel weight 6::

    sage: [HilbertCuspForms(F, 1, k).dimension() for k in [2, 4, 6]]
    [0, 0, 1]
    sage: S = HilbertCuspForms(F, 1, 6)
    sage: a = S.hecke_matrix(2)[0, 0]; a
    20
    sage: a^2 <= 4 * 4^5
    True

Over the real subfield `K` of `\QQ(\zeta_7)`, of degree 3, the elliptic
curve `E` of the LMFDB with label 3.3.49.1-27.1-a2 has conductor `(3)`, of
norm 27, and split multiplicative reduction at `(3)`. It gives the newform of
level `(3)`: the coefficients `a(P)` of the two agree, and at `(3)` they are
`a((3)) = 1` and the Atkin--Lehner sign `-1`, the local root number of `E`.
The field and `E` are written as in the LMFDB::

    sage: K.<w> = NumberField(x^3 - x^2 - 2*x + 1)
    sage: E = EllipticCurve(K, [0, -w, w, -4 - w + 2*w^2, 4 + w - 2*w^2])
    sage: E.conductor()
    Fractional ideal (3)
    sage: f, = HilbertCuspForms(K, 3, new_at=3).newforms()
    sage: all(f.hecke_eigenvalue(P) == E.reduction(P).trace_of_frobenius()
    ....:     for P in K.primes_of_bounded_norm(50) if P != K.ideal(3))
    True
    sage: f.hecke_eigenvalue(3), f.atkin_lehner_eigenvalue(3)
    (1, -1)
    sage: E.local_data(3).bad_reduction_type()
    1

Without ``new_at``, the space of all the forms of level `(3)` comes from a
Shimura curve. The level 1 has no forms, so it is the same space, with the
same newform::

    sage: S = HilbertCuspForms(K, 3); S.dimension()
    1
    sage: g, = S.newforms()
    sage: all(g.hecke_eigenvalue(P) == E.reduction(P).trace_of_frobenius()
    ....:     for P in K.primes_of_bounded_norm(50) if P != K.ideal(3))
    True
    sage: g.hecke_eigenvalue(3), g.atkin_lehner_eigenvalue(3)
    (1, -1)

The example of Greenberg and Voight ([GV2011]_, Table 7.2): over the cubic
field of discriminant 1101 the level 1 has one form, with these eigenvalues
at the primes of norm 2, 3, 3, 4 and 19::

    sage: L.<v> = NumberField(x^3 - x^2 - 9*x + 12)
    sage: S = HilbertCuspForms(L, 1); S.dimension()
    1
    sage: [S.hecke_matrix(p)[0, 0] for p in [v - 2, v - 3, v - 1, v^2 + v - 7, v + 1]]
    [0, -3, -1, -3, -6]

REFERENCES:

- [Dem2005] L. Dembélé, *Explicit computations of Hilbert modular forms on
  `\QQ(\sqrt 5)`*, Experiment. Math. 14 (2005), 457--466.
- [DV2013] L. Dembélé and J. Voight, *Explicit methods for Hilbert modular
  forms*, in: Elliptic curves, Hilbert modular forms and Galois deformations,
  Birkhäuser (2013), 135--198, arXiv:1010.5727.
- [DV2016] S. Donnelly and J. Voight, *A database of Hilbert modular forms*,
  arXiv:1605.02637.
- [GV2011] M. Greenberg and J. Voight, *Computing systems of Hecke
  eigenvalues associated to Hilbert modular forms*, Math. Comp. 80 (2011),
  arXiv:0904.3908.
- [Voi2010] J. Voight, *Computing automorphic forms on Shimura curves over
  fields with arbitrary class number*, in: Algorithmic number theory (ANTS
  IX), Lecture Notes in Comput. Sci. 6197, Springer (2010), 357--371.
"""

from sage.libs.pari import pari
from sage.matrix.special import identity_matrix
from sage.misc.cachefunc import cached_method
from sage.misc.misc_c import prod
from sage.modules.free_module import VectorSpace
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field import NumberField
from sage.rings.qqbar import AA, QQbar
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

from hilbert_modular_forms.field import TotallyRealFieldData
from hilbert_modular_forms.quaternion import (definite_quaternion_algebra,
                                              indefinite_quaternion_algebra)
from hilbert_modular_forms.quaternionic_forms import (QuaternionicModularForms,
                                                      weight_tuple)

#: The number of primes that :meth:`HilbertCuspFormsAmbient._pieces` tries
#: before it gives up.
_PRIME_LIMIT = 50


def HilbertCuspForms(F, N, k=2, trivial_central_character=False, new_at=None):
    r"""
    Return the space `S_k(\mathfrak N)` of Hilbert cusp forms of weight `k`
    and level `\mathfrak N` over the totally real field `F`, or its subspace
    of the forms that are new at the primes of ``new_at``.

    INPUT:

    - ``F`` -- a totally real number field. For `\QQ`, use a field of degree
      1, such as ``NumberField(x - 1, 'a')``.
    - ``N`` -- a nonzero integral ideal of `\ZZ_F`, or a generator of it
    - ``k`` -- (default: 2) the weight: an integer for parallel weight, or a
      list of integers, one for each real place, in the order of
      ``F.real_embeddings()``
    - ``trivial_central_character`` -- (default: ``False``) if ``True``,
      keep only the forms with trivial central character
    - ``new_at`` -- (default: ``None``) a product `\mathfrak D` of distinct
      primes that divide `\mathfrak N` exactly once, as an ideal or a
      generator of it. If it is given, the space is the subspace
      `S_k(\mathfrak N)^{\mathfrak D\text{-new}}` of the forms that are new
      at every prime of `\mathfrak D`. If the number of these primes has
      the parity of the degree of `F`, the space is computed with the
      definite method; otherwise with a Shimura curve (see the top of this
      module).

    So far every entry of the weight must be even. Over `\QQ`, ``new_at``
    must be given.

    OUTPUT: a :class:`HilbertCuspFormsAmbient`

    EXAMPLES:

    Over `\QQ(\sqrt 5)`, the dimensions at the levels `(c)` for some
    integers `c` are those that Magma computes; for example
    `\dim S_2((99)) = 215`::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: [HilbertCuspForms(F, c).dimension() for c in [3, 7, 9, 11, 27, 31, 61, 99]]
        [0, 1, 1, 3, 13, 19, 67, 215]

    Over `\QQ(\sqrt 2)` at the level `(11)`, of norm 121, there are 6
    forms, all new: a newform with rational eigenvalues and a newform of
    dimension 5 (Magma's handbook, Example H149E6). The first one is the base
    change of the elliptic curve `X_0(11)`: at each prime `P` above a prime
    number `p` that splits, its eigenvalue is `a_p(X_0(11))`::

        sage: K.<b> = NumberField(x^2 - 2)
        sage: S = HilbertCuspForms(K, 11)
        sage: S.dimension()
        6
        sage: f, g = S.newforms()
        sage: f.dimension(), g.dimension()
        (1, 5)
        sage: E = EllipticCurve('11a')
        sage: all(f.hecke_eigenvalue(P) == E.ap(p)
        ....:     for p in [7, 17, 23, 31] for P in K.primes_above(p))
        True
        sage: [S.hecke_polynomial(P).factor() for P in K.primes_above(7)]
        [(x + 2) * (x^5 - 16*x^3 + 8*x^2 + 40*x - 32),
         (x + 2) * (x^5 - 16*x^3 + 8*x^2 + 40*x - 32)]

    Over `\QQ(\sqrt{10})`, whose class number is 2, the dimensions at the
    levels 1, `(3, a + 1)` and `(3)` are those of Magma and the LMFDB.
    Four of the forms of level `(3)` have the nontrivial character of the
    class group as central character::

        sage: L.<a> = NumberField(x^2 - 10)
        sage: [HilbertCuspForms(L, N).dimension() for N in [1, L.ideal(3, a + 1), 3]]
        [2, 4, 18]
        sage: HilbertCuspForms(L, 3, trivial_central_character=True).dimension()
        14

    In weight 4 over `\QQ(\sqrt 5)` at the level `(4)`, three forms: two
    old forms from the form of level `(2)` and one new form. In weight
    `(2, 4)` the dimensions at the levels of norm 11, 59 and 900 are those of
    [Dem2005]_, Examples 3.5, 3.6 and 3.7::

        sage: S = HilbertCuspForms(F, 4, 4)
        sage: S.dimension(), S.new_subspace().dimension()
        (3, 1)
        sage: [HilbertCuspForms(F, N, [2, 4]).dimension() for N in [w + 3, 2*w + 7, 30]]
        [1, 3, 74]

    Over the real subfield `K` of `\QQ(\zeta_7)`, a field of degree 3, the
    space comes from a Shimura curve. At the level `(3)`, of norm 27, there
    is one form. Its eigenvalues at the primes of norm 7, 8 and 13 are those
    of Magma's handbook. The forms that are new at `(3)`, which the definite
    method gives, are the same::

        sage: K.<a> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: S = HilbertCuspForms(K, 3); S
        Hilbert cusp forms of weight 2 and level (3) over Number Field in a with defining polynomial x^3 + x^2 - 2*x - 1
        sage: S.dimension()
        1
        sage: [(P.norm(), S.hecke_matrix(P)[0, 0]) for P in K.primes_of_bounded_norm(13)]
        [(7, -5), (8, -4), (13, 1), (13, 1), (13, 1)]
        sage: T = HilbertCuspForms(K, 3, new_at=3); T
        Hilbert cusp forms of weight 2 and level (3), new at (3), over Number Field in a with defining polynomial x^3 + x^2 - 2*x - 1
        sage: [T.hecke_matrix(P)[0, 0] for P in K.primes_of_bounded_norm(13)]
        [-5, -4, 1, 1, 1]

    Over `\QQ`, as a field of degree 1, the forms of level 11 are new at 11.
    They are the newform of the elliptic curve `E = X_0(11)`, with `a_2(E)
    = -2`, `a_{11}(E) = 1` and the Atkin--Lehner sign `-1`::

        sage: Q = NumberField(x - 1, 'b')
        sage: S = HilbertCuspForms(Q, 11, new_at=11)
        sage: S.hecke_matrix(2), S.hecke_matrix(11), S.atkin_lehner_operator(11).matrix()
        ([-2], [1], [-1])
        sage: E = EllipticCurve('11a')
        sage: E.ap(2), E.ap(11), E.modular_form().atkin_lehner_eigenvalue()
        (-2, 1, -1)

    The same object is returned for equal input::

        sage: HilbertCuspForms(F, 5*w - 3) is HilbertCuspForms(F, F.ideal(5*w - 3), (2, 2))
        True
        sage: HilbertCuspForms(F, 5*w - 3) is HilbertCuspForms(F, 5*w - 3, new_at=1)
        True

    TESTS::

        sage: HilbertCuspForms(QQ, 11)
        Traceback (most recent call last):
        ...
        TypeError: F must be a number field; for the rational numbers use a field of degree 1, such as NumberField(x - 1, 'a')
        sage: HilbertCuspForms(NumberField(x - 1, 'c'), 11)
        Traceback (most recent call last):
        ...
        NotImplementedError: over QQ, give new_at, or use Sage's ModularSymbols for all the forms of a level
        sage: HilbertCuspForms(Q, 44, new_at=2)
        Traceback (most recent call last):
        ...
        ValueError: new_at must be a product of distinct primes that divide the level exactly once
        sage: HilbertCuspForms(Q, 22, new_at=3)
        Traceback (most recent call last):
        ...
        ValueError: new_at must be a product of distinct primes that divide the level exactly once
        sage: HilbertCuspForms(Q, 22, new_at=0)
        Traceback (most recent call last):
        ...
        ValueError: new_at must be a nonzero integral ideal
        sage: HilbertCuspForms(F, 5*w - 3, 3)
        Traceback (most recent call last):
        ...
        NotImplementedError: only even weights are available so far
        sage: HilbertCuspForms(F, 5*w - 3, (2, 3))
        Traceback (most recent call last):
        ...
        ValueError: the weights must all have the same parity
        sage: HilbertCuspForms(F, 0)
        Traceback (most recent call last):
        ...
        ValueError: the level must be a nonzero integral ideal
    """
    return HilbertCuspFormsAmbient(F, N, k, trivial_central_character, new_at)


def _divisors(N):
    r"""
    Return the integral ideals that divide ``N``, sorted by norm.

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _divisors
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: [D.norm() for D in _divisors(F.ideal(10))]
        [1, 4, 5, 20, 25, 100]
        sage: _divisors(F.ideal(1))
        [Fractional ideal (1)]
    """
    divisors = [N.number_field().ideal(1)]
    for P, e in N.factor():
        divisors = [D * P ** a for D in divisors for a in range(e + 1)]
    return sorted(divisors, key=lambda D: D.norm())


def _number_of_divisors(N):
    r"""
    Return the number `\sigma_0(\mathfrak N)` of integral ideals that divide
    ``N``.

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _number_of_divisors
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 10)
        sage: _number_of_divisors(F.ideal(3)), _number_of_divisors(F.ideal(2))
        (4, 3)
    """
    return prod((e + 1 for _, e in N.factor()), ZZ.one())


def _inverse_divisor_count(N):
    r"""
    Return `\beta(\mathfrak N)`, where `\beta` is the inverse of
    `\sigma_0` for the Dirichlet convolution of functions on ideals.

    So `\dim S^{\mathrm{new}}(\mathfrak N) = \sum_{\mathfrak M \mid \mathfrak
    N} \beta(\mathfrak N/\mathfrak M) \dim S(\mathfrak M)`. The function
    `\beta` is multiplicative, with `\beta(P) = -2`, `\beta(P^2) = 1` and
    `\beta(P^e) = 0` for `e \geq 3`.

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _inverse_divisor_count
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: [_inverse_divisor_count(F.ideal(c)) for c in [1, 2, 4, 8, 6]]
        [1, -2, 1, 0, 4]
    """
    result = ZZ.one()
    for _, e in N.factor():
        if e >= 3:
            return ZZ.zero()
        result *= (-2, 1)[e - 1]
    return result


def _span(V, subspaces):
    r"""
    Return the sum of the given subspaces of the vector space ``V``.

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _span
        sage: V = QQ^3
        sage: _span(V, [V.subspace([[1, 0, 0]]), V.subspace([[1, 1, 0]])])
        Vector space of degree 3 and dimension 2 over Rational Field
        Basis matrix:
        [1 0 0]
        [0 1 0]
        sage: _span(V, []).dimension()
        0
    """
    return V.subspace([v for W in subspaces for v in W.basis()])


def _restrict(T, W):
    r"""
    Return the matrix of ``T`` on the subspace ``W``, in the echelon basis of
    ``W``.

    INPUT:

    - ``T`` -- a square matrix, acting on the right on row vectors
    - ``W`` -- a subspace that ``T`` preserves; this is not checked

    The rows of the echelon basis matrix of ``W`` have the entries of the
    identity matrix in its pivot columns. So the coordinates of a vector of
    ``W`` are its entries in these columns, and no linear system has to be
    solved, unlike in ``T.restrict(W)``.

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _restrict
        sage: T = matrix(QQ, [[1, 2, 0], [2, 1, 0], [0, 0, 5]])
        sage: W = (QQ^3).subspace([[1, 1, 0], [0, 0, 1]])
        sage: _restrict(T, W)
        [3 0]
        [0 5]
        sage: _restrict(T, W) == T.restrict(W)
        True
        sage: _restrict(T, QQ^3) == T
        True
    """
    B = W.echelonized_basis_matrix()
    return (B * T).matrix_from_columns(B.pivots())


class _DefiniteBackEnd(SageObject):
    r"""
    The definite method for the Hilbert cusp forms of level `\mathfrak N`
    that are new at the primes of `\mathfrak D`.

    The forms are the cuspidal quaternionic modular forms of level
    `\mathfrak N/\mathfrak D` on the quaternion algebra over `F` that is
    ramified exactly at the real places and at the primes of `\mathfrak D`.
    The number of these primes must have the parity of the degree of `F`;
    if `F` has even degree, `\mathfrak D` can be `(1)`, which gives all the
    forms of level `\mathfrak N`. In
    parallel weight 2 they are written in a basis of the lattice of the
    cuspidal forms with integer values, reduced with LLL. The Hecke
    operators preserve this lattice, so their matrices have integer
    entries. In other weights the basis is the echelon basis of the space
    over :meth:`base_ring`.

    A back end gives the dimension of the space and the matrices of the
    Hecke operators in a fixed basis. :class:`HilbertCuspFormsAmbient` uses
    only these. The other back end is :class:`_ShimuraBackEnd`, which uses
    Shimura curves.

    INPUT:

    - ``F`` -- a totally real field
    - ``N`` -- a nonzero integral ideal of `\ZZ_F`
    - ``k`` -- the weight, as a tuple
    - ``trivial_central_character`` -- a boolean
    - ``D`` -- (default: `(1)`) a product of distinct primes that divide
      ``N`` exactly once

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: E = _DefiniteBackEnd(F, F.ideal(3*w + 7), (2, 2), False); E
        Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (7*w - 4) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 3
        sage: E.dimension()
        2
        sage: E.hecke_matrix(F.ideal(2)).charpoly()
        x^2 + 2*x - 4

    Over `\QQ`, as a field of degree 1, the forms of level 15 that are new
    at 5 come from the algebra ramified at 5, at the level 3::

        sage: Q = NumberField(x - 1, 'b')
        sage: _DefiniteBackEnd(Q, Q.ideal(15), (2,), False, Q.ideal(5))
        Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (3) on Quaternion Algebra (-2, -5) with base ring Number Field in b with defining polynomial x - 1, of dimension 2
    """
    def __init__(self, F, N, k, trivial_central_character, D=None):
        r"""
        Initialize ``self``.

        TESTS:

        Over `\QQ(\sqrt{65})` at level 1 two of the 4 cusp forms have a
        nontrivial central character::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 16)
            sage: [_DefiniteBackEnd(F, F.ideal(1), (2, 2), c).dimension() for c in [False, True]]
            [4, 2]
        """
        if D is None:
            D = F.ideal(1)
        B = definite_quaternion_algebra(F, [P for P, _ in D.factor()])
        M = QuaternionicModularForms(B, N / D, k)
        S = M.cuspidal_subspace()
        if trivial_central_character:
            S = S.intersection(M.trivial_character_subspace())
        B = S.basis_matrix()
        if M.weight_representation().is_trivial():
            if B.nrows():
                B = (B.denominator() * B).change_ring(ZZ).saturation().LLL()
            B = B.change_ring(QQ)
        else:
            B = S.echelonized_basis_matrix()
        self._forms = M
        self._new_at = D
        self._basis = B
        self._basis.set_immutable()

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(1), (2, 2), False)
            Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (1) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 1
        """
        return f"Definite back end for {self._forms}"

    def quaternionic_modular_forms(self):
        r"""
        Return the space of quaternionic modular forms that ``self`` uses.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).quaternionic_modular_forms().dimension()
            2
        """
        return self._forms

    def base_ring(self):
        r"""
        Return the field of the entries of the Hecke matrices.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(w + 3), (2, 4), False).base_ring() is F
            True
        """
        return self._forms.base_ring()

    def weight_representation(self):
        r"""
        Return the representation of the algebra that carries the weight.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(w + 3), (2, 4), False).weight_representation()
            Weight representation of weight (2, 4) and dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
        """
        return self._forms.weight_representation()

    def basis_matrix(self):
        r"""
        Return the matrix whose rows are the basis of the cusp forms, as
        functions on the points of the quaternionic space.

        EXAMPLES:

        At the level `(5w - 3)` over `\QQ(\sqrt 5)` there are two points,
        with stabilizers of orders 5 and 3. The cusp form is orthogonal to
        the constant functions for the inner product weighted by `1/5` and
        `1/3`::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).basis_matrix()
            [ 5 -3]
        """
        return self._basis

    def dimension(self):
        r"""
        Return the dimension of the space of cusp forms.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).dimension()
            1
        """
        return self._basis.nrows()

    def hecke_matrix(self, n):
        r"""
        Return the matrix of `T_\mathfrak n` on the cusp forms, in the basis
        of :meth:`basis_matrix`.

        INPUT:

        - ``n`` -- a nonzero integral ideal

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: E = _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False)
            sage: E.hecke_matrix(F.ideal(3)), E.hecke_matrix(F.ideal(5*w - 3))
            ([2], [-1])

        The matrices have integer entries::

            sage: E = _DefiniteBackEnd(F, F.ideal(99), (2, 2), False)
            sage: E.hecke_matrix(F.ideal(2)).denominator()
            1
        """
        return self._on_cusp_forms(self._forms.hecke_matrix(n))

    def atkin_lehner_matrix(self, Q):
        r"""
        Return the matrix of the Atkin--Lehner operator `W_\mathfrak Q` on
        the cusp forms, in the basis of :meth:`basis_matrix`.

        INPUT:

        - ``Q`` -- a divisor of the level that is coprime to its cofactor

        The part of `\mathfrak Q` that is coprime to `\mathfrak D` gives
        the Atkin--Lehner operator of the quaternionic modular forms. At a
        prime `\mathfrak p` of `\mathfrak D`, `W_\mathfrak p =
        -T_\mathfrak p/N(\mathfrak p)^{(w-2)/2}`, where `w` is the largest
        entry of the weight (see the top of
        :mod:`~hilbert_modular_forms.quaternionic_forms`).

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: E = _DefiniteBackEnd(F, F.ideal(6*w - 3), (2, 2), False)
            sage: E.atkin_lehner_matrix(F.ideal(3)), E.atkin_lehner_matrix(F.ideal(6*w - 3))
            ([-1], [1])

        With `\mathfrak D = (6w - 3)`, the level, the same form comes from
        the algebra ramified at `(2w - 1)` and `(3)`, and the signs are the
        same::

            sage: E = _DefiniteBackEnd(F, F.ideal(6*w - 3), (2, 2), False, F.ideal(6*w - 3))
            sage: E.atkin_lehner_matrix(F.ideal(3)), E.atkin_lehner_matrix(F.ideal(6*w - 3))
            ([-1], [1])
        """
        M = self._forms
        D = self._new_at
        ramified = Q + D
        T = M.atkin_lehner_operator(Q / ramified)
        if not ramified.is_one():
            w = max(M.weight())
            sign = (-1) ** len(ramified.factor())
            T = sign * T * M.hecke_matrix(ramified) / ramified.norm() ** ((w - 2) // 2)
        return self._on_cusp_forms(T)

    def _on_cusp_forms(self, T):
        r"""
        Return the matrix on the cusp forms, in the basis of
        :meth:`basis_matrix`, of the operator with matrix ``T`` on the
        quaternionic modular forms; the operator must preserve the cusp
        forms.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: E = _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False)
            sage: E._on_cusp_forms(matrix(QQ, [[2, 0], [0, 2]]))
            [2]
        """
        B = self._basis
        T = B.solve_left(B * T)
        T.set_immutable()
        return T


class _ShimuraBackEnd(SageObject):
    r"""
    The method of Shimura curves for the Hilbert cusp forms of weight `k`
    and level `\mathfrak N` that are new at the primes of `\mathfrak D`.

    Let `B` be the quaternion algebra over `F` that is split at the first
    real place and ramified at the other real places and at the primes of
    `\mathfrak D`; the number of these primes must have the parity of the
    degree of `F` minus 1. By the Jacquet--Langlands correspondence and the
    Eichler--Shimura isomorphism, the forms are the `+1` part, for complex
    conjugation, of the homology of the Shimura curve of `B` of level
    `\mathfrak N/\mathfrak D` (see
    :mod:`~hilbert_modular_forms.shimura_curve`); in weight `k` the homology
    has coefficients in the representation `W_k` of
    :class:`~hilbert_modular_forms.weight.WeightRepresentation`. In parallel
    weight 2 the basis is made of integer vectors in the coordinates of the
    homology, saturated and reduced with LLL; in the examples the Hecke
    matrices have integer entries. In other weights the basis is an echelon
    form over the field of `W_k`.

    When the class group of `F` is not trivial, the space contains the
    forms with all central characters, as in the definite method. With
    ``trivial_central_character``, it is the subspace that the central
    operators `S_\mathfrak a` fix (see
    :meth:`~hilbert_modular_forms.shimura_curve.ShimuraCurveHomology.central_operator`).

    INPUT:

    - ``F`` -- a totally real field
    - ``N`` -- a nonzero integral ideal of `\ZZ_F`
    - ``D`` -- a product of distinct primes that divide ``N`` exactly once
    - ``trivial_central_character`` -- (default: ``False``) a boolean
    - ``k`` -- (default: parallel weight 2) the weight, a tuple of even
      integers `\geq 2`, one for each real place of `F`

    EXAMPLES:

    The example of Greenberg and Voight: over the cubic field of
    discriminant 1101 there is one form of level 1::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
        sage: E = _ShimuraBackEnd(F, F.ideal(1), F.ideal(1)); E
        Shimura curve back end for Homology of the Shimura curve of level Fractional ideal (1) of Quaternion Algebra (-w - 2, -1) with base ring Number Field in w with defining polynomial x^3 - x^2 - 9*x + 12
        sage: E.dimension(), E.hecke_matrix(F.ideal(w - 3))
        (1, [-3])

    Over `\QQ`, as a field of degree 1, the forms of level 30 that are new at
    2 and 3::

        sage: Q = NumberField(x - 1, 'b')
        sage: E = _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6))
        sage: E.dimension(), E.hecke_matrix(Q.ideal(7)), E.atkin_lehner_matrix(Q.ideal(5))
        (1, [-4], [1])

    In weight 4 at level 6, the newform `q - 2q^2 - 3q^3 + 4q^4 + 6q^5 +
    \cdots`, with the Atkin--Lehner sign `+1` at 2::

        sage: E = _ShimuraBackEnd(Q, Q.ideal(6), Q.ideal(6), k=(4,))
        sage: E.dimension(), E.hecke_matrix(Q.ideal(5)), E.atkin_lehner_matrix(Q.ideal(2))
        (1, [6], [1])
    """
    def __init__(self, F, N, D, trivial_central_character=False, k=None):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(66), Q.ideal(6)).dimension()
            3

        Over `\QQ(\sqrt{10})`, of class number 2, at the level `P_2 P_3 =
        (\sqrt{10} - 2)`, where `P_2` and `P_3` are primes above 2 and 3,
        the forms that are new at `P_3`: 2 of the 4 forms have a nontrivial
        central character::

            sage: F.<a> = NumberField(x^2 - 10)
            sage: P2, P3 = F.primes_above(2)[0], F.primes_above(3)[0]
            sage: [_ShimuraBackEnd(F, P2 * P3, P3, c).dimension() for c in [False, True]]
            [4, 2]
        """
        from hilbert_modular_forms.shimura_curve import ShimuraCurveHomology, _saturated
        if k is None:
            k = (2,) * F.degree()
        B = indefinite_quaternion_algebra(F, [P for P, _ in D.factor()])
        H = ShimuraCurveHomology(B, N / D, k)
        basis = H._plus_basis()
        if trivial_central_character:
            w = max(k)
            fixed = identity_matrix(H.base_ring(), basis.nrows())
            for P in TotallyRealFieldData(F).narrow_class_primes(N):
                S = H.central_operator_plus(P) - P.norm() ** (w - 2)
                fixed = fixed.row_space().intersection(S.left_kernel()).basis_matrix()
            basis = _saturated(fixed, w == 2) * basis
        basis.set_immutable()
        self._homology = H
        self._basis = basis
        self._level = N
        self._new_at = D

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(6), Q.ideal(6))
            Shimura curve back end for Homology of the Shimura curve of level Fractional ideal (1) of Quaternion Algebra (3, -1) with base ring Number Field in b with defining polynomial x - 1
        """
        return f"Shimura curve back end for {self._homology}"

    def shimura_curve_homology(self):
        r"""
        Return the homology of the Shimura curve that ``self`` uses.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6)).shimura_curve_homology().dimension()
            2
        """
        return self._homology

    def quaternionic_modular_forms(self):
        r"""
        Raise an error: the forms come from a Shimura curve.

        TESTS::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(6), Q.ideal(6)).quaternionic_modular_forms()
            Traceback (most recent call last):
            ...
            ValueError: the space is computed from a Shimura curve; use shimura_curve_homology()
        """
        raise ValueError("the space is computed from a Shimura curve; "
                         "use shimura_curve_homology()")

    def base_ring(self):
        r"""
        Return the field of the entries of the Hecke matrices: `\QQ` in
        parallel weight, and otherwise the field of definition of the weight
        (see :mod:`~hilbert_modular_forms.weight`).

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(6), Q.ideal(6)).base_ring()
            Rational Field
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _ShimuraBackEnd(F, F.ideal(2), F.ideal(2), k=(2, 4)).base_ring() is F
            True
        """
        return self._homology.base_ring()

    def weight_representation(self):
        r"""
        Return the representation of the algebra that carries the weight.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(6), Q.ideal(6), k=(4,)).weight_representation()
            Weight representation of weight 4 and dimension 3 over Rational Field
        """
        return self._homology.weight_representation()

    def basis_matrix(self):
        r"""
        Return the matrix whose rows are the basis of the cusp forms, as
        elements of the homology of the Shimura curve.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6)).basis_matrix().dimensions()
            (1, 2)
        """
        return self._basis

    def dimension(self):
        r"""
        Return the dimension of the space of cusp forms.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: _ShimuraBackEnd(Q, Q.ideal(78), Q.ideal(6)).dimension()
            1
        """
        return self._basis.nrows()

    def hecke_matrix(self, n):
        r"""
        Return the matrix of `T_\mathfrak n` on the cusp forms, in the basis
        of :meth:`basis_matrix`.

        It is computed from the operators at the primes: `T_{\mathfrak p^e}
        = T_\mathfrak p T_{\mathfrak p^{e-1}} - N(\mathfrak p) S_\mathfrak p
        T_{\mathfrak p^{e-2}}` if `\mathfrak p` does not divide the level,
        where `S_\mathfrak p` is the central operator, `T_{\mathfrak p^e} =
        U_\mathfrak p^e` if it does, and `T_{\mathfrak m \mathfrak n} =
        T_\mathfrak m T_\mathfrak n` if `\mathfrak m` and `\mathfrak n` are
        coprime.

        INPUT:

        - ``n`` -- a nonzero integral ideal

        EXAMPLES:

        Over `\QQ`, the form of level 30 that is new at 2 and 3 is that of
        the elliptic curve 30a::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: E = _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6))
            sage: [E.hecke_matrix(Q.ideal(n))[0, 0] for n in [2, 3, 5, 7, 49, 6]]
            [-1, 1, -1, -4, 9, -1]
            sage: C = EllipticCurve('30a'); [C.an(n) for n in [2, 3, 5, 7, 49, 6]]
            [-1, 1, -1, -4, 9, -1]

        Over `\QQ(\sqrt{10})` the prime `P_5` above 5 is not principal, so
        `S_{P_5}` is not the identity. At the level `P_2 P_3`, new at `P_3`,
        where `P_2` and `P_3` are primes above 2 and 3::

            sage: F.<a> = NumberField(x^2 - 10)
            sage: P2, P3, P5 = [F.primes_above(p)[0] for p in [2, 3, 5]]
            sage: E = _ShimuraBackEnd(F, P2 * P3, P3)
            sage: S = E._on_space(E.shimura_curve_homology().central_operator(P5))
            sage: S == 1, E.hecke_matrix(P5^2) == E.hecke_matrix(P5)^2 - 5 * S
            (False, True)
        """
        H = self._homology
        result = None
        for P, e in n.factor():
            T = self._on_space(H.hecke_matrix(P))
            if P.divides(self._level):
                power = T ** e
            else:
                S = self._on_space(H.central_operator(P))
                previous, power = T.parent().one(), T
                for _ in range(e - 1):
                    previous, power = power, T * power - P.norm() * S * previous
            result = power if result is None else result * power
        if result is None:
            result = identity_matrix(self.base_ring(), self.dimension())
        result.set_immutable()
        return result

    def atkin_lehner_matrix(self, Q):
        r"""
        Return the matrix of the Atkin--Lehner operator `W_\mathfrak Q` on
        the cusp forms, in the basis of :meth:`basis_matrix`.

        INPUT:

        - ``Q`` -- a divisor of the level that is coprime to its cofactor

        At a prime `\mathfrak p` of `\mathfrak D`, `W_\mathfrak p =
        -U_\mathfrak p/N(\mathfrak p)^{(w-2)/2}`, where `w` is the largest
        entry of the weight (see
        :meth:`~hilbert_modular_forms.shimura_curve.ShimuraCurveHomology.atkin_lehner_matrix`).

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: E = _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6))
            sage: [E.atkin_lehner_matrix(Q.ideal(n))[0, 0] for n in [2, 3, 5, 30]]
            [1, -1, 1, -1]
        """
        H = self._homology
        result = identity_matrix(self.base_ring(), self.dimension())
        for P, _ in Q.factor():
            result = result * self._on_space(H.atkin_lehner_matrix(P))
        result.set_immutable()
        return result

    def _on_space(self, T):
        r"""
        Return the matrix on the cusp forms, in the basis of
        :meth:`basis_matrix`, of the operator with matrix ``T`` on the
        homology of the Shimura curve; the operator must preserve the space.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _ShimuraBackEnd
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: E = _ShimuraBackEnd(Q, Q.ideal(30), Q.ideal(6))
            sage: E._on_space(identity_matrix(QQ, 2))
            [1]
        """
        B = self._basis
        T = B.solve_left(B * T)
        T.set_immutable()
        return T


class _HilbertCuspFormsSpace(SageObject):
    r"""
    The methods that the spaces `S_k(\mathfrak N)` and their subspaces share.

    A class that uses them provides ``ambient()``, ``free_module()``,
    ``dimension()`` and ``hecke_matrix(n)``. The forms in the space are the
    vectors of ``free_module()``, a subspace of
    ``ambient().free_module()``, and its Hecke matrices are written in the
    echelon basis of ``free_module()``.

    EXAMPLES::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: S = HilbertCuspForms(F, 3*w + 7)
        sage: V = S.new_subspace()
        sage: V.base_field() is F, V.level(), V.weight()
        (True, Fractional ideal (7*w - 4), (2, 2))
    """
    def base_field(self):
        r"""
        Return the totally real field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 2).base_field() is F
            True
        """
        return self.ambient()._field

    def level(self):
        r"""
        Return the level `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).level()
            Fractional ideal (5*w - 3)
        """
        return self.ambient()._level

    def weight(self):
        r"""
        Return the weight, as a tuple with one entry for each real place.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 2).weight()
            (2, 2)
        """
        return self.ambient()._weight

    def new_at(self):
        r"""
        Return the ideal `\mathfrak D` of the option ``new_at``: the forms in
        ``self`` are new at the primes that divide it. Without this option it
        is `(1)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 6).new_at()
            Fractional ideal (1)
            sage: HilbertCuspForms(F, 6, new_at=6).new_subspace().new_at()
            Fractional ideal (6)
        """
        return self.ambient()._new_at

    def is_ambient(self):
        r"""
        Return whether ``self`` is the whole space `S_k(\mathfrak N)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.is_ambient(), S.new_subspace().is_ambient()
            (True, False)
        """
        return self.ambient() is self

    def hecke_operator(self, n):
        r"""
        Return the Hecke operator `T_\mathfrak n` on ``self``.

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it. At the
          primes `\mathfrak q` that divide the level, `T_{\mathfrak q^e}` is
          `U_\mathfrak q^e`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T = S.hecke_operator(2); T
            Hecke operator T_(2) on Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
            sage: T.charpoly()
            x^2 + 2*x - 4
        """
        n = self.ambient()._check_index(n)
        return HilbertHeckeOperator(self, self.hecke_matrix(n), n)

    def hecke_polynomial(self, n, var='x'):
        r"""
        Return the characteristic polynomial of `T_\mathfrak n`.

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it
        - ``var`` -- (default: ``'x'``) the name of the variable

        EXAMPLES:

        The eigenvalues at `(2)` of the two forms of level `(3w + 7)` over
        `\QQ(\sqrt 5)` are `-1 \pm \sqrt 5` ([DV2013]_, Example 4.4)::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.hecke_polynomial(2)
            x^2 + 2*x - 4
            sage: S.hecke_polynomial(F.ideal(2*w - 1), 'T')
            T^2 + T - 11
        """
        return self.hecke_matrix(n).charpoly(var)

    def atkin_lehner_operator(self, q=None):
        r"""
        Return the Atkin--Lehner operator `W_\mathfrak q` on ``self``.

        INPUT:

        - ``q`` -- (default: the level) an integral ideal that divides the
          level, or a generator of it

        As for Sage's modular symbols, the operator depends only on the
        primes that divide `\mathfrak q`: it is `W_\mathfrak Q` for the
        largest divisor `\mathfrak Q` of the level with these primes. It is
        normalized as in the LMFDB, so that it is an involution on the forms
        with trivial central character. See
        :meth:`~hilbert_modular_forms.quaternionic_forms.QuaternionicModularForms.atkin_lehner_operator`
        for its definition and properties.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(6w - 3) = (2w - 1)(3)`, of norm
        45, there is one form, the base change of the elliptic curve 15a.
        Its Atkin--Lehner signs are those of the LMFDB newform
        2.2.5.1-45.1-a::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 6*w - 3)
            sage: W = S.atkin_lehner_operator(3); W
            Atkin-Lehner operator W_(3) on Hilbert cusp forms of weight 2 and level (6*w - 3) over Number Field in w with defining polynomial x^2 - x - 1
            sage: W.matrix(), S.atkin_lehner_operator(2*w - 1).matrix()
            ([-1], [-1])

        On a space of old forms `W_\mathfrak q` and `U_\mathfrak q` need not
        commute. At the level `(2)(5w - 3)`, of norm 124, the newform of
        level `(5w - 3)` gives two old forms::

            sage: S = HilbertCuspForms(F, 2*(5*w - 3))
            sage: V = S.old_subspace(2); V.dimension()
            2
            sage: U, W = V.hecke_operator(2), V.atkin_lehner_operator(2)
            sage: (W^2).matrix() == 1, U * W == W * U
            (True, False)

        On these two old forms `U_{(2)}` has the characteristic polynomial
        `x^2 - a((2)) x + N((2)) = x^2 + 3x + 4`, where `a((2)) = -3` is the
        eigenvalue of the newform of level `(5w - 3)`::

            sage: U.charpoly()
            x^2 + 3*x + 4
        """
        Q = self.ambient()._hall_divisor(q)
        name = f"Atkin-Lehner operator W_{Q._repr_short()}"
        return HilbertHeckeOperator(self, self._atkin_lehner_matrix(Q), name=name)

    def is_subspace(self, other):
        r"""
        Return whether ``self`` is contained in ``other``, a space of the
        same level.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.new_subspace().is_subspace(S), S.is_subspace(S.new_subspace())
            (True, False)
        """
        return (self.ambient() is other.ambient()
                and self.free_module().is_subspace(other.free_module()))

    def intersection(self, other):
        r"""
        Return the intersection of ``self`` and ``other``, a space of the same
        level.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at the level `(3) = P P'`, all old forms come
        from level 1, so they are old at both primes::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: P, Q = F.primes_above(3)
            sage: S.old_subspace(P).intersection(S.old_subspace(Q)) == S.old_subspace()
            True
        """
        if self.ambient() is not other.ambient():
            raise ValueError("the spaces have different levels")
        V = self.free_module().intersection(other.free_module())
        return HilbertCuspFormsSubspace(self.ambient(), V)

    def new_subspace(self, p=None):
        r"""
        Return the subspace of the forms that are new at the prime ``p``, or
        new at every prime if ``p`` is ``None``.

        See :meth:`HilbertCuspFormsAmbient.new_subspace`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.old_subspace().new_subspace().dimension()
            0
        """
        return self.ambient().new_subspace(p).intersection(self)

    def old_subspace(self, p=None):
        r"""
        Return the subspace of the forms that are old at the prime ``p``, or
        the sum of these subspaces over the primes dividing the level if
        ``p`` is ``None``.

        See :meth:`HilbertCuspFormsAmbient.old_subspace`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.new_subspace().old_subspace().dimension()
            0
        """
        return self.ambient().old_subspace(p).intersection(self)

    def is_new(self):
        r"""
        Return whether every form in ``self`` is new.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.is_new(), S.new_subspace().is_new()
            (False, True)
        """
        return self.is_subspace(self.ambient().new_subspace())

    def decomposition(self):
        r"""
        Return the decomposition of ``self`` into the isotypic pieces for the
        Hecke operators `T_\mathfrak n` with `\mathfrak n` coprime to the
        level.

        Each piece consists of the forms with the Hecke eigenvalues of one
        newform `g`, up to Galois conjugacy, of a level `\mathfrak M` that
        divides `\mathfrak N`. If `\mathfrak M = \mathfrak N`, the piece is
        spanned by `g` and its conjugates, and the Hecke operators cannot
        split it. Otherwise it consists of old forms, and has dimension
        `\sigma_0(\mathfrak N/\mathfrak M) \dim g`. The newform of a piece is
        given by :meth:`~HilbertCuspFormsSubspace.newform`.

        The space ``self`` must be a sum of such pieces, as are the spaces
        that :meth:`new_subspace` and :meth:`old_subspace` give.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at the level `(3)`, the 18 forms are 8 old forms
        from the newform of level 1, of dimension 2, and four newforms of
        dimensions 2, 2, 3 and 3, as in the LMFDB (2.2.40.1-9.1-a to d)::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: D = S.decomposition()
            sage: [(V.dimension(), V.newform().level().norm(), V.is_new()) for V in D]
            [(8, 1, False), (2, 9, True), (2, 9, True), (3, 9, True), (3, 9, True)]
            sage: [V.dimension() for V in S.old_subspace().decomposition()]
            [8]
        """
        V = self.free_module()
        pieces = [W for W in self.ambient().decomposition()
                  if W.free_module().is_subspace(V)]
        if _span(V, [W.free_module() for W in pieces]) != V:
            raise ValueError("the space is not a sum of pieces of the decomposition")
        return pieces

    def newforms(self):
        r"""
        Return the newforms of the pieces of :meth:`decomposition` that are
        new.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: [f.dimension() for f in S.new_subspace().newforms()]
            [2, 2, 3, 3]
            sage: S.old_subspace().newforms()
            []
        """
        return [W.newform() for W in self.decomposition() if W.is_new()]

    def _piece(self):
        r"""
        Return the piece of the decomposition of the ambient space that
        contains ``self``, or ``None`` if there is none or ``self`` is zero.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.old_subspace()._piece() == S.decomposition()[0]
            True
            sage: S._piece() is None
            True
        """
        V = self.free_module()
        if V.dimension():
            for W in self.ambient().decomposition():
                if V.is_subspace(W.free_module()):
                    return W
        return None

    def is_irreducible(self):
        r"""
        Return whether the Hecke operators `T_\mathfrak n`, for `\mathfrak
        n` coprime to the level, cannot split ``self``: whether ``self`` is
        not zero, and contains no smaller nonzero subspace that they
        preserve.

        This is the case when ``self`` lies in one piece of the
        decomposition, for a newform `g`, and has the dimension of `g`. For
        example, the space of a newform of level `\mathfrak N` and its
        conjugates is irreducible, but the old forms of a newform of lower
        level are not: they contain one copy of it for each divisor of
        `\mathfrak N/\mathfrak M`.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at the level `(3)`, the old forms are 4
        copies of the newform of level 1, of dimension 2::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: [V.is_irreducible() for V in S.decomposition()]
            [False, True, True, True, True]
            sage: S.is_irreducible()
            False

        On the old forms, `T_P` for the prime `P` above 2 has the
        eigenvalues `\pm\sqrt 2`, and every Hecke operator is a polynomial
        in it. So a form `v` and its image under `T_P` span one copy::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import HilbertCuspFormsSubspace
            sage: T = S.hecke_matrix(F.ideal(2, a))
            sage: v = S.old_subspace().free_module().basis()[0]
            sage: W = HilbertCuspFormsSubspace(S, S.free_module().subspace([v, v*T]))
            sage: W.hecke_polynomial(F.ideal(2, a))
            x^2 - 2
            sage: W.is_irreducible()
            True
            sage: W.newform() == S.old_subspace().newform()
            True
        """
        W = self._piece()
        return W is not None and self.dimension() == W.newform().dimension()


class HilbertCuspFormsAmbient(UniqueRepresentation, _HilbertCuspFormsSpace):
    r"""
    The space `S_k(\mathfrak N)` of Hilbert cusp forms of weight `k` and
    level `\mathfrak N`, for `\Gamma_0(\mathfrak N)` and trivial nebentypus.

    Use :func:`HilbertCuspForms` to make such a space; see there for the
    input.

    The space is computed when it is first used. The Hecke matrices are
    computed once and kept.

    EXAMPLES:

    At the level `(5w - 3)` over `\QQ(\sqrt 5)`, the eigenvalues of the
    form are those of the LMFDB newform 2.2.5.1-31.2-a::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: S = HilbertCuspForms(F, 5*w - 3)
        sage: [S.hecke_matrix(p)[0, 0] for p in [2, 2*w - 1, 3, 3*w - 2, 3*w - 1]]
        [-3, -2, 2, -4, 4]

    The space has dimension 0 at every level of norm less than 31
    ([DV2013]_, Example 6.3)::

        sage: all(HilbertCuspForms(F, N).dimension() == 0
        ....:     for ideals in F.ideals_of_bdd_norm(30).values() for N in ideals)
        True

    Over `\QQ(\sqrt{65})`, whose class number is 2, the level 1 has 4 forms,
    two of which have the nontrivial character `\chi` of the class group as
    central character. At the prime level `(5, v + 2)` the new forms have
    dimension `18 - 2 \cdot 4 = 10`, as Voight found with two different
    methods ([Voi2010]_, Example 2)::

        sage: K.<v> = NumberField(x^2 - x - 16)
        sage: [HilbertCuspForms(K, N).dimension() for N in [1, K.ideal(5, v + 2)]]
        [4, 18]
        sage: S = HilbertCuspForms(K, K.ideal(5, v + 2))
        sage: S.new_subspace().dimension()
        10

    Voight's second method is a Shimura curve: with ``new_at``, the same
    forms come from the algebra that is ramified at `(5, v + 2)` and at one
    real place. Its curve has one piece for each narrow ideal class. Only 4
    of the 10 forms have trivial central character::

        sage: P = K.ideal(5, v + 2)
        sage: [HilbertCuspForms(K, P, new_at=P, trivial_central_character=c).dimension()
        ....:  for c in [False, True]]
        [10, 4]

    Voight prints the characteristic polynomial of `T_P` on the new forms, for
    either prime `P` above 2, and it is the same here::

        sage: T = polygen(QQ, 'T')
        sage: f6 = T^6 + 11*T^4 + 31*T^2 + 9
        sage: voight = (T^2 - 2*T - 1) * (T^2 + 2*T - 1) * f6
        sage: [S.new_subspace().hecke_polynomial(P, 'T') == voight
        ....:  for P in K.primes_above(2)]
        [True, True]

    The factor of degree 6 is irreducible over `\QQ`, so over `\QQ` these 6
    forms make one newform `f`, with central character `\chi`. Voight lists
    newforms of dimensions 2, 2, 3 and 3: his 3 and 3 match the two factors of
    this polynomial over `\QQ(\sqrt{-1})`. We count the orbits over `\QQ`, as
    the LMFDB does over `\QQ(\sqrt{10})` (see :meth:`new_subspace`)::

        sage: [g.dimension() for g in S.newforms()]
        [2, 2, 6]
        sage: G.<i> = QuadraticField(-1)
        sage: f6.change_ring(G).factor()
        (T^3 - i*T^2 + 5*T - 3*i) * (T^3 + i*T^2 + 5*T + 3*i)

    The Hecke eigenvalue field of `f` is a CM field: the eigenvalues at the
    primes `P` with `\chi(P) = -1`, which are the primes that are not
    principal, are purely imaginary::

        sage: f = S.newforms()[2]
        sage: f.hecke_eigenvalue_field().is_CM()
        True
        sage: P = K.primes_above(2)[0]
        sage: P.is_principal()
        False
        sage: f.hecke_polynomial(P)
        x^6 + 11*x^4 + 31*x^2 + 9

    The forms that are new at some primes. Over `\QQ`, as a field of degree
    1, the forms of level 22 that are new at 11 are the two old forms of the
    elliptic curve `X_0(11)`: they are old at 2. The forms of level 30 that
    are new at 2, 3 and 5 are the newform of the curve 30a; its signs are
    `-a_p`::

        sage: Q = NumberField(x - 1, 'b')
        sage: S = HilbertCuspForms(Q, 22, new_at=11)
        sage: S.dimension(), S.old_subspace(2).dimension(), S.new_subspace(11).dimension()
        (2, 2, 2)
        sage: [V.newform().level() for V in S.decomposition()]
        [Fractional ideal (11)]
        sage: f, = HilbertCuspForms(Q, 30, new_at=30).newforms()
        sage: E = EllipticCurve('30a')
        sage: all(f.hecke_eigenvalue(p) == E.ap(p) for p in prime_range(50))
        True
        sage: [f.atkin_lehner_eigenvalue(p) for p in [2, 3, 5]], [E.ap(p) for p in [2, 3, 5]]
        ([1, -1, 1], [-1, 1, -1])

    Over `\QQ(\sqrt{10})`, the forms of level `(3) = P P'` that are new at
    both primes are the 10 new forms, also those whose central character is
    not trivial. With ``new_at`` they come from the algebra ramified at `P`
    and `P'`, and the Atkin--Lehner operators at these primes come from
    `U_P` and `U_{P'}`. The operators have the characteristic polynomials of
    the new subspace of the whole space::

        sage: L.<a> = NumberField(x^2 - 10)
        sage: S = HilbertCuspForms(L, 3, new_at=3)
        sage: V = HilbertCuspForms(L, 3).new_subspace()
        sage: S.dimension(), V.dimension()
        (10, 10)
        sage: P, P2 = L.primes_above(3)
        sage: all(S.hecke_polynomial(q) == V.hecke_polynomial(q) for q in [L.ideal(2, a), P])
        True
        sage: all(S.atkin_lehner_operator(q).charpoly() == V.atkin_lehner_operator(q).charpoly()
        ....:     for q in [P, P2])
        True
        sage: [g.atkin_lehner_eigenvalue(P)^2 for g in S.newforms()]
        [-1, -1, 1, 1]

    TESTS::

        sage: S = HilbertCuspForms(F, 5*w - 3)
        sage: TestSuite(S).run()
        sage: loads(dumps(S)) is S
        True
        sage: S = HilbertCuspForms(Q, 22, new_at=11)
        sage: TestSuite(S).run()
        sage: loads(dumps(S)) is S
        True

    Over `\QQ`, the spaces with ``new_at`` have the Hecke polynomials and the
    newforms of Sage's modular symbols, also in weight 4::

        sage: for N, k, D in [(15, 2, 5), (30, 2, 30), (35, 2, 7), (14, 4, 7), (21, 4, 3)]:
        ....:     S = HilbertCuspForms(Q, N, k, new_at=D)
        ....:     M = ModularSymbols(N, k, sign=1).cuspidal_subspace()
        ....:     for p in prime_divisors(D):
        ....:         M = M.new_subspace(p)
        ....:     print(N, k, D, S.dimension(), M.dimension(),
        ....:           all(S.hecke_polynomial(q) == M.hecke_polynomial(q) for q in primes(12)),
        ....:           sorted(f.dimension() for f in S.newforms())
        ....:           == sorted(A.dimension() for A in M.new_subspace().decomposition()))
        15 2 5 1 1 True True
        30 2 30 1 1 True True
        35 2 7 3 3 True True
        14 4 7 4 4 True True
        21 4 3 4 4 True True

    The same with two primes in ``new_at``, where the spaces come from
    Shimura curves; the Atkin--Lehner operators also agree::

        sage: for N, D in [(30, 6), (66, 6), (70, 10), (90, 10)]:
        ....:     S = HilbertCuspForms(Q, N, new_at=D)
        ....:     M = ModularSymbols(N, 2, sign=1).cuspidal_subspace()
        ....:     for p in prime_divisors(D):
        ....:         M = M.new_subspace(p)
        ....:     print(N, D, S.dimension(), M.dimension(),
        ....:           all(S.hecke_polynomial(q) == M.hecke_polynomial(q) for q in primes(12)),
        ....:           all(S.atkin_lehner_operator(q).charpoly() == M.atkin_lehner_operator(q^valuation(N, q)).charpoly()
        ....:               for q in prime_divisors(N)),
        ....:           sorted(f.dimension() for f in S.newforms())
        ....:           == sorted(A.dimension() for A in M.new_subspace().decomposition()))
        30 6 1 1 True True True
        66 6 3 3 True True True
        70 10 1 1 True True True
        90 10 5 5 True True True

    Over `\QQ(\sqrt 5)`, a field of even degree, one prime in ``new_at``
    also needs a Shimura curve. At the levels `2(5w - 3)` and `2(3w + 7)`,
    of norms 124 and 244, the forms that are new at 2 agree with the new
    subspace at 2 of the whole space, which comes from the definite method::

        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: for N in [2*(5*w - 3), 2*(3*w + 7)]:
        ....:     S = HilbertCuspForms(F, N, new_at=2)
        ....:     T = HilbertCuspForms(F, N).new_subspace(F.ideal(2))
        ....:     print(N.norm(), S.dimension(), T.dimension(),
        ....:           all(S.hecke_polynomial(P) == T.hecke_polynomial(P)
        ....:               for P in F.primes_of_bounded_norm(30)),
        ....:           all(S.atkin_lehner_operator(q).charpoly() == T.atkin_lehner_operator(q).charpoly()
        ....:               for q, _ in F.ideal(N).factor()))
        -124 1 1 True True
        244 2 2 True True

    The Shimura curves also give the forms of higher weight. Over `\QQ`
    with two primes in ``new_at``, the spaces agree with Sage's modular
    symbols in weights 4 and 6; the Atkin--Lehner operators of modular
    symbols are divided by `q^{e(k-2)/2}` at `q^e \| N`, as here::

        sage: for N, k, D in [(6, 4, 6), (30, 4, 6), (10, 6, 10)]:
        ....:     S = HilbertCuspForms(Q, N, k, new_at=D)
        ....:     M = ModularSymbols(N, k, sign=1).cuspidal_subspace()
        ....:     for p in prime_divisors(D):
        ....:         M = M.new_subspace(p)
        ....:     print(N, k, D, S.dimension(), M.dimension(),
        ....:           all(S.hecke_polynomial(q) == M.hecke_polynomial(q) for q in primes(12)),
        ....:           all(S.atkin_lehner_operator(q).charpoly()
        ....:               == (M.atkin_lehner_operator(q^valuation(N, q)).matrix()
        ....:                   / q^(valuation(N, q) * (k - 2) / 2)).charpoly()
        ....:               for q in prime_divisors(N)))
        6 4 6 1 1 True True
        30 4 6 4 4 True True
        10 6 10 3 3 True True

    Over `\QQ(\sqrt 5)` at the prime level `3w - 1` of norm 11, the forms of
    weights `(4, 4)`, `(2, 4)` and `(4, 2)` that are new at it come from a
    Shimura curve, and they agree with the definite method::

        sage: P = F.ideal(3*w - 1)
        sage: for k in [(4, 4), (2, 4), (4, 2)]:
        ....:     S = HilbertCuspForms(F, P, k, new_at=P)
        ....:     T = HilbertCuspForms(F, P, k).new_subspace(P)
        ....:     print(k, S.dimension(), T.dimension(),
        ....:           all(S.hecke_polynomial(Q) == T.hecke_polynomial(Q)
        ....:               for Q in F.primes_of_bounded_norm(20)))
        (4, 4) 1 1 True
        (2, 4) 1 1 True
        (4, 2) 1 1 True
    """
    @staticmethod
    def __classcall__(cls, F, N, k=2, trivial_central_character=False, new_at=None):
        r"""
        Normalize the input, so that equal input gives the same object.

        The level and ``new_at`` are written with generators that depend
        only on the ideal
        (see :meth:`~hilbert_modular_forms.field.TotallyRealFieldData.normalized_ideal`),
        so that the output does not depend on the generators given first.
        Without ``new_at``, it is the ideal `(1)`.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: from hilbert_modular_forms.hilbert_cusp_forms import HilbertCuspFormsAmbient
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspFormsAmbient(F, 2) is HilbertCuspForms(F, F.ideal(2), [2, 2], 0)
            True
            sage: S = HilbertCuspForms(F, 3*w + 7); S.level()
            Fractional ideal (7*w - 4)
            sage: S is HilbertCuspForms(F, -7*w + 4)
            True
            sage: HilbertCuspForms(F, 6, new_at=6) is HilbertCuspForms(F, 6, new_at=-6)
            True
        """
        data = TotallyRealFieldData(F)
        N = data.normalized_ideal(N)
        D = data.normalized_ideal(1 if new_at is None else new_at)
        k = weight_tuple(F, k)
        return super().__classcall__(cls, F, N, k, bool(trivial_central_character), D)

    def __init__(self, F, N, k, trivial_central_character, D):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, w/2)
            Traceback (most recent call last):
            ...
            ValueError: the level must be a nonzero integral ideal
        """
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if D.is_zero() or not D.is_integral():
            raise ValueError("new_at must be a nonzero integral ideal")
        factors = D.factor()
        if any(e > 1 or N.valuation(P) != 1 for P, e in factors):
            raise ValueError("new_at must be a product of distinct primes that "
                             "divide the level exactly once")
        if (len(factors) - F.degree()) % 2:
            # the method of Shimura curves
            if F.degree() == 1 and not factors:
                raise NotImplementedError("over QQ, give new_at, or use Sage's "
                                          "ModularSymbols for all the forms of a level")
        if any(t % 2 for t in k):
            raise NotImplementedError("only even weights are available so far")
        self._field = F
        self._level = N
        self._weight = k
        self._trivial_central_character = trivial_central_character
        self._new_at = D
        self._hecke_matrices = {}
        self._good_prime_list = []
        self._good_prime_bound = 0

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, F.ideal(3, a + 1))
            Hilbert cusp forms of weight 2 and level (3, a + 1) over Number Field in a with defining polynomial x^2 - 10
            sage: HilbertCuspForms(F, 3, trivial_central_character=True)
            Hilbert cusp forms of weight 2 and level (3) with trivial central character over Number Field in a with defining polynomial x^2 - 10
            sage: HilbertCuspForms(F, 3, new_at=3)
            Hilbert cusp forms of weight 2 and level (3), new at (3), over Number Field in a with defining polynomial x^2 - 10
        """
        k = self._weight
        weight = k[0] if len(set(k)) == 1 else k
        character = (" with trivial central character"
                     if self._trivial_central_character else "")
        if self._new_at.is_one():
            new = " "
        else:
            new = f", new at {self._new_at._repr_short()}, "
        return (f"Hilbert cusp forms of weight {weight} and level "
                f"{self._level._repr_short()}{character}{new}over {self._field}")

    def ambient(self):
        r"""
        Return ``self``, the space that contains all subspaces of this
        level.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.ambient() is S, S.new_subspace().ambient() is S
            (True, True)
        """
        return self

    @cached_method
    def _back_end(self):
        r"""
        Return the back end that computes the space.

        It is :class:`_DefiniteBackEnd` when the number of primes of
        :meth:`new_at` has the parity of the degree of the field, and
        :class:`_ShimuraBackEnd` otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3)._back_end()
            Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (5*w - 3) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 2
            sage: HilbertCuspForms(F, 2*(5*w - 3), new_at=2)._back_end()
            Shimura curve back end for Homology of the Shimura curve of level Fractional ideal (5*w - 3) of Quaternion Algebra (-w, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
        """
        if (len(self._new_at.factor()) - self._field.degree()) % 2:
            return _ShimuraBackEnd(self._field, self._level, self._new_at,
                                   self._trivial_central_character, self._weight)
        return _DefiniteBackEnd(self._field, self._level, self._weight,
                                self._trivial_central_character, self._new_at)

    def quaternionic_modular_forms(self):
        r"""
        Return the space of quaternionic modular forms from which ``self`` is
        computed.

        Its cuspidal subspace has the same Hecke matrices as ``self``. The
        rest is the Eisenstein subspace, whose dimension is the narrow class
        number of `F`. If ``self`` is computed from a Shimura curve, there is
        no such space; see :meth:`shimura_curve_homology`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = HilbertCuspForms(F, 5*w - 3).quaternionic_modular_forms()
            sage: M.dimension(), M.eisenstein_subspace().dimension()
            (2, 1)
        """
        return self._back_end().quaternionic_modular_forms()

    def shimura_curve_homology(self):
        r"""
        Return the homology of the Shimura curve from which ``self`` is
        computed, if the method of Shimura curves is used.

        Its `+1` part for complex conjugation has the same Hecke matrices as
        ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: K.<a> = NumberField(x^3 + x^2 - 2*x - 1)
            sage: H = HilbertCuspForms(K, 3).shimura_curve_homology(); H
            Homology of the Shimura curve of level Fractional ideal (3) of Quaternion Algebra (-a - 1, -1) with base ring Number Field in a with defining polynomial x^3 + x^2 - 2*x - 1
            sage: H.dimension(), H.plus_dimension()
            (2, 1)

        TESTS::

            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).shimura_curve_homology()
            Traceback (most recent call last):
            ...
            ValueError: the space is computed with the definite method; use quaternionic_modular_forms()
        """
        back_end = self._back_end()
        if not isinstance(back_end, _ShimuraBackEnd):
            raise ValueError("the space is computed with the definite method; "
                             "use quaternionic_modular_forms()")
        return back_end.shimura_curve_homology()

    def dimension(self):
        r"""
        Return the dimension of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 1).dimension(), HilbertCuspForms(F, 5*w - 3).dimension()
            (0, 1)
        """
        return self._back_end().dimension()

    def free_module(self):
        r"""
        Return the vector space of the coordinates of the forms in
        ``self``.

        The subspaces of ``self`` are subspaces of this vector space.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).free_module()
            Vector space of dimension 2 over Rational Field
            sage: HilbertCuspForms(F, 7 + 2*w, [2, 4]).free_module()
            Vector space of dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
        """
        return VectorSpace(self.base_ring(), self.dimension())

    def base_ring(self):
        r"""
        Return the field of the entries of the Hecke matrices.

        It is `\QQ` in parallel weight. In a non-parallel weight over a
        quadratic field it is `F`, and an element `c` of `F` stands for the
        complex number `\tau_1(c)`, where `\tau_1` is the first real
        embedding of `F` (see :mod:`~hilbert_modular_forms.weight`).

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).base_ring(), HilbertCuspForms(F, 1, 4).base_ring()
            (Rational Field, Rational Field)
            sage: HilbertCuspForms(F, 7 + 2*w, [2, 4]).base_ring() is F
            True
        """
        return self._back_end().base_ring()

    def _check_index(self, n):
        r"""
        Return ``n`` as an ideal of `\ZZ_F`, after checking that it is a
        nonzero integral ideal.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S._check_index(2), S._check_index(5*w - 3)
            (Fractional ideal (2), Fractional ideal (5*w - 3))
            sage: S._check_index(w/2)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be a nonzero integral ideal
        """
        n = self._field.ideal(n)
        if n.is_zero() or not n.is_integral():
            raise ValueError("the ideal must be a nonzero integral ideal")
        return n

    def _hall_divisor(self, q):
        r"""
        Return the largest divisor `\mathfrak Q` of the level that has the
        same prime divisors as ``q``, after checking that ``q`` divides the
        level. If ``q`` is ``None``, return the level.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 12)
            sage: S._hall_divisor(2), S._hall_divisor(6), S._hall_divisor(None)
            (Fractional ideal (4), Fractional ideal (12), Fractional ideal (12))
            sage: S._hall_divisor(1)
            Fractional ideal (1)
            sage: S._hall_divisor(5)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must divide the level
        """
        if q is None:
            return self._level
        q = self._check_index(q)
        if not q.divides(self._level):
            raise ValueError("the ideal must divide the level")
        Q = self._field.ideal(1)
        for P, _ in q.factor():
            Q *= P ** self._level.valuation(P)
        return TotallyRealFieldData(self._field).normalized_ideal(Q)

    def _atkin_lehner_matrix(self, Q):
        r"""
        Return the matrix of `W_\mathfrak Q`, for a divisor `\mathfrak Q` of
        the level that is coprime to its cofactor, as returned by
        :meth:`_hall_divisor`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S._atkin_lehner_matrix(S.level())
            [1]
        """
        key = ('W', Q)
        if key not in self._hecke_matrices:
            self._hecke_matrices[key] = self._back_end().atkin_lehner_matrix(Q)
        return self._hecke_matrices[key]

    def hecke_matrix(self, n):
        r"""
        Return the matrix of the Hecke operator `T_\mathfrak n`.

        In parallel weight 2 the matrix has integer entries, written over
        `\QQ`; in general its entries lie in :meth:`base_ring`. It acts on
        the right on row vectors. Its basis is fixed, but it has no meaning of its
        own, so only basis-free data such as the characteristic polynomial can
        be compared with other sources.

        At a prime `\mathfrak q` that divides the level, `T_\mathfrak q` is
        the operator `U_\mathfrak q`, and `T_{\mathfrak q^e} = U_\mathfrak
        q^e`. On a newform its eigenvalue is the coefficient `a(\mathfrak
        q)`, as in the LMFDB (see
        :meth:`~hilbert_modular_forms.quaternionic_forms.QuaternionicModularForms.hecke_matrix`).

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T2 = S.hecke_matrix(2); T2
            [ 0 -2]
            [-2 -2]
            sage: T2.is_immutable()
            True

        As for elliptic modular forms, `T_{(4)} = T_{(2)}^2 - N((2))` in
        parallel weight 2 (in other weights `N((2))` becomes `N((2))^{w-1}`,
        with `w` the largest entry of the weight), and `T_{(6)} = T_{(2)}
        T_{(3)}`::

            sage: S.hecke_matrix(4) == T2^2 - 4
            True
            sage: S.hecke_matrix(6) == T2 * S.hecke_matrix(3)
            True

        At the level `(5w - 3)`, the eigenvalue of `U_{(5w - 3)}` is `-1`, as
        for the LMFDB newform 2.2.5.1-31.2-a::

            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_matrix(5*w - 3), S.hecke_matrix((5*w - 3)^2)
            ([-1], [1])
        """
        n = self._check_index(n)
        if n not in self._hecke_matrices:
            self._hecke_matrices[n] = self._back_end().hecke_matrix(n)
        return self._hecke_matrices[n]

    def _lower(self, M):
        r"""
        Return the space of the same weight and kind at the level ``M``,
        which must be a multiple of :meth:`new_at`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, 3, trivial_central_character=True)._lower(F.ideal(1))
            Hilbert cusp forms of weight 2 and level (1) with trivial central character over Number Field in a with defining polynomial x^2 - 10
            sage: Q = NumberField(x - 1, 'b')
            sage: HilbertCuspForms(Q, 22, new_at=11)._lower(Q.ideal(11))
            Hilbert cusp forms of weight 2 and level (11), new at (11), over Number Field in b with defining polynomial x - 1
        """
        return HilbertCuspFormsAmbient(self._field, M, self._weight,
                                       self._trivial_central_character, self._new_at)

    def _lower_levels(self):
        r"""
        Return the divisors of the level that are multiples of
        :meth:`new_at`, sorted by norm: the levels of the newforms whose old
        forms make up ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: HilbertCuspForms(Q, 66, new_at=11)._lower_levels()
            [Fractional ideal (11), Fractional ideal (22), Fractional ideal (33), Fractional ideal (66)]
        """
        D = self._new_at
        return [M for M in _divisors(self._level) if D.divides(M)]

    def _good_primes(self):
        r"""
        Iterate over the prime ideals coprime to the level, by increasing
        norm.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: primes = HilbertCuspForms(F, 6)._good_primes()
            sage: [next(primes).norm() for _ in range(6)]
            [5, 11, 11, 19, 19, 29]
        """
        i = 0
        while True:
            while i >= len(self._good_prime_list):
                old = self._good_prime_bound
                new = max(2 * old, 64)
                self._good_prime_list.extend(
                    P for P in self._field.primes_of_bounded_norm(new)
                    if P.norm() > old and P.is_coprime(self._level))
                self._good_prime_bound = new
            yield self._good_prime_list[i]
            i += 1

    def _first_good_primes(self, m):
        r"""
        Return the first ``m`` primes of :meth:`_good_primes`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3)._first_good_primes(2)
            [Fractional ideal (2), Fractional ideal (-2*w + 1)]
        """
        primes = self._good_primes()
        return [next(primes) for _ in range(m)]

    def _new_dimension(self):
        r"""
        Return the dimension of the new subspace, computed from the
        dimensions of the spaces whose levels divide the level.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` the level 1 has dimension 2 and the primes
        above 3 have no newforms, so at the level `(3)` the new dimension is
        `18 - 4 \cdot 2 = 10`::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, 3)._new_dimension()
            10

        In the forms that are new at some primes, only the levels `\mathfrak
        M` divisible by these primes count. Over `\QQ` the forms of level 22
        that are new at 11 are two old forms of level 11::

            sage: Q = NumberField(x - 1, 'b')
            sage: S = HilbertCuspForms(Q, 22, new_at=11)
            sage: S.dimension(), S._new_dimension()
            (2, 0)
        """
        N = self._level
        return sum(_inverse_divisor_count(N / M) * self._lower(M).dimension()
                   for M in self._lower_levels() if _inverse_divisor_count(N / M))

    def _check_prime_of_level(self, p):
        r"""
        Return ``p`` as a prime ideal that divides the level, or ``None`` if
        ``p`` is ``None``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 10)
            sage: S._check_prime_of_level(2*w - 1)
            Fractional ideal (2*w - 1)
            sage: S._check_prime_of_level(3)
            Traceback (most recent call last):
            ...
            ValueError: the prime must divide the level
            sage: S._check_prime_of_level(10)
            Traceback (most recent call last):
            ...
            ValueError: Fractional ideal (10) is not a prime ideal
        """
        if p is None:
            return None
        p = self._field.ideal(p)
        if not p.is_prime():
            raise ValueError(f"{p} is not a prime ideal")
        if not p.divides(self._level):
            raise ValueError("the prime must divide the level")
        return p

    def old_subspace(self, p=None):
        r"""
        Return the subspace of the forms that are old at the prime ``p``, or
        the sum of these subspaces over the primes dividing the level if
        ``p`` is ``None``.

        The forms that are old at `P` come from the levels `\mathfrak N/P`;
        their dimension is `2\dim S(\mathfrak N/P) - \dim S(\mathfrak N/P^2)`.

        INPUT:

        - ``p`` -- (default: ``None``) a prime ideal that divides the level,
          or a generator of it

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(2)(5w - 3)`, of norm 124, the
        form of level `(5w - 3)` gives two old forms, so the old part at `(2)`
        has dimension 2. Their eigenvalue at `(3)` is still 2::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 2*(5*w - 3))
            sage: S.old_subspace(2)
            Subspace of dimension 2 of Hilbert cusp forms of weight 2 and level (10*w - 6) over Number Field in w with defining polynomial x^2 - x - 1
            sage: S.old_subspace(2).hecke_polynomial(3)
            x^2 - 4*x + 4
            sage: S.old_subspace(5*w - 3).dimension()
            0
        """
        p = self._check_prime_of_level(p)
        return HilbertCuspFormsSubspace(self, self._old_and_new(p)[0])

    def new_subspace(self, p=None):
        r"""
        Return the subspace of the forms that are new at the prime ``p``, or
        new at every prime if ``p`` is ``None``.

        It is the complement of :meth:`old_subspace` that the Hecke operators
        preserve.

        INPUT:

        - ``p`` -- (default: ``None``) a prime ideal that divides the level,
          or a generator of it

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at the level `(3) = P P'`, the new subspace
        has dimension 10 (Magma's handbook). The old forms all come from the
        level 1, so the forms that are new at `P` are new::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.new_subspace()
            Subspace of dimension 10 of Hilbert cusp forms of weight 2 and level (3) over Number Field in a with defining polynomial x^2 - 10
            sage: P = F.ideal(3, a + 1)
            sage: S.new_subspace(P).dimension(), S.old_subspace(P).dimension()
            (10, 8)

        The new and the old forms make up the space::

            sage: V = S.new_subspace().free_module() + S.old_subspace().free_module()
            sage: V == S.free_module()
            True

        The newforms have the dimensions of the LMFDB: 2, 2, 3 and 3 at the
        level `(3)` (2.2.40.1-9.1-a to d), and 2, 2 and 2 at `P^2` and at
        `P'^2` (2.2.40.1-9.2 and 9.3). Four of these forms at each level have
        the nontrivial character of the class group as central character::

            sage: [f.dimension() for f in S.newforms()]
            [2, 2, 3, 3]
            sage: [[f.dimension() for f in HilbertCuspForms(F, Q^2).newforms()]
            ....:  for Q in F.primes_above(3)]
            [[2, 2, 2], [2, 2, 2]]
            sage: T = HilbertCuspForms(F, 3, trivial_central_character=True)
            sage: [f.dimension() for f in T.newforms()]
            [3, 3]
        """
        p = self._check_prime_of_level(p)
        return HilbertCuspFormsSubspace(self, self._old_and_new(p)[1])

    def _sort_key(self, W):
        r"""
        Return a key that sorts the newforms: by dimension, then by the
        characteristic polynomials of the first Hecke operators.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S._sort_key(S.free_module())[0]
            1
        """
        return (W.dimension(),
                tuple(tuple(_restrict(self.hecke_matrix(q), W).charpoly().list())
                      for q in self._first_good_primes(5)))

    @staticmethod
    def _primary_components(W, T):
        r"""
        Return the kernels on ``W`` of the irreducible factors of the
        characteristic polynomial of ``T`` on ``W``.

        INPUT:

        - ``W`` -- a subspace of :meth:`free_module` that the Hecke operators
          preserve
        - ``T`` -- the matrix of a Hecke operator on the whole space, or of a
          combination of Hecke operators

        OUTPUT: a list with a triple ``(f, e, U)`` for each irreducible factor
        `f^e` of the characteristic polynomial of ``T`` on ``W``, where `U`
        is the kernel of `f(T)` on ``W``. The Hecke operators can be
        diagonalized, so `U` has dimension `e \deg f`, and ``W`` is the sum of
        these kernels.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at the level `(3)`, the operator `T_P` for the
        prime `P` above 2 is 0 on one of the newforms of dimension 2, so its
        kernel there has dimension 2::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: V = S.new_subspace().free_module()
            sage: C = S._primary_components(V, S.hecke_matrix(F.ideal(2, a)))
            sage: [(f, e, U.dimension()) for f, e, U in C]
            [(x, 2, 2), (x^2 + 4, 1, 2), (x^3 - x^2 - 6*x + 4, 1, 3), (x^3 + x^2 - 6*x - 4, 1, 3)]
        """
        TW = _restrict(T, W)
        factors = TW.charpoly().factor()
        if len(factors) == 1:
            f, e = factors[0]
            return [(f, e, W)]
        B = W.basis_matrix()
        return [(f, e, W.subspace(f(TW).left_kernel().basis_matrix() * B))
                for f, e in factors]

    @cached_method
    def _pieces(self):
        r"""
        Return the isotypic pieces of the space, as a pair ``(old, new)`` of
        tuples.

        The tuple ``old`` has a pair ``(W, g)`` for each newform `g` of a
        level `\mathfrak M` that divides `\mathfrak N` strictly: the subspace
        `W` of :meth:`free_module` of the old forms of `g`, of dimension
        `\sigma_0(\mathfrak N/\mathfrak M) \dim g`. The pairs come in the order
        of the levels, by norm, and for each level in the order of its
        newforms.

        The tuple ``new`` has a triple ``(W, T, f)`` for each newform of level
        `\mathfrak N`: the subspace `W` of the newform and its Galois
        conjugates, the matrix `T` on `W` of a Hecke operator, or of a
        combination of Hecke operators, and its characteristic polynomial
        `f`, which is irreducible. The triples are sorted by dimension, and
        then by the characteristic polynomials of the first Hecke operators.

        ALGORITHM:

        The old forms of a newform `g` of lower level have the Hecke
        eigenvalues of `g`, so on them `T_\mathfrak q` has the minimal
        polynomial `f_\mathfrak q(g)` of the eigenvalue `a_\mathfrak q(g)`.
        The space is split with the operators `T_\mathfrak q`, prime after
        prime: each piece `W` is replaced by the kernels on `W` of the
        irreducible factors `f` of the characteristic polynomial of
        `T_\mathfrak q` on `W` (see :meth:`_primary_components`). Each piece
        keeps the newforms `g` of lower level with `f_\mathfrak q(g) = f` at
        all the primes used so far. Then:

        - a piece with no such `g` has only new forms;
        - a piece with one such `g`, whose dimension is that of the old forms
          of `g`, is the space of these old forms;
        - the other pieces are split again with the next prime.

        A piece of new forms is the space of one newform once some operator
        has an irreducible characteristic polynomial on it. An eigenvalue
        `a_\mathfrak q` can lie in a proper subfield of the Hecke eigenvalue
        field for every `\mathfrak q`, so these pieces are also split with the
        combination `\sum_j (j + 1) T_{\mathfrak q_j}` of the operators used
        so far, as in [DV2016]_, Section 2.

        By strong multiplicity one, two different newforms differ at some
        prime, so this ends. It is like the method of [DV2016]_, Section 2,
        but compares the pieces with each newform of lower level, not with
        all of them at once; so it needs fewer primes.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(2)(5w - 3)`, of norm 124::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: old, new = HilbertCuspForms(F, 2*(5*w - 3))._pieces()
            sage: [(W.dimension(), g.level()) for W, g in old]
            [(2, Fractional ideal (5*w - 3))]
            sage: [(W.dimension(), f) for W, T, f in new]
            [(1, x)]
        """
        N = self._level
        V = self.free_module()
        if not V.dimension():
            # the old forms of lower levels would lie in V, so there are none
            return (), ()
        lower = [(g, _number_of_divisors(N / M) * g.dimension())
                 for M in self._lower_levels()[:-1] for g in self._lower(M).newforms()]
        mixed = [(V, tuple(range(len(lower))))]
        new = []
        old = []
        newforms = []
        combination = None
        for count, q in enumerate(self._good_primes()):
            if not mixed and not new:
                break
            if count == _PRIME_LIMIT:
                raise RuntimeError(f"the space was not split with the first {_PRIME_LIMIT} primes")
            T = self.hecke_matrix(q)
            combination = T if combination is None else combination + (count + 1) * T
            # split the pieces of new forms
            for A in ([T] if count == 0 else [T, combination]):
                pending, new = new, []
                for W in pending:
                    for f, e, U in self._primary_components(W, A):
                        if e == 1:
                            newforms.append((U, _restrict(A, U), f))
                        else:
                            new.append(U)
            # split the other pieces
            minimal_polynomials = {}
            pending, mixed = mixed, []
            for W, candidates in pending:
                for f, e, U in self._primary_components(W, T):
                    found = []
                    for i in candidates:
                        if i not in minimal_polynomials:
                            g = lower[i][0]
                            minimal_polynomials[i] = g.hecke_polynomial(q).radical()
                        if minimal_polynomials[i] == f:
                            found.append(i)
                    expected = sum(lower[i][1] for i in found)
                    if not found:
                        if e == 1:
                            newforms.append((U, _restrict(T, U), f))
                        else:
                            new.append(U)
                    elif U.dimension() < expected:
                        raise RuntimeError("some old forms are missing")
                    elif U.dimension() == expected and len(found) == 1:
                        old.append((found[0], U))
                    else:
                        mixed.append((U, tuple(found)))
        if len(old) != len(lower):
            raise RuntimeError("some old forms are missing")
        old.sort(key=lambda piece: piece[0])
        newforms.sort(key=lambda piece: self._sort_key(piece[0]))
        return tuple((U, lower[i][0]) for i, U in old), tuple(newforms)

    @cached_method
    def _old_and_new(self, p):
        r"""
        Return the old and the new forms at the prime ``p``, or at all primes
        if ``p`` is ``None``, as subspaces of :meth:`free_module`.

        The forms that are old at `P` make up the pieces of :meth:`_pieces`
        of the newforms whose levels divide `\mathfrak N/P`, and the forms
        that are new at `P` the other pieces. The old forms at all primes are
        the pieces of the newforms of lower level.

        As a check, the dimension of the old forms is compared with its value
        from the dimensions alone: `2\dim S(\mathfrak N/P) - \dim S(\mathfrak
        N/P^2)` for one prime, and `\dim S(\mathfrak N) - \dim
        S(\mathfrak N)^{\mathrm{new}}` for all primes (see
        :meth:`_new_dimension`).

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: old, new = HilbertCuspForms(F, 3)._old_and_new(None)
            sage: old.dimension(), new.dimension()
            (8, 10)
        """
        N = self._level
        V = self.free_module()
        old_pieces, newform_pieces = self._pieces()
        if p is None:
            target = self.dimension() - self._new_dimension()
            is_old = [True for _ in old_pieces]
        else:
            M = N / p
            if self._new_at.divides(M):
                target = 2 * self._lower(M).dimension()
                if N.valuation(p) >= 2:
                    target -= self._lower(M / p).dimension()
            else:
                # p divides new_at, so all the forms are new at p
                target = 0
            is_old = [g.level().divides(M) for _, g in old_pieces]
        old = _span(V, [W for (W, _), o in zip(old_pieces, is_old) if o])
        new = _span(V, [W for (W, _), o in zip(old_pieces, is_old) if not o]
                    + [W for W, _, _ in newform_pieces])
        if old.dimension() != target or new.dimension() != V.dimension() - target:
            raise RuntimeError("the old and new forms do not have the expected dimensions")
        return old, new

    @cached_method
    def _newforms(self):
        r"""
        Return the newforms of level `\mathfrak N`, as a tuple.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3)._newforms()
            (Hilbert newform of weight 2 and level (5*w - 3) over Number Field in w with defining polynomial x^2 - x - 1, with Hecke eigenvalue field of degree 1,)
        """
        return tuple(HilbertNewform(self, W, T, f) for W, T, f in self._pieces()[1])

    def newforms(self):
        r"""
        Return the newforms of level `\mathfrak N`, up to Galois conjugacy.

        They are sorted by dimension, and then by the characteristic
        polynomials of the first Hecke operators.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(2)(19, 4w - 3)`, of norm 76,
        there are two newforms with rational eigenvalues, as in the LMFDB
        (2.2.5.1-76.1-a and -b)::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 2*(4*w - 3))
            sage: [f.dimension() for f in S.newforms()]
            [1, 1]
            sage: [f.hecke_eigenvalue_field() for f in S.newforms()]
            [Rational Field, Rational Field]

        TESTS:

        Over `\QQ(\sqrt 5)`, the newforms at all 44 levels of norm at most
        100 have the dimensions of the LMFDB. There are 30 newforms, at 27
        levels::

            sage: from hilbert_modular_forms.tests.known_values import NEWFORMS, NEWFORMS_COMPLETE_UP_TO_NORM
            sage: data = [e for e in NEWFORMS if e.field == 'Q(sqrt5)']
            sage: lmfdb = {F.ideal([F(g) for g in e.level]): e.dimensions for e in data}
            sage: all(N.norm() == e.level_norm for N, e in zip(lmfdb, data))
            True
            sage: bound = NEWFORMS_COMPLETE_UP_TO_NORM['Q(sqrt5)']
            sage: levels = [N for ideals in F.ideals_of_bdd_norm(bound).values() for N in ideals]
            sage: len(levels), len(lmfdb), sum(len(d) for d in lmfdb.values())
            (44, 27, 30)
            sage: spaces = {N: HilbertCuspForms(F, N) for N in levels}
            sage: all([f.dimension() for f in spaces[N].newforms()]
            ....:     == sorted(lmfdb.get(N, ())) for N in levels)
            True

        Table 3 of [Dem2005]_ lists these newforms up to Galois conjugation,
        with their eigenvalues at the primes of norm up to 89, and gives each
        level only by its norm. Each column agrees with exactly one newform,
        at one of the levels of its norm. Here the eigenvalues are compared
        at the primes of norm up to 19 that do not divide the level, which is
        quick, and at the primes that divide the level, where they are the
        eigenvalues of `U_P`. All 456 values of the table, at the primes of
        norm up to 89, agree as well; 29 of them are at primes that divide
        the level. The eigenvalues of the form of norm 61 lie in
        `\ZZ[(1 + \sqrt 5)/2]`::

            sage: from hilbert_modular_forms.tests.known_values import DEMBELE_TABLE_3
            sage: E.<u> = NumberField(x^2 - x - 1)
            sage: def agrees(column, f):
            ....:     K = f.hecke_eigenvalue_field()
            ....:     values = [(F.ideal(F(p)), E(v.replace('w', 'u'))) for (p,), v in column.eigenvalues]
            ....:     values = [(P, v) for P, v in values if P.norm() <= 19 or f.level().valuation(P)]
            ....:     return any(all(phi(f.hecke_eigenvalue(P)) == v for P, v in values)
            ....:                for phi in ([E] if K is QQ else K.embeddings(E)))
            sage: for column in DEMBELE_TABLE_3:
            ....:     n = column.level_norm
            ....:     found = [f.level() for N in levels if N.norm() == n
            ....:              for f in spaces[N].newforms() if agrees(column, f)]
            ....:     print(n, column.label, found)
            31 f [Fractional ideal (5*w - 3)]
            36 f [Fractional ideal (6)]
            41 f [Fractional ideal (w + 6)]
            45 f [Fractional ideal (6*w - 3)]
            49 f [Fractional ideal (7)]
            55 f [Fractional ideal (w - 8)]
            61 f [Fractional ideal (7*w - 4)]
            64 f [Fractional ideal (8)]
            71 f [Fractional ideal (w + 8)]
            76 f1 [Fractional ideal (8*w - 6)]
            76 f2 [Fractional ideal (8*w - 6)]
            79 f [Fractional ideal (8*w - 3)]
            80 f [Fractional ideal (8*w - 4)]
            81 f [Fractional ideal (9)]
            89 f [Fractional ideal (w + 9)]
            95 f [Fractional ideal (2*w - 11)]
            99 f [Fractional ideal (9*w - 6)]
            100 f1 [Fractional ideal (10)]
            100 f2 [Fractional ideal (10)]

        Tables 1 and 2 of [Dem2005]_: the newforms of weight `(2, 4)` in the
        paper, which is `(4, 2)` in the order of ``F.real_embeddings()``, at
        the levels `(w + 3)` and `(2w + 7)`, of norm 11 and 59. Each column
        agrees with exactly one newform, at all 21 values::

            sage: from hilbert_modular_forms.tests.known_values import DEMBELE_WEIGHT_2_4
            sage: for column in DEMBELE_WEIGHT_2_4:
            ....:     N = {11: w + 3, 59: 2*w + 7}[column.level_norm]
            ....:     found = [f for f in HilbertCuspForms(F, N, [4, 2]).newforms()
            ....:              if all(f.hecke_eigenvalue(F(p)) == F(v) for (p,), v in column.eigenvalues)]
            ....:     print(column.level_norm, column.label, len(found), found[0].dimension())
            11 f 1 1
            59 f1 1 1
            59 f2 1 1
            59 f3 1 1

        The paper does not say which real place has the weight 2. Exchanging
        the two weights conjugates the eigenvalues: the forms of weight
        `(2, 4)` in the order of ``F.real_embeddings()``, at the same levels
        and primes, have the values of the paper with `w` replaced by
        `1 - w`::

            sage: sigma = F.hom([1 - w])
            sage: for column in DEMBELE_WEIGHT_2_4:
            ....:     N = {11: w + 3, 59: 2*w + 7}[column.level_norm]
            ....:     found = [f for f in HilbertCuspForms(F, N, [2, 4]).newforms()
            ....:              if all(f.hecke_eigenvalue(F(p)) == sigma(F(v)) for (p,), v in column.eigenvalues)]
            ....:     print(column.level_norm, column.label, len(found))
            11 f 1
            59 f1 1
            59 f2 1
            59 f3 1

        Over `\QQ(\sqrt{10})`, the newforms at the levels of the test data,
        with all central characters, as in the LMFDB::

            sage: L.<a> = NumberField(x^2 - 10)
            sage: for e in NEWFORMS:
            ....:     if e.field == 'Q(sqrt10)':
            ....:         N = L.ideal([L(g) for g in e.level])
            ....:         dimensions = [f.dimension() for f in HilbertCuspForms(L, N).newforms()]
            ....:         print(e.label, N.norm() == e.level_norm, dimensions, dimensions == sorted(e.dimensions))
            2.1 True [] True
            3.1 True [] True
            9.1 True [2, 2, 3, 3] True
            9.2 True [2, 2, 2] True
            9.3 True [2, 2, 2] True
        """
        return list(self._newforms())

    @cached_method
    def _decomposition(self):
        r"""
        Return the pieces of :meth:`decomposition`, as a tuple.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: len(HilbertCuspForms(F, 2*(5*w - 3))._decomposition())
            2
        """
        pieces = [HilbertCuspFormsSubspace(self, W, g) for W, g in self._pieces()[0]]
        pieces += [HilbertCuspFormsSubspace(self, g._module, g) for g in self._newforms()]
        return tuple(pieces)

    def decomposition(self):
        r"""
        Return the decomposition of ``self`` into the isotypic pieces for the
        Hecke operators `T_\mathfrak n` with `\mathfrak n` coprime to the
        level.

        Each piece consists of the forms with the Hecke eigenvalues of one
        newform `g` of a level `\mathfrak M` that divides `\mathfrak N`, and
        has dimension `\sigma_0(\mathfrak N/\mathfrak M) \dim g`. The pieces
        come in the order of the levels, by norm, and for each level in the
        order of :meth:`newforms`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(2)(5w - 3)`, of norm 124, the
        form of level `(5w - 3)` gives two old forms, and there is one new
        form, with rational eigenvalues::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 2*(5*w - 3))
            sage: [(V.dimension(), V.newform().level()) for V in S.decomposition()]
            [(2, Fractional ideal (5*w - 3)), (1, Fractional ideal (10*w - 6))]

        TESTS:

        The spaces of the test data whose new part is known: their
        dimension, the dimension of the new subspace, the dimensions of the
        newforms, and the old parts. Where the data does not give the
        dimension of the whole space, it does not give the old parts either.
        Over a field of odd degree, the whole space comes from a Shimura curve
        (see :func:`~hilbert_modular_forms.tests.lmfdb_curves.new_at_primes`)::

            sage: from hilbert_modular_forms.tests.known_values import DIMENSIONS, FIELDS
            sage: from hilbert_modular_forms.tests.lmfdb_curves import new_at_primes
            sage: for d in DIMENSIONS:
            ....:     field = FIELDS[d.field]
            ....:     if d.weight != 2 or (d.new_dimension, d.newform_dimensions) == (None, None):
            ....:         continue
            ....:     K = NumberField(QQ['x'](field.polynomial), field.generator)
            ....:     N = K.ideal([K(g) for g in d.level])
            ....:     D = new_at_primes(K, N)
            ....:     if D is None:
            ....:         continue
            ....:     S = HilbertCuspForms(K, N, new_at=D)
            ....:     newforms = [f.dimension() for f in S.newforms()]
            ....:     old = sorted((V.newform().dimension(), V.dimension() // V.newform().dimension())
            ....:                  for V in S.decomposition() if not V.is_new())
            ....:     print(d.field, d.level, S.dimension(), newforms, old,
            ....:           d.dimension in (None, S.dimension())
            ....:           and d.new_dimension in (None, S.new_subspace().dimension())
            ....:           and d.newform_dimensions in (None, tuple(newforms))
            ....:           and (d.dimension is None or sorted(d.old_parts) == old))
            Q(sqrt5) ('5*w - 3',) 1 [1] [] True
            Q(sqrt5) ('5*w - 2',) 1 [1] [] True
            Q(sqrt5) ('3*w + 7',) 2 [2] [] True
            Q(sqrt5) ('8 + 2*w',) 2 [1, 1] [] True
            Q(sqrt5) ('11',) 3 [1, 2] [] True
            Q(sqrt5) ('10*w - 6',) 3 [1] [(1, 2)] True
            Q(sqrt5) ('17',) 5 [1, 4] [] True
            Q(sqrt2) ('11',) 6 [1, 5] [] True
            Q(sqrt10) ('1',) 2 [2] [] True
            Q(sqrt10) ('3', 'a + 1') 4 [] [(2, 2)] True
            Q(sqrt10) ('3',) 18 [2, 2, 3, 3] [(2, 4)] True
            Q(zeta7)+ ('3',) 1 [1] [] True
            Q(sqrt65) ('5', 'w + 2') 18 [2, 2, 6] [(1, 2), (1, 2), (2, 2)] True
        """
        return list(self._decomposition())


class HilbertCuspFormsSubspace(_HilbertCuspFormsSpace):
    r"""
    A subspace of a space `S_k(\mathfrak N)` of Hilbert cusp forms that the
    Hecke operators `T_\mathfrak n`, for `\mathfrak n` coprime to the level,
    preserve.

    INPUT:

    - ``ambient`` -- a :class:`HilbertCuspFormsAmbient`
    - ``V`` -- a subspace of ``ambient.free_module()``, stable under the
      Hecke operators
    - ``newform`` -- (default: ``None``) for a piece of the decomposition,
      the newform it belongs to

    The usual way to get one is from :meth:`~HilbertCuspFormsAmbient.new_subspace`,
    :meth:`~HilbertCuspFormsAmbient.old_subspace` or
    :meth:`~HilbertCuspFormsAmbient.decomposition`.

    EXAMPLES::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 10)
        sage: S = HilbertCuspForms(F, 3)
        sage: V = S.old_subspace(); V
        Subspace of dimension 8 of Hilbert cusp forms of weight 2 and level (3) over Number Field in a with defining polynomial x^2 - 10
        sage: V.hecke_polynomial(F.ideal(2, a))
        x^8 - 8*x^6 + 24*x^4 - 32*x^2 + 16

    The old forms come from the newform of level 1, whose eigenvalue at the
    prime above 2 is `\pm\sqrt 2`, four times over::

        sage: V.hecke_polynomial(F.ideal(2, a)) == (x^2 - 2)^4
        True

    TESTS::

        sage: V == S.old_subspace(), V == S.new_subspace()
        (True, False)
        sage: hash(V) == hash(S.old_subspace())
        True
        sage: loads(dumps(V)) == V
        True
        sage: V.hecke_matrix(a/3)
        Traceback (most recent call last):
        ...
        ValueError: the ideal must be a nonzero integral ideal
    """
    def __init__(self, ambient, V, newform=None):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: from hilbert_modular_forms.hilbert_cusp_forms import HilbertCuspFormsSubspace
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: HilbertCuspFormsSubspace(S, VectorSpace(QQ, 3))
            Traceback (most recent call last):
            ...
            ValueError: V must be a subspace of the coordinates of the space
        """
        if not V.is_subspace(ambient.free_module()):
            raise ValueError("V must be a subspace of the coordinates of the space")
        self._ambient = ambient
        self._module = V
        self._newform = newform
        self._hecke_matrices = {}

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).new_subspace()
            Subspace of dimension 2 of Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
        """
        return f"Subspace of dimension {self.dimension()} of {self._ambient}"

    def ambient(self):
        r"""
        Return the space `S_k(\mathfrak N)` that contains ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.new_subspace().ambient() is S
            True
        """
        return self._ambient

    def free_module(self):
        r"""
        Return the coordinates of the forms in ``self``, a subspace of
        ``self.ambient().free_module()``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).new_subspace().free_module()
            Vector space of degree 2 and dimension 2 over Rational Field
            Basis matrix:
            [1 0]
            [0 1]
            sage: HilbertCuspForms(F, 2*(5*w - 3)).new_subspace().free_module().dimension()
            1
        """
        return self._module

    def dimension(self):
        r"""
        Return the dimension of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).old_subspace().dimension()
            0
        """
        return self._module.dimension()

    def hecke_matrix(self, n):
        r"""
        Return the matrix of `T_\mathfrak n` on ``self``, in the echelon basis
        of :meth:`free_module`.

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: T = S.old_subspace().hecke_matrix(F.ideal(2, a))
            sage: T.dimensions(), T.is_immutable()
            ((8, 8), True)

        The operators `U_\mathfrak q` preserve the new and old subspaces::

            sage: P = F.ideal(3, a + 1)
            sage: S.old_subspace().hecke_matrix(P).dimensions()
            (8, 8)
        """
        n = self._ambient._check_index(n)
        if n not in self._hecke_matrices:
            T = self._ambient.hecke_matrix(n).restrict(self._module)
            T.set_immutable()
            self._hecke_matrices[n] = T
        return self._hecke_matrices[n]

    def _atkin_lehner_matrix(self, Q):
        r"""
        Return the matrix of `W_\mathfrak Q` on ``self``, in the echelon basis
        of :meth:`free_module`, for a divisor `\mathfrak Q` of the level that
        is coprime to its cofactor.

        EXAMPLES:

        At the level `(3)` over `\QQ(\sqrt{10})`, the new subspace has
        dimension 10::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: W = S.new_subspace()._atkin_lehner_matrix(S.level())
            sage: W.dimensions()
            (10, 10)
        """
        key = ('W', Q)
        if key not in self._hecke_matrices:
            T = self._ambient._atkin_lehner_matrix(Q).restrict(self._module)
            T.set_immutable()
            self._hecke_matrices[key] = T
        return self._hecke_matrices[key]

    def newform(self):
        r"""
        Return the newform of the piece of the decomposition that contains
        ``self``.

        For a piece of new forms this is the newform that the piece consists
        of. For a piece of old forms it is the newform of lower level whose
        old forms make up the piece.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: S = HilbertCuspForms(F, 3)
            sage: S.old_subspace().newform()
            Hilbert newform of weight 2 and level (1) over Number Field in a with defining polynomial x^2 - 10, with Hecke eigenvalue field of degree 2
            sage: S.new_subspace().newform()
            Traceback (most recent call last):
            ...
            ValueError: the space is not contained in one piece of the decomposition
        """
        if self._newform is not None:
            return self._newform
        W = self._piece()
        if W is None:
            raise ValueError("the space is not contained in one piece of the decomposition")
        return W._newform

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are the same subspace.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.new_subspace() == S.new_subspace(3*w + 7), S.new_subspace() == S
            (True, False)
        """
        return (isinstance(other, HilbertCuspFormsSubspace)
                and self._ambient is other._ambient
                and self._module == other._module)

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` differ.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.new_subspace() != S.old_subspace()
            True
        """
        return not self == other

    def __hash__(self):
        r"""
        Return a hash of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: hash(S.new_subspace()) == hash(S.new_subspace())
            True
        """
        return hash((self._ambient, self._module.basis_matrix()))


class HilbertNewform(SageObject):
    r"""
    A Hilbert newform, up to Galois conjugacy, given by its Hecke
    eigenvalues.

    INPUT:

    - ``space`` -- the :class:`HilbertCuspFormsAmbient` of the level of the
      newform
    - ``module`` -- the subspace of ``space.free_module()`` of the newform and
      its Galois conjugates
    - ``operator`` -- the matrix of a Hecke operator on ``module``, in its
      echelon basis
    - ``polynomial`` -- the characteristic polynomial of ``operator``, which
      must be irreducible

    The usual way to get one is from
    :meth:`~HilbertCuspFormsAmbient.newforms`.

    The Hecke eigenvalue field is generated by an eigenvalue of ``operator``.
    In parallel weight its defining polynomial is made as small as possible
    with PARI's ``polredabs``, as in the LMFDB. In other weights it is an
    extension of the field `K` of the Hecke matrices (see
    :meth:`HilbertCuspFormsAmbient.base_ring`), and the newform is given up
    to the conjugations over `K`.

    EXAMPLES:

    The newform 2.2.5.1-31.1-a of the LMFDB, at the level `(5w - 2)` over
    `\QQ(\sqrt 5)`, and its eigenvalues at the primes of norm 4, 5, 9 and 11
    ([Dem2005]_, Example 3.4)::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: f, = HilbertCuspForms(F, 5*w - 2).newforms(); f
        Hilbert newform of weight 2 and level (5*w - 2) over Number Field in w with defining polynomial x^2 - x - 1, with Hecke eigenvalue field of degree 1
        sage: [f.hecke_eigenvalue(p) for p in [2, 2*w - 1, 3, 3*w - 2, 3*w - 1]]
        [-3, -2, 2, 4, -4]

    In parallel weight 2, as for elliptic curves, the coefficients satisfy
    `a(P^2) = a(P)^2 - N(P)` and `a(\mathfrak m\mathfrak n) = a(\mathfrak m)
    a(\mathfrak n)` for coprime ideals. In general `N(P)` becomes
    `\chi(P) N(P)^{w-1}`, where `w` is the largest entry of the weight and
    `\chi` the central character::

        sage: f.coefficient(4), f.coefficient(6)
        (5, -6)

    At the prime `(5w - 2)` of the level, the coefficient is the eigenvalue of
    `U_{(5w - 2)}`, and the Atkin--Lehner sign is `+1`, as in the LMFDB. For
    a prime `\mathfrak q` that divides the level exactly once, in weight 2
    and with trivial central character, `a(\mathfrak q) = -w_\mathfrak q`::

        sage: f.hecke_eigenvalue(5*w - 2), f.atkin_lehner_eigenvalue(5*w - 2)
        (-1, 1)

    TESTS::

        sage: f.hecke_eigenvalue(4)
        Traceback (most recent call last):
        ...
        ValueError: Fractional ideal (4) is not a prime ideal
        sage: loads(dumps(f)) == f
        True
    """
    def __init__(self, space, module, operator, polynomial):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: f._polynomial.is_irreducible()
            True
        """
        self._space = space
        self._module = module
        self._operator = operator
        self._polynomial = polynomial
        self._eigenvalues = {}

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).newforms()
            [Hilbert newform of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1, with Hecke eigenvalue field of degree 2]
        """
        k = self._space._weight
        weight = k[0] if len(set(k)) == 1 else k
        return (f"Hilbert newform of weight {weight} and level "
                f"{self._space._level._repr_short()} over {self._space._field}, "
                f"with Hecke eigenvalue field of degree {self.dimension()}")

    def space(self):
        r"""
        Return the space of cusp forms of the level of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.newforms()[0].space() is S
            True
        """
        return self._space

    def base_field(self):
        r"""
        Return the totally real field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).newforms()[0].base_field() is F
            True
        """
        return self._space._field

    def level(self):
        r"""
        Return the level of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).newforms()[0].level()
            Fractional ideal (7*w - 4)
        """
        return self._space._level

    def weight(self):
        r"""
        Return the weight of ``self``, as a tuple.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).newforms()[0].weight()
            (2, 2)
        """
        return self._space._weight

    def dimension(self):
        r"""
        Return the number of Galois conjugates of ``self``, the degree of its
        Hecke eigenvalue field.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).newforms()[0].dimension()
            2
        """
        return self._module.dimension()

    def subspace(self):
        r"""
        Return the subspace of the space of cusp forms spanned by ``self``
        and its Galois conjugates.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: f.subspace()
            Subspace of dimension 2 of Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
            sage: f.subspace().newform() == f
            True
        """
        return HilbertCuspFormsSubspace(self._space, self._module, self)

    @cached_method
    def hecke_eigenvalue_field(self):
        r"""
        Return the field generated by the Hecke eigenvalues of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).newforms()[0].hecke_eigenvalue_field()
            Rational Field
            sage: HilbertCuspForms(F, 3*w + 7).newforms()[0].hecke_eigenvalue_field()
            Number Field in e with defining polynomial x^2 - x - 1

        At the level `(17)` there are newforms of dimensions 1 and 4. The
        Hecke eigenvalue field of the second one is given by `t^4 - 6t^2 -
        2t + 5`, as in Voight's slides (see the test data)::

            sage: f, g = HilbertCuspForms(F, 17).newforms()
            sage: f.dimension(), g.dimension()
            (1, 4)
            sage: g.hecke_eigenvalue_field()
            Number Field in e with defining polynomial x^4 - 6*x^2 - 2*x + 5

        No single eigenvalue need generate this field. Over
        `\QQ(\sqrt{15})` at the level `(5, \sqrt{15})`, the field of the
        newform of dimension 8 is generated by `\sqrt{17}`, `\sqrt{-1}` and
        the square root of `(5 + \sqrt{17})/2` ([DV2013]_, Example 4.5),
        while each eigenvalue has degree 2 or 4::

            sage: L.<r> = NumberField(x^2 - 15)
            sage: f, = HilbertCuspForms(L, L.ideal(5, r)).newforms()
            sage: E = f.hecke_eigenvalue_field()
            sage: E.degree()
            8
            sage: primes_ = [P for p in [2, 3, 7, 11, 17]
            ....:            for P in L.primes_above(p) if P.norm() <= 17]
            sage: a = [f.hecke_eigenvalue(P) for P in primes_]
            sage: sorted({c.minpoly().degree() for c in a})
            [2, 4]
            sage: t = polygen(E)
            sage: roots = (t^2 - 17).roots(multiplicities=False)
            sage: len((t^2 + 1).roots()), len(roots)
            (2, 2)
            sage: any((t^2 - (5 + s)/2).roots() for s in roots)
            True

        The reason is the central character of `f`: it is the nontrivial
        character of the class group, so `a_P` is real when `P` is principal
        and purely imaginary when it is not::

            sage: all(all((z.real() > 0) == P.is_principal()
            ....:         for z in (c^2).complex_embeddings())
            ....:     for P, c in zip(primes_, a) if c)
            True
        """
        f = self._polynomial
        K = f.base_ring()
        if f.degree() == 1:
            return K
        if K is not QQ:
            return K.extension(f, 'e')
        return NumberField(f.parent()(pari(f).polredabs()), 'e')

    @cached_method
    def _eigenvector(self):
        r"""
        Return an eigenvector of the Hecke operators on the module of
        ``self``, with entries in the Hecke eigenvalue field.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: v = f._eigenvector()
            sage: v * f._operator == f._polynomial.roots(v.base_ring())[0][0] * v
            True
        """
        K = self.hecke_eigenvalue_field()
        alpha = self._polynomial.roots(K, multiplicities=False)[0]
        A = self._operator.change_ring(K) - alpha
        return A.left_kernel().basis()[0]

    def _eigenvalue(self, T):
        r"""
        Return the eigenvalue on ``self`` of the operator with matrix ``T`` on
        the space of cusp forms.

        The operator must commute with the Hecke operators `T_P` for the
        primes `P` that do not divide the level. Then it preserves the
        subspace of ``self`` and acts on it as an element of the Hecke
        eigenvalue field, since this subspace has dimension 1 over that field.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: f, = S.newforms()
            sage: f._eigenvalue(S.hecke_matrix(2)) == f.hecke_eigenvalue(2)
            True
        """
        v = self._eigenvector()
        u = v * _restrict(T, self._module).change_ring(v.base_ring())
        i = next(i for i, c in enumerate(v) if c)
        return u[i] / v[i]

    def coefficient(self, n):
        r"""
        Return the coefficient `a(\mathfrak n)` of ``self``: its eigenvalue
        for `T_\mathfrak n`.

        At the primes `\mathfrak q` that divide the level, `T_{\mathfrak q^e}
        = U_\mathfrak q^e`, so `a(\mathfrak q^e) = a(\mathfrak q)^e`.

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it

        OUTPUT: an element of :meth:`hecke_eigenvalue_field`

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(5w - 3)`, `a((4)) = a((2))^2 -
        N((2)) = 9 - 4 = 5`. The coefficient at the level is `a((5w - 3)) =
        -1`, so `a((10w - 6)) = a((2)) a((5w - 3)) = 3`::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 5*w - 3).newforms()
            sage: f.coefficient(4), f.coefficient(1)
            (5, 1)
            sage: f.coefficient(10*w - 6)
            3
        """
        n = self._space._check_index(n)
        if n not in self._eigenvalues:
            self._eigenvalues[n] = self._eigenvalue(self._space.hecke_matrix(n))
        return self._eigenvalues[n]

    def atkin_lehner_eigenvalue(self, q=None):
        r"""
        Return the eigenvalue of the Atkin--Lehner operator `W_\mathfrak q`
        on ``self``.

        INPUT:

        - ``q`` -- (default: the level) an integral ideal that divides the
          level, or a generator of it; only its prime divisors matter (see
          :meth:`HilbertCuspFormsAmbient.atkin_lehner_operator`)

        OUTPUT: an element of :meth:`hecke_eigenvalue_field`

        The operator is normalized as in the LMFDB. For a newform with
        trivial central character the eigenvalue is `\pm 1`, and at a prime
        `\mathfrak q` that divides the level exactly once, `a(\mathfrak q) =
        -N(\mathfrak q)^{(w-2)/2} w_\mathfrak q`, where `w` is the largest
        entry of the weight. If the central character `\chi` is not trivial,
        the square of the eigenvalue at `\mathfrak q` is `\chi(\mathfrak Q)`,
        where `\mathfrak Q` is the part of the level at `\mathfrak q`.

        EXAMPLES:

        The newform 2.2.5.1-45.1-a of the LMFDB, at the level `(6w - 3) =
        (2w - 1)(3)` over `\QQ(\sqrt 5)`. It is the base change of the
        elliptic curve 15a, which over `\QQ(\sqrt 5)` has split
        multiplicative reduction at both primes. So `a(\mathfrak q) = 1`, and
        both signs are `-1`::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 6*w - 3).newforms()
            sage: [(f.hecke_eigenvalue(q), f.atkin_lehner_eigenvalue(q)) for q in [2*w - 1, 3]]
            [(1, -1), (1, -1)]
            sage: f.atkin_lehner_eigenvalue()
            1

        In weight 4 at the level `(5w - 3)`, `a(\mathfrak q) = -31
        w_\mathfrak q` for `\mathfrak q = (5w - 3)`::

            sage: [(g.hecke_eigenvalue(5*w - 3), g.atkin_lehner_eigenvalue())
            ....:  for g in HilbertCuspForms(F, 5*w - 3, 4).newforms()]
            [(31, -1), (-31, 1)]

        Over `\QQ(\sqrt{10})` at the prime `(3, a + 1)`, which is not
        principal, the newforms with the nontrivial central character
        `\chi` of the class group have `w_\mathfrak q^2 = \chi(\mathfrak q)
        = -1`::

            sage: L.<a> = NumberField(x^2 - 10)
            sage: P = L.ideal(3, a + 1)
            sage: [g.atkin_lehner_eigenvalue(P)^2 for g in HilbertCuspForms(L, 3).newforms()]
            [-1, -1, 1, 1]

        TESTS:

        The Atkin--Lehner signs and the coefficients at the primes that
        divide the level of the LMFDB newforms in the test data::

            sage: from hilbert_modular_forms.tests.known_values import EIGENVALUES
            sage: for e in EIGENVALUES:
            ....:     if e.atkin_lehner:
            ....:         N = F.ideal([F(g) for g in e.level])
            ....:         g, = HilbertCuspForms(F, N).newforms()
            ....:         signs = [(F.ideal([F(c) for c in p]), s) for p, s in e.atkin_lehner]
            ....:         values = [(F.ideal([F(c) for c in p]), QQ(v)) for p, v in e.eigenvalues]
            ....:         values = [(P, v) for P, v in values if N.valuation(P)]
            ....:         print(e.label, all(g.atkin_lehner_eigenvalue(P) == s for P, s in signs),
            ....:               all(g.hecke_eigenvalue(P) == v for P, v in values))
            2.2.5.1-31.1-a True True
            2.2.5.1-41.2-a True True
            2.2.5.1-45.1-a True True

        The elliptic curves of the LMFDB in the test data, over seven real
        quadratic fields. For each curve `E` there is exactly one rational
        newform with trivial central character whose eigenvalue at each prime
        `P` of norm at most 20 not dividing the conductor is `N(P) + 1 -
        \#E(\ZZ_F/P)`. At the bad primes, its coefficient and its sign are
        those of the LMFDB (the first ``True``). The product of its signs is
        the global root number of `E`, as computed by PARI (the second
        ``True``): over a real quadratic field, the global root number is the
        product of the local root numbers at the bad primes, because each of
        the two real places gives `-1`::

            sage: from hilbert_modular_forms.tests.known_values import FIELDS, LMFDB_ELLIPTIC_CURVES
            sage: for curve in LMFDB_ELLIPTIC_CURVES:  # long time
            ....:     data = FIELDS[curve.field]
            ....:     K = NumberField(QQ['x'](data.polynomial), data.generator)
            ....:     E = EllipticCurve(K, [K(c) for c in curve.ainvs])
            ....:     N = K.ideal([K(g) for g in curve.conductor])
            ....:     good = [P for P in K.primes_of_bounded_norm(20) if N.valuation(P) == 0]
            ....:     bad = [(K.ideal([K(g) for g in p]), a, s) for p, a, s in curve.bad_primes]
            ....:     forms = [g for g in HilbertCuspForms(K, N, trivial_central_character=True).newforms()
            ....:              if g.dimension() == 1 and all(g.hecke_eigenvalue(P)
            ....:                  == E.reduction(P).trace_of_frobenius() for P in good)]
            ....:     print(curve.label, len(forms),
            ....:           all(g.hecke_eigenvalue(P) == a and g.atkin_lehner_eigenvalue(P) == s
            ....:               for g in forms for P, a, s in bad),
            ....:           all(prod(g.atkin_lehner_eigenvalue(P) for P, _, _ in bad)
            ....:               == E.pari_curve().ellrootno() for g in forms))
            2.2.5.1-31.1-a1 1 True True
            2.2.5.1-36.1-a1 1 True True
            2.2.5.1-80.1-a1 1 True True
            2.2.5.1-81.1-a1 1 True True
            2.2.8.1-28.1-a1 1 True True
            2.2.8.1-32.1-a1 1 True True
            2.2.8.1-34.1-a1 1 True True
            2.2.12.1-9.1-a1 1 True True
            2.2.12.1-24.1-a1 1 True True
            2.2.12.1-33.1-b1 1 True True
            2.2.13.1-4.1-a1 1 True True
            2.2.13.1-27.1-a1 1 True True
            2.2.13.1-36.1-a1 1 True True
            2.2.17.1-8.3-a1 1 True True
            2.2.17.1-16.1-a1 1 True True
            2.2.17.1-18.1-a1 1 True True
            2.2.40.1-6.1-b1 1 True True
            2.2.40.1-12.1-b1 1 True True
            2.2.40.1-18.2-d1 1 True True
            2.2.65.1-1.1-a1 1 True True
            2.2.65.1-8.1-a1 1 True True
            2.2.65.1-10.2-a1 1 True True

        ::

            sage: f.atkin_lehner_eigenvalue(2)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must divide the level
        """
        Q = self._space._hall_divisor(q)
        key = ('W', Q)
        if key not in self._eigenvalues:
            self._eigenvalues[key] = self._eigenvalue(self._space._atkin_lehner_matrix(Q))
        return self._eigenvalues[key]

    def hecke_eigenvalue(self, p):
        r"""
        Return the eigenvalue of `T_P` on ``self``, for a prime `P`.

        If `P` divides the level, this is the eigenvalue of `U_P`.

        INPUT:

        - ``p`` -- a prime ideal of `\ZZ_F`, or a generator of it

        OUTPUT: an element of :meth:`hecke_eigenvalue_field`

        EXAMPLES:

        The two forms of level `(3w + 7)` over `\QQ(\sqrt 5)` have the
        eigenvalues `-1 \pm \sqrt 5` at `(2)` ([DV2013]_, Example 4.4)::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: a = f.hecke_eigenvalue(2); a.minpoly()
            x^2 + 2*x - 4
            sage: a in [2*f.hecke_eigenvalue_field().gen() - 2, -2*f.hecke_eigenvalue_field().gen()]
            True

        At a prime that divides the level, the eigenvalue of `U_P` is 0 if
        `P^2` divides the level. If `P` divides it once, the eigenvalue is
        `\pm 1` in weight 2 when the central character is trivial. At the
        level `(10) = (2)(2w - 1)^2`, of norm 100, both cases occur::

            sage: f, g = HilbertCuspForms(F, 10).newforms()
            sage: [(f.hecke_eigenvalue(q), g.hecke_eigenvalue(q)) for q in [2, 2*w - 1]]
            [(-1, 1), (0, 0)]

        TESTS:

        The eigenvalues of the LMFDB newforms in the test data, at the primes
        of the data of norm up to 31. The data of the first three go up to
        norm 89, and the other values agree as well, but the primes of large
        norm take longer::

            sage: from hilbert_modular_forms.tests.known_values import EIGENVALUES
            sage: for e in EIGENVALUES:
            ....:     if not e.label.startswith('2.2.5.1-'):
            ....:         continue
            ....:     N = F.ideal([F(g) for g in e.level])
            ....:     g, = HilbertCuspForms(F, N).newforms()
            ....:     values = [(F.ideal([F(c) for c in p]), QQ(v)) for p, v in e.eigenvalues]
            ....:     values = [(P, v) for P, v in values if P.norm() <= 31]
            ....:     print(e.label, len(values), all(g.hecke_eigenvalue(P) == v for P, v in values))
            2.2.5.1-31.1-a 11 True
            2.2.5.1-41.2-a 11 True
            2.2.5.1-45.1-a 11 True
            2.2.5.1-31.2-a 5 True

        The eigenvalues of Magma's example over the real subfield of
        `\QQ(\zeta_7)`, which are given for the primes of each norm::

            sage: from hilbert_modular_forms.tests.known_values import FIELDS
            sage: e, = [e for e in EIGENVALUES if e.field == 'Q(zeta7)+']
            sage: data = FIELDS[e.field]
            sage: K = NumberField(QQ['x'](data.polynomial), data.generator)
            sage: f, = HilbertCuspForms(K, K.ideal([K(g) for g in e.level]), new_at=3).newforms()
            sage: [(n, [f.hecke_eigenvalue(P) for P in K.primes_of_bounded_norm(n) if P.norm() == n])
            ....:  for n, _ in e.eigenvalues]
            [(7, [-5]), (8, [-4]), (13, [1, 1, 1])]
            sage: all(f.hecke_eigenvalue(P) == QQ(v) for n, v in e.eigenvalues
            ....:     for P in K.primes_of_bounded_norm(n) if P.norm() == n)
            True
        """
        P = self._space._field.ideal(p)
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
        return self.coefficient(P)

    def hecke_polynomial(self, n, var='x'):
        r"""
        Return the characteristic polynomial of `T_\mathfrak n` on ``self``
        and its Galois conjugates: the product of `x - \sigma(a(\mathfrak
        n))` over the embeddings `\sigma` of the Hecke eigenvalue field.

        INPUT:

        - ``n`` -- a nonzero integral ideal, or a generator of it
        - ``var`` -- (default: ``'x'``) the name of the variable

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: f.hecke_polynomial(4)
            x^2 - 4*x - 16
            sage: f.hecke_polynomial(4) == f.coefficient(4).charpoly()
            True
        """
        n = self._space._check_index(n)
        return _restrict(self._space.hecke_matrix(n), self._module).charpoly(var)

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are the same newform.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: f, g, h, k = HilbertCuspForms(F, 3).newforms()
            sage: f == f, f == g
            (True, False)
        """
        return (isinstance(other, HilbertNewform)
                and self._space is other._space
                and self._module == other._module)

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` differ.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: f != f
            False
        """
        return not self == other

    def __hash__(self):
        r"""
        Return a hash of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: f, = HilbertCuspForms(F, 3*w + 7).newforms()
            sage: hash(f) == hash(HilbertCuspForms(F, 3*w + 7).newforms()[0])
            True
        """
        return hash((self._space, self._module.basis_matrix()))


class HilbertHeckeOperator(SageObject):
    r"""
    A Hecke operator on a space of Hilbert cusp forms.

    It is `T_\mathfrak n` for a nonzero ideal `\mathfrak n`, an
    Atkin--Lehner operator `W_\mathfrak q`, or a sum or product of such
    operators and rational numbers.

    INPUT:

    - ``space`` -- a :class:`HilbertCuspFormsAmbient` or a
      :class:`HilbertCuspFormsSubspace`
    - ``matrix`` -- the matrix of the operator, as in
      :meth:`HilbertCuspFormsAmbient.hecke_matrix`
    - ``index`` -- (default: ``None``) the ideal `\mathfrak n` if the
      operator is `T_\mathfrak n`, and ``None`` otherwise
    - ``name`` -- (default: ``None``) the name of the operator, such as
      ``'Atkin-Lehner operator W_(3)'``; by default the name is made from
      ``index``

    The usual way to get one is ``S.hecke_operator(n)`` or
    ``S.atkin_lehner_operator(q)``.

    EXAMPLES:

    The operators can be added and multiplied. When `\mathfrak m` and
    `\mathfrak n` are coprime, `T_\mathfrak m T_\mathfrak n =
    T_{\mathfrak m\mathfrak n}`::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: S = HilbertCuspForms(F, 3*w + 7)
        sage: T2, T3 = S.hecke_operator(2), S.hecke_operator(3)
        sage: T2 * T3
        Hecke operator T_(6) on Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
        sage: T2 * T3 == S.hecke_operator(6)
        True
        sage: T2^2 - 4 == S.hecke_operator(4)
        True
        sage: A = T2 + 2*T3; A
        Hecke operator on Hilbert cusp forms of weight 2 and level (7*w - 4) over Number Field in w with defining polynomial x^2 - x - 1
        sage: A.index() is None
        True
        sage: A.matrix() == T2.matrix() + 2 * T3.matrix()
        True

    Operators on subspaces work in the same way::

        sage: S.new_subspace().hecke_operator(2).charpoly()
        x^2 + 2*x - 4

    TESTS::

        sage: T2 + HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
        Traceback (most recent call last):
        ...
        ValueError: the operators act on different spaces
        sage: T2 == loads(dumps(T2))
        True
        sage: hash(T2) == hash(S.hecke_operator(2))
        True
    """
    def __init__(self, space, matrix, index=None, name=None):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 3*w + 7).hecke_operator(2)
            sage: T.matrix().is_immutable()
            True
        """
        if not matrix.is_immutable():
            matrix = matrix.__copy__()
            matrix.set_immutable()
        if name is None:
            name = ("Hecke operator" if index is None
                    else f"Hecke operator T_{index._repr_short()}")
        self._space = space
        self._matrix = matrix
        self._index = index
        self._name = name

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, 1).hecke_operator(F.ideal(3, a + 1))
            Hecke operator T_(3, a + 1) on Hilbert cusp forms of weight 2 and level (1) over Number Field in a with defining polynomial x^2 - 10
            sage: HilbertCuspForms(F, 3).atkin_lehner_operator(F.ideal(3, a + 1))
            Atkin-Lehner operator W_(3, a + 1) on Hilbert cusp forms of weight 2 and level (3) over Number Field in a with defining polynomial x^2 - 10
        """
        return f"{self._name} on {self._space}"

    def space(self):
        r"""
        Return the space on which ``self`` acts.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2).space() is S
            True
        """
        return self._space

    def index(self):
        r"""
        Return the ideal `\mathfrak n` if ``self`` is `T_\mathfrak n`, and
        ``None`` otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2).index()
            Fractional ideal (2)
            sage: (S.hecke_operator(2) + 1).index() is None
            True
        """
        return self._index

    def matrix(self):
        r"""
        Return the matrix of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).hecke_operator(3).matrix()
            [2]
        """
        return self._matrix

    def charpoly(self, var='x'):
        r"""
        Return the characteristic polynomial of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).hecke_operator(3).charpoly()
            x^2 + 5*x + 5
        """
        return self._matrix.charpoly(var)

    def eigenvalues(self):
        r"""
        Return the eigenvalues of ``self``, with multiplicity, as algebraic
        numbers.

        In a non-parallel weight the entries of the matrix lie in the field
        of :meth:`HilbertCuspFormsAmbient.base_ring`, and they are read as
        real numbers through the embedding of the weight.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).hecke_operator(2).eigenvalues()
            [-3]
            sage: sorted(HilbertCuspForms(F, 3*w + 7).hecke_operator(2).eigenvalues())
            [-3.236067977499790?, 1.236067977499790?]

        In weight `(4, 2)` the entries lie in `F` and are read with `w =
        (1 - \sqrt 5)/2`; the eigenvalues at `(2)` satisfy `x^2 - 8x - 16w -
        32`::

            sage: S = HilbertCuspForms(F, 5*w - 3, [4, 2])
            sage: T = S.hecke_operator(2); T.charpoly()
            x^2 - 8*x - 16*w - 32
            sage: sorted(T.eigenvalues())
            [-2.173447673707269?, 10.173447673707268?]
        """
        M = self._matrix
        K = M.base_ring()
        if K is QQ:
            return M.eigenvalues()
        phi = self._space.ambient()._back_end().weight_representation().complex_embedding()
        # the real embedding of K into the algebraic numbers that agrees with phi
        value = phi(K.gen())
        psi = min(K.embeddings(AA), key=lambda h: abs(h(K.gen()) - value))
        f = M.charpoly().map_coefficients(psi)
        return [a for a, e in f.roots(QQbar) for _ in range(e)]

    def _check_space(self, other):
        r"""
        Check that the operator ``other`` acts on the same space as ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: T._check_space(T)
            sage: T._check_space(HilbertCuspForms(F, 3*w + 7).hecke_operator(2))
            Traceback (most recent call last):
            ...
            ValueError: the operators act on different spaces
        """
        if other._space != self._space:
            raise ValueError("the operators act on different spaces")

    def _as_operator(self, other):
        r"""
        Return ``other`` as an operator on the space of ``self``: a rational
        number becomes a multiple of the identity.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: T._as_operator(3).matrix()
            [3]
        """
        if isinstance(other, HilbertHeckeOperator):
            return other
        return HilbertHeckeOperator(self._space, QQ(other) * self._space.hecke_matrix(1))

    def __add__(self, other):
        r"""
        Return the sum of ``self`` and ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: (T + 3).matrix(), (3 + T).matrix()
            ([0], [0])
        """
        try:
            other = self._as_operator(other)
        except TypeError:
            return NotImplemented
        self._check_space(other)
        return HilbertHeckeOperator(self._space, self._matrix + other._matrix)

    __radd__ = __add__

    def __neg__(self):
        r"""
        Return the negative of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: (-HilbertCuspForms(F, 5*w - 3).hecke_operator(2)).matrix()
            [3]
        """
        return HilbertHeckeOperator(self._space, -self._matrix)

    def __sub__(self, other):
        r"""
        Return the difference of ``self`` and ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: (S.hecke_operator(2) - S.hecke_operator(3)).matrix()
            [-5]
            sage: (1 - S.hecke_operator(2)).matrix()
            [4]
        """
        return self + (-self._as_operator(other))

    def __rsub__(self, other):
        r"""
        Return ``other`` minus ``self``, for a rational number ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: (2 - HilbertCuspForms(F, 5*w - 3).hecke_operator(2)).matrix()
            [5]
        """
        return (-self) + other

    def __mul__(self, other):
        r"""
        Return the product of ``self`` and ``other``: the operator that
        applies ``other`` first, then ``self``.

        The matrices act on the right on row vectors, so the matrix of the
        product is the product of the matrices in the other order. The
        operators `T_\mathfrak n` commute with each other, but
        `U_\mathfrak q = T_\mathfrak q` and `W_\mathfrak q` need not commute
        on the old forms (see :meth:`HilbertCuspFormsAmbient.atkin_lehner_operator`).

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T2, T3 = S.hecke_operator(2), S.hecke_operator(3)
            sage: (T2 * T3).matrix() == T3.matrix() * T2.matrix()
            True
            sage: (2 * T2).matrix() == (T2 * 2).matrix() == 2 * T2.matrix()
            True
            sage: (T2 * T2).index() is None
            True
        """
        try:
            other = self._as_operator(other)
        except TypeError:
            return NotImplemented
        self._check_space(other)
        index = None
        if self._index is not None and other._index is not None:
            if self._index.is_coprime(other._index):
                index = self._index * other._index
        return HilbertHeckeOperator(self._space, other._matrix * self._matrix, index)

    __rmul__ = __mul__

    def __pow__(self, e):
        r"""
        Return ``self`` to the power ``e``, a nonnegative integer.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 3*w + 7).hecke_operator(2)
            sage: (T^2).matrix() == T.matrix()^2
            True
            sage: T^0 == T.space().hecke_operator(1)
            True
            sage: T^-1
            Traceback (most recent call last):
            ...
            ValueError: the exponent must be a nonnegative integer
        """
        e = ZZ(e)
        if e < 0:
            raise ValueError("the exponent must be a nonnegative integer")
        if e == 0:
            return self._space.hecke_operator(1)
        result = self
        for _ in range(e - 1):
            result = result * self
        return result

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are the same operator on the
        same space.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2) == S.hecke_operator(2)
            True
            sage: S.hecke_operator(2) == S.hecke_operator(3)
            False
            sage: S.hecke_operator(2) == 2
            False
        """
        if not isinstance(other, HilbertHeckeOperator):
            return False
        return self._space == other._space and self._matrix == other._matrix

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` differ.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2) != S.hecke_operator(3)
            True
        """
        return not self == other

    def __hash__(self):
        r"""
        Return a hash of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: hash(S.hecke_operator(2)) == hash(S.hecke_operator(2))
            True
        """
        return hash((self._space, self._matrix))
