r"""
Hilbert modular forms from the homology of Shimura curves

Let `B` be a quaternion algebra over a totally real field `F`, split at
exactly one real place and ramified at the others, with discriminant `D`.
Let `\mathcal O` be a maximal order and `\mathfrak N` a level coprime to `D`.
The Shimura curve `X_0^D(\mathfrak N)` is a disjoint union of `h^+` curves,
one for each class `[\mathfrak b]` of the narrow class group of `F`. For a
right ideal `J_\mathfrak b` of `\mathcal O` of reduced norm `\mathfrak b`,
with left order `\mathcal O_\mathfrak b`, the curve of `[\mathfrak b]` is
`\Gamma(1)_\mathfrak b(\mathfrak N) \backslash \mathcal H`, where
`\Gamma(1)_\mathfrak b = \mathcal O_{\mathfrak b,+}^\times/\ZZ_F^\times` is
the group of the units of totally positive reduced norm modulo the center,
and `\Gamma(1)_\mathfrak b(\mathfrak N)` is the subgroup of an Eichler order
of level `\mathfrak N`. The space of Hilbert cusp forms of parallel weight 2
and level `D\mathfrak N` that are new at the primes of `D`, with all central
characters, is isomorphic, as a module for the Hecke operators, to the `+1`
part of `H^1(X_0^D(\mathfrak N), \QQ)` for an involution `W_\infty` (complex
conjugation). This is the Jacquet--Langlands correspondence together with the
Eichler--Shimura isomorphism (Greenberg and Voight, Theorems 2.9 and 3.8;
Voight, Section 2). Phases 9 and 10 of the plan use it for the levels that
the definite method cannot reach, for example all levels over a field of odd
degree.

**Higher weight (Phase 11).** For a weight `k = (k_1, \ldots, k_n)` with all
`k_i` even, the first entry belonging to the split place, the coefficients
`\QQ` become the representation `W_k = \bigotimes_i \mathrm{Sym}^{k_i - 2}
\otimes \det^{(w - k_i)/2}` of `B^\times`, with `w = \max_i k_i`, the same
representation as in the definite method (see
:mod:`~hilbert_modular_forms.weight`; its harmonic polynomials on the trace
zero quaternions do not need a definite algebra). The space `S_k(D\mathfrak
N)^{D\text{-new}}` is then the `+1` part of the sum of the homologies
`H_1(\Gamma(1)_\mathfrak b(\mathfrak N), W_k)`; since `W_k` has no
invariants when `k \neq (2, \ldots, 2)`, all of the homology comes from cusp
forms (Greenberg and Voight, Section 3). In parallel weight `W_k` and the
Hecke matrices are rational; in other weights they have entries in the field
of :meth:`ShimuraCurveHomology.base_ring`.

This module computes the dual space, the homology. Each curve is a
:class:`ShimuraCurveComponent`. By Shapiro's lemma, `H_1(\Gamma_0(\mathfrak
N), \QQ)` is `H_1(\Gamma, \QQ[X])` for the set `X = \mathbf
P^1(\ZZ_F/\mathfrak N) = \Gamma/\Gamma_0(\mathfrak N)`, so a fundamental
domain is needed only once for each class, for the group `\Gamma_\mathfrak b
= \mathcal O_\mathfrak b^1/\{\pm 1\}` of the maximal order `\mathcal
O_\mathfrak b`. This group has index `[\ZZ_{F,+}^\times : \ZZ_F^{\times 2}] =
h^+/h` in `\Gamma(1)_\mathfrak b`, so the homology of `\Gamma(1)_\mathfrak b`
is the part of the homology of `\Gamma_\mathfrak b` that is fixed by the
conjugations by the units of `\mathcal O_\mathfrak b` whose reduced norms
are totally positive units of `\ZZ_F` (Hochschild--Serre). When `h^+ = 1`
there is one curve, `\mathfrak b = (1)`, and `\Gamma(1)_\mathfrak b =
\Gamma`.

ALGORITHM:

Let `g_1, \ldots, g_m` be the generators of `\Gamma_\mathfrak b` given by its
fundamental domain. The group acts on `X` through `\mathcal O_\mathfrak b \to
M_2(\ZZ_F/\mathfrak N)`, on column vectors. The *symbols* `(x, g_i)`, for `x
\in X`, span the chains, with the rule

.. MATH::

    (x, \gamma\delta) = (\delta x, \gamma) + (x, \delta),
    \qquad (x, \gamma^{-1}) = -(\gamma^{-1}x, \gamma),

which writes `(x, \gamma)` in symbols for any word `\gamma`. Each relation
`r = 1` of the presentation and each `x` give the relation `(x, r) = 0`. The
quotient by these relations is computed by sparse elimination; the symbols
that are left are a basis. The homology is the kernel of the boundary
`\partial (x, \gamma) = [\gamma x] - [x]`.

In weight `k` the symbols are the `(x \otimes v, g_i)` with `v \in W_k`, and
the vector moves along with the point: `B^\times` acts on `W_k` on the right,
`v \mapsto v\rho(\gamma)`, and `\gamma \cdot v = v\rho(\bar\gamma)` is a
left action, so that

.. MATH::

    (x \otimes v, \gamma\delta) = (\delta x \otimes \delta \cdot v, \gamma) +
    (x \otimes v, \delta), \qquad \partial(x \otimes v, \gamma) = [\gamma x
    \otimes \gamma \cdot v] - [x \otimes v].

The elements of `\Gamma_\mathfrak b` have reduced norm 1, and `-1` acts
trivially on `W_k` since the weights are even.

The Hecke operators move between the curves. Let `\mathfrak p \nmid
D\mathfrak N` be a prime, and `\mathfrak c` the representative of the class
of `\mathfrak b \mathfrak p`. The right ideals `I \subset J_\mathfrak b` of
reduced norm `\mathfrak b \mathfrak p` are the ideals `I = \lambda_a
J_\mathfrak c`, for elements `\lambda_a \in J_\mathfrak b J_\mathfrak
c^{-1}` of reduced norm `t`, a totally positive generator of `\mathfrak b
\mathfrak p \mathfrak c^{-1}`, one for each point `a \in \mathbf
P^1(\ZZ_F/\mathfrak p)`. For `\gamma \in \Gamma_\mathfrak b` write `\gamma
\lambda_a = \lambda_{\gamma a} \delta_a(\gamma)`, with `\delta_a(\gamma) \in
\Gamma_\mathfrak c`. Then

.. MATH::

    T_\mathfrak p (x, \gamma)_\mathfrak b = \sum_a (\lambda_a^{\iota} x,
    \delta_a(\gamma))_\mathfrak c,

where `\lambda^\iota` is the adjugate matrix modulo `\mathfrak N`. This is the
transpose of the operator `(f \mid T_\mathfrak p)(\gamma) = \sum_a
f(\delta_a(\gamma)) \lambda_a^\iota` on cocycles; Greenberg and Voight's
formula (3.4) is the same in weight 2 with trivial coefficients, where the
action of `\lambda_a` does not matter, but on `\QQ[X]` it does. Dembele and
Voight, Section 9, give the operator between the curves. When `\mathfrak c =
\mathfrak b`, the `\lambda_a` are the elements of
:meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._hecke_representatives`.
In weight `k`,

.. MATH::

    T_\mathfrak p (x \otimes v, \gamma)_\mathfrak b = \sum_a (\lambda_a^{\iota}
    x \otimes v\rho(\lambda_a), \delta_a(\gamma))_\mathfrak c,

which is the only way to move the vector that agrees with the rule for
products above; `\rho(\lambda_a)` has the size `N(\mathfrak p)^{(w-2)/2}`, so
the eigenvalues satisfy `|a(\mathfrak p)| \leq 2 N(\mathfrak p)^{(w-1)/2}`,
as in the definite method. Over `\QQ` this gives the Hecke matrices of Sage's
modular symbols.

The other operators have the same shape; when there is only one ideal `I`
there is one term `(\lambda^\iota x, \lambda^{-1}\gamma\lambda)`:

- at a prime `\mathfrak q \mid \mathfrak N`, `U_\mathfrak q` is the sum
  above without the one term in which `\lambda_a^\iota x` is not a point of
  `X` (see :meth:`ShimuraCurveHomology._hecke_terms`);
- for the largest power `\mathfrak Q = \mathfrak q^e` of a prime that divides
  `\mathfrak N`, `W_\mathfrak Q` keeps, for each `x`, only the term of the
  ideal of norm `\mathfrak b \mathfrak Q` whose image modulo `\mathfrak Q` is
  the image of `x` (see :meth:`ShimuraCurveHomology._atkin_lehner_terms`).
  Greenberg and Voight's formula (3.7) conjugates by an element that
  normalizes `\Gamma_0(\mathfrak N)`; here the level is in the coefficients,
  and this element does not normalize `\Gamma`;
- at a prime `\mathfrak p \mid D`, `U_\mathfrak p` has the one ideal `I =
  J_\mathfrak b \mathfrak P`, where `\mathfrak P^2 = \mathfrak p \mathcal
  O`, and `W_\mathfrak p = -U_\mathfrak p`;
- the central operator `S_\mathfrak a` has the one ideal `I = J_\mathfrak b
  \mathfrak a`;
- complex conjugation `W_\infty` has `J_\mathfrak b = \lambda J_\mathfrak
  c`, with `\lambda` of reduced norm negative at the split real place and
  positive at the others.

In weight `k` each of these terms also moves the vector, to `v\rho(\lambda)`;
`W_\mathfrak Q` and `W_\mathfrak p` are divided by `N(\mathfrak
Q)^{(w-2)/2}` and `N(\mathfrak p)^{(w-2)/2}`, and a principal ideal
`\mathfrak a` gives `S_\mathfrak a = N(\mathfrak a)^{w-2}`, as in the
definite method.

EXAMPLES:

Over `\QQ`, as a field of degree 1, the algebra of discriminant 6 and the
level 5 give the newform of level 30, the modular form of the elliptic
curve 30a::

    sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
    sage: x = polygen(QQ, 'x')
    sage: Q = NumberField(x - 1, 'a')
    sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(Q, [2, 3]), 5)
    sage: H.dimension(), H.plus_dimension()
    (2, 1)
    sage: [H.hecke_matrix_plus(p)[0, 0] for p in [7, 11, 13]]
    [-4, 0, 2]
    sage: E = EllipticCurve('30a')
    sage: [E.ap(p) for p in [7, 11, 13]]
    [-4, 0, 2]

Voight's example: the cubic field of discriminant 2057 has narrow class
number 2, and the Shimura curve of level 1 is the union of two curves of
genus 1. The prime `(w + 2)` of norm 3 has no totally positive generator, so
`T_{(w+2)}` exchanges the two curves; the prime `(w + 3)` of norm 5 has one,
and `T_{(w+3)}` acts on each curve. The Hecke eigenvalues are those of
Voight's Table 1::

    sage: F.<w> = NumberField(x^3 - 11*x - 11)
    sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
    sage: [C.dimension() for C in H.components()], H.plus_dimension()  # long time
    ([2, 2], 2)
    sage: T = H.hecke_matrix_plus(w + 2); T.charpoly()  # long time
    x^2 - 4
    sage: H.hecke_matrix_plus(w + 3) == 1  # long time
    True

REFERENCES:

- Matthew Greenberg and John Voight, *Computing systems of Hecke eigenvalues
  associated to Hilbert modular forms*, Math. Comp. 80 (2011),
  arXiv:0904.3908.
- John Voight, *Computing automorphic forms on Shimura curves over fields
  with arbitrary class number*, ANTS IX (2010), LNCS 6197, arXiv:1004.5340.
- Lassina Dembele and John Voight, *Explicit methods for Hilbert modular
  forms*, in *Elliptic curves, Hilbert modular forms and Galois
  deformations*, Birkhauser, 2013, arXiv:1010.5727, Section 9.
- Kenneth S. Brown, *Cohomology of groups*, Springer, 1982 (Shapiro's lemma).
"""

# ****************************************************************************
#       Distributed under the terms of the GNU General Public License (GPL)
#                  https://www.gnu.org/licenses/
# ****************************************************************************

import itertools
from collections import defaultdict

import numpy as np

from sage.arith.functions import lcm
from sage.matrix.constructor import matrix
from sage.matrix.special import identity_matrix
from sage.misc.cachefunc import cached_method
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation


# the largest number of entries of the dense rational matrices of the maps
# in weights other than parallel weight 2; larger maps use sparse matrices
_DENSE_ENTRIES = 4 * 10**6


def _coordinates(basis, image, pivots=None):
    r"""
    Return the matrix `X` such that `X \cdot \mathrm{basis} = \mathrm{image}`.

    INPUT:

    - ``basis`` -- a matrix whose rows are linearly independent
    - ``image`` -- a matrix whose rows are in the row space of ``basis``
    - ``pivots`` -- (optional) columns where ``basis`` is the identity
      matrix, for example the pivots of a reduced echelon form; then `X` is
      read off these columns of ``image``, and the result is checked

    EXAMPLES::

        sage: from hilbert_modular_forms.shimura_curve import _coordinates
        sage: basis = matrix(QQ, [[1, 0, 2], [0, 1, -1]])
        sage: image = matrix(QQ, [[2, 3, 1]])
        sage: _coordinates(basis, image), _coordinates(basis, image, [0, 1])
        ([2 3], [2 3])
        sage: _coordinates(basis, matrix(QQ, [[1, 1, 0]]), [0, 1])
        Traceback (most recent call last):
        ...
        ArithmeticError: the image is not in the row space of the basis
    """
    if pivots is None:
        return basis.solve_left(image)
    if image.is_sparse():
        image = image.dense_matrix()
    X = image.matrix_from_columns(pivots)
    if X * basis != image:
        raise ArithmeticError("the image is not in the row space of the basis")
    return X


def _fixed_part(V, X):
    r"""
    Return a basis, in reduced echelon form, of the vectors of the row space
    of ``V`` that the involution ``X`` fixes, assuming that ``X`` preserves
    this row space.

    It is the row space of `V(X + 1)`, which is much faster to compute than
    the kernel of `X - 1` when the entries are large.

    INPUT:

    - ``V`` -- a matrix whose rows are linearly independent
    - ``X`` -- a square matrix with `X^2 = 1`

    EXAMPLES::

        sage: from hilbert_modular_forms.shimura_curve import _fixed_part
        sage: X = matrix(QQ, [[0, 1, 0], [1, 0, 0], [0, 0, -1]])
        sage: _fixed_part(identity_matrix(QQ, 3), X)
        [1 1 0]
        sage: _fixed_part(identity_matrix(QQ, 3), 2 * X)
        Traceback (most recent call last):
        ...
        ArithmeticError: the matrix is not an involution
    """
    if X * X != 1:
        raise ArithmeticError("the matrix is not an involution")
    return (V * (X + 1)).row_space().basis_matrix()


def _eliminate(relations, count, ring=QQ):
    r"""
    Return a basis of the quotient of `K^{count}` by the span of
    ``relations``, by sparse Gauss--Jordan elimination.

    INPUT:

    - ``relations`` -- an iterable of dictionaries ``{index: coefficient}``
      with coefficients in `K`
    - ``count`` -- the number of basis vectors
    - ``ring`` -- (default: `\QQ`) the field `K`

    OUTPUT: a pair ``(free, pivots)``: the sorted list of the indices that
    are left, which give a basis of the quotient, and a dictionary that
    writes each other index as a combination ``{free index: coefficient}``
    of them

    EXAMPLES:

    With `e_0 + e_1 = 0` and `e_1 - e_2 = 0`, the quotient of `\QQ^4` has the
    basis `e_0, e_3`, with `e_1 = e_2 = -e_0`::

        sage: from hilbert_modular_forms.shimura_curve import _eliminate
        sage: free, pivots = _eliminate([{0: 1, 1: 1}, {1: 1, 2: -1}], 4)
        sage: free, sorted(pivots.items())
        ([0, 3], [(1, {0: -1}), (2, {0: -1})])
        sage: _eliminate([{0: 2}], 2)
        ([1], {0: {}})

    Over a number field::

        sage: K.<a> = QuadraticField(5)
        sage: free, pivots = _eliminate([{0: a, 1: 1}], 2, K)
        sage: free, pivots
        ([0], {1: {0: -a}})
    """
    pivots = {}
    uses = defaultdict(set)
    for relation in relations:
        reduced = defaultdict(ring)
        for s, c in relation.items():
            if s in pivots:
                for t, e in pivots[s].items():
                    reduced[t] += c * e
            else:
                reduced[s] += c
        reduced = {s: c for s, c in reduced.items() if c}
        if not reduced:
            continue
        p = min(reduced, key=lambda s: (len(uses[s]), reduced[s] not in (1, -1), -s))
        cp = reduced.pop(p)
        expression = {s: -c / cp for s, c in reduced.items()}
        for q in uses.pop(p, ()):
            row = pivots[q]
            coefficient = row.pop(p)
            for s, c in expression.items():
                value = row.get(s, 0) + coefficient * c
                if value:
                    row[s] = value
                    uses[s].add(q)
                elif s in row:
                    del row[s]
                    uses[s].discard(q)
        pivots[p] = expression
        for s in expression:
            uses[s].add(p)
    free = [s for s in range(count) if s not in pivots]
    return free, pivots


def _adjugate(M):
    r"""
    Return the adjugate of the `2 \times 2` matrix ``M``.

    EXAMPLES::

        sage: from hilbert_modular_forms.shimura_curve import _adjugate
        sage: _adjugate(matrix(ZZ, 2, 2, [1, 2, 3, 4]))
        [ 4 -2]
        [-3  1]
    """
    return matrix(M.base_ring(), 2, 2, [M[1, 1], -M[0, 1], -M[1, 0], M[0, 0]])


def _saturated(basis, saturate=True):
    r"""
    Return an LLL-reduced basis of the saturation of the row space of the
    rational matrix ``basis``, as a rational matrix.

    With ``saturate=False``, or over a number field, return the echelon basis
    of the row space instead. This is used in weights other than parallel
    weight 2, where the coordinates do not come from a lattice that the
    Hecke operators preserve, and the saturation of large matrices with
    large entries is slow.

    EXAMPLES::

        sage: from hilbert_modular_forms.shimura_curve import _saturated
        sage: _saturated(matrix(QQ, [[2, 4, 0], [1/3, 1/3, 1/3]]))
        [ 0 -1  1]
        [ 1  1  1]
        sage: _saturated(matrix(QQ, [[2, 4, 0], [1/3, 1/3, 1/3]]), False)
        [ 1  0  2]
        [ 0  1 -1]
        sage: K.<a> = QuadraticField(5)
        sage: _saturated(matrix(K, [[2, 2*a], [1, a]]))
        [1 a]
    """
    if not saturate or (basis.base_ring() is not QQ and basis.base_ring() is not ZZ):
        return basis.row_space().basis_matrix()
    if basis.nrows():
        basis = (basis.denominator() * basis).change_ring(ZZ).saturation().LLL()
    return basis.change_ring(QQ)


class ShimuraCurveComponent(SageObject):
    r"""
    One of the curves `\Gamma(1)_\mathfrak b(\mathfrak N) \backslash
    \mathcal H` of a Shimura curve, with the homology of its group.

    Let `\mathfrak b` be an ideal of `\ZZ_F`, `J_\mathfrak b` a right ideal of
    the maximal order `\mathcal O` of reduced norm `\mathfrak b`, and
    `\mathcal O_\mathfrak b` its left order. The homology of the curve is the
    part of `H_1(\Gamma_\mathfrak b, \QQ[X])`, for the group
    `\Gamma_\mathfrak b = \mathcal O_\mathfrak b^1/\{\pm 1\}` and `X =
    \mathbf P^1(\ZZ_F/\mathfrak N)`, that is fixed by the conjugations by the
    elements `\lambda_\varepsilon \in \mathcal O_\mathfrak b` of reduced norm
    `\varepsilon`, for the totally positive units `\varepsilon` of `\ZZ_F`.
    Each `\lambda_\varepsilon` normalizes `\Gamma_\mathfrak b`, and the
    conjugation by `\lambda_\varepsilon` only depends on the class of
    `\varepsilon` modulo the squares of units, on the homology.

    In a weight `k` other than parallel weight 2, the coefficients `\QQ[X]`
    become `\QQ[X] \otimes W_k`, where `W_k` is the representation of
    :class:`~hilbert_modular_forms.weight.WeightRepresentation`, and
    each symbol carries a vector of `W_k`.

    The components of a Shimura curve are made by
    :meth:`ShimuraCurveHomology.components`; this class is not meant to be
    called directly.

    INPUT:

    - ``curve`` -- the :class:`ShimuraCurveHomology` of the Shimura curve
    - ``index`` -- the number of the component, from 0
    - ``b`` -- the ideal `\mathfrak b`, which is `(1)` for the component of
      the trivial class, and otherwise a prime ideal whose prime number
      divides neither the norm of the level nor that of the discriminant
    - ``J`` -- the right ideal `J_\mathfrak b`

    EXAMPLES:

    Over `\QQ(\sqrt 3)`, of narrow class number 2, the algebra ramified at
    the second real place and at the prime above 3 gives two curves. The
    second one belongs to the prime `(1 + \sqrt 3)` above 2, which has no
    totally positive generator::

        sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 3)
        sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
        sage: C = H.components()[1]; C
        Component of the homology of the Shimura curve of level Fractional ideal (2*a - 1) of Quaternion Algebra (-a, -1) with base ring Number Field in a with defining polynomial x^2 - 3 for the narrow class of Fractional ideal (a + 1)
    """
    def __init__(self, curve, index, b, J):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5).components()[0]
            sage: C.order() is C.ideal().left_order(), C.group() is ShimuraCurveHomology(B, 5).group()
            (True, True)
        """
        from hilbert_modular_forms.fuchsian_group import ArithmeticFuchsianGroup
        self._curve = curve
        self._index = index
        self._narrow_class_ideal = b
        self._ideal = J
        self._order = curve._maximal_order if b.is_one() else J.left_order()
        self._group = ArithmeticFuchsianGroup(self._order, curve._center)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).components()[0]
            Component of the homology of the Shimura curve of level Fractional ideal (5) of Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1 for the narrow class of Fractional ideal (1)
        """
        curve = self._curve
        return (f"Component of the homology of the Shimura curve of level {curve.level()} "
                f"of {curve.algebra()} for the narrow class of {self._narrow_class_ideal}")

    def narrow_class_ideal(self):
        r"""
        Return the ideal `\mathfrak b` of `\ZZ_F` whose narrow class gives
        ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).components()[0].narrow_class_ideal()
            Fractional ideal (1)
        """
        return self._narrow_class_ideal

    def ideal(self):
        r"""
        Return the right ideal `J_\mathfrak b` of the maximal order, of
        reduced norm `\mathfrak b`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: [C.ideal().norm() for C in H.components()]
            [Fractional ideal (1), Fractional ideal (a + 1)]
        """
        return self._ideal

    def order(self):
        r"""
        Return the left order `\mathcal O_\mathfrak b` of `J_\mathfrak b`, a
        maximal order.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: [C.order().is_maximal() for C in H.components()]
            [True, True]
        """
        return self._order

    def group(self):
        r"""
        Return the group `\Gamma_\mathfrak b = \mathcal O_\mathfrak b^1/\{\pm
        1\}`.

        EXAMPLES:

        The two groups have the same coarea::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: [C.group().coarea() for C in H.components()]
            [1/3, 1/3]
        """
        return self._group

    def level(self):
        r"""
        Return the level `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).components()[0].level()
            Fractional ideal (5)
        """
        return self._curve.level()

    def algebra(self):
        r"""
        Return the quaternion algebra.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).components()[0].algebra() is B
            True
        """
        return self._curve.algebra()

    @cached_method
    def _generator_permutations(self):
        r"""
        Return, for each generator `g` of `\Gamma_\mathfrak b`, the
        permutations of `X` given by `g` and by `g^{-1}`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: perms = ShimuraCurveHomology(B, 5).components()[0]._generator_permutations()
            sage: all(sorted(p) == list(range(6)) and all(q[p] == range(6)) for p, q in perms)
            True
        """
        G = self._group
        R = G._arithmetic
        phi = self._curve._splitting()
        result = []
        for g in G._presentation_data()[0]:
            perm = self._curve._images(phi(R.element(g)))
            inverse = np.empty_like(perm)
            inverse[perm] = np.arange(len(perm))
            result.append((perm, inverse))
        return result

    @cached_method
    def _generator_actions(self):
        r"""
        Return, for each generator `g` of `\Gamma_\mathfrak b`, the matrices
        `\rho(g)` and `\rho(\bar g)` of `g` and `\bar g = g^{-1}` on the
        representation `W_k` of the weight.

        EXAMPLES:

        Over `\QQ` in weight 4, `W_k` has dimension 3, and `\rho(\bar g)` is the
        inverse of `\rho(g)`::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5, 4).components()[0]
            sage: all(r.dimensions() == (3, 3) and r * s == 1 for r, s in C._generator_actions())
            True
        """
        G = self._group
        R = G._arithmetic
        rho = self._curve._rho
        result = []
        for g in G._presentation_data()[0]:
            # g has reduced norm 1, so rho(conj(g)) = rho(g)^(-1)
            r = rho(R.element(g))
            s = ~r
            s.set_immutable()
            result.append((r, s))
        return result

    def _expand(self, word, start):
        r"""
        Return the symbols of `(y, w)`, for the word ``w`` and all the points
        `y` of the array ``start`` at once.

        OUTPUT: a list of pairs ``(symbols, sign)``: the array of the numbers
        of the symbols, one for each entry of ``start``, and `\pm 1`. The
        symbol `(y, g_i)` has the number `i \cdot \#X + y`.

        EXAMPLES:

        At level 1 there is one point, and `(0, g_1 g_2^{-1}) = (0, g_1) - (0,
        g_2)`::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B).components()[0]
            sage: [(list(s), e) for s, e in C._expand([1, -2], np.zeros(1, dtype=int))]
            [([1], -1), ([0], 1)]
        """
        d = self._curve._projective_line.cardinality()
        perms = self._generator_permutations()
        current = start
        terms = []
        for letter in reversed(word):
            i = abs(letter) - 1
            perm, inverse = perms[i]
            if letter > 0:
                terms.append((i * d + current, 1))
                current = perm[current]
            else:
                current = inverse[current]
                terms.append((i * d + current, -1))
        return terms

    def _expand_with_weight(self, word, start):
        r"""
        Return the symbols of `(y \otimes v, w)`, for the word ``w``, all the
        points `y` of the array ``start`` at once and all `v \in W_k`.

        A generator `g` moves the point `y` to `gy` and the vector `v` to
        `g \cdot v = v\rho(\bar g)`, so that `(y \otimes v, \gamma\delta) =
        (y \otimes v, \delta) + (\delta y \otimes \delta \cdot v, \gamma)`
        and `(y \otimes v, \gamma^{-1}) = -(\gamma^{-1} y \otimes \gamma^{-1}
        \cdot v, \gamma)`.

        OUTPUT: a list of triples ``(symbols, sign, M)``: the array of the
        numbers `i \cdot \#X + z` of the symbols `(z, g_i)`, one for each entry
        of ``start``, the sign `\pm 1`, and a matrix `M`: the term is `\pm(z
        \otimes vM, g_i)`.

        EXAMPLES:

        At level 1, `(0 \otimes v, g_1 g_2^{-1}) = -(0 \otimes v\rho(g_2),
        g_2) + (0 \otimes v\rho(g_2), g_1)`::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 1, 4).components()[0]
            sage: terms = C._expand_with_weight([1, -2], np.zeros(1, dtype=int))
            sage: [(list(s), e) for s, e, _ in terms]
            [([1], -1), ([0], 1)]
            sage: terms[0][2] == terms[1][2] == C._generator_actions()[1][0]
            True
        """
        d = self._curve._projective_line.cardinality()
        perms = self._generator_permutations()
        actions = self._generator_actions()
        M = self._curve._identity_of_weight()
        current = start
        terms = []
        for letter in reversed(word):
            i = abs(letter) - 1
            perm, inverse = perms[i]
            rho, rho_bar = actions[i]
            if letter > 0:
                terms.append((i * d + current, 1, M))
                current = perm[current]
                M = M * rho_bar
            else:
                current = inverse[current]
                M = M * rho
                terms.append((i * d + current, -1, M))
        return terms

    @cached_method
    def _quotient(self):
        r"""
        Return the basis of the quotient of the symbols by the relations.

        OUTPUT: a triple ``(free, column, pivots)``: the list of the numbers
        of the free symbols, the dictionary of their positions, and the
        dictionary that writes the other symbols in the free ones

        EXAMPLES:

        At level 1 the quotient is `\Gamma^{ab} \otimes \QQ`, which is zero
        for a group of genus 0::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B).components()[0]._quotient()[0]
            []

        In weight `k` the symbols are the `(x \otimes e_t, g_i)` for a basis
        `e_t` of `W_k`, with the number `(i \cdot \#X + x) \dim W_k + t`. Over
        `\QQ` in weight 4 at level 1, the quotient has dimension 5::

            sage: len(ShimuraCurveHomology(B, 1, 4).components()[0]._quotient()[0])
            5
        """
        d = self._curve._projective_line.cardinality()
        relators = self._group._presentation_data()[2]
        m = len(self._group._presentation_data()[0])
        start = np.arange(d)
        relations = []
        if self._curve._weighted:
            K = self._curve.base_ring()
            r = self._curve.weight_representation().dimension()
            for word in sorted(relators, key=len):
                terms = [(symbols, sign, [list(row) for row in M.rows()])
                         for symbols, sign, M in self._expand_with_weight(word, start)]
                for x in range(d):
                    for t in range(r):
                        relation = defaultdict(K)
                        for symbols, sign, rows in terms:
                            base = int(symbols[x]) * r
                            for u, c in enumerate(rows[t]):
                                if c:
                                    relation[base + u] += sign * c
                        relations.append(relation)
            free, pivots = _eliminate(relations, m * d * r, K)
        else:
            for word in sorted(relators, key=len):
                terms = self._expand(word, start)
                for x in range(d):
                    relation = defaultdict(int)
                    for symbols, sign in terms:
                        relation[int(symbols[x])] += sign
                    relations.append(relation)
            free, pivots = _eliminate(relations, m * d)
        column = {s: t for t, s in enumerate(free)}
        return free, column, pivots

    @cached_method
    def _projection(self):
        r"""
        Return the matrix of the projection of all the symbols onto the free
        symbols, as an integer SciPy sparse matrix, and its denominator.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7])
            sage: P, denominator = ShimuraCurveHomology(B).components()[0]._projection()
            sage: P.shape, denominator
            ((7, 2), 1)
        """
        from scipy.sparse import csr_matrix
        free, column, pivots = self._quotient()
        d = self._curve._projective_line.cardinality()
        m = len(self._group._presentation_data()[0])
        denominator = lcm([QQ(c).denominator() for row in pivots.values()
                           for c in row.values()] + [1])
        rows, cols, data = [], [], []
        for s in range(m * d):
            if s in column:
                rows.append(s)
                cols.append(column[s])
                data.append(int(denominator))
            else:
                for t, c in pivots[s].items():
                    rows.append(s)
                    cols.append(column[t])
                    data.append(int(c * denominator))
        P = csr_matrix((np.array(data, dtype=np.int64), (rows, cols)),
                       shape=(m * d, len(free)))
        return P, ZZ(denominator)

    @cached_method
    def _projection_with_weight(self, dense=False):
        r"""
        Return the matrix of the projection of all the symbols onto the free
        symbols in weight `k`, as a sparse matrix over the field of `W_k`, or
        as a dense one with ``dense=True``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 1, 4).components()[0]
            sage: P = C._projection_with_weight()
            sage: P.dimensions(), P.is_sparse(), C._projection_with_weight(True) == P
            ((15, 5), True, True)
        """
        if dense:
            P = self._projection_with_weight().dense_matrix()
            P.set_immutable()
            return P
        free, column, pivots = self._quotient()
        d = self._curve._projective_line.cardinality()
        m = len(self._group._presentation_data()[0])
        r = self._curve.weight_representation().dimension()
        entries = {}
        for s in range(m * d * r):
            if s in column:
                entries[s, column[s]] = 1
            else:
                for t, c in pivots[s].items():
                    entries[s, column[t]] = c
        P = matrix(self._curve.base_ring(), m * d * r, len(free), entries, sparse=True)
        P.set_immutable()
        return P

    @cached_method
    def _homology_basis(self):
        r"""
        Return the matrix whose rows are a basis of the homology of
        `\Gamma_\mathfrak b`, in the coordinates of the free symbols.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7])
            sage: ShimuraCurveHomology(B).components()[0]._homology_basis().nrows()
            2

        In weight `k` the boundary is `\partial(x \otimes v, g) = [gx \otimes
        v\rho(\bar g)] - [x \otimes v]`. Over `\QQ` with the discriminant 6 at
        level 1, the group has signature `(0; 2, 2, 3, 3)`, so there is one
        form of weight 4, and the homology has dimension 2::

            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 1, 4).components()[0]._homology_basis().nrows()
            2
        """
        free, column, pivots = self._quotient()
        d = self._curve._projective_line.cardinality()
        perms = self._generator_permutations()
        if self._curve._weighted:
            K = self._curve.base_ring()
            r = self._curve.weight_representation().dimension()
            actions = self._generator_actions()
            entries = defaultdict(K)
            for row, s in enumerate(free):
                q, t = divmod(s, r)
                i, x = divmod(q, d)
                y = int(perms[i][0][x])
                for u, c in enumerate(actions[i][1].row(t)):
                    if c:
                        entries[row, y * r + u] += c
                entries[row, x * r + t] -= 1
            boundary = matrix(K, len(free), d * r, {key: c for key, c in entries.items() if c},
                              sparse=True)
            return boundary.left_kernel().basis_matrix().dense_matrix()
        boundary = matrix(QQ, len(free), d, sparse=True)
        for t, s in enumerate(free):
            i, x = divmod(s, d)
            boundary[t, int(perms[i][0][x])] += 1
            boundary[t, x] -= 1
        return _saturated(boundary.left_kernel().basis_matrix().dense_matrix())

    def _free_map(self, terms, target):
        r"""
        Return the matrix, on the free symbols, of a map from the chains of
        ``self`` to those of ``target``, acting on row vectors.

        INPUT:

        - ``terms`` -- a list with one entry for each generator `g_i` of the
          group of ``self``: the list of the pairs ``(images, word)`` such that
          the map sends `(x, g_i)` to the sum of the `(\mathrm{images}[x],
          \mathrm{word})` over the pairs with `\mathrm{images}[x] \ne -1`;
          the words are in the generators of the group of ``target``
        - ``target`` -- a component of the same Shimura curve

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5).components()[0]
            sage: m = len(C.group().generators())
            sage: M = C._free_map([[(np.arange(6), [i + 1])] for i in range(m)], C)
            sage: M.dimensions(), M == 1
            ((7, 7), True)
        """
        if self._curve._weighted:
            return self._free_map_with_weight(terms, target)
        from scipy.sparse import csr_matrix
        free, column, pivots = self._quotient()
        target_free = target._quotient()[0]
        d = self._curve._projective_line.cardinality()
        m = len(target._group._presentation_data()[0])
        rows, cols, data = [], [], []
        by_generator = defaultdict(list)
        for t, s in enumerate(free):
            i, x = divmod(s, d)
            by_generator[i].append((t, x))
        for i, entries in by_generator.items():
            positions = np.array([t for t, _ in entries], dtype=np.int64)
            points = np.array([x for _, x in entries], dtype=np.int64)
            for images, word in terms[i]:
                targets = images[points]
                keep = targets >= 0
                if not keep.any():
                    continue
                kept = positions[keep]
                for symbols, sign in target._expand(word, targets[keep]):
                    rows.append(kept)
                    cols.append(symbols)
                    data.append(np.full(len(kept), sign, dtype=np.int64))
        on_free = matrix(QQ, len(free), len(target_free), sparse=True)
        if not data:
            return on_free
        raw = csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(len(free), m * d))
        P, denominator = target._projection()
        image = (raw @ P).tocoo()
        for r, c, v in zip(image.row, image.col, image.data):
            if v:
                on_free[int(r), int(c)] += QQ((int(v), denominator))
        return on_free

    def _free_map_with_weight(self, terms, target, basis=None):
        r"""
        Return the matrix, on the free symbols, of a map from the chains of
        ``self`` to those of ``target`` in weight `k`, acting on row vectors.

        With ``basis``, return ``basis`` times this matrix; the product is
        computed in the order that keeps the matrices small.

        INPUT:

        - ``terms`` -- a list with one entry for each generator `g_i` of the
          group of ``self``: the list of the triples ``(images, word, A)``
          such that the map sends `(x \otimes v, g_i)` to the sum of the
          `(\mathrm{images}[x] \otimes vA, \mathrm{word})` over the triples
          with `\mathrm{images}[x] \ne -1`; the words are in the generators
          of the group of ``target``, and `A` is a square matrix of the size
          of `W_k`
        - ``target`` -- a component of the same Shimura curve
        - ``basis`` -- (optional) a matrix with one column for each free
          symbol of ``self``

        EXAMPLES:

        The identity::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5, 4)
            sage: C = H.components()[0]
            sage: m = len(C.group().generators())
            sage: one = H._identity_of_weight()
            sage: terms = [[(np.arange(6), [i + 1], one)] for i in range(m)]
            sage: M = C._free_map_with_weight(terms, C)
            sage: M == 1, C._free_map_with_weight(terms, C, 2 * M) == 2
            (True, True)
        """
        free = self._quotient()[0]
        d = self._curve._projective_line.cardinality()
        r = self._curve.weight_representation().dimension()
        K = self._curve.base_ring()
        m = len(target._group._presentation_data()[0])
        # the free symbols (row, t) of each generator i and point x
        by_generator = defaultdict(lambda: defaultdict(list))
        for row, s in enumerate(free):
            q, t = divmod(s, r)
            i, x = divmod(q, d)
            by_generator[i][x].append((row, t))
        images_of_rows = [{} for _ in free]
        for i, groups in by_generator.items():
            xs = list(groups)
            points = np.array(xs, dtype=np.int64)
            for images, word, A in terms[i]:
                targets = images[points]
                keep = np.flatnonzero(targets >= 0)
                if not len(keep):
                    continue
                for symbols, sign, M in target._expand_with_weight(word, targets[keep]):
                    rows = [[(u, c if sign > 0 else -c) for u, c in enumerate(row) if c]
                            for row in (A * M).rows()]
                    for position, index in enumerate(keep):
                        base = int(symbols[position]) * r
                        for row, t in groups[xs[index]]:
                            image = images_of_rows[row]
                            for u, c in rows[t]:
                                column = base + u
                                image[column] = image.get(column, 0) + c
        columns = m * d * r
        if K is QQ and len(free) * columns <= _DENSE_ENTRIES:
            flat = [0] * (len(free) * columns)
            for row, image in enumerate(images_of_rows):
                offset = row * columns
                for column, c in image.items():
                    flat[offset + column] = c
            raw = matrix(K, len(free), columns, flat)
            if basis is not None:
                raw = basis * raw
            return raw * target._projection_with_weight(True)
        entries = {(row, column): c for row, image in enumerate(images_of_rows)
                   for column, c in image.items() if c}
        raw = matrix(K, len(free), columns, entries, sparse=True)
        image = raw * target._projection_with_weight()
        return image if basis is None else basis * image

    @cached_method
    def _unit_elements(self):
        r"""
        Return elements `\lambda_\varepsilon` of `\mathcal O_\mathfrak b` of
        reduced norm `\varepsilon`, for units `\varepsilon` whose classes form
        a basis of the totally positive units modulo the squares of units.

        EXAMPLES:

        Over `\QQ(\sqrt 3)` the fundamental unit `2 + \sqrt 3` is totally
        positive, and it is not a square::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: [[u.reduced_norm() for u in C._unit_elements()] for C in H.components()]
            [[a + 2], [a + 2]]
            sage: Q = NumberField(x - 1, 'b')
            sage: ShimuraCurveHomology(indefinite_quaternion_algebra(Q, [2, 3])).components()[0]._unit_elements()
            ()
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        etas = TotallyRealFieldData(self._group.base_field()).totally_positive_units_mod_squares()
        G = self._group
        R = G._arithmetic
        rank = len(etas).bit_length() - 1
        return tuple(R.element(G._element_of_norm(G._balanced_generator(etas[2 ** k])))
                     for k in range(rank))

    @cached_method
    def _invariant_basis(self):
        r"""
        Return the matrix whose rows are a basis of the part of the homology
        of `\Gamma_\mathfrak b` that is fixed by the conjugations by the
        elements of :meth:`_unit_elements`, in the basis of
        :meth:`_homology_basis`.

        It is the identity matrix when every totally positive unit is a
        square, for example when `h^+ = 1`.

        EXAMPLES:

        Over `\QQ(\sqrt 3)`, at the level `(2\sqrt 3 - 1)` of norm 11, the
        group `\Gamma_0(\mathfrak N)` of each curve has genus 3, and the curve
        itself has genus 2::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: [C._invariant_basis().dimensions() for C in H.components()]
            [(4, 6), (4, 6)]

        The conjugations are involutions on the homology, and they commute
        there. In weight `k` the fixed part is computed as the row space of
        `X + 1` for each of their matrices `X`, which is faster than a
        kernel when the entries are large. At the level `(1 + \sqrt 3)` of
        norm 2 in weight 4, the homology of each group has dimension 6 and
        its fixed part has dimension 2; the `+1` part has dimension 2, as
        the definite method gives for the forms of weight 4 and level
        `(\sqrt 3)(1 + \sqrt 3)` that are new at `(\sqrt 3)`::

            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), a + 1, 4)
            sage: [(C._homology_basis().nrows(), C._invariant_basis().nrows()) for C in H.components()]
            [(6, 2), (6, 2)]
            sage: H.plus_dimension()
            2
        """
        H = self._homology_basis()
        V = identity_matrix(self._curve.base_ring(), H.nrows())
        for unit in self._unit_elements():
            if not V.nrows():
                break
            terms = self._curve._single_terms(self._index, self._index, unit)
            C = _coordinates(H, self._image(terms, self, H), self._homology_pivots())
            if self._curve._weighted:
                # the conjugations are commuting involutions on the homology
                V = _fixed_part(V, C)
                continue
            fixed = (C - 1).left_kernel()
            V = V.row_space().intersection(fixed).basis_matrix()
        if self._curve._weighted:
            # a reduced echelon form already
            V.set_immutable()
            return V
        return _saturated(V)

    def _image(self, terms, target, basis):
        r"""
        Return ``basis`` times the matrix of :meth:`_free_map`.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: for k in [2, 4]:
            ....:     H = ShimuraCurveHomology(B, 5, k)
            ....:     C = H.components()[0]
            ....:     m = len(C.group().generators())
            ....:     one = (H._identity_of_weight(),) if k > 2 else ()
            ....:     terms = [[(np.arange(6), [i + 1]) + one] for i in range(m)]
            ....:     print(C._image(terms, C, C._basis()) == C._basis())
            True
            True
        """
        if self._curve._weighted:
            return self._free_map_with_weight(terms, target, basis)
        return basis * self._free_map(terms, target)

    @cached_method
    def _homology_pivots(self):
        r"""
        Return the pivots of :meth:`_homology_basis` in weights other than
        parallel weight 2, where it is a reduced echelon form, and ``None``
        in parallel weight 2.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 1, 4).components()[0]
            sage: C._homology_pivots()
            (0, 1)
            sage: ShimuraCurveHomology(B).components()[0]._homology_pivots() is None
            True
        """
        if not self._curve._weighted:
            return None
        return tuple(self._homology_basis().pivots())

    @cached_method
    def _basis_pivots(self):
        r"""
        Return columns where :meth:`_basis` is the identity matrix in weights
        other than parallel weight 2, and ``None`` in parallel weight 2.

        Both :meth:`_homology_basis` and :meth:`_invariant_basis` are then
        reduced echelon forms, so the columns are the pivots of the first at
        the positions of the pivots of the second.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5, 4).components()[0]
            sage: p = C._basis_pivots()
            sage: C._basis().matrix_from_columns(p) == 1
            True
        """
        pivots = self._homology_pivots()
        if pivots is None:
            return None
        return tuple(pivots[j] for j in self._invariant_basis().pivots())

    @cached_method
    def _basis(self):
        r"""
        Return the matrix whose rows are the basis of the homology of
        ``self``, in the coordinates of the free symbols.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5).components()[0]
            sage: C._basis() == C._homology_basis()
            True
        """
        return self._invariant_basis() * self._homology_basis()

    def dimension(self):
        r"""
        Return the dimension of the homology of ``self``: twice the genus of
        the curve.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: [C.dimension() for C in H.components()]
            [4, 4]
        """
        return self._invariant_basis().nrows()

    def _operator(self, terms, target=None):
        r"""
        Return the matrix of a map from the homology of ``self`` to that of
        ``target``, in the bases of :meth:`_basis`, acting on row vectors.

        INPUT:

        - ``terms`` -- the terms of the map, as for :meth:`_free_map`
        - ``target`` -- (default: ``self``) a component of the same Shimura
          curve

        EXAMPLES:

        The identity::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: C = ShimuraCurveHomology(B, 5).components()[0]
            sage: m = len(C.group().generators())
            sage: C._operator([[(np.arange(6), [i + 1])] for i in range(m)]) == 1
            True
        """
        if target is None:
            target = self
        source_basis = self._basis()
        target_basis = target._basis()
        if not source_basis.nrows() or not target_basis.nrows():
            return matrix(self._curve.base_ring(), source_basis.nrows(), target_basis.nrows())
        image = self._image(terms, target, source_basis)
        return _coordinates(target_basis, image, target._basis_pivots())


class ShimuraCurveHomology(UniqueRepresentation, SageObject):
    r"""
    The homology `H_1(X_0^D(\mathfrak N), \QQ)` of the Shimura curve
    `X_0^D(\mathfrak N)`, with its Hecke operators and complex conjugation;
    in a weight `k` other than parallel weight 2, the homology with
    coefficients in the representation `W_k` of
    :class:`~hilbert_modular_forms.weight.WeightRepresentation`.

    The curve is the disjoint union of the curves of :meth:`components`, one
    for each narrow ideal class of the field. The homology is the direct sum
    of theirs, and the operators are block matrices.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real field, split at the
      first real place and ramified at the others (see
      :func:`~hilbert_modular_forms.quaternion.indefinite_quaternion_algebra`),
      and a division algebra
    - ``N`` -- (default: 1) the level, a nonzero integral ideal coprime to the
      discriminant of ``B``, or a generator of it
    - ``k`` -- (default: 2) the weight: an even integer `\geq 2` (parallel
      weight), or a list with one even integer `k_i \geq 2` for each real
      place, in the order of ``F.real_embeddings()``
    - ``center`` -- (optional) the center of the fundamental domains, as for
      :class:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup`

    EXAMPLES:

    Over `\QQ`, the algebra of discriminant 6 at level 1 in weight 4: the
    group has signature `(0; 2, 2, 3, 3)`, so there is one form of weight 4.
    It is the newform of level 6 and weight 4, `q - 2q^2 - 3q^3 + 4q^4 + 6q^5
    + \cdots - 16q^7 + \cdots + 12q^{11}`; at 2 and 3 the Hecke operators are
    `U_2` and `U_3`::

        sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: B6 = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
        sage: H = ShimuraCurveHomology(B6, 1, 4)
        sage: H.dimension(), H.plus_dimension()
        (2, 1)
        sage: [H.hecke_matrix_plus(p)[0, 0] for p in [2, 3, 5, 7, 11]]
        [-2, -3, 6, -16, 12]

    The example of Greenberg and Voight, the cubic field of discriminant 1101
    at level 1: the curve has genus 1, and the Hecke eigenvalues are those
    of the elliptic curve of their Table 7.2::

        sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
        sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
        sage: H.dimension(), H.plus_dimension()  # long time
        (2, 1)
        sage: [H.hecke_matrix_plus(p)[0, 0] for p in [w - 2, w - 3, w - 1, w^2 + w - 7]]  # long time
        [0, -3, -1, -3]

    In weight `(k, 2, \ldots, 2)`, with `k` at the split place, the
    dimension is twice the number of forms of weight `k` on the curve. For
    a group of signature `(g; e_1, \ldots, e_t)` and `k \geq 4`, the
    Riemann--Roch theorem gives `(k - 1)(g - 1) + \sum_i \lfloor k(e_i -
    1)/(2e_i) \rfloor` of them. Over the cubic field of discriminant 49,
    the group is the triangle group of signature `(0; 2, 3, 7)`, and the
    first form has weight `(12, 2, 2)`::

        sage: K.<v> = NumberField(x^3 - x^2 - 2*x + 1)
        sage: BK = indefinite_quaternion_algebra(K)
        sage: ShimuraCurveHomology(BK).group().signature()
        (0, (2, 3, 7))
        sage: [ShimuraCurveHomology(BK, 1, [k, 2, 2]).dimension() for k in [4, 6, 8, 10, 12]]
        [0, 0, 0, 0, 2]

    Over the field of discriminant 2057, of narrow class number 2, the curve
    of the trivial class is the quotient by Voight's group of signature `(1;
    2^5, 3^2)`, so it has 7 forms of weight 4, and so has the other curve::

        sage: M.<u> = NumberField(x^3 - 11*x - 11)
        sage: BM = indefinite_quaternion_algebra(M)
        sage: [C.dimension() for C in ShimuraCurveHomology(BM, 1, [4, 2, 2]).components()]  # long time
        [14, 14]

    TESTS:

    The three examples of Greenberg and Voight, Tables 7.2, 7.3 and 7.4. For
    the tables that give the primes by their norm, one prime of each norm
    is used::

        sage: from hilbert_modular_forms.tests.known_values import GREENBERG_VOIGHT_TABLES
        sage: for d, (f, kind, rows) in sorted(GREENBERG_VOIGHT_TABLES.items()):  # long time
        ....:     F = NumberField(QQ['x'](f), 'w')
        ....:     H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
        ....:     ok = True
        ....:     for p, c in rows:
        ....:         if kind == 'generator':
        ....:             P = F.ideal(F(p))
        ....:         else:
        ....:             P = next(P for P in F.primes_of_bounded_norm(p) if P.norm() == p)
        ....:         ok = ok and H.hecke_matrix_plus(P).charpoly().list()[::-1] == list(c)
        ....:     print(d, H.plus_dimension(), len(rows), ok)
        961 2 6 True
        1101 1 12 True
        1369 1 9 True

    Two examples over fields of narrow class number 2: Table 1 of Voight,
    over the field of discriminant 2057 at level 1, and Example 9.4 of
    Dembele and Voight, over the field of discriminant 257 at level
    `(w)^2`. That table gives the primes by their norm; at the prime `(w)`
    of norm 3, which divides the level, it gives the Atkin--Lehner sign, and
    the eigenvalue of `U_{(w)}` is 0::

        sage: from hilbert_modular_forms.tests.known_values import VOIGHT_TABLE_1, DEMBELE_VOIGHT_EXAMPLE_9_4
        sage: R.<t> = QQ[]
        sage: f, rows = VOIGHT_TABLE_1
        sage: F = NumberField(QQ['x'](f), 'w')
        sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
        sage: all(H.hecke_matrix_plus(F.ideal(F(p))).charpoly(t) == (t - a) * (t - b)  # long time
        ....:     for p, n, a, b in rows)
        True
        sage: f, level, rows = DEMBELE_VOIGHT_EXAMPLE_9_4
        sage: K = NumberField(QQ['x'](f), 'w')
        sage: N = K.ideal([K(g) for g in level])
        sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(K), N)
        sage: expected = {}
        sage: for n, a, b in rows:
        ....:     expected.setdefault(n, []).append((t - a) * (t - b))
        sage: def found(n):
        ....:     primes = [P for P in K.primes_of_bounded_norm(n) if P.norm() == n]
        ....:     return sorted((H.atkin_lehner_matrix_plus(P) if P.divides(N)
        ....:                    else H.hecke_matrix_plus(P)).charpoly(t) for P in primes)
        sage: all(found(n) == sorted(expected[n]) for n in expected)  # long time
        True
        sage: H.hecke_matrix_plus(K.gen()) == 0  # long time
        True
    """
    @staticmethod
    def __classcall__(cls, B, N=1, k=2, center=None):
        r"""
        Normalize the input, so that equal input gives the same object.

        TESTS::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5) is ShimuraCurveHomology(B, -5)
            True
            sage: ShimuraCurveHomology(B, 5, 4) is ShimuraCurveHomology(B, 5, [4])
            True
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        from hilbert_modular_forms.weight import weight_tuple
        N = TotallyRealFieldData(B.base_ring()).normalized_ideal(N)
        k = weight_tuple(B.base_ring(), k)
        if center is not None:
            center = (float(center[0]), float(center[1]))
        return super().__classcall__(cls, B, N, k, center)

    def __init__(self, B, N, k, center):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 6)
            Traceback (most recent call last):
            ...
            ValueError: the level must be coprime to the discriminant
            sage: ShimuraCurveHomology(QuaternionAlgebra(NumberField(x - 1, 'a'), 1, 1), 1)
            Traceback (most recent call last):
            ...
            ValueError: the quaternion algebra must be a division algebra
            sage: ShimuraCurveHomology(B, 5, 3)
            Traceback (most recent call last):
            ...
            NotImplementedError: only even weights are available so far
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        from hilbert_modular_forms.fuchsian_group import ArithmeticFuchsianGroup
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        from hilbert_modular_forms.quaternion import maximal_order
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if not N.is_coprime(B.discriminant()):
            raise ValueError("the level must be coprime to the discriminant")
        if any(c.is_square() for c in B.invariants()):
            # split; PARI cannot compute a maximal order of such a presentation
            raise ValueError("the quaternion algebra must be a division algebra")
        if any(t % 2 for t in k):
            raise NotImplementedError("only even weights are available so far")
        self._algebra = B
        self._level = N
        self._weight = k
        self._weighted = max(k) > 2
        self._center = center
        self._field_data = TotallyRealFieldData(B.base_ring())
        self._maximal_order = maximal_order(B)
        self._group = ArithmeticFuchsianGroup(self._maximal_order, center)
        self._projective_line = ProjectiveLineNF(N)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)
            Homology of the Shimura curve of level Fractional ideal (5) of Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1
            sage: ShimuraCurveHomology(B, 5, 4)
            Homology in weight 4 of the Shimura curve of level Fractional ideal (5) of Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1
        """
        if self._weighted:
            k = self._weight
            weight = k[0] if len(set(k)) == 1 else k
            return (f"Homology in weight {weight} of the Shimura curve of level "
                    f"{self._level} of {self._algebra}")
        return f"Homology of the Shimura curve of level {self._level} of {self._algebra}"

    def weight(self):
        r"""
        Return the weight, as a tuple with one entry for each real place; the
        first place is the split one.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).weight(), ShimuraCurveHomology(B, 5, 6).weight()
            ((2,), (6,))
        """
        return self._weight

    @cached_method
    def weight_representation(self):
        r"""
        Return the representation `W_k` of `B^\times` that carries the weight
        (see :class:`~hilbert_modular_forms.weight.WeightRepresentation`).

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, with the algebra split at the first real place,
        the weight `(4, 2)` gives the representation `\mathrm{Sym}^2` at the
        split place, twisted by the norm at the other place::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = indefinite_quaternion_algebra(F, [F.ideal(2)])
            sage: ShimuraCurveHomology(B, 1, [4, 2]).weight_representation()
            Weight representation of weight (4, 2) and dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
        """
        from hilbert_modular_forms.weight import WeightRepresentation
        return WeightRepresentation(self._algebra, self._weight)

    def base_ring(self):
        r"""
        Return the field over which the homology is computed: `\QQ` in
        parallel weight, and otherwise the field of definition of `W_k` (see
        :meth:`~hilbert_modular_forms.weight.WeightRepresentation.base_ring`).

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = indefinite_quaternion_algebra(F, [F.ideal(2)])
            sage: ShimuraCurveHomology(B, 1, 4).base_ring(), ShimuraCurveHomology(B, 1, [2, 4]).base_ring() is F
            (Rational Field, True)
        """
        if self._weighted:
            return self.weight_representation().base_ring()
        return QQ

    @cached_method
    def _identity_of_weight(self):
        r"""
        Return the identity matrix of the size of `W_k`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5, 6)._identity_of_weight().dimensions()
            (5, 5)
        """
        W = self.weight_representation()
        one = identity_matrix(W.base_ring(), W.dimension())
        one.set_immutable()
        return one

    def _rho(self, x):
        r"""
        Return the matrix `\rho(x)` of a nonzero element ``x`` of the algebra
        on `W_k`, acting on the right on row vectors.

        EXAMPLES:

        An element of reduced norm 5 acts in weight 4 over `\QQ` with
        determinant `5^3`::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: i, j, k = B.gens()
            sage: (2 + j).reduced_norm(), ShimuraCurveHomology(B, 5, 4)._rho(2 + j).det()
            (5, 125)
        """
        return self.weight_representation().action(x)

    def group(self):
        r"""
        Return the group `\Gamma` of the maximal order: the group of the
        component of the trivial narrow class.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).group().signature()
            (0, (2, 2, 3, 3))
        """
        return self._group

    def level(self):
        r"""
        Return the level `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).level()
            Fractional ideal (5)
        """
        return self._level

    def algebra(self):
        r"""
        Return the quaternion algebra.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5).algebra() is B
            True
        """
        return self._algebra

    @cached_method
    def _classes(self):
        r"""
        Return the narrow ideal classes, as tuples of exponents (see
        :meth:`~hilbert_modular_forms.field.TotallyRealFieldData.narrow_class_log`),
        and the dictionary of their positions.

        The trivial class comes first.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))._classes()
            ([(0,), (1,)], {(0,): 0, (1,): 1})
        """
        cyc = self._field_data._narrow_class_group_invariants()
        classes = list(itertools.product(*[range(c) for c in cyc]))
        return classes, {c: i for i, c in enumerate(classes)}

    def _class_index(self, I):
        r"""
        Return the number of the component of the narrow class of the ideal
        ``I``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: H._class_index(2), H._class_index(a + 1)
            (0, 1)
        """
        return self._classes()[1][tuple(self._field_data.narrow_class_log(I))]

    @cached_method
    def _representatives(self):
        r"""
        Return the ideals `\mathfrak b` of the components: `(1)` for the
        trivial narrow class, and for each other class the prime ideal of
        smallest norm in it whose prime number divides neither the norm of
        the level nor that of the discriminant.

        These conditions keep the right ideals `J_\mathfrak b` and their
        left orders equal to `\mathcal O` at the primes of the level and of
        the discriminant.

        EXAMPLES:

        Over `\QQ(\sqrt 3)` the primes above 2 and 3 have no totally positive
        generator. At level 1 the prime above 2 is used. At level 2 it is
        skipped, and so is the prime above 3, which divides the
        discriminant; the prime `(2\sqrt 3 - 1)` of norm 11 is used::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: B = indefinite_quaternion_algebra(F, [F.ideal(a)])
            sage: ShimuraCurveHomology(B)._representatives()
            [Fractional ideal (1), Fractional ideal (a + 1)]
            sage: ShimuraCurveHomology(B, 2)._representatives()
            [Fractional ideal (1), Fractional ideal (2*a - 1)]
        """
        K = self._field_data
        F = self._algebra.base_ring()
        classes, index = self._classes()
        result = [None] * len(classes)
        result[0] = F.ideal(1)
        bad = ZZ(self._level.norm() * self._algebra.discriminant().norm())
        missing = len(classes) - 1
        bound = 50
        while missing:
            for P in F.primes_of_bounded_norm(bound):
                if bad % P.smallest_integer() == 0:
                    continue
                i = index[tuple(K.narrow_class_log(P))]
                if result[i] is None:
                    result[i] = K.normalized_ideal(P)
                    missing -= 1
            bound *= 2
        return result

    @cached_method
    def components(self):
        r"""
        Return the components of the Shimura curve, one for each narrow
        ideal class of the field, with the trivial class first.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: [C.narrow_class_ideal() for C in H.components()]
            [Fractional ideal (1), Fractional ideal (a + 1)]
            sage: [C.ideal().norm() == C.narrow_class_ideal() for C in H.components()]
            [True, True]
        """
        O = self._maximal_order
        result = []
        for i, b in enumerate(self._representatives()):
            if b.is_one():
                J = O.unit_ideal()
            else:
                unit = O.local_splitting(b).matrix_units()[0][0]
                J = O.right_ideal(list(b.gens()) + [unit])
            result.append(ShimuraCurveComponent(self, i, b, J))
        return tuple(result)

    def _target(self, i, I):
        r"""
        Return the number of the component of the class of `\mathfrak b_i I`,
        where `\mathfrak b_i` is the ideal of the component number ``i``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: [H._target(i, F.ideal(a + 1)) for i in range(2)]
            [1, 0]
        """
        return self._class_index(self._representatives()[i] * I)

    def _positive_generator(self, I):
        r"""
        Return a totally positive generator of the ideal ``I``, made small
        by :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._balanced_generator`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: H._positive_generator(F.ideal(a + 1)^2)
            2*a + 4
        """
        t = self._field_data.totally_positive_generator(I)
        if t is None:
            raise ValueError(f"{I} has no totally positive generator")
        return self._group._balanced_generator(t)

    @cached_method
    def _negative_element(self):
        r"""
        Return an element of the field that is negative at the split real
        place and positive at the others.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra, TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 - 11*x - 11)
            sage: s = ShimuraCurveHomology(indefinite_quaternion_algebra(F))._negative_element(); s
            w + 2
            sage: TotallyRealFieldData(F).signs(s)
            (-1, 1, 1)
        """
        from sage.rings.real_mpfi import RealIntervalField
        F = self._algebra.base_ring()
        if F.degree() == 1:
            return F(-1)
        values = sorted(phi(F.gen()) for phi in F.real_embeddings())
        gap = (values[1] - values[0]) / 4
        c = RealIntervalField(53)(values[0] + gap, values[1] - gap).simplest_rational()
        s = F.gen() - c
        wanted = (-1,) + (1,) * (F.degree() - 1)
        if self._field_data.signs(s) != wanted:
            raise RuntimeError("the signs of the element are wrong")
        return s

    def _splitting(self):
        r"""
        Return the map `\mathcal O \to M_2(\ZZ_F/\mathfrak N)` through which
        the groups of all the components act on `X`.

        The left orders `\mathcal O_\mathfrak b` are equal to `\mathcal O` at
        the primes of the level, so the map is defined on them too.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)._splitting()(1)
            [1 0]
            [0 1]
        """
        return self._maximal_order.local_splitting(self._level)

    def _images(self, M):
        r"""
        Return the numbers of the images of the points of `X = \mathbf
        P^1(\ZZ_F/\mathfrak N)` under the matrix ``M``, as a NumPy array, with
        `-1` where the image is not a point.

        INPUT:

        - ``M`` -- a `2 \times 2` matrix with entries in `\ZZ_F`; it acts on
          column vectors

        EXAMPLES:

        The translation `(a : b) \mapsto (a + b : b)` of `\mathbf
        P^1(\ZZ/5\ZZ)` fixes only the point `(1 : 0)`::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: p = H._images(matrix(2, 2, [1, 1, 0, 1]))
            sage: sorted(p) == list(range(6)), sum(p == range(6))
            (True, 1)

        The matrix `\begin{pmatrix} 1 & 0 \\ 0 & 5 \end{pmatrix}` sends `(a :
        b)` to `(a : 0)`, which is the point `(1 : 0)` unless `a = 0`. So
        the point `(0 : 1)`, with number 0, has no image::

            sage: H._images(matrix(2, 2, [1, 0, 0, 5]))
            array([-1,  5,  5,  5,  5,  5])
        """
        P1 = self._projective_line
        if P1.cardinality() == 1:
            return np.zeros(1, dtype=np.int64)
        images = np.zeros(1, dtype=np.int64)
        for L, matrices, stride in zip(P1._local, P1._local_matrices(M), P1._strides):
            L._compute_inverses()
            here = []
            for t in range(L.cardinality()):
                try:
                    here.append(L.image(matrices, t))
                except ValueError:
                    here.append(-1)
            here = np.array(here, dtype=np.int64)
            combined = images[None, :] + stride * here[:, None]
            combined[(here < 0)[:, None] | (images < 0)[None, :]] = -1
            images = combined.ravel()
        return images

    def _check_prime(self, P):
        r"""
        Return ``P`` as a prime ideal of `\ZZ_F`, after checking that it is
        one.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)._check_prime(7)
            Fractional ideal (7)
            sage: ShimuraCurveHomology(B, 5)._check_prime(6)
            Traceback (most recent call last):
            ...
            ValueError: Fractional ideal (6) is not a prime ideal
        """
        P = self._algebra.base_ring().ideal(P)
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
        return P

    def _offsets(self):
        r"""
        Return the positions of the blocks of the components in the basis of
        the homology, and its dimension at the end.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)._offsets()
            [0, 4, 8]
        """
        offsets = [0]
        for C in self.components():
            offsets.append(offsets[-1] + C.dimension())
        return offsets

    def dimension(self):
        r"""
        Return the dimension of the homology: twice the genus of the curve,
        the sum over the components.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: [ShimuraCurveHomology(B, N).dimension() for N in [1, 5, 7, 11, 13]]
            [0, 2, 2, 6, 2]
        """
        return self._offsets()[-1]

    def _assemble(self, blocks):
        r"""
        Return the matrix on the homology with the given blocks.

        INPUT:

        - ``blocks`` -- a dictionary that maps pairs ``(i, j)`` of numbers of
          components to the matrix of the map from the homology of the
          component ``i`` to that of ``j``

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: T = H._assemble({(0, 1): identity_matrix(QQ, 4), (1, 0): 2 * identity_matrix(QQ, 4)})
            sage: T.charpoly()
            x^8 - 8*x^6 + 24*x^4 - 32*x^2 + 16
        """
        offsets = self._offsets()
        T = matrix(self.base_ring(), offsets[-1], offsets[-1])
        for (i, j), M in blocks.items():
            if M.nrows() and M.ncols():
                T.set_block(offsets[i], offsets[j], M)
        T.set_immutable()
        return T

    def _single_terms(self, i, j, lam):
        r"""
        Return the terms, in the format of
        :meth:`ShimuraCurveComponent._free_map`, of the map `(x, \gamma)
        \mapsto (\lambda^\iota x, \lambda^{-1} \gamma \lambda)` from the
        component ``i`` to the component ``j``; in weight `k`, of the map `(x
        \otimes v, \gamma) \mapsto (\lambda^\iota x \otimes v\rho(\lambda),
        \lambda^{-1} \gamma \lambda)` (in the format of
        :meth:`ShimuraCurveComponent._free_map_with_weight`).

        INPUT:

        - ``i``, ``j`` -- numbers of components
        - ``lam`` -- an element `\lambda` of the algebra with `\lambda^{-1}
          \mathcal O_{\mathfrak b_i} \lambda = \mathcal O_{\mathfrak b_j}`, such
          as an element with `J_{\mathfrak b_i} A = \lambda J_{\mathfrak b_j}`
          for a two-sided ideal `A` of `\mathcal O`; it must be invertible at
          the primes of the level

        EXAMPLES:

        Conjugation by `1`::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: C = H.components()[0]
            sage: C._operator(H._single_terms(0, 0, B.one())) == 1
            True
        """
        source, target = self.components()[i], self.components()[j]
        Rs, Rt = source.group()._arithmetic, target.group()._arithmetic
        Gt = target.group()
        conjugate = lam.conjugate()
        nu = lam.reduced_norm()
        images = self._images(_adjugate(self._splitting()(lam)))
        action = (self._rho(lam),) if self._weighted else ()
        terms = []
        for g in source.group()._presentation_data()[0]:
            delta = conjugate * Rs.element(g) * lam / nu
            terms.append([(images, Gt._reduce(Rt.vector(delta))) + action])
        return terms

    @cached_method
    def _transfer(self, i, P, e=1, general=False):
        r"""
        Return the data of the right ideals `I \subset J_{\mathfrak b_i}` of
        reduced norm `\mathfrak b_i \mathfrak p^e` that are not contained in
        `\mathfrak p J_{\mathfrak b_i}`.

        Let `j` be the component of the class of `\mathfrak b_i \mathfrak
        p^e` and `t` a totally positive generator of `\mathfrak b_i
        \mathfrak p^e \mathfrak b_j^{-1}`. The ideals are the `I_a = \lambda_a
        J_{\mathfrak b_j}`, for elements `\lambda_a \in J_{\mathfrak b_i}
        J_{\mathfrak b_j}^{-1}` of reduced norm `t`, one for each point `a`
        of `\mathbf P^1(\ZZ_F/\mathfrak p^e)`: the line `K_a/\mathfrak p^e`
        of the right ideal `K_a = I_a J_{\mathfrak b_i}^{-1}` of `\mathcal
        O_{\mathfrak b_i}`, of norm `\mathfrak p^e`. For `\gamma` in the group
        of `i`, `\gamma\lambda_a = \lambda_{\gamma a} \delta_a(\gamma)` with
        `\delta_a(\gamma)` in the group of `j`.

        ALGORITHM:

        If `j = i`, the elements are those of
        :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._hecke_representatives`
        for the group of `i`, unless ``general`` is true. Otherwise one
        element is found in the lattice `K_0 J_{\mathfrak b_i} J_{\mathfrak
        b_j}^{-1}`, where `K_0 = \mathfrak p^e \mathcal O_{\mathfrak b_i} +
        e_{11} \mathcal O_{\mathfrak b_i}` for a matrix unit `e_{11}` modulo
        `\mathfrak p^e`: each element of reduced norm `t` of this lattice
        generates the ideal `K_0 J_{\mathfrak b_i}`. The others are products
        `w\lambda_0` with words `w` in the generators of the group of `i`,
        found by a breadth-first search on the points, and then made small on
        the right by the group of `j` (see
        :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._reduce_on_the_right`).

        INPUT:

        - ``i`` -- the number of a component
        - ``P`` -- a prime ideal that does not divide the discriminant
        - ``e`` -- (default: 1) a positive integer
        - ``general`` -- (default: ``False``) whether to use the general
          method also when `j = i`; for tests

        OUTPUT: a triple ``(j, lambdas, words)``: the number `j`, the
        elements `\lambda_a`, and for each generator `g` of the group of `i`
        the list of the words of the `\delta_a(g)` in the generators of the
        group of `j`

        EXAMPLES:

        Over `\QQ(\sqrt 3)` the prime above 2 has no totally positive
        generator, so the three ideals of `T_\mathfrak p` lie in the other
        class::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: P = F.ideal(a + 1)
            sage: j, lambdas, words = H._transfer(0, P)
            sage: j, [l.reduced_norm() for l in lambdas]
            (1, [1, 1, 1])
            sage: J0, J1 = [C.ideal() for C in H.components()]
            sage: all((l * J1).is_contained_in(J0) and (l * J1).norm() == P for l in lambdas)
            True

        TESTS:

        The general method gives the operators of Phase 9, here `T_7`, `U_5`
        and `W_{25}` at level 25 over `\QQ`::

            sage: Q = NumberField(x - 1, 'b')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(Q, [2, 3]), 25)
            sage: C = H.components()[0]
            sage: [C._operator(H._hecke_terms(0, Q.ideal(p), True)[1]) == H.hecke_matrix(p)
            ....:  for p in [5, 7]]
            [True, True]
            sage: C._operator(H._atkin_lehner_terms(0, Q.ideal(5), True)[1]) == H.atkin_lehner_matrix(5)
            True
        """
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        components = self.components()
        source = components[i]
        j = self._target(i, P ** e)
        target = components[j]
        Gs, Gt = source.group(), target.group()
        Rs, Rt = Gs._arithmetic, Gt._arithmetic
        if i == j and not general:
            _, alphas, _ = Gs._hecke_representatives(P, e)
            return j, tuple(Rs.element(alpha) for alpha in alphas), Gs._hecke_words(P, e)
        Q = P ** e
        bi, bj = self._representatives()[i], self._representatives()[j]
        t = self._positive_generator(bi * Q / bj)
        Os = source.order()
        phi = Os.local_splitting(Q)
        P1 = ProjectiveLineNF(Q)
        Js, Jt = source.ideal(), target.ideal()
        K0 = Os.right_ideal(list(Q.gens()) + [phi.matrix_units()[0][0]])
        lam = self._group._lattice_element_of_norm(K0 * Js * Jt.inverse(), t)
        z = (Jt * Js.inverse())._local_generator(P)

        def label(x):
            M = phi(x * z)
            if M[0, 0] in P and M[1, 0] in P:
                return P1.index(M[0, 1], M[1, 1])
            return P1.index(M[0, 0], M[1, 0])

        gens = [Rs.element(g) for g in Gs._presentation_data()[0]]
        perms = [P1.permutation(phi(g)) for g in gens]
        inverses = []
        for perm in perms:
            inverse = [0] * len(perm)
            for a, b in enumerate(perm):
                inverse[b] = a
            inverses.append(inverse)
        start = label(lam)
        lambdas = {start: lam}
        queue = [start]
        while queue:
            a = queue.pop(0)
            for g, perm, inverse in zip(gens, perms, inverses):
                for b, h in ((perm[a], g), (inverse[a], g.conjugate())):
                    if b not in lambdas:
                        lambdas[b] = h * lambdas[a]
                        queue.append(b)
        lambdas = tuple(Gt._reduce_on_the_right(lambdas[a]) for a in range(P1.cardinality()))
        words = []
        for g, perm in zip(gens, perms):
            row = []
            for a, x in enumerate(lambdas):
                delta = lambdas[perm[a]].conjugate() * g * x / t
                row.append(Gt._reduce(Rt.vector(delta)))
            words.append(row)
        return j, lambdas, words

    def _hecke_terms(self, i, P, general=False):
        r"""
        Return the number `j` of the target component and the terms, in the
        format of :meth:`ShimuraCurveComponent._free_map`, of `T_\mathfrak p`
        or `U_\mathfrak p` on the component ``i``, for a prime `\mathfrak p`
        that does not divide the discriminant.

        The operator sends `(x, g)` to the sum of the `(\lambda_a^\iota x,
        \delta_a(g))` of :meth:`_transfer` with `\lambda_a^\iota x \in X`. If
        `\mathfrak p` does not divide the level, this is every `a`. If it
        does, the term of `a` is left out when `\lambda_a^\iota x \equiv 0
        \pmod{\mathfrak p}`, which happens for one `a`: the `N\mathfrak p`
        terms that are left give `U_\mathfrak p`. Over `\QQ`, with `x =
        \infty`, these are the matrices `\begin{pmatrix} 1 & j \\ 0 & p
        \end{pmatrix}`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: [sum(images[0] >= 0 for images, _ in H._hecke_terms(0, p)[1][0]) for p in [5, 7]]
            [5, 8]
        """
        j, lambdas, words = self._transfer(i, P, 1, general)
        phi = self._splitting()
        images = [self._images(_adjugate(phi(lam))) for lam in lambdas]
        if self._weighted:
            actions = [self._rho(lam) for lam in lambdas]
            return j, [[(images[a], row[a], actions[a]) for a in range(len(lambdas))]
                       for row in words]
        return j, [[(images[a], row[a]) for a in range(len(lambdas))] for row in words]

    def _atkin_lehner_terms(self, i, P, general=False):
        r"""
        Return the number `j` of the target component and the terms, in the
        format of :meth:`ShimuraCurveComponent._free_map`, of the
        Atkin--Lehner operator `W_\mathfrak Q` on the component ``i``, where
        `\mathfrak Q = \mathfrak p^e` is the largest power of the prime
        `\mathfrak p` that divides the level.

        Let `x_\mathfrak Q \in \mathbf P^1(\ZZ_F/\mathfrak Q)` be the image of
        `x \in X` and `\lambda = \lambda_a` the element of :meth:`_transfer`
        with `e` whose image modulo `\mathfrak Q` has the image `x_\mathfrak
        Q`. Then `W_\mathfrak Q (x, g) = (\tilde x, \delta_a(g))`, where
        `\tilde x` is the kernel of `\lambda` modulo `\mathfrak Q` and
        `\lambda^\iota x` modulo `\mathfrak N/\mathfrak Q`. Over `\QQ`, with
        `x = \infty`, this is the map `z \mapsto -1/(Qz)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 25)
            sage: j, terms = H._atkin_lehner_terms(0, 5)
            sage: j, len(terms[0]), sorted(sum(images >= 0) for images, _ in terms[0]) == [1] * 30
            (0, 30, True)
        """
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        P = self._check_prime(P)
        N = self._level
        e = N.valuation(P)
        Q = P ** e
        j, lambdas, words = self._transfer(i, P, e, general)
        P1 = self._projective_line
        PQ = ProjectiveLineNF(Q)
        k = [R0 for R0, _ in P1._factors].index(P)
        phi = self._splitting()
        d = P1.cardinality()
        local = [list(P1._local_indices(m)) for m in range(d)]
        points = defaultdict(list)
        for m, t in enumerate(local):
            points[t[k]].append(m)

        def column(M):
            if M[0, 0] in P and M[1, 0] in P:
                return PQ.index(M[0, 1], M[1, 1])
            return PQ.index(M[0, 0], M[1, 0])

        terms = [[] for _ in words]
        covered = 0
        for a, lam in enumerate(lambdas):
            M = phi(lam)
            adjugate = _adjugate(M)
            target = column(adjugate)
            matrices = P1._local_matrices(adjugate)
            images = np.full(d, -1, dtype=np.int64)
            for m in points[column(M)]:
                t = list(local[m])
                for r, (L, data) in enumerate(zip(P1._local, matrices)):
                    t[r] = target if r == k else L.image(data, t[r])
                images[m] = P1._number(t)
                covered += 1
            action = (self._rho(lam),) if self._weighted else ()
            for r, row in enumerate(words):
                terms[r].append((images, row[a]) + action)
        if covered != d:
            raise RuntimeError("the representatives do not match the points")
        return j, terms

    @cached_method
    def _ramified_element(self, i, P):
        r"""
        Return the number `j` of the component of the class of `\mathfrak b_i
        \mathfrak p` and an element `\lambda` with `J_{\mathfrak b_i}
        \mathfrak P = \lambda J_{\mathfrak b_j}`, for a prime `\mathfrak p` of
        the discriminant, where `\mathfrak P^2 = \mathfrak p \mathcal O`.

        The element is an element of `J_{\mathfrak b_i} J_{\mathfrak
        b_j}^{-1}` whose reduced norm `s` is a totally positive generator of
        `\mathfrak b_i \mathfrak p \mathfrak b_j^{-1}`: then `\lambda
        J_{\mathfrak b_j}` is a right ideal of `J_{\mathfrak b_i}` of index
        `\mathfrak p`, and there is only one, because `\mathfrak p` ramifies
        in `B`. If `j = i`, it is the conjugate of the element of
        :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._ramified_element`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra, TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]))
            sage: j, lam = H._ramified_element(0, F.ideal(a)); nu = lam.reduced_norm()
            sage: j, F.ideal(nu) == F.ideal(a) / H._representatives()[1], TotallyRealFieldData(F).is_totally_positive(nu)
            (1, True, True)
        """
        components = self.components()
        j = self._target(i, P)
        source, target = components[i], components[j]
        if i == j:
            G = source.group()
            return j, G._arithmetic.element(G._ramified_element(P)).conjugate()
        bi, bj = self._representatives()[i], self._representatives()[j]
        s = self._positive_generator(bi * P / bj)
        return j, self._group._lattice_element_of_norm(source.ideal() * target.ideal().inverse(), s)

    @cached_method
    def _star_element(self, i):
        r"""
        Return the number `j` of the component of complex conjugation from
        the component ``i``, and an element `\lambda` with `J_{\mathfrak b_i}
        = \lambda J_{\mathfrak b_j}` whose reduced norm is negative at the
        split real place and positive at the others.

        If `j = i`, it is the conjugate of the unit of
        :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._conjugation_element`.

        EXAMPLES:

        Over the cubic field of discriminant 2057, no unit is negative only
        at the split place, so complex conjugation exchanges the two
        curves::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra, TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 - 11*x - 11)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
            sage: j, lam = H._star_element(0)  # long time
            sage: j, TotallyRealFieldData(F).signs(lam.reduced_norm())  # long time
            (1, (-1, 1, 1))
        """
        components = self.components()
        s0 = self._negative_element()
        F = self._algebra.base_ring()
        j = self._target(i, F.ideal(s0))
        source, target = components[i], components[j]
        if i == j:
            G = source.group()
            return j, G._arithmetic.element(G._conjugation_element()).conjugate()
        bi, bj = self._representatives()[i], self._representatives()[j]
        s = self._group._balanced_generator(self._positive_generator(bi * s0 / bj) / s0)
        return j, self._group._lattice_element_of_norm(source.ideal() * target.ideal().inverse(), s)

    @cached_method
    def hecke_matrix(self, P):
        r"""
        Return the matrix of the Hecke operator `T_\mathfrak p` on the
        homology, acting on row vectors.

        At a prime that divides the level it is `U_\mathfrak p`. At a prime
        `\mathfrak p` of the discriminant it is the map of the ideal
        `J_\mathfrak b \mathfrak P` of :meth:`_ramified_element`, which is
        the action of an element `\varpi` of reduced norm `\pi` when
        `\mathfrak p = (\pi)` with `\pi` totally positive: on the forms that
        correspond to Hilbert newforms of level divisible by `\mathfrak p`,
        it is `U_\mathfrak p` (see
        :mod:`~hilbert_modular_forms.quaternionic_forms` for the definite
        case).

        In weight `k` the eigenvalues are those of the Hilbert newforms, of
        size at most `2 N(\mathfrak p)^{(w-1)/2}` with `w = \max k_i` at the
        primes that divide neither the level nor the discriminant.

        INPUT:

        - ``P`` -- a prime ideal, or a generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7])
            sage: H = ShimuraCurveHomology(B)
            sage: H.hecke_matrix(3).charpoly(), H.hecke_matrix(7).charpoly()
            (x^2 + 4*x + 4, x^2 - 2*x + 1)

        In weight 4, the same algebra gives the two newforms of level 14 and
        weight 4, `q - 2q^2 + 8q^3 + \cdots` and `q + 2q^2 - 2q^3 + \cdots`,
        each twice::

            sage: H = ShimuraCurveHomology(B, 1, 4)
            sage: H.hecke_matrix(3).charpoly().factor()
            (x - 8)^2 * (x + 2)^2
            sage: [f.coefficient(3) for f in CuspForms(14, 4).newforms()]
            [8, -2]

        Over `\QQ(\sqrt 3)` the prime above 2 exchanges the two curves::

            sage: F.<a> = NumberField(x^2 - 3)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.ideal(a)]), 2*a - 1)
            sage: T = H.hecke_matrix(a + 1)
            sage: T.submatrix(0, 0, 4, 4) == 0, T.submatrix(4, 4, 4, 4) == 0
            (True, True)
        """
        P = self._check_prime(P)
        blocks = {}
        components = self.components()
        for i, C in enumerate(components):
            if P.divides(self._algebra.discriminant()):
                j, lam = self._ramified_element(i, P)
                terms = self._single_terms(i, j, lam)
            else:
                j, terms = self._hecke_terms(i, P)
            blocks[i, j] = C._operator(terms, components[j])
        return self._assemble(blocks)

    @cached_method
    def atkin_lehner_matrix(self, P):
        r"""
        Return the matrix of the Atkin--Lehner operator `W_\mathfrak Q` on the
        homology, acting on row vectors, where `\mathfrak Q` is the largest
        power of the prime ``P`` that divides the level, or ``P`` if it
        divides the discriminant.

        At a prime of the discriminant, `W_\mathfrak p = -U_\mathfrak p`, as
        for the Hilbert newforms of weight 2 that are new at `\mathfrak p`.

        In weight `k` the operator is divided by `N(\mathfrak Q)^{(w-2)/2}`,
        where `w` is the largest entry of the weight, as in
        :meth:`~hilbert_modular_forms.quaternionic_forms.QuaternionicModularForms.atkin_lehner_operator`;
        then `W_\mathfrak Q^2 = S_\mathfrak Q/N(\mathfrak Q)^{w-2}`, and
        `W_\mathfrak p = -U_\mathfrak p/N(\mathfrak p)^{(w-2)/2}` at a prime
        of the discriminant.

        INPUT:

        - ``P`` -- a prime ideal that divides the level or the discriminant,
          or a generator of it

        EXAMPLES:

        Over `\QQ` with the discriminant 6 and the level 5, the form of the
        elliptic curve 30a has the signs `-a_p`::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 5)
            sage: [H.atkin_lehner_matrix(p).charpoly() for p in [2, 3, 5]]
            [x^2 - 2*x + 1, x^2 + 2*x + 1, x^2 - 2*x + 1]
            sage: E = EllipticCurve('30a'); [E.ap(p) for p in [2, 3, 5]]
            [-1, 1, -1]

        In weight 4, `W_5` is an involution, and so is `W_2`::

            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 5, 4)
            sage: [H.atkin_lehner_matrix(p)^2 == 1 for p in [2, 5]]
            [True, True]
        """
        P = self._check_prime(P)
        w = max(self._weight)
        if P.divides(self._algebra.discriminant()):
            W = -self.hecke_matrix(P)
            Q = P
        elif P.divides(self._level):
            components = self.components()
            blocks = {}
            for i, C in enumerate(components):
                j, terms = self._atkin_lehner_terms(i, P)
                blocks[i, j] = C._operator(terms, components[j])
            W = self._assemble(blocks)
            Q = P ** self._level.valuation(P)
        else:
            raise ValueError("the prime must divide the level or the discriminant")
        if w > 2:
            W = W / Q.norm() ** ((w - 2) // 2)
        W.set_immutable()
        return W

    @cached_method
    def star_involution_matrix(self):
        r"""
        Return the matrix of the involution `W_\infty` (complex conjugation)
        on the homology, acting on row vectors.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: W = ShimuraCurveHomology(B, 5).star_involution_matrix()
            sage: W^2 == 1, W.charpoly()
            (True, x^2 - 1)
        """
        components = self.components()
        blocks = {}
        for i, C in enumerate(components):
            j, lam = self._star_element(i)
            blocks[i, j] = C._operator(self._single_terms(i, j, lam), components[j])
        return self._assemble(blocks)

    def _central_ideal(self, a):
        r"""
        Return an integral ideal coprime to the level in the class of the
        ideal ``a`` in the class group, or ``None`` if ``a`` is principal.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: P2 = F.primes_above(2)[0]
            sage: B = indefinite_quaternion_algebra(F, [F.primes_above(5)[0]])
            sage: ShimuraCurveHomology(B)._central_ideal(P2) == P2
            True
            sage: ShimuraCurveHomology(B, P2)._central_ideal(P2)
            Fractional ideal (3, a + 1)
            sage: ShimuraCurveHomology(B, P2)._central_ideal(3) is None
            True

        TESTS:

        The zero ideal is principal, but it has no central operator::

            sage: ShimuraCurveHomology(B).central_operator(0)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be nonzero
        """
        F = self._algebra.base_ring()
        a = F.ideal(a)
        if a.is_zero():
            raise ValueError("the ideal must be nonzero")
        if a.is_principal():
            return None
        if a.is_integral() and a.is_coprime(self._level):
            return a
        for P in F.primes_of_bounded_norm(1000):
            if P.is_coprime(self._level) and (P / a).is_principal():
                return P
        raise RuntimeError("no prime was found in the class of the ideal")

    @cached_method
    def central_operator(self, a):
        r"""
        Return the matrix of the central operator `S_\mathfrak a` on the
        homology, acting on row vectors.

        It is the action of the center: `J_\mathfrak b \mathfrak a = \lambda
        J_\mathfrak c` for each component `\mathfrak b`, and `S_\mathfrak a
        (x, \gamma) = (\lambda^\iota x, \lambda^{-1}\gamma\lambda)`. It only
        depends on the class of `\mathfrak a` in the class group, and it is
        the identity when `\mathfrak a` is principal. The forms with trivial
        central character are those that `S_\mathfrak a` fixes for all
        `\mathfrak a`.

        In weight `k`, `S_\mathfrak a (x \otimes v, \gamma) = (\lambda^\iota x
        \otimes v\rho(\lambda), \lambda^{-1}\gamma\lambda)`; this is normalized
        as in
        :meth:`~hilbert_modular_forms.quaternionic_forms.QuaternionicModularForms.central_operator`,
        so that a principal ideal `\mathfrak a` acts as `N(\mathfrak
        a)^{w-2}`, where `w` is the largest entry of the weight, and the forms
        with trivial central character are those on which `S_\mathfrak a`
        acts as `N(\mathfrak a)^{w-2}` for all `\mathfrak a`.

        INPUT:

        - ``a`` -- a nonzero fractional ideal, or a generator of it

        EXAMPLES:

        Over `\QQ(\sqrt{10})`, of class number 2, the prime above 2 is not
        principal, and the square of `S_\mathfrak p` is the identity::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.primes_above(3)[0]]))
            sage: S = H.central_operator(F.primes_above(2)[0])
            sage: S^2 == 1, S == H.central_operator(F.primes_above(3)[0])
            (True, True)

        In weight 4 the square of the prime `P_2` above 2 is `(2)`, so
        `S_{P_2}^2 = S_{(2)} = 4^2`. The ideal `P_3 P_2^{-1}`, where `P_3` is
        a prime above 3, is principal of norm `3/2`, so `S_{P_3} = (3/2)^2
        S_{P_2}`::

            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F, [F.primes_above(3)[0]]), 1, 4)
            sage: P2, P3 = F.primes_above(2)[0], F.primes_above(3)[0]
            sage: S = H.central_operator(P2)
            sage: S^2 == 16, H.central_operator(2) == 16, H.central_operator(P3) == (3/2)^2 * S
            (True, True, True)
        """
        b = self._central_ideal(a)
        w = max(self._weight)
        if b is None:
            T = identity_matrix(self.base_ring(), self.dimension())
            if w > 2:
                T = T * self._algebra.base_ring().ideal(a).norm() ** (w - 2)
            T.set_immutable()
            return T
        components = self.components()
        blocks = {}
        for i, C in enumerate(components):
            j = self._target(i, b ** 2)
            bi, bj = self._representatives()[i], self._representatives()[j]
            s = self._positive_generator(bi * b ** 2 / bj)
            L = C.ideal() * components[j].ideal().inverse() * b
            lam = self._group._lattice_element_of_norm(L, s)
            blocks[i, j] = C._operator(self._single_terms(i, j, lam), components[j])
        T = self._assemble(blocks)
        if w > 2:
            T = T * (self._algebra.base_ring().ideal(a).norm() / b.norm()) ** (w - 2)
            T.set_immutable()
        return T

    @cached_method
    def _plus_basis(self):
        r"""
        Return the matrix whose rows are a basis of the `+1` part of the
        homology for `W_\infty`, in the basis of the homology.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)._plus_basis().nrows()
            1
        """
        W = self.star_involution_matrix()
        if self._weighted:
            return _fixed_part(identity_matrix(self.base_ring(), W.nrows()), W)
        return _saturated((W - 1).left_kernel().basis_matrix())

    def plus_dimension(self):
        r"""
        Return the dimension of the `+1` part of the homology: the genus of
        the curve, which is the dimension of the space of Hilbert cusp forms.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 11).plus_dimension()
            3
        """
        return self._plus_basis().nrows()

    def hecke_matrix_plus(self, P):
        r"""
        Return the matrix of `T_\mathfrak p` on the `+1` part of the homology,
        in the basis of :meth:`_plus_basis`.

        EXAMPLES:

        The forms of level 66 that are new at 2 and 3 are those of the three
        elliptic curves 66a, 66b and 66c::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 11)
            sage: H.hecke_matrix_plus(5).charpoly().factor()
            (x - 2) * x * (x + 4)
            sage: S = ModularSymbols(66, 2, sign=1).cuspidal_subspace().new_subspace(2).new_subspace(3)
            sage: S.hecke_polynomial(5).factor()
            (x - 2) * x * (x + 4)
        """
        return self._on_plus_part(self.hecke_matrix(P))

    def atkin_lehner_matrix_plus(self, P):
        r"""
        Return the matrix of `W_\mathfrak Q` on the `+1` part of the homology,
        in the basis of :meth:`_plus_basis` (see :meth:`atkin_lehner_matrix`).

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 25)
            sage: H.plus_dimension(), H.atkin_lehner_matrix_plus(5).charpoly().factor()
            (5, (x - 1)^2 * (x + 1)^3)
        """
        return self._on_plus_part(self.atkin_lehner_matrix(P))

    def central_operator_plus(self, a):
        r"""
        Return the matrix of `S_\mathfrak a` on the `+1` part of the
        homology, in the basis of :meth:`_plus_basis` (see
        :meth:`central_operator`).

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 5)
            sage: H.central_operator_plus(7)
            [1]
        """
        return self._on_plus_part(self.central_operator(a))

    def _on_plus_part(self, T):
        r"""
        Return the matrix on the `+1` part, in the basis of :meth:`_plus_basis`,
        of the operator with matrix ``T`` on the homology; the operator must
        commute with `W_\infty`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]), 5)
            sage: H._on_plus_part(identity_matrix(QQ, 2))
            [1]
        """
        basis = self._plus_basis()
        pivots = tuple(basis.pivots()) if self._weighted else None
        T = _coordinates(basis, basis * T, pivots)
        T.set_immutable()
        return T
