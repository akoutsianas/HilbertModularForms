r"""
Orders and ideals in quaternion algebras over totally real fields

Let `F` be a totally real number field of degree `n`, with ring of integers
`\ZZ_F`, and let `B` be a quaternion algebra over `F`. Sage has quaternion
algebras over number fields, but over a field other than `\QQ` it has no
orders and no ideals. This module provides them, for the computation of
Hilbert modular forms with a totally definite `B`.

- :func:`definite_quaternion_algebra` returns a quaternion algebra over `F`
  that is ramified at all real places and at given primes.
- :func:`maximal_order` returns a maximal order of `B`.
- :class:`QuaternionOrderNF` is an order of `B`: a subring that contains
  `\ZZ_F` and is a lattice of full rank.
- :class:`QuaternionIdealNF` is a fractional ideal of `B`: a `\ZZ_F`-lattice
  of full rank. It has a left order and a right order.

Each order and each ideal is stored by a `\ZZ`-basis, which has `4n`
elements. An element `x = x_0 + x_1 i + x_2 j + x_3 k` of `B` has `4n`
rational coordinates: those of `x_0, x_1, x_2, x_3` in the power basis
`1, g, \ldots, g^{n-1}` of `F`, where `g` is the generator of `F`. The
`\ZZ`-basis is kept as the rows of a matrix in Hermite normal form, so two
lattices are equal exactly when their matrices are equal.

EXAMPLES:

Over `\QQ(\sqrt 5)` the algebra `(-1, -1)` is ramified only at the two real
places. A maximal order of it is the icosian ring. Its unit group, modulo the
units of `\ZZ_F`, has 60 elements, and it has only one class of right ideals::

    sage: from hilbert_modular_forms import definite_quaternion_algebra, maximal_order
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: B = definite_quaternion_algebra(F); B
    Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
    sage: O = maximal_order(B)
    sage: O.discriminant()
    Fractional ideal (1)
    sage: O.unit_group().order()
    60
    sage: O.right_ideal_classes().cardinality()
    1

Over `\QQ(\sqrt{10})` a maximal order has 4 classes of right ideals [Voi2021]_.
The masses `1/\#(\mathcal O_i^\times/\ZZ_F^\times)` of the classes add up to
Eichler's mass `7/6`::

    sage: F.<a> = NumberField(x^2 - 10)
    sage: C = maximal_order(definite_quaternion_algebra(F)).right_ideal_classes()
    sage: C.cardinality(), C.mass()
    (4, 7/6)

REFERENCES:

- [KV2010] M. Kirschmer and J. Voight, *Algorithmic enumeration of ideal
  classes for quaternion orders*, SIAM J. Comput. 39 (2010),
  arXiv:0808.3833.
- [Voi2021] J. Voight, *Quaternion algebras*, Graduate Texts in Mathematics
  288, Springer, 2021.
"""

import itertools
from contextlib import contextmanager

from sage.algebras.quatalg.quaternion_algebra import (QuaternionAlgebra,
                                                      QuaternionAlgebra_ab)
from sage.libs.pari import pari
from sage.matrix.constructor import matrix
from sage.matrix.special import block_diagonal_matrix, diagonal_matrix
from sage.misc.cachefunc import cached_method
from sage.misc.misc_c import prod
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field_ideal import NumberFieldFractionalIdeal
from sage.rings.power_series_ring import PowerSeriesRing
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

from hilbert_modular_forms.enumeration import short_vectors, vectors_with_values
from hilbert_modular_forms.field import TotallyRealFieldData


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------

@contextmanager
def _fixed_pari_seed(seed=1):
    r"""
    Run a block of code with PARI's random seed set to ``seed``, and restore
    the previous state of PARI's random generator afterwards.

    PARI's ``alginit`` uses random elements, so without a fixed seed the
    maximal order it returns (always a correct one) changes from one run to
    the next.

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _fixed_pari_seed
        sage: state = pari.getrand()
        sage: with _fixed_pari_seed():
        ....:     a = pari.random(10^20)
        sage: with _fixed_pari_seed():
        ....:     b = pari.random(10^20)
        sage: a == b, pari.getrand() == state
        (True, True)
    """
    state = pari.getrand()
    pari.setrand(seed)
    try:
        yield
    finally:
        pari.setrand(state)


# ----------------------------------------------------------------------------
# Lattices in Q^d
# ----------------------------------------------------------------------------

def _hnf(rows, dimension):
    r"""
    Return the Hermite normal form of the `\ZZ`-span of ``rows``.

    INPUT:

    - ``rows`` -- a list of vectors in `\QQ^d`, or a matrix
    - ``dimension`` -- the integer `d`

    OUTPUT: an immutable matrix over `\QQ` whose rows are a basis of the
    span, in Hermite normal form

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _hnf
        sage: _hnf([vector([1/2, 1]), vector([0, 2]), vector([1, 0])], 2)
        [1/2   1]
        [  0   2]
    """
    M = matrix(QQ, len(rows), dimension, rows)
    d = M.denominator()
    H = (d * M).change_ring(ZZ).echelon_form(include_zero_rows=False)
    H = H.change_ring(QQ) / d
    H.set_immutable()
    return H


def _dual(H):
    r"""
    Return a basis of the dual lattice of the lattice with basis ``H``.

    The dual of a lattice `L \subset \QQ^d` of full rank is the set of
    `v \in \QQ^d` with `v \cdot x \in \ZZ` for all `x \in L`.

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _dual
        sage: _dual(matrix(QQ, [[2, 0], [1, 3]]))
        [ 1/2 -1/6]
        [   0  1/3]
    """
    return H.inverse().transpose()


# ----------------------------------------------------------------------------
# Coordinates in a quaternion algebra
# ----------------------------------------------------------------------------

class _Coordinates(UniqueRepresentation, SageObject):
    r"""
    The coordinates of a quaternion algebra over a totally real field.

    This object turns elements of `B` into vectors in `\QQ^{4n}` and back. It
    also holds the matrices of multiplication and of the norm form, and the
    maximal order that :func:`maximal_order` returns. There is only one such
    object for each algebra.

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _Coordinates
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: C = _Coordinates(B)
        sage: v = C.vector(1 + w*i - 3*k); v
        (1, 0, 0, 1, 0, 0, -3, 0)
        sage: C.element(v)
        1 + w*i + (-3)*k

    Multiplication is a matrix product::

        sage: x, y = 1 + w*i - 3*k, w + j
        sage: C.vector(x) * C.right_matrix(C.vector(y)) == C.vector(x * y)
        True
        sage: C.vector(y) * C.left_matrix(C.vector(x)) == C.vector(x * y)
        True
    """
    def __init__(self, B):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: _Coordinates(QuaternionAlgebra(QQ, -1, -1))
            Traceback (most recent call last):
            ...
            TypeError: F must be a number field; for the rational numbers use a field of degree 1, such as NumberField(x - 1, 'a')
        """
        if not isinstance(B, QuaternionAlgebra_ab):
            raise TypeError("B must be a quaternion algebra")
        F = B.base_ring()
        self.field_data = TotallyRealFieldData(F)
        self.algebra = B
        self.field = F
        self.n = n = F.degree()
        self.dimension = 4 * n
        a, b = B.invariants()
        self.invariants = (a, b)
        g = F.gen()
        basis = [g ** s * e for e in B.basis() for s in range(n)]
        d = self.dimension
        right = [matrix(QQ, [self.vector(x * y) for x in basis]) for y in basis]
        left = [matrix(QQ, [self.vector(y * x) for x in basis]) for y in basis]
        self._right_tensor = matrix(QQ, [R.list() for R in right])
        self._left_tensor = matrix(QQ, [L.list() for L in left])
        self.conjugation = diagonal_matrix(QQ, [1] * n + [-1] * (d - n))
        self._norm_coefficients = (F.one(), -a, -b, a * b)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: _Coordinates(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
            Coordinates of Quaternion Algebra (-1, -1) with base ring Number Field in a with defining polynomial x^2 - 2
        """
        return f"Coordinates of {self.algebra}"

    def vector(self, x):
        r"""
        Return the coordinates of ``x``, a vector in `\QQ^{4n}`.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -11)
            sage: _Coordinates(B).vector((1 + j)/2)
            (1/2, 0, 1/2, 0)
        """
        n = self.n
        result = []
        for c in self.algebra(x).coefficient_tuple():
            coefficients = c.list()
            result.extend(coefficients)
            result.extend([0] * (n - len(coefficients)))
        return vector(QQ, result)

    def element(self, v):
        r"""
        Return the element of `B` with coordinates ``v``.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 2)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: _Coordinates(B).element([1, 2, 0, 0, 0, 0, 1/2, 1/2])
            2*a + 1 + (1/2*a + 1/2)*k
        """
        n, F = self.n, self.field
        return self.algebra([F(list(v[t * n:(t + 1) * n])) for t in range(4)])

    def right_matrix(self, v):
        r"""
        Return the matrix of right multiplication by the element with
        coordinates ``v``.

        The rows of the matrix are the images of the basis elements, so the
        coordinates of `xy` are ``self.vector(x) * self.right_matrix(v)``,
        where ``v`` are the coordinates of `y`.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)
            sage: _Coordinates(B).right_matrix(vector([0, 1, 0, 0]))
            [ 0  1  0  0]
            [-1  0  0  0]
            [ 0  0  0 -1]
            [ 0  0  1  0]
        """
        d = self.dimension
        return matrix(QQ, d, d, (vector(QQ, v) * self._right_tensor).list())

    def left_matrix(self, v):
        r"""
        Return the matrix of left multiplication by the element with
        coordinates ``v``.

        The coordinates of `yx` are ``self.vector(x) * self.left_matrix(v)``,
        where ``v`` are the coordinates of `y`.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)
            sage: _Coordinates(B).left_matrix(vector([0, 1, 0, 0]))
            [ 0  1  0  0]
            [-1  0  0  0]
            [ 0  0  0  1]
            [ 0  0 -1  0]
        """
        d = self.dimension
        return matrix(QQ, d, d, (vector(QQ, v) * self._left_tensor).list())

    def scalar_matrix(self, c):
        r"""
        Return the matrix of multiplication by the element ``c`` of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 2)
            sage: C = _Coordinates(QuaternionAlgebra(F, -1, -1))
            sage: C.scalar_matrix(a)[:2, :2]
            [0 1]
            [2 0]
        """
        M = self.field(c).matrix()
        return block_diagonal_matrix([M] * 4)

    @cached_method
    def gram_matrix(self, nu):
        r"""
        Return the Gram matrix of the quadratic form
        `x \mapsto \mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)/\nu)` in the
        coordinates of `B`.

        INPUT:

        - ``nu`` -- a nonzero element of `F`

        OUTPUT: a symmetric matrix `G` with `\mathrm{Tr}(\mathrm{nrd}(x)/\nu)
        = v G v^T`, where `v` are the coordinates of `x`

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: C = _Coordinates(B)
            sage: G = C.gram_matrix(F(1)); G[:2, :2]
            [2 1]
            [1 3]
            sage: y = 1 + w*i + 3*k
            sage: C.vector(y) * G * C.vector(y) == y.reduced_norm().trace()
            True
        """
        F, n = self.field, self.n
        g = F.gen()
        nu = F(nu)
        blocks = []
        for c in self._norm_coefficients:
            traces = [(c * g ** e / nu).trace() for e in range(2 * n - 1)]
            blocks.append(matrix(QQ, n, n, lambda s, t: traces[s + t]))
        G = block_diagonal_matrix(blocks)
        G.set_immutable()
        return G

    def field_element_from_pari(self, c):
        r"""
        Return the element of `F` given by ``c``, an element of PARI's
        ``nf`` of `F`.

        EXAMPLES:

        PARI writes the field with a monic integral polynomial. For
        `F = \QQ(c)` with `2c^2 = 3` this is `y^2 - 6`, where `y = 2c`::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<c> = NumberField(2*x^2 - 3)
            sage: C = _Coordinates(QuaternionAlgebra(F, -1, -1))
            sage: C.field_element_from_pari(pari('y + 1/2'))
            2*c + 1/2
            sage: C.field_element_from_pari(pari('Mod(y, y^2 - 6)'))
            2*c
            sage: C.field_element_from_pari(pari(3))
            3
        """
        c = pari(c)
        if c.type() == 't_POL':
            c = pari.Mod(c, self.field.pari_polynomial('y'))
        return self.field(c)

    @cached_method
    def maximal_order(self):
        r"""
        Return a maximal order of `B`, computed by PARI.

        PARI's ``alginit`` computes a maximal order of the cyclic algebra
        `L \oplus Lj`, where `L = F[x]/(x^2 - a)`, `j^2 = b` and
        `j\ell = \bar\ell j`. This is `B = (a, b)` with `i = x`, so the
        element `(s_0 + r_0 x) + (s_1 + r_1 x) j` of PARI is
        `s_0 + r_0 i + s_1 j + r_1 k` in Sage. PARI's random seed is fixed
        during the computation, so the same order is returned every time.

        EXAMPLES::

            sage: from hilbert_modular_forms.quaternion import _Coordinates
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x - 1)
            sage: O = _Coordinates(QuaternionAlgebra(F, -1, -11)).maximal_order()
            sage: O.discriminant()
            Fractional ideal (11)
        """
        F = self.field
        a, b = self.invariants
        with _fixed_pari_seed():
            al = pari.alginit(F.pari_nf(), [a, b])
        X = pari('x')
        rows = []
        for m in range(self.dimension):
            e = [0] * self.dimension
            e[m] = 1
            element = pari.algbasistoalg(al, pari(e).Col())
            coefficients = []
            for t in range(2):
                xt = element[t]
                if xt.type() == 't_POLMOD':
                    xt = xt.lift()
                coefficients.append(self.field_element_from_pari(pari.polcoef(xt, 0, X)))
                coefficients.append(self.field_element_from_pari(pari.polcoef(xt, 1, X)))
            s0, r0, s1, r1 = coefficients
            rows.append(self.vector(self.algebra([s0, r0, s1, r1])))
        return _new_lattice(QuaternionOrderNF, self, _hnf(rows, self.dimension),
                            _eichler_level=F.ideal(1))


# ----------------------------------------------------------------------------
# The algebra
# ----------------------------------------------------------------------------

def _is_definite_with_discriminant(K, a, b, D):
    r"""
    Return whether `(a, b)` is ramified at all real places and has
    discriminant ``D``.

    EXAMPLES::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: from hilbert_modular_forms.quaternion import _is_definite_with_discriminant
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 17)
        sage: K = TotallyRealFieldData(F)
        sage: _is_definite_with_discriminant(K, F(-1), F(-1), F.ideal(1))
        False
        sage: _is_definite_with_discriminant(K, F(-1), F(-3), F.ideal(1))
        True
        sage: _is_definite_with_discriminant(K, F(-1), F(3), F.ideal(1))
        False
    """
    if any(s > 0 for s in K.signs(a)) or any(s > 0 for s in K.signs(b)):
        return False
    return QuaternionAlgebra(K.field(), a, b).discriminant() == D


def _is_indefinite_with_discriminant(K, a, b, D):
    r"""
    Return whether `(a, b)` is split exactly at the first real place, with
    `a` positive there, and has discriminant ``D``.

    The real places are in the order of
    :meth:`~hilbert_modular_forms.field.TotallyRealFieldData.real_places`.

    EXAMPLES:

    Over the cubic field of discriminant 49, `(-1, -1)` is ramified at the
    three real places, while `w^2 - 3` is positive only at the first one::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: from hilbert_modular_forms.quaternion import _is_indefinite_with_discriminant
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: K = TotallyRealFieldData(F)
        sage: K.signs(w^2 - 3)
        (1, -1, -1)
        sage: _is_indefinite_with_discriminant(K, F(-1), F(-1), F.ideal(1))
        False
        sage: _is_indefinite_with_discriminant(K, w^2 - 3, F(-1), F.ideal(1))
        True
    """
    signs_a, signs_b = K.signs(a), K.signs(b)
    if signs_a[0] < 0:
        return False
    if any(sa > 0 or sb > 0 for sa, sb in zip(signs_a[1:], signs_b[1:])):
        return False
    return QuaternionAlgebra(K.field(), a, b).discriminant() == D


def _pari_invariants(K, primes, split=False):
    r"""
    Return `(a, b)` such that `(a, b)` is ramified exactly at ``primes`` and
    at the real places, except at the first real place if ``split`` is
    true, computed by PARI from the Hasse invariants.

    PARI's ``alginit`` builds the algebra as a cyclic algebra
    `(L/F, \sigma, b)`. Its splitting field `L` is given by a polynomial
    `x^2 + px + q`, so `L = F(\sqrt a)` with `a = p^2/4 - q`. When ``split``
    is true, `a` and `b` are swapped if needed, so that `a` is positive at
    the first real place.

    EXAMPLES:

    Rational `a` and `b` cannot ramify at a prime that is inert over `\QQ`,
    so `(2)(3)` over `\QQ(\sqrt 5)` needs `a` and `b` outside `\QQ`::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: from hilbert_modular_forms.quaternion import _pari_invariants
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: a, b = _pari_invariants(TotallyRealFieldData(F), [F.ideal(2), F.ideal(3)])
        sage: QuaternionAlgebra(F, a, b).discriminant()
        Fractional ideal (6)

    With ``split``, the algebra is split at the first real place::

        sage: K = TotallyRealFieldData(F)
        sage: a, b = _pari_invariants(K, [F.ideal(2)], split=True)
        sage: K.signs(a)[0], [K.signs(c)[1] for c in (a, b)]
        (1, [-1, -1])
        sage: QuaternionAlgebra(F, a, b).discriminant()
        Fractional ideal (2)
    """
    F = K.field()
    half = QQ((1, 2))
    hasse_finite = [[P.pari_prime() for P in primes], [half] * len(primes)]
    hasse_infinite = [half] * K.degree()
    if split:
        # PARI orders the real places by its own polynomial: find the one
        # where the generator of F is smallest, Sage's first real place
        values = list(pari.nfeltembed(F.pari_nf(), F.gen()))
        hasse_infinite[values.index(min(values))] = 0
    with _fixed_pari_seed():
        al = pari.alginit(F.pari_nf(), [2, hasse_finite, hasse_infinite], flag=0)
    C = _Coordinates(QuaternionAlgebra(F, -1, -1))
    X = pari('x')
    polynomial = pari.algsplittingfield(al)[0]
    p = C.field_element_from_pari(pari.polcoef(polynomial, 1, X))
    q = C.field_element_from_pari(pari.polcoef(polynomial, 0, X))
    a, b = p ** 2 / 4 - q, C.field_element_from_pari(pari.algb(al))
    if split and K.signs(a)[0] < 0:
        a, b = b, a
    return a, b


def definite_quaternion_algebra(F, primes=()):
    r"""
    Return a quaternion algebra over ``F`` that is ramified exactly at the
    real places of ``F`` and at ``primes``.

    Such an algebra is *totally definite*: at every real place it becomes
    Hamilton's quaternions. It exists exactly when the number of ramified
    places is even, that is, when the degree of ``F`` and the number of
    primes have the same parity. It is unique up to isomorphism.

    INPUT:

    - ``F`` -- a totally real number field (for `\QQ`, a field of degree 1)
    - ``primes`` -- (default: no primes) a list of distinct prime ideals of
      ``F``, or generators of them

    OUTPUT: Sage's ``QuaternionAlgebra(F, a, b)``, with `a` and `b` totally
    negative

    ALGORITHM:

    First a short search among small `a` and `b`: rational integers, and the
    negatives of totally positive generators of the product of ``primes``.
    The discriminant of each candidate is computed by Sage. If none fits,
    PARI builds the algebra from its Hasse invariants (``alginit``); its `a`
    and `b` can be large.

    EXAMPLES:

    Over `\QQ(\sqrt 5)` the algebra `(-1, -1)` is ramified only at the two real
    places. Over `\QQ(\sqrt{17})` it is also ramified at the primes above 2,
    so another algebra is returned::

        sage: from hilbert_modular_forms import definite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: definite_quaternion_algebra(F)
        Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
        sage: B = definite_quaternion_algebra(NumberField(x^2 - 17, 'a')); B
        Quaternion Algebra (-1, -3) with base ring Number Field in a with defining polynomial x^2 - 17
        sage: B.discriminant(), B.is_totally_definite()
        (Fractional ideal (1), True)

    A field of odd degree needs an odd number of primes. Over the real
    subfield of `\QQ(\zeta_7)`, take the prime above 7::

        sage: K.<a> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: P = K.primes_above(7)[0]
        sage: B = definite_quaternion_algebra(K, [P])
        sage: B.discriminant() == P, B.is_totally_definite()
        (True, True)

    Over `\QQ`, as a field of degree 1::

        sage: definite_quaternion_algebra(NumberField(x - 1, 'a'), [11])
        Quaternion Algebra (-1, -11) with base ring Number Field in a with defining polynomial x - 1

    Rational `a` and `b` cannot ramify at a prime of `F` that is inert over
    `\QQ`. For the primes `(2)` and `(3)` of `\QQ(\sqrt 5)` the algebra comes
    from PARI::

        sage: B = definite_quaternion_algebra(F, [2, 3])
        sage: B.discriminant(), B.is_totally_definite()
        (Fractional ideal (6), True)

    TESTS::

        sage: definite_quaternion_algebra(F, [2])
        Traceback (most recent call last):
        ...
        ValueError: over Number Field in w with defining polynomial x^2 - x - 1 the number of primes must be even
        sage: definite_quaternion_algebra(K)
        Traceback (most recent call last):
        ...
        ValueError: over Number Field in a with defining polynomial x^3 + x^2 - 2*x - 1 the number of primes must be odd
        sage: definite_quaternion_algebra(F, [4, 2*w - 1])
        Traceback (most recent call last):
        ...
        ValueError: Fractional ideal (4) is not a prime ideal
        sage: definite_quaternion_algebra(F, [2, -2])
        Traceback (most recent call last):
        ...
        ValueError: the primes must be distinct
        sage: definite_quaternion_algebra(NumberField(x^2 + 1, 'i'))
        Traceback (most recent call last):
        ...
        ValueError: Number Field in i with defining polynomial x^2 + 1 is not totally real
    """
    K = TotallyRealFieldData(F)
    primes = [F.ideal(P) for P in primes]
    for P in primes:
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
    if len(set(primes)) != len(primes):
        raise ValueError("the primes must be distinct")
    n = K.degree()
    if (n + len(primes)) % 2:
        parity = "even" if n % 2 == 0 else "odd"
        raise ValueError(f"over {F} the number of primes must be {parity}")
    D = prod(primes, F.ideal(1))
    small = [F(c) for c in (-1, -2, -3, -5, -6, -7, -10, -11, -13, -14, -15)]
    b_candidates = []
    if primes:
        g = K.totally_positive_generator(D)
        if g is not None:
            b_candidates = [-c * g for c in (1, 2, 3, 5)]
    b_candidates += small
    for b in b_candidates:
        for position, a in enumerate(small):
            if b in small and position > small.index(b):
                break
            if _is_definite_with_discriminant(K, a, b, D):
                return QuaternionAlgebra(F, a, b)
    a, b = _pari_invariants(K, primes)
    if not _is_definite_with_discriminant(K, a, b, D):
        raise RuntimeError("PARI returned an algebra with the wrong ramification")
    return QuaternionAlgebra(F, a, b)


def _first_place_candidates(K, count=12):
    r"""
    Return some small integral elements of `F` that are positive at the
    first real place and negative at the others.

    These are units with this sign, if there are any, then elements with
    coefficients of absolute value at most 2 in the power basis, by
    increasing absolute norm, and their multiples by 2, 3 and 5.

    EXAMPLES::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: from hilbert_modular_forms.quaternion import _first_place_candidates
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: K = TotallyRealFieldData(F)
        sage: c = _first_place_candidates(K)
        sage: all(K.signs(a) == (1, -1, -1) for a in c)
        True
        sage: _first_place_candidates(TotallyRealFieldData(NumberField(x - 1, 'a')))[:5]
        [1, 2, 3, 5, 6]
    """
    F = K.field()
    n = K.degree()
    wanted = (1,) + (-1,) * (n - 1)
    if n == 1:
        return [F(c) for c in (1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23)]
    found = []
    units = K.units()
    for signs in itertools.product([0, 1], repeat=len(units)):
        u = prod((v for v, e in zip(units, signs) if e), F.one())
        for v in (u, -u):
            if K.signs(v) == wanted:
                found.append(v)
    g = F.gen()
    small = []
    for coefficients in itertools.product(range(-2, 3), repeat=n):
        a = sum(c * g ** t for t, c in enumerate(coefficients))
        if a and K.signs(a) == wanted:
            small.append(a)
    small.sort(key=lambda a: (abs(a.norm()), str(a)))
    for a in small[:count]:
        if a not in found:
            found.append(a)
    found += [c * a for c in (2, 3, 5) for a in small[:count // 2]]
    return found


def indefinite_quaternion_algebra(F, primes=()):
    r"""
    Return a quaternion algebra over ``F`` that is split at the first real
    place of ``F``, ramified at the other real places, and ramified at the
    primes ``primes`` and nowhere else.

    Its units of reduced norm 1 act on the upper half-plane through the
    split real place, and give the Shimura curves of Phase 9. Such an
    algebra exists exactly when the number of ramified places is even, that
    is, when the degree of ``F`` minus 1 and the number of primes have the
    same parity. It is unique up to isomorphism. Over a field of degree 1 it
    needs at least two primes, since otherwise it is the matrix algebra.

    The real places are in the order of ``F.real_embeddings()``, which is
    the order of the entries of a weight.

    INPUT:

    - ``F`` -- a totally real number field (for `\QQ`, a field of degree 1)
    - ``primes`` -- (default: no primes) a list of distinct prime ideals of
      ``F``, or generators of them

    OUTPUT: Sage's ``QuaternionAlgebra(F, a, b)``, with `a` positive at the
    first real place and both `a` and `b` negative at the others

    ALGORITHM:

    As for :func:`definite_quaternion_algebra`: first a short search among
    small `a` and `b`, then PARI's ``alginit`` with the Hasse invariants.

    EXAMPLES:

    Over the cubic field of discriminant 1101 of Greenberg and Voight, there
    is an algebra that is ramified at two of the three real places and at no
    prime::

        sage: from hilbert_modular_forms import TotallyRealFieldData, indefinite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
        sage: B = indefinite_quaternion_algebra(F); B
        Quaternion Algebra (-w - 2, -1) with base ring Number Field in w with defining polynomial x^3 - x^2 - 9*x + 12
        sage: a, b = B.invariants()
        sage: K = TotallyRealFieldData(F)
        sage: K.signs(a), K.signs(b), B.discriminant()
        ((1, -1, -1), (-1, -1, -1), Fractional ideal (1))

    Over `\QQ`, as a field of degree 1, the algebra of discriminant 6 is
    the one that Voight uses for the Shimura curve `X_0^6(13)`::

        sage: indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
        Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1

    A field of even degree needs an odd number of primes::

        sage: L.<u> = NumberField(x^2 - x - 1)
        sage: B = indefinite_quaternion_algebra(L, [2]); B.discriminant()
        Fractional ideal (2)

    TESTS:

    The algebras of a few fields, with and without primes::

        sage: for f, P in [(x^3 + x^2 - 2*x - 1, []), (x^3 - x^2 - 12*x - 11, []),
        ....:              (x^3 - 3*x - 1, [3, 17]), (x^5 - x^4 - 4*x^3 + 3*x^2 + 3*x - 1, [])]:
        ....:     E = NumberField(f, 'w')
        ....:     primes = [E.ideal(p).factor()[0][0] for p in P]
        ....:     B = indefinite_quaternion_algebra(E, primes)
        ....:     K = TotallyRealFieldData(E)
        ....:     a, b = B.invariants()
        ....:     print(K.signs(a)[0] > 0, all(K.signs(a)[t] < 0 and K.signs(b)[t] < 0 for t in range(1, E.degree())),
        ....:           B.discriminant() == prod(primes, E.ideal(1)))
        True True True
        True True True
        True True True
        True True True

        sage: indefinite_quaternion_algebra(F, [F.primes_above(2)[0]])
        Traceback (most recent call last):
        ...
        ValueError: over Number Field in w with defining polynomial x^3 - x^2 - 9*x + 12 the number of primes must be even
        sage: indefinite_quaternion_algebra(L)
        Traceback (most recent call last):
        ...
        ValueError: over Number Field in u with defining polynomial x^2 - x - 1 the number of primes must be odd
        sage: indefinite_quaternion_algebra(NumberField(x - 1, 'a'))
        Traceback (most recent call last):
        ...
        ValueError: over a field of degree 1 at least two primes are needed
        sage: indefinite_quaternion_algebra(L, [4])
        Traceback (most recent call last):
        ...
        ValueError: Fractional ideal (4) is not a prime ideal
    """
    K = TotallyRealFieldData(F)
    primes = [F.ideal(P) for P in primes]
    for P in primes:
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
    if len(set(primes)) != len(primes):
        raise ValueError("the primes must be distinct")
    n = K.degree()
    if (n - 1 + len(primes)) % 2:
        parity = "even" if n % 2 == 1 else "odd"
        raise ValueError(f"over {F} the number of primes must be {parity}")
    if n == 1 and not primes:
        raise ValueError("over a field of degree 1 at least two primes are needed")
    D = prod(primes, F.ideal(1))
    b_candidates = [F(c) for c in (-1, -2, -3, -5, -6, -7, -10, -11)]
    if primes:
        g = K.totally_positive_generator(D)
        if g is not None:
            b_candidates += [-c * g for c in (1, 2, 3)]
    a_candidates = _first_place_candidates(K)
    tries = 0
    for b in b_candidates:
        for a in a_candidates:
            tries += 1
            if tries > 200:
                break
            if _is_indefinite_with_discriminant(K, a, b, D):
                return QuaternionAlgebra(F, a, b)
    a, b = _pari_invariants(K, primes, split=True)
    if not _is_indefinite_with_discriminant(K, a, b, D):
        raise RuntimeError("PARI returned an algebra with the wrong ramification")
    return QuaternionAlgebra(F, a, b)


def maximal_order(B):
    r"""
    Return a maximal order of the quaternion algebra ``B``.

    The order is computed by PARI (``alginit``) and then converted to Sage's
    coordinates. It is computed once for each algebra.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real number field

    OUTPUT: a :class:`QuaternionOrderNF`

    EXAMPLES::

        sage: from hilbert_modular_forms import maximal_order
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
        sage: O.is_maximal(), O.discriminant()
        (True, Fractional ideal (1))

    The discriminant of a maximal order is the product of the ramified
    primes::

        sage: B = QuaternionAlgebra(NumberField(x - 1, 'a'), -2, -5)
        sage: maximal_order(B).discriminant()
        Fractional ideal (5)

    TESTS::

        sage: maximal_order(QuaternionAlgebra(F, -1, -1)) is maximal_order(QuaternionAlgebra(F, -1, -1))
        True
    """
    return _Coordinates(B).maximal_order()


# ----------------------------------------------------------------------------
# Lattices
# ----------------------------------------------------------------------------

def _new_lattice(cls, coordinates, basis_matrix, **attributes):
    r"""
    Return a new lattice of class ``cls``, without any check.

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _Coordinates, _new_lattice, QuaternionIdealNF
        sage: x = polygen(QQ, 'x')
        sage: C = _Coordinates(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1))
        sage: _new_lattice(QuaternionIdealNF, C, identity_matrix(QQ, 4))
        Fractional ideal generated over Z_F by (1, i, j, k)
    """
    L = cls.__new__(cls)
    L._coordinates = coordinates
    L._basis_matrix = basis_matrix
    for name, value in attributes.items():
        setattr(L, name, value)
    return L


def _lattice_from_module_generators(coordinates, gens):
    r"""
    Return the Hermite normal form of the `\ZZ_F`-module generated by
    ``gens``.

    EXAMPLES::

        sage: from hilbert_modular_forms.quaternion import _Coordinates, _lattice_from_module_generators
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 2)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: _lattice_from_module_generators(_Coordinates(B), [1, i, j, a*k]).diagonal()
        [1, 1, 1, 1, 1, 1, 2, 1]
    """
    C = coordinates
    F = C.field
    rows = []
    for x in gens:
        v = C.vector(x)
        for c in F.ring_of_integers().basis():
            rows.append(v * C.scalar_matrix(c))
    H = _hnf(rows, C.dimension)
    if H.nrows() != C.dimension:
        raise ValueError("the elements do not generate a lattice of full rank")
    return H


class QuaternionLatticeNF(SageObject):
    r"""
    A `\ZZ_F`-lattice of full rank in a quaternion algebra over a totally
    real field `F`.

    This is the common base of :class:`QuaternionOrderNF` and
    :class:`QuaternionIdealNF`; it is not meant to be used directly. A lattice
    is stored by a `\ZZ`-basis of rank `4n`, where `n = [F : \QQ]`.

    EXAMPLES::

        sage: from hilbert_modular_forms import maximal_order
        sage: from hilbert_modular_forms.quaternion import QuaternionLatticeNF
        sage: x = polygen(QQ, 'x')
        sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
        sage: isinstance(O, QuaternionLatticeNF)
        True
        sage: len(O.basis())
        8
    """
    _left_order = None
    _right_order = None

    def algebra(self):
        r"""
        Return the quaternion algebra that contains ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1)).algebra()
            Quaternion Algebra (-1, -1) with base ring Number Field in a with defining polynomial x^2 - 2
        """
        return self._coordinates.algebra

    def base_field(self):
        r"""
        Return the field `F` over which the algebra is defined.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1)).base_field()
            Number Field in a with defining polynomial x^2 - 2
        """
        return self._coordinates.field

    def basis_matrix(self):
        r"""
        Return the matrix whose rows are the coordinates of a `\ZZ`-basis of
        ``self``, in Hermite normal form.

        The coordinates of `x_0 + x_1 i + x_2 j + x_3 k` are those of
        `x_0, x_1, x_2, x_3` in the power basis of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            sage: O.basis_matrix()
            [1/2 1/2 1/2 1/2]
            [  0   1   0   0]
            [  0   0   1   0]
            [  0   0   0   1]
        """
        return self._basis_matrix

    def basis(self):
        r"""
        Return a `\ZZ`-basis of ``self``: the elements given by the rows of
        :meth:`basis_matrix`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2]).basis()
            (1/2 + 1/2*i + 1/2*j + 1/2*k, i, j, k)
        """
        return tuple(self._coordinates.element(r) for r in self._basis_matrix.rows())

    @cached_method
    def _inverse_basis_matrix(self):
        r"""
        Return the inverse of :meth:`basis_matrix`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            sage: O._inverse_basis_matrix() * O.basis_matrix() == 1
            True
        """
        return self._basis_matrix.inverse()

    def coordinates(self, x):
        r"""
        Return the coordinates of ``x`` in the `\ZZ`-basis of ``self``.

        They are integers exactly when ``x`` lies in ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            sage: O.coordinates(1)
            (2, -1, -1, -1)
            sage: O.coordinates(1/2)
            (1, -1/2, -1/2, -1/2)
        """
        return self._coordinates.vector(x) * self._inverse_basis_matrix()

    def __contains__(self, x):
        r"""
        Return whether ``x`` lies in ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            sage: (1 + i + j + k)/2 in O, (1 + i)/2 in O
            (True, False)
        """
        try:
            return self.coordinates(x).denominator() == 1
        except (TypeError, ValueError):
            return False

    def is_contained_in(self, other):
        r"""
        Return whether ``self`` is contained in the lattice ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: (O * F.ideal(2)).is_contained_in(O), O.is_contained_in(O * F.ideal(2))
            (True, False)
        """
        M = self._basis_matrix * other._inverse_basis_matrix()
        return M.denominator() == 1

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are the same lattice.

        An order and an ideal are equal when they are the same lattice.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
            sage: O * O == O, O * 2 == O
            (True, False)
        """
        if not isinstance(other, QuaternionLatticeNF):
            return False
        return (self._coordinates is other._coordinates
                and self._basis_matrix == other._basis_matrix)

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` are different lattices.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
            sage: O != O * 2
            True
        """
        return not self == other

    def __hash__(self):
        r"""
        Return the hash of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
            sage: hash(O) == hash(O * O)
            True
        """
        return hash((self._coordinates, self._basis_matrix))

    @cached_method
    def module_generators(self):
        r"""
        Return a few elements that generate ``self`` as a `\ZZ_F`-module.

        They are taken from the `\ZZ`-basis, in order, keeping each element
        that enlarges the module generated by the ones before it. Since
        ``self`` has rank 4 over `\ZZ_F`, there are at least 4 of them.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, k])
            sage: O.module_generators()
            (1, i, j, k)
        """
        C = self._coordinates
        F = C.field
        integral_basis = [C.scalar_matrix(c) for c in F.ring_of_integers().basis()]
        generators = []
        rows = []
        rank_and_matrix = None
        for v in self._basis_matrix.rows():
            new_rows = rows + [v * M for M in integral_basis]
            H = _hnf(new_rows, C.dimension)
            if rank_and_matrix is not None and H == rank_and_matrix:
                continue
            generators.append(C.element(v))
            rows = list(H.rows())
            rank_and_matrix = H
            if H == self._basis_matrix:
                break
        return tuple(generators)

    def _repr_generators(self):
        r"""
        Return the module generators of ``self`` as a string.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: QuaternionOrderNF(B, [1, i, j, k])._repr_generators()
            '(1, i, j, k)'
        """
        return "(" + ", ".join(str(g) for g in self.module_generators()) + ")"

    def _scale(self, ideal):
        r"""
        Return the lattice `\mathfrak a L`, for a fractional ideal
        `\mathfrak a` of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: O._scale(F.ideal(2)).norm()
            Fractional ideal (4)
        """
        C = self._coordinates
        ideal = C.field.ideal(ideal)
        if ideal.is_zero():
            raise ValueError("the ideal must be nonzero")
        rows = []
        for c in ideal.basis():
            rows.extend((self._basis_matrix * C.scalar_matrix(c)).rows())
        return _new_lattice(QuaternionIdealNF, C, _hnf(rows, C.dimension),
                            _left_order=self._left_order_if_known(),
                            _right_order=self._right_order_if_known())

    def _left_order_if_known(self):
        r"""
        Return the left order of ``self`` if it is already known, and
        ``None`` otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O._left_order_if_known() is O
            True
        """
        return self._left_order

    def _right_order_if_known(self):
        r"""
        Return the right order of ``self`` if it is already known, and
        ``None`` otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O._right_order_if_known() is O
            True
        """
        return self._right_order

    def __mul__(self, other):
        r"""
        Return the product of ``self`` and ``other``.

        INPUT:

        - ``other`` -- a lattice, an element of the algebra, an element of
          `F`, or a nonzero fractional ideal of `F`

        OUTPUT:

        A :class:`QuaternionIdealNF`. The product `LM` of two lattices is the
        lattice spanned by the products `xy` with `x \in L` and `y \in M`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: (O * O) == O
            True
            sage: (O * (1 + i)).norm()
            Fractional ideal (2)
            sage: (O * F.ideal(w + 2)).norm()
            Fractional ideal (5)
            sage: ((2*w - 1) * O) == O * F.ideal(2*w - 1)
            True

        TESTS::

            sage: O * 0
            Traceback (most recent call last):
            ...
            ValueError: the elements do not generate a lattice of full rank
            sage: O * maximal_order(QuaternionAlgebra(F, -1, -3))
            Traceback (most recent call last):
            ...
            ValueError: the lattices are in different algebras
        """
        C = self._coordinates
        if isinstance(other, QuaternionLatticeNF):
            if other._coordinates is not C:
                raise ValueError("the lattices are in different algebras")
            rows = []
            for v in other._basis_matrix.rows():
                rows.extend((self._basis_matrix * C.right_matrix(v)).rows())
            return _new_lattice(QuaternionIdealNF, C, _hnf(rows, C.dimension))
        if isinstance(other, NumberFieldFractionalIdeal):
            return self._scale(other)
        try:
            x = C.algebra(other)
        except (TypeError, ValueError):
            return NotImplemented
        H = _hnf((self._basis_matrix * C.right_matrix(C.vector(x))).rows(),
                 C.dimension)
        if H.nrows() != C.dimension:
            raise ValueError("the elements do not generate a lattice of full rank")
        return _new_lattice(QuaternionIdealNF, C, H,
                            _left_order=self._left_order_if_known())

    def __rmul__(self, other):
        r"""
        Return the product of ``other`` and ``self``, for an element
        ``other`` of the algebra or of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = (1 + i) * O; I.norm()
            Fractional ideal (2)
            sage: I.right_order() == O
            True
        """
        C = self._coordinates
        try:
            x = C.algebra(other)
        except (TypeError, ValueError):
            return NotImplemented
        H = _hnf((self._basis_matrix * C.left_matrix(C.vector(x))).rows(),
                 C.dimension)
        if H.nrows() != C.dimension:
            raise ValueError("the elements do not generate a lattice of full rank")
        return _new_lattice(QuaternionIdealNF, C, H,
                            _right_order=self._right_order_if_known())

    def _order_from_conditions(self, matrices):
        r"""
        Return the order of the `x` with `x b \in L` (or `b x \in L`) for all
        `b` in the basis of ``self``, given the multiplication matrices.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: C = O._coordinates
            sage: O._order_from_conditions([C.right_matrix(v) for v in O.basis_matrix().rows()]) == O.basis_matrix()
            True
        """
        C = self._coordinates
        inverse = self._inverse_basis_matrix()
        columns = []
        for M in matrices:
            columns.extend((M * inverse).columns())
        return _hnf(_dual(_hnf(columns, C.dimension)).rows(), C.dimension)

    def left_order(self):
        r"""
        Return the left order of ``self``: the `x` in the algebra with
        `xL \subseteq L`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O * (1 + j)
            sage: I.left_order() == O
            True
            sage: I.right_order() == O
            False
            sage: I.right_order() == (1 + j)^-1 * O * (1 + j)
            True
        """
        if self._left_order is None:
            C = self._coordinates
            H = self._order_from_conditions(
                [C.right_matrix(v) for v in self._basis_matrix.rows()])
            self._left_order = _new_lattice(QuaternionOrderNF, C, H)
        return self._left_order

    def right_order(self):
        r"""
        Return the right order of ``self``: the `x` in the algebra with
        `Lx \subseteq L`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O.right_ideal([2, 1 + i])
            sage: I.right_order() is O
            True
            sage: I.left_order().is_maximal()
            True
        """
        if self._right_order is None:
            C = self._coordinates
            H = self._order_from_conditions(
                [C.left_matrix(v) for v in self._basis_matrix.rows()])
            self._right_order = _new_lattice(QuaternionOrderNF, C, H)
        return self._right_order

    @cached_method
    def norm(self):
        r"""
        Return the reduced norm of ``self``: the fractional ideal of `F`
        generated by the reduced norms of its elements.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: O.norm()
            Fractional ideal (1)
            sage: (1 + w*i).reduced_norm()
            w + 2
            sage: (O * (1 + w*i)).norm() == F.ideal(w + 2)
            True
            sage: (O * F.ideal(1/2)).norm()
            Fractional ideal (1/4)

        ALGORITHM:

        The norm is generated by `\mathrm{nrd}(b)` and
        `\mathrm{trd}(b \bar c)` for `b, c` in a `\ZZ`-basis, because
        `\mathrm{nrd}(x + y) = \mathrm{nrd}(x) + \mathrm{nrd}(y) +
        \mathrm{trd}(x \bar y)`.
        """
        basis = self.basis()
        F = self.base_field()
        generators = [x.reduced_norm() for x in basis]
        for x, y in itertools.combinations(basis, 2):
            generators.append((x * y.conjugate()).reduced_trace())
        return F.ideal(generators)

    def conjugate(self):
        r"""
        Return the lattice of the conjugates `\bar x` of the elements of
        ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O * (1 + j)
            sage: I.conjugate() == (1 - j) * O
            True
            sage: I.conjugate().left_order() == I.right_order()
            True
        """
        C = self._coordinates
        H = _hnf((self._basis_matrix * C.conjugation).rows(), C.dimension)
        return _new_lattice(QuaternionIdealNF, C, H,
                            _left_order=self._right_order_if_known(),
                            _right_order=self._left_order_if_known())

    def _gram_matrix(self, nu):
        r"""
        Return the Gram matrix of `x \mapsto \mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)
        /\nu)` on the `\ZZ`-basis of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])._gram_matrix(1)
            [  1 1/2 1/2 1/2]
            [1/2   1   0   0]
            [1/2   0   1   0]
            [1/2   0   0   1]
        """
        C = self._coordinates
        H = self._basis_matrix
        return H * C.gram_matrix(C.field(nu)) * H.transpose()

    def _check_definite(self):
        r"""
        Raise an error if the algebra is not totally definite.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, 3))
            sage: O._check_definite()
            Traceback (most recent call last):
            ...
            ValueError: the quaternion algebra must be totally definite
        """
        a, b = self._coordinates.invariants
        K = self._coordinates.field_data
        if any(s > 0 for s in K.signs(a)) or any(s > 0 for s in K.signs(b)):
            raise ValueError("the quaternion algebra must be totally definite")

    def short_vectors(self, bound, nu=1):
        r"""
        Return the nonzero elements `x` of ``self``, up to sign, with
        `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)/\nu) \leq` ``bound``.

        In a totally definite algebra, `x \mapsto \mathrm{Tr}_{F/\QQ}
        (\mathrm{nrd}(x)/\nu)` is a positive definite quadratic form on the
        lattice for every totally positive `\nu`, so these elements are
        finitely many. They are found with PARI's ``qfminim``.

        INPUT:

        - ``bound`` -- a rational number
        - ``nu`` -- (default: 1) a totally positive element of `F`

        OUTPUT:

        A list of pairs ``(value, x)``, sorted by the value
        `\mathrm{Tr}(\mathrm{nrd}(x)/\nu)`. Of `x` and `-x` only one is
        listed.

        EXAMPLES:

        In the icosian ring, the elements of reduced norm 1 are the 120
        units of the binary icosahedral group. They have
        `\mathrm{Tr}(\mathrm{nrd}(x)) = 2`, the smallest possible value::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: S = O.short_vectors(2)
            sage: len(S), set(value for value, _ in S)
            (60, {2})
            sage: all(y.reduced_norm() == 1 for _, y in S)
            True

        TESTS::

            sage: O.short_vectors(2, nu=-1)
            Traceback (most recent call last):
            ...
            ValueError: nu must be totally positive
        """
        found = short_vectors(self._gram_matrix(self._check_nu(nu)), bound)
        elements = self._elements([v for _, v in found])
        return [(value, x) for (value, _), x in zip(found, elements)]

    def _check_nu(self, nu):
        r"""
        Return ``nu`` as an element of `F`, after checking that the algebra is
        totally definite and that ``nu`` is totally positive.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O._check_nu(3)
            3
            sage: O._check_nu(-3)
            Traceback (most recent call last):
            ...
            ValueError: nu must be totally positive
        """
        self._check_definite()
        C = self._coordinates
        nu = C.field(nu)
        if not C.field_data.is_totally_positive(nu):
            raise ValueError("nu must be totally positive")
        return nu

    def _elements(self, vectors):
        r"""
        Return the elements of `B` with the given coordinate vectors in the
        `\ZZ`-basis of ``self``.

        The vectors are converted with one matrix product, which is much
        faster than one product for each vector.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O._elements([[1, 0, 0, 0], [0, 1, 0, 0]]) == list(O.basis()[:2])
            True
            sage: O._elements([])
            []
        """
        if not vectors:
            return []
        C = self._coordinates
        rows = (matrix(QQ, vectors) * self._basis_matrix).rows()
        return [C.element(row) for row in rows]

    def _vectors_of_norm(self, nu):
        r"""
        Return the coordinate vectors, in the `\ZZ`-basis of ``self``, of
        the elements `x` with `\mathrm{nrd}(x) = \nu`, up to sign.

        Such `x` have `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)\,g^s/\nu) =
        \mathrm{Tr}_{F/\QQ}(g^s)` for `s = 0, \ldots, n - 1`, where `g`
        generates `F`, and these conditions characterize them. The first one
        bounds the search, and the vectors found are checked one at a time
        (:func:`~hilbert_modular_forms.enumeration.vectors_with_values`), so
        the memory needed grows only with the number of solutions.

        INPUT:

        - ``nu`` -- a totally positive element of `F`

        OUTPUT:

        A list of tuples of integers, each with a positive first nonzero
        entry.

        EXAMPLES:

        The icosian ring has 600 elements of reduced norm 3, up to sign: 120
        for each of the `N(3) + 1 = 10` neighbours at `(3)`::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: vectors = O._vectors_of_norm(3); len(vectors)
            600
            sage: all(y.reduced_norm() == 3 for y in O._elements(vectors[:10]))
            True
        """
        nu = self._check_nu(nu)
        C = self._coordinates
        g = C.field.gen()
        grams = [self._gram_matrix(nu / g ** s) for s in range(C.n)]
        return vectors_with_values(grams, [(g ** s).trace() for s in range(C.n)])

    def _elements_of_value(self, value, nu=1, limit=None):
        r"""
        Return the elements `x` of ``self``, up to sign, with
        `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)/\nu)` equal to ``value``.

        This is :meth:`short_vectors` with the other values left out before
        the vectors are converted to elements of `B`, which saves time.

        INPUT:

        - ``value`` -- a rational number
        - ``nu`` -- (default: 1) a totally positive element of `F`
        - ``limit`` -- (default: ``None``) if given, return at most this
          many elements

        EXAMPLES:

        In the icosian ring, the value 2 with `\nu = 1` gives the 120 units,
        and with `\nu = 2` the 600 elements of reduced norm 2, up to sign::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: len(O._elements_of_value(2)), len(O._elements_of_value(2, nu=2))
            (60, 300)
            sage: len(O._elements_of_value(2, limit=1))
            1
        """
        found = [v for t, v in short_vectors(self._gram_matrix(self._check_nu(nu)), value)
                 if t == value]
        if limit is not None:
            found = found[:limit]
        return self._elements(found)


# ----------------------------------------------------------------------------
# Orders
# ----------------------------------------------------------------------------

class QuaternionOrderNF(QuaternionLatticeNF):
    r"""
    An order in a quaternion algebra over a totally real field `F`.

    An order `\mathcal O` of `B` is a subring that contains `\ZZ_F` and is a
    `\ZZ_F`-lattice of full rank. It is stored by a `\ZZ`-basis of rank
    `4n`, where `n = [F:\QQ]`.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real field `F`
    - ``gens`` -- elements of ``B`` that generate the order as a
      `\ZZ_F`-module
    - ``check`` -- (default: ``True``) whether to check that the module is a
      ring that contains 1

    EXAMPLES:

    The icosian ring is a maximal order of `(-1, -1)` over `\QQ(\sqrt 5)`.
    With `\bar w = 1 - w` it is spanned over `\ZZ_F` by
    `(1 - \bar w i + w j)/2`, `(-\bar w i + j + w k)/2`,
    `(w i - \bar w j + k)/2` and `(i + w j - \bar w k)/2`::

        sage: from hilbert_modular_forms import QuaternionOrderNF
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: v = 1 - w
        sage: O = QuaternionOrderNF(B, [(1 - v*i + w*j)/2, (-v*i + j + w*k)/2,
        ....:                           (w*i - v*j + k)/2, (i + w*j - v*k)/2])
        sage: O.is_maximal()
        True
        sage: O.unit_group().order()
        60

    The Lipschitz quaternions `\ZZ_F\langle i, j\rangle` form an order of
    discriminant `(4)`. It is not maximal::

        sage: L = QuaternionOrderNF(B, [1, i, j, k]); L
        Order of Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1 generated over Z_F by (1, i, j, k)
        sage: L.discriminant()
        Fractional ideal (4)
        sage: L.maximal_order().is_maximal()
        True

    TESTS::

        sage: QuaternionOrderNF(B, [1, i, j, k/2])
        Traceback (most recent call last):
        ...
        ValueError: the module is not closed under multiplication
        sage: QuaternionOrderNF(B, [2, i, j, k])
        Traceback (most recent call last):
        ...
        ValueError: the module does not contain 1
        sage: QuaternionOrderNF(B, [1, i, j])
        Traceback (most recent call last):
        ...
        ValueError: the elements do not generate a lattice of full rank
    """
    _eichler_level = None

    def __init__(self, B, gens, check=True):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: O = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            sage: TestSuite(O).run()
        """
        C = _Coordinates(B)
        self._coordinates = C
        self._basis_matrix = _lattice_from_module_generators(C, gens)
        if check:
            inverse = self._inverse_basis_matrix()
            if (C.vector(1) * inverse).denominator() != 1:
                raise ValueError("the module does not contain 1")
            for v in self._basis_matrix.rows():
                M = self._basis_matrix * C.right_matrix(v) * inverse
                if M.denominator() != 1:
                    raise ValueError("the module is not closed under multiplication")

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
            Order of Quaternion Algebra (-1, -1) with base ring Number Field in a with defining polynomial x - 1 generated over Z_F by (1/2 + 1/2*i + 1/2*j + 1/2*k, i, j, k)
        """
        return f"Order of {self.algebra()} generated over Z_F by {self._repr_generators()}"

    def _left_order_if_known(self):
        r"""
        Return ``self``, the left order of an order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.left_order() is O
            True
        """
        return self

    def _right_order_if_known(self):
        r"""
        Return ``self``, the right order of an order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.right_order() is O
            True
        """
        return self

    def left_order(self):
        r"""
        Return ``self``, which is its own left order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.left_order() is O
            True
        """
        return self

    def right_order(self):
        r"""
        Return ``self``, which is its own right order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.right_order() is O
            True
        """
        return self

    def _discriminant_norm(self):
        r"""
        Return the absolute norm of the discriminant of ``self``.

        The `\ZZ`-lattice ``self`` has discriminant
        `\det(\mathrm{Tr}_{F/\QQ}\,\mathrm{trd}(b_k \bar b_l)) =
        d_F^4 \, N(\mathrm{disc}(\mathcal O))^2`, where `d_F` is the
        discriminant of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))._discriminant_norm()
            11
        """
        C = self._coordinates
        n = C.n
        square = abs(2 ** (4 * n) * self._gram_matrix(1).det()) / C.field.discriminant() ** 4
        return ZZ(square.sqrt())

    @cached_method
    def discriminant(self):
        r"""
        Return the (reduced) discriminant of ``self``, an ideal of `\ZZ_F`.

        A maximal order has discriminant equal to the product of the primes
        where the algebra is ramified. An Eichler order of level
        `\mathfrak N` in it has discriminant `\mathfrak D \mathfrak N`.

        ALGORITHM:

        The discriminant is generated by the elements
        `\mathrm{trd}((xy - yx)z)` for `x, y, z` in the order
        ([Voi2021]_, Lemma 15.4.7); it is enough to take `x, y, z` in a
        `\ZZ`-basis. The search stops when the norm of the ideal they
        generate equals the norm of the discriminant, which is known from
        a determinant.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: O.discriminant()
            Fractional ideal (1)
            sage: O.eichler_order(5*w - 3).discriminant() == F.ideal(5*w - 3)
            True
        """
        F = self.base_field()
        target = self._discriminant_norm()
        ideal = F.ideal(0)
        for x, y, z in itertools.combinations(self.basis(), 3):
            t = ((x * y - y * x) * z).reduced_trace()
            if t:
                ideal = ideal + F.ideal(t)
                if ideal.norm() == target:
                    return ideal
        raise RuntimeError("the discriminant was not found")

    @cached_method
    def is_maximal(self):
        r"""
        Return whether ``self`` is a maximal order.

        An order is maximal exactly when its discriminant is the product of
        the primes where the algebra is ramified. Only the norms of the two
        ideals are compared, since every order is contained in a maximal one.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: maximal_order(B).is_maximal()
            True
            sage: QuaternionOrderNF(B, [1, i, j, k]).is_maximal()
            False
        """
        return self._discriminant_norm() == self.algebra().discriminant().norm()

    def maximal_order(self):
        r"""
        Return a maximal order that contains ``self``.

        ALGORITHM:

        Let `\mathcal M` be the maximal order of :func:`maximal_order`. The
        lattice `\mathcal M \mathcal O` has left order `\mathcal M`, so it is
        invertible, and its right order is maximal and contains
        `\mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 2)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: L = QuaternionOrderNF(B, [1, i, j, k])
            sage: M = L.maximal_order()
            sage: M.is_maximal(), L.is_contained_in(M)
            (True, True)
        """
        if self.is_maximal():
            return self
        M = maximal_order(self.algebra())
        order = (M * self).right_order()
        order._eichler_level = self.base_field().ideal(1)
        return order

    def eichler_level(self):
        r"""
        Return the level of ``self`` as an Eichler order, if it is known.

        A maximal order has level `(1)`, and an order made by
        :meth:`eichler_order` knows its level. For other orders the level is
        not computed, and ``None`` is returned.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionOrderNF, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: O.eichler_level()
            Fractional ideal (1)
            sage: O.eichler_order(3).eichler_level()
            Fractional ideal (3)
            sage: QuaternionOrderNF(B, [1, i, j, k]).eichler_level() is None
            True
        """
        if self._eichler_level is None and self.is_maximal():
            self._eichler_level = self.base_field().ideal(1)
        return self._eichler_level

    def unit_group(self):
        r"""
        Return the unit group `\mathcal O^\times / \ZZ_F^\times` of ``self``.

        The algebra must be totally definite; then this group is finite.

        OUTPUT: a :class:`~hilbert_modular_forms.unit_group.QuaternionUnitGroup`

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 2)
            sage: G = maximal_order(QuaternionAlgebra(F, -1, -1)).unit_group(); G
            Unit group of order 24 of an order in Quaternion Algebra (-1, -1) with base ring Number Field in a with defining polynomial x^2 - 2, modulo the units of Z_F
            sage: G.as_permutation_group().structure_description()
            'S4'
        """
        if self.__dict__.get('_unit_group') is None:
            from hilbert_modular_forms.unit_group import QuaternionUnitGroup
            self._unit_group = QuaternionUnitGroup(self)
        return self._unit_group

    def local_splitting(self, N):
        r"""
        Return an isomorphism `\mathcal O / \mathfrak N \mathcal O \to
        M_2(\ZZ_F/\mathfrak N)`.

        INPUT:

        - ``N`` -- a nonzero integral ideal of `\ZZ_F`, coprime to the
          discriminant of ``self``, or a generator of it

        OUTPUT: a :class:`~hilbert_modular_forms.splitting.LocalSplitting`,
        computed once for each ideal

        EXAMPLES:

        The entries of the matrices are reduced with ``N.reduce()``, as the
        residues in Sage's ``P1NFList``. For `\mathfrak N = (5w - 3)` the
        residue of 1 is `12w`, since `12w \equiv 1 \pmod{\mathfrak N}`::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: phi = O.local_splitting(5*w - 3)
            sage: phi(1)
            [12*w    0]
            [   0 12*w]
            sage: N = F.ideal(5*w - 3)
            sage: N.reduce(1)
            12*w
            sage: phi(i).det() - i.reduced_norm() in N
            True
        """
        N = self.base_field().ideal(N)
        splittings = self.__dict__.setdefault('_local_splittings', {})
        if N not in splittings:
            from hilbert_modular_forms.splitting import LocalSplitting
            splittings[N] = LocalSplitting(self, N)
        return splittings[N]

    def right_ideal(self, gens):
        r"""
        Return the right ideal `\sum_g g \mathcal O` generated by ``gens``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O.right_ideal([2, 1 + i]); I.norm()
            Fractional ideal (2)
            sage: I.right_order() is O
            True
        """
        C = self._coordinates
        rows = []
        for g in gens:
            rows.extend((self._basis_matrix * C.left_matrix(C.vector(g))).rows())
        H = _hnf(rows, C.dimension)
        if H.nrows() != C.dimension:
            raise ValueError("the elements do not generate a lattice of full rank")
        I = _new_lattice(QuaternionIdealNF, C, H)
        if I.right_order() == self:
            I._right_order = self
        return I

    def left_ideal(self, gens):
        r"""
        Return the left ideal `\sum_g \mathcal O g` generated by ``gens``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O.left_ideal([2, 1 + i]); I.norm()
            Fractional ideal (2)
            sage: I.left_order() is O
            True
        """
        C = self._coordinates
        rows = []
        for g in gens:
            rows.extend((self._basis_matrix * C.right_matrix(C.vector(g))).rows())
        H = _hnf(rows, C.dimension)
        if H.nrows() != C.dimension:
            raise ValueError("the elements do not generate a lattice of full rank")
        I = _new_lattice(QuaternionIdealNF, C, H)
        if I.left_order() == self:
            I._left_order = self
        return I

    def unit_ideal(self):
        r"""
        Return ``self`` as a two-sided ideal of itself.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
            sage: I = O.unit_ideal(); I
            Fractional ideal generated over Z_F by ...
            sage: I == O, I.left_order() is O, I.right_order() is O
            (True, True, True)
        """
        return _new_lattice(QuaternionIdealNF, self._coordinates,
                            self._basis_matrix, _left_order=self,
                            _right_order=self)

    def eichler_order(self, N):
        r"""
        Return the Eichler order of level ``N`` contained in ``self``.

        Let `\varphi : \mathcal O \to M_2(\ZZ_F/\mathfrak N)` be the
        splitting of :meth:`local_splitting`. The Eichler order is the set of
        `x \in \mathcal O` for which `\varphi(x)` is upper triangular. It is
        the intersection of two maximal orders, and its discriminant is
        `\mathfrak D \mathfrak N`.

        INPUT:

        - ``N`` -- a nonzero integral ideal of `\ZZ_F` coprime to the
          discriminant of ``self``, or a generator of it

        OUTPUT: a :class:`QuaternionOrderNF`; ``self`` must be maximal

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, the Eichler order of level `(5w - 3)`, a prime of
        norm 31, has two classes of right ideals [KV2010]_. Their unit groups
        have orders 3 and 5::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: E = O.eichler_order(5*w - 3)
            sage: E.discriminant() == E.eichler_level() == F.ideal(5*w - 3)
            True
            sage: C = E.right_ideal_classes()
            sage: sorted(G.order() for G in C.unit_groups())
            [3, 5]

        TESTS::

            sage: O.eichler_order(1) is O
            True
            sage: E.eichler_order(2)
            Traceback (most recent call last):
            ...
            ValueError: the order must be maximal
        """
        if not self.is_maximal():
            raise ValueError("the order must be maximal")
        F = self.base_field()
        N = F.ideal(N)
        if N == F.ideal(1):
            return self
        C = self._coordinates
        e = self.local_splitting(N).matrix_units()
        rows = []
        for c in F.ring_of_integers().basis():
            for u in (e[0][0], e[0][1], e[1][1]):
                rows.append(C.vector(F(c) * u))
        rows.extend(self._scale(N)._basis_matrix.rows())
        return _new_lattice(QuaternionOrderNF, C, _hnf(rows, C.dimension),
                            _eichler_level=N)

    def theta_series(self, m):
        r"""
        Return the theta series `\sum_{x \in \mathcal O}
        q^{\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x))}`, up to `O(q^{m+1})`.

        Its coefficient of `q^r` is the number of `x \in \mathcal O` with
        `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)) = r`. Conjugate orders have
        the same theta series, so it can show that two orders are not
        conjugate.

        INPUT:

        - ``m`` -- a nonnegative integer

        EXAMPLES:

        In the icosian ring, the 120 units of reduced norm 1 give the term
        `120 q^2`. The trace 3 comes from the reduced norms `w^2` and
        `\bar w^2`, each with 120 elements, and the trace 4 only from the
        reduced norm 2: one element for each of the `N(2) + 1 = 5`
        neighbours at `(2)`, times 120 units::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: maximal_order(QuaternionAlgebra(F, -1, -1)).theta_series(4)
            1 + 120*q^2 + 240*q^3 + 600*q^4 + O(q^5)

        Over `\QQ` the term `q^r` counts the elements of reduced norm `r`.
        Sage's own maximal order of the algebra ramified at 11 has the same
        theta series::

            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.theta_series(3)
            1 + 4*q + 4*q^2 + 8*q^3 + O(q^4)
            sage: QuaternionAlgebra(QQ, -1, -11).maximal_order().unit_ideal().theta_series(4)
            1 + 4*q + 4*q^2 + 8*q^3 + O(q^4)
        """
        R = PowerSeriesRing(ZZ, 'q')
        coefficients = [0] * (m + 1)
        if m >= 0:
            coefficients[0] = 1
        for value, _ in short_vectors(self._gram_matrix(self._check_nu(1)), m):
            coefficients[ZZ(value)] += 2
        return R(coefficients).add_bigoh(m + 1)

    def right_ideal_classes(self, avoid=None):
        r"""
        Return the classes of right ideals of ``self``.

        INPUT:

        - ``avoid`` -- (default: ``None``) a nonzero ideal of `\ZZ_F`; the
          norms of the representatives are coprime to it

        OUTPUT: a
        :class:`~hilbert_modular_forms.ideal_classes.RightIdealClasses`,
        computed once for each ``avoid``

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes(); C
            The 4 classes of right ideals of an order in Quaternion Algebra (-1, -1) with base ring Number Field in a with defining polynomial x^2 - 10
        """
        F = self.base_field()
        avoid = F.ideal(1) if avoid is None else F.ideal(avoid)
        classes = self.__dict__.setdefault('_right_ideal_classes', {})
        if avoid not in classes:
            from hilbert_modular_forms.ideal_classes import RightIdealClasses
            classes[avoid] = RightIdealClasses(self, avoid)
        return classes[avoid]


# ----------------------------------------------------------------------------
# Ideals
# ----------------------------------------------------------------------------

class QuaternionIdealNF(QuaternionLatticeNF):
    r"""
    A fractional ideal of a quaternion algebra over a totally real field `F`.

    A fractional ideal is a `\ZZ_F`-lattice `I` of full rank in `B`. It is a
    left ideal of its left order `\mathcal O_L(I) = \{x : xI \subseteq I\}`
    and a right ideal of its right order `\mathcal O_R(I)`. Ideals are
    usually made from an order, with
    :meth:`QuaternionOrderNF.right_ideal` or
    :meth:`QuaternionOrderNF.left_ideal`, or as products.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real field `F`
    - ``gens`` -- elements of ``B`` that generate the ideal as a
      `\ZZ_F`-module

    EXAMPLES::

    The lattice spanned by `2, 2i, 2j, 1 + i + j + k` is twice the Hurwitz
    order `\ZZ_F\langle i, j, (1 + i + j + k)/2\rangle`::

        sage: from hilbert_modular_forms import QuaternionIdealNF, QuaternionOrderNF, maximal_order
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: I = QuaternionIdealNF(B, [2, 2*i, 2*j, 1 + i + j + k]); I
        Fractional ideal generated over Z_F by (1 + i + j + k, 2*i, 2*j, 2*k)
        sage: H = QuaternionOrderNF(B, [1, i, j, (1 + i + j + k)/2])
        sage: I == H * 2, I.norm()
        (True, Fractional ideal (4))
        sage: I.left_order() == I.right_order() == H
        True

    Every right ideal of a maximal order over `\QQ(\sqrt 5)` is principal::

        sage: O = maximal_order(B)
        sage: J = O.right_ideal([3, 1 + i + j])
        sage: J.norm()
        Fractional ideal (3)
        sage: alpha = O.unit_ideal().is_equivalent(J)
        sage: alpha * O == J
        True
    """
    def __init__(self, B, gens):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import QuaternionIdealNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: I = QuaternionIdealNF(B, [1, i, j, k])
            sage: TestSuite(I).run()
        """
        C = _Coordinates(B)
        self._coordinates = C
        self._basis_matrix = _lattice_from_module_generators(C, gens)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionIdealNF
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)
            sage: QuaternionIdealNF(B, [2, 2*i, 2*j, 1 + i + j + k])
            Fractional ideal generated over Z_F by (1 + i + j + k, 2*i, 2*j, 2*k)
        """
        return f"Fractional ideal generated over Z_F by {self._repr_generators()}"

    def is_integral(self):
        r"""
        Return whether ``self`` is contained in its left order (equivalently,
        in its right order).

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: (O * F.ideal(2)).is_integral(), (O * F.ideal(1/2)).is_integral()
            (True, False)
        """
        return self.is_contained_in(self.left_order())

    @cached_method
    def inverse(self, check=True):
        r"""
        Return the inverse `I^{-1} = \bar I \, \mathrm{nrd}(I)^{-1}` of
        ``self``.

        If `I` is invertible, then `I I^{-1} = \mathcal O_L(I)` and
        `I^{-1} I = \mathcal O_R(I)`. Every ideal whose left or right order
        is maximal (or Eichler) is invertible.

        INPUT:

        - ``check`` -- (default: ``True``) whether to check that ``self`` is
          invertible

        EXAMPLES::

        A neighbour of the order at the prime `(2, a)` above 2::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O.unit_ideal().neighbours(F.ideal(2, a))[0]
            sage: I.norm()
            Fractional ideal (2, a)
            sage: J = I.inverse()
            sage: I * J == I.left_order(), J * I == O
            (True, True)

        TESTS:

        Over `\QQ`, the lattice spanned by `2, i, j, k` is not invertible:
        `I \bar I\, \mathrm{nrd}(I)^{-1}` is smaller than its left order::

            sage: from hilbert_modular_forms import QuaternionIdealNF
            sage: Q.<b> = NumberField(x - 1)
            sage: C.<i,j,k> = QuaternionAlgebra(Q, -1, -1)
            sage: QuaternionIdealNF(C, [2, i, j, k]).inverse()
            Traceback (most recent call last):
            ...
            ValueError: the ideal is not invertible
        """
        inverse = self.conjugate()._scale(self.norm() ** -1)
        if check and self * inverse != self.left_order():
            raise ValueError("the ideal is not invertible")
        return inverse

    def is_equivalent(self, J):
        r"""
        Return an `\alpha` with `J = \alpha I`, where `I` is ``self``, or
        ``None`` if there is none.

        Two right ideals `I` and `J` of the same order `\mathcal O` are in
        the same class when `J = \alpha I` for some `\alpha \in B^\times`.

        INPUT:

        - ``J`` -- a right ideal with the same right order as ``self``

        ALGORITHM:

        [KV2010]_, Algorithm 6.3. If `J = \alpha I`, then `\alpha` lies in
        `J I^{-1}` and `\mathrm{nrd}(\alpha)` generates
        `\mathrm{nrd}(J)/\mathrm{nrd}(I)`. Since `B` is totally definite,
        `\mathrm{nrd}(\alpha)` is totally positive, so it is `\eta\nu`, where
        `\nu` is a fixed totally positive generator and `\eta` is a totally
        positive unit, which can be taken modulo squares. For such `\alpha`
        the value of `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(x)/(\eta\nu))` is `n`,
        the smallest value on `J I^{-1}`, so `\alpha` is found among the
        short vectors.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` the class of an ideal depends on the narrow
        class of its norm. The prime `(2, a)` above 2 is not principal, so
        the ideal below is not equivalent to the order itself::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: I = O.unit_ideal().neighbours(F.ideal(2, a))[0]
            sage: I.norm()
            Fractional ideal (2, a)
            sage: O.unit_ideal().is_equivalent(I) is None
            True
            sage: alpha = I.is_equivalent((1 + j) * I)
            sage: alpha * I == (1 + j) * I
            True

        TESTS:

        Ideals with different right orders are never equivalent::

            sage: I.is_equivalent(I * (1 + j)) is None
            True
        """
        if self.right_order() != J.right_order():
            return None
        C = self._coordinates
        K = C.field_data
        nu = K.totally_positive_generator(J.norm() / self.norm())
        if nu is None:
            return None
        L = J * self.inverse()
        n = C.n
        for eta in K.totally_positive_units_mod_squares():
            found = L._elements_of_value(n, nu * eta, limit=1)
            if found:
                return found[0]
        return None

    def _local_generator(self, P):
        r"""
        Return an element `\alpha` of ``self`` with `I_P = \alpha
        \mathcal O_P`, where `\mathcal O` is the right order of ``self``.

        These are the elements whose reduced norm has the same valuation at
        `P` as the norm of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: P = F.primes_above(2)[0]
            sage: alpha = O.unit_ideal()._local_generator(P)
            sage: alpha.reduced_norm().valuation(P)
            0
        """
        import random
        v = self.norm().valuation(P)
        basis = self.basis()
        candidates = itertools.chain(
            basis, (x + y for x, y in itertools.combinations(basis, 2)),
            (x - y for x, y in itertools.combinations(basis, 2)))
        for alpha in candidates:
            norm = alpha.reduced_norm()
            if norm and norm.valuation(P) == v:
                return alpha
        generator = random.Random(0)
        for _ in range(1000):
            alpha = sum(generator.randint(-3, 3) * x for x in basis)
            norm = alpha.reduced_norm()
            if norm and norm.valuation(P) == v:
                return alpha
        raise RuntimeError("no local generator was found")

    def neighbours(self, P):
        r"""
        Return the `P`-neighbours of ``self``.

        Let `I` be ``self`` and `\mathcal O` its right order. The
        `P`-neighbours of `I` are the right `\mathcal O`-ideals `J` with
        `IP \subset J \subset I` and `\mathrm{nrd}(J) = P\,\mathrm{nrd}(I)`.
        There are `N(P) + 1` of them, one for each point of
        `\mathbb P^1(\ZZ_F/P)`.

        INPUT:

        - ``P`` -- a prime ideal of `\ZZ_F` that does not divide the
          discriminant of `\mathcal O`

        ALGORITHM:

        Let `\alpha \in I` with `I_P = \alpha\mathcal O_P`, and let `e_{st}`
        be the matrix units of the splitting `\mathcal O/P\mathcal O \cong
        M_2(\ZZ_F/P)`. The neighbour for the point `(v_1 : v_2)` is
        `\alpha(v_1 e_{11} + v_2 e_{21})\mathcal O + IP`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, the order has 5 neighbours at the prime `(2)`,
        and since there is only one class, all of them are principal::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: N = O.unit_ideal().neighbours(F.ideal(2))
            sage: len(N), len(set(N))
            (5, 5)
            sage: all(J.norm() == F.ideal(2) and J.right_order() is O for J in N)
            True
            sage: all(O.unit_ideal().is_equivalent(J) is not None for J in N)
            True

        The neighbours of a neighbour::

            sage: M = N[0].neighbours(F.ideal(2*w - 1))
            sage: len(M), all(J.norm() == F.ideal(4*w - 2) for J in M)
            (6, True)
            sage: all(J.is_contained_in(N[0]) for J in M)
            True

        TESTS::

            sage: O.unit_ideal().neighbours(4)
            Traceback (most recent call last):
            ...
            ValueError: Fractional ideal (4) is not a prime ideal
        """
        O = self.right_order()
        F = O.base_field()
        P = F.ideal(P)
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
        splitting = O.local_splitting(P)
        e = splitting.matrix_units()
        alpha = self._local_generator(P)
        k = F.residue_field(P)
        IP_rows = list(self._scale(P)._basis_matrix.rows())
        C = self._coordinates
        points = [(F.one(), k.lift(t)) for t in k] + [(F.zero(), F.one())]
        result = []
        for v1, v2 in points:
            x = alpha * (v1 * e[0][0] + v2 * e[1][0])
            rows = list((O._basis_matrix * C.left_matrix(C.vector(x))).rows())
            J = _new_lattice(QuaternionIdealNF, C, _hnf(rows + IP_rows, C.dimension),
                             _right_order=O)
            result.append(J)
        return result
