r"""
The projective line over `\ZZ_F/\mathfrak N`

Let `F` be a number field and `\mathfrak N` a nonzero ideal of its ring of
integers `\ZZ_F`. The projective line `\mathbb P^1(\ZZ_F/\mathfrak N)` is the
set of pairs `(c, d)` of elements of `\ZZ_F/\mathfrak N` that generate the
unit ideal, where two pairs are the same point when they differ by a unit of
`\ZZ_F/\mathfrak N`. The point of `(c, d)` is written `(c : d)`.

In the definite method for Hilbert modular forms the level enters through
this finite set: the unit groups of quaternion orders act on it through a
splitting `\mathcal O/\mathfrak N\mathcal O \cong M_2(\ZZ_F/\mathfrak N)`,
and the forms are functions on the orbits.

By the Chinese remainder theorem, `\mathbb P^1(\ZZ_F/\mathfrak N)` is the
product of the sets `\mathbb P^1(\ZZ_F/P^e)` over the prime powers `P^e` that
exactly divide `\mathfrak N`, so it has

.. MATH::

    N(\mathfrak N) \prod_{P \mid \mathfrak N} \left(1 + \frac{1}{N(P)}\right)

points. A point of `\mathbb P^1(\ZZ_F/P^e)` has exactly one representative
`(x : 1)` with `x \in \ZZ_F/P^e`, or `(1 : y)` with `y \in P/P^e`. The code
works with these normal forms one prime power at a time, with the elements
of `\ZZ_F/P^e` written as integer coordinates in an integral basis.

EXAMPLES:

Over `\QQ(\sqrt 5)`, the prime `(5w - 3)` has norm 31, so the projective line
has 32 points::

    sage: from hilbert_modular_forms import ProjectiveLineNF
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: P1 = ProjectiveLineNF(F.ideal(5*w - 3)); P1
    The projective line over the ring of integers modulo Fractional ideal (5*w - 3)
    sage: P1.cardinality()
    32
    sage: P1.index(0, 1), P1.index(1, 0), P1.index(2, 2) == P1.index(1, 1)
    (0, 31, True)

The unit group `A_5` of the icosian ring acts on it, through a splitting of
the icosian ring modulo `(5w - 3)`, with two orbits of sizes 12 and 20::

    sage: from hilbert_modular_forms import maximal_order
    sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
    sage: phi = O.local_splitting(5*w - 3)
    sage: sorted(len(o) for o in P1.orbits([phi(g) for g in O.unit_group().gens()]))
    [12, 20]

The points are the same as those of Sage's ``P1NFList``, which is slower::

    sage: from sage.modular.modsym.p1list_nf import P1NFList
    sage: for N in [F.ideal(4), F.ideal(6), F.ideal(5*w - 3)]:
    ....:     P1 = ProjectiveLineNF(N)
    ....:     indices = [P1.index(*m.tuple()) for m in P1NFList(N).list()]
    ....:     print(N.norm(), P1.cardinality(), sorted(indices) == list(range(len(P1))))
    16 20 True
    36 50 True
    31 32 True
"""

from sage.matrix.constructor import matrix
from sage.misc.cachefunc import cached_function
from math import prod
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field_ideal import NumberFieldFractionalIdeal
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation


@cached_function
def _integral_basis(F):
    r"""
    Return an integral basis of `F`, the matrix that gives the coordinates of
    an element in this basis, and the multiplication table of the basis.

    OUTPUT:

    A triple ``(basis, to_coordinates, table)``: the coordinates of `x` are
    ``x.vector() * to_coordinates``, and ``table[s][t]`` is the list of
    coordinates of ``basis[s] * basis[t]``.

    EXAMPLES::

        sage: from hilbert_modular_forms.projective_line import _integral_basis
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: basis, to_coordinates, table = _integral_basis(F)
        sage: basis
        (1, w)
        sage: table[1][1]
        [1, 1]
    """
    basis = tuple(F(b) for b in F.ring_of_integers().basis())
    to_coordinates = matrix(QQ, [b.vector() for b in basis]).inverse()
    n = len(basis)
    table = [[[int(c) for c in (basis[s] * basis[t]).vector() * to_coordinates]
              for t in range(n)] for s in range(n)]
    return basis, to_coordinates, table


def _coordinates(F, x):
    r"""
    Return the coordinates of the algebraic integer ``x`` in the integral
    basis of `F`, as a list of Python integers.

    EXAMPLES::

        sage: from hilbert_modular_forms.projective_line import _coordinates
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: _coordinates(F, 3 - 2*w)
        [3, -2]
        sage: _coordinates(F, w/2)
        Traceback (most recent call last):
        ...
        ValueError: 1/2*w is not an algebraic integer
    """
    v = F(x).vector() * _integral_basis(F)[1]
    if v.denominator() != 1:
        raise ValueError(f"{x} is not an algebraic integer")
    return [int(c) for c in v]


def _hermite_form(F, ideal):
    r"""
    Return the Hermite normal form of an integral ideal, in the coordinates
    of the integral basis of `F`, as a list of rows.

    The matrix is upper triangular, so the residues modulo the ideal are the
    coordinate vectors with `0 \leq x_s <` ``H[s][s]``.

    EXAMPLES::

        sage: from hilbert_modular_forms.projective_line import _hermite_form
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: _hermite_form(F, F.ideal(2))
        [[2, 0], [0, 2]]
    """
    to_coordinates = _integral_basis(F)[1]
    M = matrix(ZZ, [list(F(g).vector() * to_coordinates) for g in ideal.basis()])
    return [[int(c) for c in row] for row in M.echelon_form().rows()]


class _IdealReduction:
    r"""
    Reduction modulo an integral ideal `\mathfrak N`, with the same residues
    as ``N.reduce()``.

    Sage's ``reduce`` computes the Hermite normal form of `\mathfrak N`
    every time; here it is computed once.

    EXAMPLES::

        sage: from hilbert_modular_forms.projective_line import _IdealReduction
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: N = F.ideal(5*w - 3)
        sage: reduce = _IdealReduction(N)
        sage: reduce(1)
        12*w
        sage: elements = [F.random_element(num_bound=100, den_bound=1) for _ in range(50)]
        sage: all(reduce(y) == N.reduce(y) for y in elements)
        True
        sage: reduce(w/2)
        Traceback (most recent call last):
        ...
        ValueError: 1/2*w is not an algebraic integer
    """
    def __init__(self, N):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms.projective_line import _IdealReduction
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _IdealReduction(F.ideal(1))(w + 7)
            0
        """
        F = N.number_field()
        self._field = F
        self._basis = _integral_basis(F)[0]
        self._hnf = _hermite_form(F, N)

    def __call__(self, f):
        r"""
        Return the residue of the algebraic integer ``f``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _IdealReduction
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _IdealReduction(F.ideal(3))(7 + 5*w)
            -w + 1
        """
        F = self._field
        v = _coordinates(F, f)
        n = len(v)
        for s, row in enumerate(self._hnf):
            q, r = divmod(v[s], row[s])
            if 2 * r > row[s]:
                q += 1
            if q:
                for t in range(n):
                    v[t] -= q * row[t]
        return F(sum(c * b for c, b in zip(v, self._basis)))


class _LocalProjectiveLine:
    r"""
    The projective line over `\ZZ_F/P^e`, for a prime `P`.

    An element of `\ZZ_F/P^e` is a tuple of integers: its coordinates in the
    integral basis of `F`, reduced modulo the Hermite normal form of `P^e`.
    The residues are numbered by these coordinates. The points are numbered
    as follows: the point `(x : 1)` has the number of the residue `x`, and
    the points `(1 : y)` with `y \in P/P^e` come after them, in the order of
    the residues `y`.

    When `\ZZ_F/P^e` is cyclic as a group, it is the ring `\ZZ/p^e`. This
    is the case when `P` has degree 1 and is unramified, or when `e = 1`
    and `P` has degree 1. Then the matrices act through their entries in
    `\ZZ/p^e`, which is much faster (see :meth:`local_data`).

    EXAMPLES:

    The prime `(2)` is inert in `\QQ(\sqrt 5)`, so `\ZZ_F/(4)` has 16
    elements, 4 of them in `(2)/(4)`, and the projective line has 20
    points::

        sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: L = _LocalProjectiveLine(F, F.ideal(2), 2)
        sage: L.cardinality()
        20
        sage: L.point(0), L.point(19)
        (((0, 0), (1, 0)), ((1, 0), (2, 2)))
    """
    def __init__(self, F, P, e):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(5*w - 3), 1)
            sage: L._moduli, L._one
            ([1, 31], (0, 12))
        """
        n = F.degree()
        self._n = n
        self._table = _integral_basis(F)[2]
        self._hnf = _hermite_form(F, P ** e)
        self._hnf_prime = _hermite_form(F, P)
        self._moduli = [self._hnf[s][s] for s in range(n)]
        self._radix = [prod(self._moduli[:s]) for s in range(n)]
        self._size = prod(self._moduli)
        q = prod(self._hnf_prime[s][s] for s in range(n))
        # x^(-1) = x^(m - 1), where m is the number of units of Z_F/P^e
        self._inverse_exponent = self._size // q * (q - 1) - 1
        self._one = self.reduce(_coordinates(F, 1))
        self._inverses = {}
        self._nonunits = [i for i in range(self._size)
                          if not self.is_unit(self.element(i))]
        self._nonunit_position = {i: m for m, i in enumerate(self._nonunits)}
        self._points = ([(self.element(i), self._one) for i in range(self._size)]
                        + [(self._one, self.element(i)) for i in self._nonunits])
        self._cyclic = sum(1 for m in self._moduli if m > 1) <= 1
        if self._cyclic:
            self._set_up_cyclic(q)

    def _set_up_cyclic(self, p):
        r"""
        Set up the numbering of `\ZZ_F/P^e = \ZZ/p^e` by integers, when it
        is cyclic.

        This sets ``self._residue_of_integer``, the number of the residue of
        each integer `z` with `0 \leq z < p^e`; ``self._basis_images``, the
        integers that represent the elements of the integral basis; and
        ``self._integer_points``, the points as pairs of integers.

        TESTS:

        Over `\QQ(\sqrt 5)` the prime `(5w - 3)` divides `w - 13`, so `w`
        is 13 modulo this prime::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(5*w - 3), 1)
            sage: L._cyclic, L._basis_images
            (True, [1, 13])
            sage: (w - 13) in F.ideal(5*w - 3)
            True
        """
        n = self._n
        size = self._size
        self._prime = p
        residue_of = [self.residue_index(self.reduce([z * c for c in self._one]))
                      for z in range(size)]
        integer_of = [0] * size
        for z, r in enumerate(residue_of):
            integer_of[r] = z
        self._residue_of_integer = residue_of
        self._basis_images = [integer_of[self.residue_index(self.reduce(
            [int(s == t) for t in range(n)]))] for s in range(n)]
        self._integer_points = [(integer_of[self.residue_index(x)],
                                 integer_of[self.residue_index(y)])
                                for x, y in self._points]

    def cardinality(self):
        r"""
        Return the number of points.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _LocalProjectiveLine(F, F.ideal(3), 1).cardinality()
            10
        """
        return len(self._points)

    def reduce(self, v):
        r"""
        Return the residue of the coordinate vector ``v``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _LocalProjectiveLine(F, F.ideal(3), 1).reduce([7, -1])
            (1, 2)
        """
        v = list(v)
        n = self._n
        for s in range(n):
            q = v[s] // self._moduli[s]
            if q:
                row = self._hnf[s]
                for t in range(s, n):
                    v[t] -= q * row[t]
        return tuple(v)

    def is_unit(self, v):
        r"""
        Return whether the residue ``v`` is a unit, that is, not in `P`.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(2), 2)
            sage: L.is_unit((2, 2)), L.is_unit((1, 2))
            (False, True)
        """
        v = list(v)
        n = self._n
        H = self._hnf_prime
        for s in range(n):
            q = v[s] // H[s][s]
            if q:
                row = H[s]
                for t in range(s, n):
                    v[t] -= q * row[t]
        return any(v)

    def residue_index(self, v):
        r"""
        Return the number of the residue ``v``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: L.residue_index((1, 2)), L.element(7)
            (7, (1, 2))
        """
        return sum(c * r for c, r in zip(v, self._radix))

    def element(self, i):
        r"""
        Return the residue with number ``i``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: [L.element(i) for i in range(4)]
            [(0, 0), (1, 0), (2, 0), (0, 1)]
        """
        return tuple((i // r) % m for r, m in zip(self._radix, self._moduli))

    def multiplication_matrix(self, a):
        r"""
        Return the matrix of multiplication by ``a``: row `s` holds the
        coordinates of `b_s a`, where `b_s` is the `s`-th basis element.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: L.multiplication_matrix((0, 1))
            [[0, 1], [1, 1]]
        """
        n = self._n
        table = self._table
        return [[sum(a[t] * table[s][t][r] for t in range(n)) for r in range(n)]
                for s in range(n)]

    def mul(self, x, y):
        r"""
        Return the product of the residues ``x`` and ``y``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: L.mul((0, 1), (0, 1))
            (1, 1)
        """
        n = self._n
        table = self._table
        z = [0] * n
        for s in range(n):
            if x[s]:
                for t in range(n):
                    c = x[s] * y[t]
                    if c:
                        row = table[s][t]
                        for r in range(n):
                            z[r] += c * row[r]
        return self.reduce(z)

    def inverse(self, x):
        r"""
        Return the inverse of the unit ``x``, a reduced residue.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(2), 2)
            sage: y = L.inverse((1, 2)); L.mul(y, (1, 2)) == L._one
            True
        """
        try:
            return self._inverses[x]
        except KeyError:
            pass
        result = self._power_inverse(x)
        self._inverses[x] = result
        return result

    def _power_inverse(self, x):
        r"""
        Return the inverse of the unit ``x`` as the power `x^{m - 1}`, where
        `m` is the number of units of `\ZZ_F/P^e`.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(2), 1)
            sage: u = L.element(2); u, L._power_inverse(u)
            ((0, 1), (1, 1))
        """
        result = self._one
        power = x
        k = self._inverse_exponent
        while k:
            if k & 1:
                result = self.mul(result, power)
            power = self.mul(power, power)
            k >>= 1
        return result

    def _compute_inverses(self):
        r"""
        Compute the inverses of all units at once.

        This uses Montgomery's trick: with the products `p_k = u_1 \cdots
        u_k`, one inversion gives `p_m^{-1}`, and then `u_k^{-1} = p_k^{-1}
        p_{k-1}` and `p_{k-1}^{-1} = p_k^{-1} u_k`. So it costs one inversion
        and three multiplications for each unit, instead of one inversion
        for each unit.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 2)
            sage: L._compute_inverses()
            sage: len(L._inverses)
            72
            sage: all(L.mul(u, v) == L._one for u, v in L._inverses.items())
            True
        """
        nonunits = set(self._nonunits)
        units = [self._points[i][0] for i in range(self._size) if i not in nonunits]
        if len(self._inverses) == len(units):
            return
        prefix = []
        p = self._one
        for u in units:
            p = self.mul(p, u)
            prefix.append(p)
        inverse = self._power_inverse(prefix[-1])
        for k in range(len(units) - 1, 0, -1):
            self._inverses[units[k]] = self.mul(inverse, prefix[k - 1])
            inverse = self.mul(inverse, units[k])
        self._inverses[units[0]] = inverse

    def normalize(self, c, d):
        r"""
        Return the number of the point `(c : d)`, for coordinate vectors
        ``c`` and ``d``.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: L.normalize([2, 0], [2, 0]), L.point(1)
            (1, ((1, 0), (1, 0)))
            sage: L.normalize([3, 0], [0, 3])
            Traceback (most recent call last):
            ...
            ValueError: the pair does not define a point
        """
        c = self.reduce(c)
        d = self.reduce(d)
        if self.is_unit(d):
            return self.residue_index(self.mul(c, self.inverse(d)))
        if self.is_unit(c):
            y = self.mul(d, self.inverse(c))
            return self._size + self._nonunit_position[self.residue_index(y)]
        raise ValueError("the pair does not define a point")

    def point(self, i):
        r"""
        Return the normal form `(x, 1)` or `(1, y)` of the point with number
        ``i``, as a pair of residues.

        EXAMPLES::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: L.point(9)
            ((1, 0), (0, 0))
        """
        return self._points[i]

    def local_data(self, entries):
        r"""
        Return the data of the matrix with entries `c_{00}, c_{01}, c_{10},
        c_{11}` that :meth:`image` uses, given the coordinate vectors
        ``entries`` of the entries in the integral basis.

        OUTPUT:

        The multiplication matrices of the four entries, or, when
        `\ZZ_F/P^e = \ZZ/p^e` is cyclic, the four entries as integers
        modulo `p^e`.

        EXAMPLES:

        The prime `(3)` is inert in `\QQ(\sqrt 5)`; the prime `(5w - 3)`
        has degree 1, and `w` is 13 modulo it::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: entries = [(1, 0), (0, 1), (0, 0), (1, 1)]
            sage: _LocalProjectiveLine(F, F.ideal(3), 1).local_data(entries)[1]
            [[0, 1], [1, 1]]
            sage: _LocalProjectiveLine(F, F.ideal(5*w - 3), 1).local_data(entries)
            [1, 13, 0, 14]
        """
        if self._cyclic:
            m = self._size
            images = self._basis_images
            return [sum(c * b for c, b in zip(a, images)) % m for a in entries]
        return [self.multiplication_matrix(self.reduce(a)) for a in entries]

    def image(self, matrices, i):
        r"""
        Return the number of the image of the point ``i`` under the matrix
        with the data ``matrices`` of :meth:`local_data`.

        EXAMPLES:

        The matrix `\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}` swaps
        `(0 : 1)` and `(1 : 0)`::

            sage: from hilbert_modular_forms.projective_line import _LocalProjectiveLine
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: L = _LocalProjectiveLine(F, F.ideal(3), 1)
            sage: S = L.local_data([(0, 0), (1, 0), (1, 0), (0, 0)])
            sage: L.image(S, 0), L.image(S, 9)
            (9, 0)

        The same with a prime of degree 1, where the entries are integers::

            sage: L = _LocalProjectiveLine(F, F.ideal(5*w - 3), 1)
            sage: S = L.local_data([(0, 0), (1, 0), (1, 0), (0, 0)])
            sage: S, L.image(S, 0), L.image(S, 31)
            ([0, 1, 1, 0], 31, 0)

        It gives the same images as the computation with multiplication
        matrices, which is used when the cyclic case is switched off::

            sage: S = [(2, 1), (0, 3), (1, 1), (5, 0)]
            sage: fast = [L.image(L.local_data(S), i) for i in range(L.cardinality())]
            sage: L._cyclic = False
            sage: fast == [L.image(L.local_data(S), i) for i in range(L.cardinality())]
            True
        """
        if self._cyclic:
            a, b, c, d = matrices
            x, y = self._integer_points[i]
            m = self._size
            u = (a * x + b * y) % m
            v = (c * x + d * y) % m
            p = self._prime
            if v % p:
                return self._residue_of_integer[u * pow(v, -1, m) % m]
            if u % p:
                y = self._residue_of_integer[v * pow(u, -1, m) % m]
                return m + self._nonunit_position[y]
            raise ValueError("the pair does not define a point")
        Ma, Mb, Mc, Md = matrices
        x, y = self._points[i]
        n = self._n
        c = [sum(x[s] * Ma[s][r] + y[s] * Mb[s][r] for s in range(n))
             for r in range(n)]
        d = [sum(x[s] * Mc[s][r] + y[s] * Md[s][r] for s in range(n))
             for r in range(n)]
        return self.normalize(c, d)


class ProjectiveLineNF(UniqueRepresentation, SageObject):
    r"""
    The projective line `\mathbb P^1(\ZZ_F/\mathfrak N)`.

    INPUT:

    - ``N`` -- a nonzero integral ideal of a number field `F`

    The points are numbered from 0. The number of a point is formed from its
    numbers in the factors `\mathbb P^1(\ZZ_F/P^e)`, as the digits of a
    number in a mixed base. The point `(0 : 1)` has number 0.

    EXAMPLES:

    Over `\QQ(\sqrt 5)`, the ideal `(6)` is the product of the primes `(2)`
    and `(3)` of norms 4 and 9, so the projective line has
    `(4 + 1)(9 + 1) = 50` points::

        sage: from hilbert_modular_forms import ProjectiveLineNF
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: P1 = ProjectiveLineNF(F.ideal(6)); P1.cardinality()
        50
        sage: P1[1], P1.index(*P1[1])
        ((3, 1), 1)

    A point does not change when both coordinates are multiplied by a unit
    modulo `\mathfrak N`::

        sage: all(P1.index(w * c, w * d) == m for m, (c, d) in enumerate(P1))
        True

    The level `(1)` gives a single point::

        sage: P1 = ProjectiveLineNF(F.ideal(1)); P1.list()
        [(0, 1)]
        sage: P1.index(w, 3)
        0

    TESTS::

        sage: ProjectiveLineNF(F.ideal(6)) is ProjectiveLineNF(F.ideal(6, 12*w))
        True
        sage: ProjectiveLineNF(6)
        Traceback (most recent call last):
        ...
        TypeError: the level must be an ideal of a number field
        sage: ProjectiveLineNF(F.ideal(1/2))
        Traceback (most recent call last):
        ...
        ValueError: the level must be a nonzero integral ideal
    """
    @staticmethod
    def __classcall__(cls, N):
        r"""
        Check the input, so that equal ideals give the same object.

        TESTS::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(2)) is ProjectiveLineNF(F.ideal(2))
            True
        """
        if not isinstance(N, NumberFieldFractionalIdeal):
            raise TypeError("the level must be an ideal of a number field")
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        return super().__classcall__(cls, N)

    def __init__(self, N):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TestSuite(ProjectiveLineNF(F.ideal(4))).run()
        """
        F = N.number_field()
        self._field = F
        self._level = N
        self._factors = [(P, e) for P, e in N.factor()]
        self._local = [_LocalProjectiveLine(F, P, e) for P, e in self._factors]
        self._sizes = [L.cardinality() for L in self._local]
        self._strides = [prod(self._sizes[:k]) for k in range(len(self._sizes))]
        self._cardinality = prod(self._sizes)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(3))
            The projective line over the ring of integers modulo Fractional ideal (3)
        """
        return f"The projective line over the ring of integers modulo {self._level}"

    def level(self):
        r"""
        Return the ideal `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(3)).level()
            Fractional ideal (3)
        """
        return self._level

    def base_field(self):
        r"""
        Return the number field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(3)).base_field() is F
            True
        """
        return self._field

    def cardinality(self):
        r"""
        Return the number of points.

        EXAMPLES:

        The prime 11 splits in `\QQ(\sqrt 5)` and 3 is inert, so the ideal
        `(99) = (3)^2 \cdot (11)` gives `(81 + 9) \cdot 12 \cdot 12 = 12960`
        points::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(99)).cardinality()
            12960
        """
        return self._cardinality

    def __len__(self):
        r"""
        Return the number of points.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: len(ProjectiveLineNF(F.ideal(2)))
            5
        """
        return self._cardinality

    def _local_indices(self, m):
        r"""
        Return the numbers of the point ``m`` in the factors
        `\mathbb P^1(\ZZ_F/P^e)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(6))._local_indices(7)
            [2, 1]
        """
        return [(m // stride) % size
                for stride, size in zip(self._strides, self._sizes)]

    def __getitem__(self, m):
        r"""
        Return a pair `(c, d)` of elements of `\ZZ_F` that represents the
        point with number ``m``.

        For a prime power `\mathfrak N = P^e` the pair is the normal form
        `(x, 1)` or `(1, y)`. In general it agrees with the normal form
        modulo each prime power, and its entries are reduced modulo
        `\mathfrak N`, unless they are 1.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(3))
            sage: P1[0], P1[5], P1[9]
            ((0, 1), (w + 2, 1), (1, 0))
            sage: P1[10]
            Traceback (most recent call last):
            ...
            IndexError: there is no point with number 10
        """
        m = ZZ(m)
        if not 0 <= m < self._cardinality:
            raise IndexError(f"there is no point with number {m}")
        F = self._field
        basis = _integral_basis(F)[0]
        if not self._local:
            return F.zero(), F.one()
        coordinates = [L.point(t) for L, t in zip(self._local, self._local_indices(m))]
        pair = []
        for s in range(2):
            if all(xy[s] == L._one for L, xy in zip(self._local, coordinates)):
                pair.append(F.one())
                continue
            if len(self._local) == 1:
                pair.append(sum(c * b for c, b in zip(coordinates[0][s], basis)))
                continue
            value = F.zero()
            for (P, e), xy in zip(self._factors, coordinates):
                Q = P ** e
                u = (self._level / Q).element_1_mod(Q)
                value += u * sum(c * b for c, b in zip(xy[s], basis))
            pair.append(self._level.reduce(value))
        return tuple(pair)

    def __iter__(self):
        r"""
        Iterate over the points, as pairs `(c, d)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: list(ProjectiveLineNF(F.ideal(2)))
            [(0, 1), (1, 1), (w, 1), (w + 1, 1), (1, 0)]
        """
        for m in range(self._cardinality):
            yield self[m]

    def list(self):
        r"""
        Return the list of points, as pairs `(c, d)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: ProjectiveLineNF(F.ideal(2)).list()
            [(0, 1), (1, 1), (w, 1), (w + 1, 1), (1, 0)]
        """
        return list(self)

    def index(self, c, d):
        r"""
        Return the number of the point `(c : d)`.

        INPUT:

        - ``c``, ``d`` -- elements of `\ZZ_F` that generate the unit ideal
          modulo `\mathfrak N`

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(5*w - 3))
            sage: P1.index(w, 1), P1.index(w + 31, 32)
            (1, 1)
            sage: P1.index(5*w - 3, 31)
            Traceback (most recent call last):
            ...
            ValueError: (5*w - 3 : 31) is not a point of the projective line
        """
        F = self._field
        cv, dv = _coordinates(F, c), _coordinates(F, d)
        try:
            return sum(L.normalize(cv, dv) * stride
                       for L, stride in zip(self._local, self._strides))
        except ValueError:
            raise ValueError(f"({c} : {d}) is not a point of the projective line")

    def normalize(self, c, d):
        r"""
        Return the representative of the point `(c : d)` given by
        ``self[self.index(c, d)]``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(3))
            sage: P1.normalize(2, 2*w), P1.normalize(3, 1)
            ((w + 2, 1), (0, 1))
        """
        return self[self.index(c, d)]

    def _local_matrices(self, M):
        r"""
        Return, for each prime power, the multiplication matrices of the
        entries of the `2 \times 2` matrix ``M``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(3))
            sage: P1._local_matrices(matrix(F, [[1, 0], [w, 1]]))[0][2]
            [[0, 1], [1, 1]]
        """
        F = self._field
        return self._local_matrices_of_coordinates(
            [_coordinates(F, M[s][t]) for s in range(2) for t in range(2)])

    def _local_matrices_of_coordinates(self, entries):
        r"""
        Return the data of :meth:`_local_matrices` for the matrix whose
        entries `c_{00}, c_{01}, c_{10}, c_{11}` have the coordinate vectors
        ``entries`` in the integral basis of `F`.

        EXAMPLES:

        The integral basis of `\QQ(\sqrt 5)` is `1, w`, so `w` has the
        coordinates `(0, 1)`::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(3))
            sage: local = P1._local_matrices_of_coordinates([[1, 0], [0, 0], [0, 1], [1, 0]])
            sage: local == P1._local_matrices(matrix(F, [[1, 0], [w, 1]]))
            True
        """
        return [L.local_data(entries) for L in self._local]

    def apply(self, M, m):
        r"""
        Return the number of the image of the point ``m`` under the matrix
        ``M``.

        The matrix acts on column vectors: `(c : d)` goes to
        `(ac + bd : c'c + d'd)` for `M = \begin{pmatrix} a & b \\ c' & d'
        \end{pmatrix}`.

        INPUT:

        - ``M`` -- a `2 \times 2` matrix with entries in `\ZZ_F`, invertible
          modulo `\mathfrak N`
        - ``m`` -- the number of a point

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(6))
            sage: M = matrix(F, [[1, w], [2, 3]])
            sage: m = P1.apply(M, 7)
            sage: c, d = P1[7]
            sage: m == P1.index(c + w*d, 2*c + 3*d)
            True
        """
        return self._image(self._local_matrices(M), m)

    def _image(self, local, m, partial=False):
        r"""
        Return the number of the image of the point ``m`` under the matrix
        whose local multiplication matrices are ``local``, as returned by
        :meth:`_local_matrices`.

        This saves the conversion of the matrix when it acts on many points.

        If the matrix is not invertible modulo `\mathfrak N`, the image of a
        point need not be a point. Then a ``ValueError`` is raised, or
        ``None`` is returned if ``partial`` is ``True``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(6))
            sage: M = matrix(F, [[1, w], [2, 3]])
            sage: local = P1._local_matrices(M)
            sage: all(P1._image(local, m) == P1.apply(M, m) for m in range(50))
            True

        The matrix `\begin{pmatrix} 2 & 0 \\ 0 & 1 \end{pmatrix}` is not
        invertible modulo `(6)`. It maps `(1 : 0)` to `(2 : 0)`, which is not a
        point, and it fixes `(0 : 1)`::

            sage: local = P1._local_matrices(matrix(F, [[2, 0], [0, 1]]))
            sage: P1._image(local, P1.index(1, 0), partial=True) is None
            True
            sage: P1._image(local, P1.index(0, 1), partial=True)
            0
            sage: P1._image(local, P1.index(1, 0))
            Traceback (most recent call last):
            ...
            ValueError: the pair does not define a point
        """
        try:
            return sum(L.image(matrices, t) * stride for L, matrices, t, stride
                       in zip(self._local, local, self._local_indices(m), self._strides))
        except ValueError:
            if partial:
                return None
            raise

    def _number(self, indices):
        r"""
        Return the number of the point whose numbers in the factors
        `\mathbb P^1(\ZZ_F/P^e)` are ``indices``.

        This is the inverse of :meth:`_local_indices`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(6))
            sage: P1._number([2, 1])
            7
            sage: all(P1._number(P1._local_indices(m)) == m for m in range(50))
            True
        """
        return sum(t * stride for t, stride in zip(indices, self._strides))

    def permutation(self, M):
        r"""
        Return the list of the numbers of the images of all points under the
        matrix ``M``.

        INPUT:

        - ``M`` -- a `2 \times 2` matrix with entries in `\ZZ_F`, invertible
          modulo `\mathfrak N`

        The images are computed one prime power at a time, so the cost grows
        with the sum, not the product, of the sizes of the factors.

        EXAMPLES::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(6))
            sage: M = matrix(F, [[1, w], [2, 3]])
            sage: p = P1.permutation(M)
            sage: sorted(p) == list(range(50)), all(p[m] == P1.apply(M, m) for m in range(50))
            (True, True)
        """
        local = self._local_matrices(M)
        images = [0]
        for L, matrices, stride in zip(self._local, local, self._strides):
            L._compute_inverses()
            images_here = [L.image(matrices, t) for t in range(L.cardinality())]
            images = [image + stride * t for t in images_here for image in images]
        return images

    def orbits(self, matrices):
        r"""
        Return the orbits of the group generated by ``matrices``.

        INPUT:

        - ``matrices`` -- a list of `2 \times 2` matrices with entries in
          `\ZZ_F`, invertible modulo `\mathfrak N`

        OUTPUT:

        A list of orbits, each a sorted list of numbers of points. The orbits
        are sorted by their smallest element.

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, the residue ring `\ZZ_F/(3)` is the field with
        9 elements. The matrices `T = \begin{pmatrix} 1 & 1 \\ 0 & 1
        \end{pmatrix}` and `S = \begin{pmatrix} 0 & -1 \\ 1 & 0
        \end{pmatrix}` generate `\mathrm{SL}_2(\ZZ)`, which keeps the 4 points
        of `\mathbb P^1(\mathbf F_3)` together. With the translation by `w`
        the group acts transitively. The matrix `T` alone fixes `(1 : 0)`::

            sage: from hilbert_modular_forms import ProjectiveLineNF
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: P1 = ProjectiveLineNF(F.ideal(3))
            sage: T = matrix(F, [[1, 1], [0, 1]]); S = matrix(F, [[0, -1], [1, 0]])
            sage: [len(o) for o in P1.orbits([T, S])]
            [4, 6]
            sage: len(P1.orbits([T, S, matrix(F, [[1, w], [0, 1]])]))
            1
            sage: [len(o) for o in P1.orbits([T])]
            [3, 3, 3, 1]
        """
        parent = list(range(self._cardinality))

        def root(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for M in matrices:
            for a, b in enumerate(self.permutation(M)):
                ra, rb = root(a), root(b)
                if ra < rb:
                    parent[rb] = ra
                elif rb < ra:
                    parent[ra] = rb
        orbits = {}
        for a in range(self._cardinality):
            orbits.setdefault(root(a), []).append(a)
        return sorted(orbits.values())
