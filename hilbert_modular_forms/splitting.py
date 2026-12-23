r"""
Local splittings of quaternion orders

Let `\mathcal O` be an order in a quaternion algebra `B` over a totally real
field `F`, and let `\mathfrak N` be a nonzero ideal of `\ZZ_F` coprime to the
discriminant of `\mathcal O`. Then there is an isomorphism

.. MATH::

    \varphi : \mathcal O / \mathfrak N \mathcal O \to
    M_2(\ZZ_F / \mathfrak N).

The level structure of quaternionic modular forms is defined through such an
isomorphism: `\mathcal O^\times` acts on `\mathbb P^1(\ZZ_F/\mathfrak N)`
through `\varphi`, and the Eichler order of level `\mathfrak N` is the set of
`x \in \mathcal O` with `\varphi(x)` upper triangular.

The class :class:`LocalSplitting` finds `\varphi` as four elements
`e_{11}, e_{12}, e_{21}, e_{22}` of `\mathcal O` that behave like the matrix
units of `M_2` modulo `\mathfrak N`. Then `\varphi(x)` has entries
`\mathrm{trd}(e_{1s} x e_{t1})`.

EXAMPLES:

Over `\QQ(\sqrt 5)`, a splitting of the icosian ring modulo the prime
`(5w - 3)` of norm 31. The entries of the matrices are elements of `\ZZ_F`
reduced with ``N.reduce()``, as the residues in Sage's ``P1NFList``. Here the
residue of 1 is `12w`, since `12w \equiv 1 \pmod{5w - 3}`::

    sage: from hilbert_modular_forms import maximal_order
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
    sage: O = maximal_order(B)
    sage: N = F.ideal(5*w - 3)
    sage: phi = O.local_splitting(N); phi
    Splitting of an order in Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1 modulo Fractional ideal (5*w - 3)
    sage: phi(1)
    [12*w    0]
    [   0 12*w]
    sage: N.reduce(1)
    12*w

It is a ring homomorphism modulo `\mathfrak N`, and it maps the reduced norm
to the determinant::

    sage: def reduce(M):
    ....:     return M.apply_map(N.reduce)
    sage: y, z = O.basis()[3], O.basis()[6]
    sage: reduce(phi(y) * phi(z)) == phi(y * z)
    True
    sage: phi(y).det() - y.reduced_norm() in N
    True
"""

import itertools
import random

from sage.matrix.constructor import matrix
from sage.rings.integer_ring import ZZ
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.structure.sage_object import SageObject

from hilbert_modular_forms.projective_line import _IdealReduction


class _Reduction:
    r"""
    Reduction of elements of an order `\mathcal O` modulo
    `\mathfrak a \mathcal O`, for an integral ideal `\mathfrak a` of
    `\ZZ_F`.

    An element is written in the `\ZZ`-basis of `\mathcal O`, and its
    integer coordinates are reduced modulo the Hermite normal form of
    `\mathfrak a \mathcal O`. The result is the same for all elements of a
    class modulo `\mathfrak a \mathcal O`.

    EXAMPLES::

        sage: from hilbert_modular_forms import maximal_order
        sage: from hilbert_modular_forms.splitting import _Reduction
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: O = maximal_order(B)
        sage: R = _Reduction(O, F.ideal(2))
        sage: R(i + 2*j) == R(i), R.is_zero(2*k), R.is_zero(k)
        (True, True, False)
    """
    def __init__(self, O, ideal):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.splitting import _Reduction
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: _Reduction(O, O.base_field().ideal(3))._hnf.diagonal()
            [3, 3, 3, 3]
        """
        self._order = O
        M = O._scale(ideal).basis_matrix() * O._inverse_basis_matrix()
        self._hnf = M.change_ring(ZZ).echelon_form()

    def coordinates(self, x):
        r"""
        Return the reduced integer coordinates of ``x``, an element of the
        order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.splitting import _Reduction
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: R = _Reduction(O, O.base_field().ideal(3))
            sage: R.coordinates(7) == R.coordinates(1)
            True
            sage: all(0 <= c < 3 for c in R.coordinates(7))
            True
        """
        c = self._order.coordinates(x)
        if c.denominator() != 1:
            raise ValueError("the element is not in the order")
        c = c.change_ring(ZZ)
        H = self._hnf
        for r in range(H.nrows()):
            q = c[r] // H[r, r]
            if q:
                c -= q * H[r]
        return c

    def __call__(self, x):
        r"""
        Return the reduction of ``x``, an element of the order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.splitting import _Reduction
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)
            sage: O = maximal_order(B)
            sage: R = _Reduction(O, O.base_field().ideal(3))
            sage: y = R(7 + 4*i)
            sage: (7 + 4*i - y) / 3 in O, R(y) == y
            (True, True)
        """
        O = self._order
        return O._coordinates.element(self.coordinates(x) * O.basis_matrix())

    def is_zero(self, x):
        r"""
        Return whether ``x`` lies in `\mathfrak a \mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.splitting import _Reduction
            sage: x = polygen(QQ, 'x')
            sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)
            sage: O = maximal_order(B)
            sage: R = _Reduction(O, O.base_field().ideal(3))
            sage: R.is_zero(3*i), R.is_zero(i)
            (True, False)
        """
        return self.coordinates(x).is_zero()


def _candidates(basis):
    r"""
    Return an iterator over elements of the lattice with the given basis:
    the basis, then the sums and differences of two basis elements, then
    random small combinations (always the same ones).

    EXAMPLES::

        sage: import itertools
        sage: from hilbert_modular_forms.splitting import _candidates
        sage: B.<i,j,k> = QuaternionAlgebra(QQ, -1, -1)
        sage: list(itertools.islice(_candidates([1, i, j]), 6))
        [1, i, j, 1 + i, 1 + j, i + j]
    """
    yield from basis
    for x, y in itertools.combinations(basis, 2):
        yield x + y
    for x, y in itertools.combinations(basis, 2):
        yield x - y
    generator = random.Random(0)
    for _ in range(1000):
        yield sum(generator.randint(-3, 3) * x for x in basis)


def _matrix_units_mod_prime_power(O, P, e):
    r"""
    Return elements `e_{11}, e_{12}, e_{21}, e_{22}` of the order ``O``
    that are matrix units modulo `P^e \mathcal O`.

    ALGORITHM:

    Find `w \in \mathcal O` whose reduced characteristic polynomial has two
    different roots `\lambda, \mu` modulo `P`. Then
    `\varepsilon = (w - \lambda)/(\mu - \lambda)` is an idempotent of rank 1
    modulo `P`. Lift it to an idempotent modulo `P^e` with Newton's iteration
    `\varepsilon \mapsto 3\varepsilon^2 - 2\varepsilon^3`, and set
    `e_{11} = \varepsilon`, `e_{22} = 1 - \varepsilon`. Then
    `e_{12} = e_{11} y e_{22}` for some `y` with `e_{12} \notin P\mathcal O`,
    and `e_{21} = c^{-1} e_{22} z e_{11}`, where `c = \mathrm{trd}(e_{12}
    e_{22} z e_{11})` is a unit modulo `P`.

    EXAMPLES::

        sage: from hilbert_modular_forms import maximal_order
        sage: from hilbert_modular_forms.splitting import _matrix_units_mod_prime_power, _Reduction
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
        sage: P = F.ideal(2)
        sage: e = _matrix_units_mod_prime_power(O, P, 3)
        sage: R = _Reduction(O, P^3)
        sage: all(R.is_zero(e[s][t] * e[u][v] - (e[s][v] if t == u else 0))
        ....:     for s in range(2) for t in range(2) for u in range(2) for v in range(2))
        True
    """
    F = O.base_field()
    k = F.residue_field(P)
    T = PolynomialRing(k, 'T')
    Q = P ** e
    reduce_Q = _Reduction(O, Q)
    reduce_P = _Reduction(O, P)
    basis = O.basis()
    for w in _candidates(basis):
        f = T([k(w.reduced_norm()), -k(w.reduced_trace()), 1])
        roots = f.roots(multiplicities=False)
        if len(roots) == 2:
            lam, mu = roots
            break
    else:
        raise RuntimeError("no element with two eigenvalues was found")
    eps = (w - k.lift(lam)) * k.lift(~(mu - lam))
    precision = 1
    while precision < e:
        eps = reduce_Q(3 * eps ** 2 - 2 * eps ** 3)
        precision *= 2
    e11 = reduce_Q(eps)
    e22 = reduce_Q(1 - eps)
    for y in _candidates(basis):
        e12 = reduce_Q(e11 * y * e22)
        if not reduce_P.is_zero(e12):
            break
    else:
        raise RuntimeError("no element e12 was found")
    for z in _candidates(basis):
        u = e22 * z * e11
        c = (e12 * u).reduced_trace()
        if k(c):
            e21 = reduce_Q(u * c.inverse_mod(Q))
            break
    else:
        raise RuntimeError("no element e21 was found")
    units = ((e11, e12), (e21, e22))
    for s, t, u, v in itertools.product(range(2), repeat=4):
        expected = units[s][v] if t == u else 0
        if not reduce_Q.is_zero(units[s][t] * units[u][v] - expected):
            raise RuntimeError("the matrix units are wrong")
    return units


class LocalSplitting(SageObject):
    r"""
    An isomorphism `\mathcal O / \mathfrak N \mathcal O \to
    M_2(\ZZ_F/\mathfrak N)`.

    INPUT:

    - ``O`` -- an order in a quaternion algebra over a totally real field `F`
    - ``N`` -- a nonzero integral ideal of `\ZZ_F` coprime to the
      discriminant of ``O``, or a generator of it

    The usual way to get a splitting is ``O.local_splitting(N)``, which keeps
    it for later use.

    ALGORITHM:

    For each prime power `P^e` exactly dividing `\mathfrak N`, find matrix
    units modulo `P^e`: elements `e_{st}` of `\mathcal O` with
    `e_{st} e_{uv} \equiv \delta_{tu} e_{sv}`. Combine them with the Chinese
    remainder theorem. The image of `x` is the matrix with entries
    `\mathrm{trd}(e_{1s} x e_{t1})`, reduced modulo `\mathfrak N`.

    EXAMPLES:

    A level that is not squarefree, and one with two prime factors::

        sage: from hilbert_modular_forms import maximal_order
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: O = maximal_order(B)
        sage: for N in [F.ideal(4), F.ideal(6)]:
        ....:     phi = O.local_splitting(N)
        ....:     reduce = lambda M: M.apply_map(N.reduce)
        ....:     b = O.basis()
        ....:     print(N, all(reduce(phi(y) * phi(z)) == phi(y * z) for y in b for z in b))
        Fractional ideal (4) True
        Fractional ideal (6) True

    The matrix units map to the matrix units of `M_2`::

        sage: phi = O.local_splitting(6)
        sage: e = phi.matrix_units()
        sage: [phi(e[s][t]) for s in range(2) for t in range(2)]
        [
        [1 0]  [0 1]  [0 0]  [0 0]
        [0 0], [0 0], [1 0], [0 1]
        ]

    TESTS:

    The level must be coprime to the discriminant::

        sage: Q = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
        sage: Q.local_splitting(22)
        Traceback (most recent call last):
        ...
        ValueError: the level must be coprime to the discriminant of the order
        sage: Q.local_splitting(0)
        Traceback (most recent call last):
        ...
        ValueError: the level must be a nonzero integral ideal
    """
    def __init__(self, O, N):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: TestSuite(O.local_splitting(15)).run(skip='_test_pickling')
        """
        F = O.base_field()
        N = F.ideal(N)
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if not N.is_coprime(O.discriminant()):
            raise ValueError("the level must be coprime to the discriminant "
                             "of the order")
        self._order = O
        self._level = N
        self._reduce = _IdealReduction(N)
        factors = list(N.factor())
        if not factors:
            one, zero = O.algebra().one(), O.algebra().zero()
            self._units = ((one, zero), (zero, zero))
            return
        local_units = [(P ** e, _matrix_units_mod_prime_power(O, P, e))
                       for P, e in factors]
        if len(local_units) == 1:
            self._units = local_units[0][1]
            return
        reduce = _Reduction(O, N)
        units = [[0, 0], [0, 0]]
        for Q, e in local_units:
            u = (N / Q).element_1_mod(Q)
            for s in range(2):
                for t in range(2):
                    units[s][t] = units[s][t] + u * e[s][t]
        self._units = tuple(tuple(reduce(x) for x in row) for row in units)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.local_splitting(3)
            Splitting of an order in Quaternion Algebra (-1, -11) with base ring Number Field in a with defining polynomial x - 1 modulo Fractional ideal (3)
        """
        return (f"Splitting of an order in {self._order.algebra()} modulo "
                f"{self._level}")

    def order(self):
        r"""
        Return the order `\mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.local_splitting(3).order() is O
            True
        """
        return self._order

    def level(self):
        r"""
        Return the ideal `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.local_splitting(3).level()
            Fractional ideal (3)
        """
        return self._level

    def matrix_units(self):
        r"""
        Return the elements `((e_{11}, e_{12}), (e_{21}, e_{22}))` of the
        order that map to the matrix units of `M_2(\ZZ_F/\mathfrak N)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: e = O.local_splitting(5).matrix_units()
            sage: (e[0][0] + e[1][1] - 1) / 5 in O
            True
            sage: (e[0][0]^2 - e[0][0]) / 5 in O, (e[0][1] * e[1][0] - e[0][0]) / 5 in O
            (True, True)
        """
        return self._units

    def __call__(self, x):
        r"""
        Return the matrix `\varphi(x)`, with entries in `\ZZ_F` reduced
        modulo `\mathfrak N`.

        INPUT:

        - ``x`` -- an element of the order, or more generally an element
          `y/d` with `y` in the order and `d` an integer coprime to
          `\mathfrak N`

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: phi = O.local_splitting(2)
            sage: M = phi(i/3)
            sage: N = F.ideal(2)
            sage: (3 * M).apply_map(N.reduce) == phi(i)
            True
            sage: phi(i/2)
            Traceback (most recent call last):
            ...
            ValueError: the element is not integral at the primes dividing the level
        """
        O, N = self._order, self._level
        F = O.base_field()
        x = O.algebra()(x)
        d = O.coordinates(x).denominator()
        scale = 1
        if d != 1:
            m = N.smallest_integer()
            if ZZ(d).gcd(m) != 1:
                raise ValueError("the element is not integral at the primes "
                                 "dividing the level")
            scale = ZZ(d).inverse_mod(m)
            x = d * x
        e = self._units
        entries = [self._reduce(scale * (e[0][s] * x * e[t][0]).reduced_trace())
                   for s in range(2) for t in range(2)]
        M = matrix(F, 2, 2, entries)
        M.set_immutable()
        return M

    def lift(self, M):
        r"""
        Return an element of the order whose image is the matrix ``M``.

        INPUT:

        - ``M`` -- a `2 \times 2` matrix with entries in `\ZZ_F`

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: N = F.ideal(5*w - 3)
            sage: phi = O.local_splitting(N)
            sage: M = matrix(F, [[1, 2], [w, 0]])
            sage: phi(phi.lift(M)) == M.apply_map(N.reduce)
            True
        """
        e = self._units
        return sum(M[s][t] * e[s][t] for s in range(2) for t in range(2))
