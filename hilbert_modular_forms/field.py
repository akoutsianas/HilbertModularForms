r"""
Totally real fields

The class :class:`TotallyRealFieldData` collects the arithmetic of a totally
real number field `F` that the computation of Hilbert modular forms needs:

- the signs of an element at the real places of `F`, and total positivity;
- the class group and the narrow class group, and the narrow class of an
  ideal;
- the totally positive units modulo squares, and totally positive generators
  of ideals;
- a few primes whose classes generate the narrow class group;
- the value `\zeta_F(-1)` of the Dedekind zeta function, and Eichler's mass
  formula for orders in totally definite quaternion algebras over `F`.

There is only one such object for each field. Each value is computed the first
time it is asked for, and then kept.

EXAMPLES::

    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: K = TotallyRealFieldData(F); K
    Totally real field data for Number Field in w with defining polynomial x^2 - x - 1
    sage: K.zeta_minus_one()
    1/30
    sage: K.eichler_mass()
    1/60

The mass `1/60` is that of the icosian ring, a maximal order in the quaternion
algebra over `F` ramified only at the two real places. Its unit group modulo
`\ZZ_F^\times` is the alternating group `A_5`, of order 60, and it has only one
class of right ideals.

REFERENCES:

- [KV2010] M. Kirschmer and J. Voight, *Algorithmic enumeration of ideal
  classes for quaternion orders*, SIAM J. Comput. 39 (2010),
  arXiv:0808.3833.
- [Sie1969] C. L. Siegel, *Berechnung von Zetafunktionen an ganzzahligen
  Stellen*, Nachr. Akad. Wiss. Göttingen Math.-Phys. Kl. II (1969), 87--102.
- [Zag1976] D. Zagier, *On the values at negative integers of the
  zeta-function of a real quadratic field*, Enseign. Math. (2) 22 (1976),
  55--95.
"""

import itertools

from sage.groups.abelian_gps.abelian_group import AbelianGroup
from sage.libs.pari import pari
from sage.matrix.constructor import matrix
from sage.misc.cachefunc import cached_method
from sage.misc.misc_c import prod
from sage.modular.dims import dimension_modular_forms
from sage.modular.modform.vm_basis import victor_miller_basis
from sage.modules.free_module_element import vector
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field import NumberField_generic
from sage.rings.qqbar import AA
from sage.rings.rational_field import QQ
from sage.rings.real_mpfr import RealField
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

from hilbert_modular_forms.enumeration import short_vectors


# The search of TotallyRealFieldData._eisenstein_coefficients: for each trace
# m = 1, ..., #T, the vectors u with (u - T[m])~ * GK * (u - T[m]) < B[m] give
# the elements nu = m * v1 + K * u of trace m with Tr(nu^2) < m^2 (qfcvp,
# which needs the integral matrix GK); those whose embeddings E * nu are all
# positive are returned.
_TOTALLY_POSITIVE_GP = r"""
(GK, K, v1, E, T, B) ->
my(R = List());
for (m = 1, #T,
  my(V = qfcvp(GK, T[m], B[m])[3]);
  for (s = 1, #V,
    my(nu = m * v1 + K * V[, s]);
    if (vecmin(E * nu) > 0, listput(R, nu))));
Vec(R)
"""

_TOTALLY_POSITIVE = []


def _bezout(values):
    r"""
    Return ``(g, coefficients)``, where ``g`` is the greatest common divisor
    of the integers ``values`` and the integers ``coefficients`` satisfy
    ``sum(c * v for c, v in zip(coefficients, values)) == g``.

    EXAMPLES::

        sage: from hilbert_modular_forms.field import _bezout
        sage: g, c = _bezout([6, 10, 15])
        sage: g, sum(a * b for a, b in zip(c, [6, 10, 15]))
        (1, 1)
    """
    g = ZZ.zero()
    coefficients = []
    for v in values:
        d, a, b = g.xgcd(ZZ(v))
        coefficients = [a * c for c in coefficients] + [b]
        g = d
    return g, coefficients


class TotallyRealFieldData(UniqueRepresentation, SageObject):
    r"""
    The arithmetic of a totally real number field `F`.

    INPUT:

    - ``F`` -- an absolute number field that is totally real. For `\QQ`, use
      a number field of degree 1, such as ``NumberField(x - 1, 'a')``.

    EXAMPLES::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 3)
        sage: K = TotallyRealFieldData(F); K
        Totally real field data for Number Field in a with defining polynomial x^2 - 3
        sage: K.class_number(), K.narrow_class_number()
        (1, 2)

    There is only one such object for each field::

        sage: TotallyRealFieldData(F) is K
        True

    TESTS::

        sage: TestSuite(K).run()
        sage: TotallyRealFieldData(QQ)
        Traceback (most recent call last):
        ...
        TypeError: F must be a number field; for the rational numbers use a field of degree 1, such as NumberField(x - 1, 'a')
        sage: TotallyRealFieldData(NumberField(x^3 - 2, 'b'))
        Traceback (most recent call last):
        ...
        ValueError: Number Field in b with defining polynomial x^3 - 2 is not totally real
        sage: TotallyRealFieldData(F.extension(x^2 - 5, 'c'))
        Traceback (most recent call last):
        ...
        ValueError: Number Field in c with defining polynomial x^2 - 5 over its base field is not an absolute number field; use its absolute_field()
    """

    @staticmethod
    def __classcall__(cls, F):
        r"""
        Check the input and return the unique object for ``F``.

        TESTS::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: TotallyRealFieldData(ZZ)
            Traceback (most recent call last):
            ...
            TypeError: F must be a number field; for the rational numbers use a field of degree 1, such as NumberField(x - 1, 'a')
        """
        if not isinstance(F, NumberField_generic):
            raise TypeError("F must be a number field; for the rational "
                            "numbers use a field of degree 1, such as "
                            "NumberField(x - 1, 'a')")
        if not F.is_absolute():
            raise ValueError(f"{F} is not an absolute number field; use its "
                             "absolute_field()")
        if not F.is_totally_real():
            raise ValueError(f"{F} is not totally real")
        return super(TotallyRealFieldData, cls).__classcall__(cls, F)

    def __init__(self, F):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x - 1, 'a')).degree()
            1
        """
        self._F = F
        # answers of narrow_class_log() and totally_positive_generator(),
        # by the Hermite normal form of the ideal (see _cached())
        self._ideal_cache = {}

    def _cached(self, name, I, compute):
        r"""
        Return ``compute(I)``, computed only once for each ideal ``I``.

        The Hecke operators and the search for ideal classes ask for the same
        ideals many times, and PARI's class group computations cost about a
        millisecond. So the answers are kept, by the name of the method and
        the Hermite normal form of ``I``, which identifies the ideal.

        INPUT:

        - ``name`` -- a string, the name of the method

        - ``I`` -- a nonzero fractional ideal of `F`

        - ``compute`` -- a function of ``I``

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: K = TotallyRealFieldData(F)
            sage: K.totally_positive_generator(F.ideal(3*a + 9))
            18*a + 57

        The second time, the answer comes from the cache, without computing
        anything::

            sage: K._cached('totally_positive_generator', F.ideal(3*a + 9), None)
            18*a + 57
        """
        key = (name, str(I.pari_hnf()))
        try:
            return self._ideal_cache[key]
        except KeyError:
            pass
        result = compute(I)
        self._ideal_cache[key] = result
        return result

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 2, 'a'))
            Totally real field data for Number Field in a with defining polynomial x^2 - 2
        """
        return f"Totally real field data for {self._F}"

    def field(self):
        r"""
        Return the number field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TotallyRealFieldData(F).field() is F
            True
        """
        return self._F

    def degree(self):
        r"""
        Return the degree `n = [F:\QQ]`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^3 + x^2 - 2*x - 1, 'a')).degree()
            3
        """
        return self._F.degree()

    def discriminant(self):
        r"""
        Return the discriminant of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).discriminant()
            5
            sage: TotallyRealFieldData(NumberField(x^2 - 10, 'a')).discriminant()
            40
        """
        return self._F.discriminant()

    @cached_method
    def different(self):
        r"""
        Return the different of `F`, an ideal of `\ZZ_F`.

        EXAMPLES:

        The different of `\QQ(\sqrt 5)` is `(\sqrt 5) = (2w - 1)`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TotallyRealFieldData(F).different() == F.ideal(2*w - 1)
            True
        """
        return self._F.different()

    @cached_method
    def real_places(self):
        r"""
        Return the real embeddings of `F`, with values in the field `\mathbf{A}`
        of real algebraic numbers.

        They are in increasing order of the image of the generator of `F`,
        which is also the order of ``F.real_embeddings()``. A weight
        `(k_1, \ldots, k_n)` of Hilbert modular forms refers to this order.
        Signs computed in `\mathbf{A}` are exact.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: [phi(w) for phi in TotallyRealFieldData(F).real_places()]
            [-0.618033988749895?, 1.618033988749895?]

        TESTS:

        The order is that of ``F.real_embeddings()``::

            sage: for f in [x^2 - x - 1, x^3 + x^2 - 2*x - 1, x^3 - 11*x - 11]:
            ....:     F = NumberField(f, 'a')
            ....:     places = TotallyRealFieldData(F).real_places()
            ....:     print(all(abs(RR(phi(F.gen())) - psi(F.gen())) < 1e-10
            ....:               for phi, psi in zip(places, F.real_embeddings())))
            True
            True
            True
        """
        F = self._F
        return tuple(sorted(F.embeddings(AA), key=lambda phi: phi(F.gen())))

    def signs(self, x):
        r"""
        Return the signs of ``x`` at the real places of `F`, in the order of
        :meth:`real_places`.

        INPUT:

        - ``x`` -- a nonzero element of `F`

        OUTPUT: a tuple of integers `\pm 1`

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: K = TotallyRealFieldData(F)
            sage: K.signs(w), K.signs(w + 2), K.signs(-1)
            ((-1, 1), (1, 1), (-1, -1))

        The signs are exact, even for numbers that are very close to 0. Over
        `\QQ(\sqrt 2)`, the unit `(1 + \sqrt 2)^{41}` has the conjugate
        `(1 - \sqrt 2)^{41} \approx -2 \cdot 10^{-16}`::

            sage: F.<a> = NumberField(x^2 - 2)
            sage: K = TotallyRealFieldData(F)
            sage: K.signs((1 + a)^41), K.signs((1 + a)^42)
            ((-1, 1), (1, 1))

        TESTS::

            sage: K.signs(0)
            Traceback (most recent call last):
            ...
            ValueError: 0 has no sign
        """
        x = self._F(x)
        if not x:
            raise ValueError("0 has no sign")
        return tuple(ZZ(phi(x).sign()) for phi in self.real_places())

    def is_totally_positive(self, x):
        r"""
        Return whether ``x`` is positive at every real place of `F`.

        INPUT:

        - ``x`` -- an element of `F`

        ALGORITHM:

        The characteristic polynomial of ``x`` has the real roots
        `\sigma_1(x), \ldots, \sigma_n(x)`. They are all positive exactly when
        its coefficients alternate strictly in sign. This is exact, and faster
        than computing the signs one by one.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: K = TotallyRealFieldData(F)
            sage: K.is_totally_positive(w), K.is_totally_positive(w^2), K.is_totally_positive(0)
            (False, True, False)

        TESTS:

        Agreement with the exact signs, also for numbers very close to 0
        and for elements of a subfield (here the rational numbers)::

            sage: F.<a> = NumberField(x^2 - 2)
            sage: K = TotallyRealFieldData(F)
            sage: elements = [(1 + a)^k for k in range(-3, 43)]
            sage: elements += [30122754096401/21300003689580 - a, 7/5 - a, 3, -3]
            sage: all(K.is_totally_positive(y) == (K.signs(y) == (1, 1))
            ....:     for y in elements)
            True
            sage: Q = TotallyRealFieldData(NumberField(x - 1, 'b'))
            sage: Q.is_totally_positive(2), Q.is_totally_positive(-1/2)
            (True, False)
        """
        x = self._F(x)
        if not x:
            return False
        c = x.charpoly().list()
        n = len(c) - 1
        return all(c[i] * (-1) ** (n - i) > 0 for i in range(n + 1))

    def class_group(self):
        r"""
        Return the class group of `F`, as computed by Sage.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 10, 'a')).class_group()
            Class group of order 2 with structure C2 of Number Field in a with defining polynomial x^2 - 10
        """
        return self._F.class_group()

    def class_number(self):
        r"""
        Return the class number `h_F` of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 10, 'a')).class_number()
            2
        """
        return self._F.class_number()

    @cached_method
    def _narrow_ray_class_group(self):
        r"""
        Return PARI's data for the narrow class group of `F`.

        This is the ray class group modulo the product of all real places.
        PARI uses it to find the narrow class of an ideal.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: K = TotallyRealFieldData(NumberField(x^2 - 3, 'a'))
            sage: K._narrow_ray_class_group().bnrclassno()
            2
        """
        n = self.degree()
        return self._F.pari_bnf().bnrinit(pari([1, [1] * n]))

    @cached_method
    def _narrow_class_group_invariants(self):
        r"""
        Return the orders `c_1, \ldots, c_r` of the cyclic factors of the
        narrow class group, as PARI gives them (`c_{i+1}` divides `c_i`).

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 34, 'a'))._narrow_class_group_invariants()
            (4,)
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w'))._narrow_class_group_invariants()
            ()
        """
        cyc = pari('(bnr) -> bnr.cyc')(self._narrow_ray_class_group())
        return tuple(ZZ(c) for c in cyc)

    @cached_method
    def narrow_class_group(self):
        r"""
        Return the narrow class group of `F`, as an abstract abelian group.

        This is the group of fractional ideals modulo the principal ideals
        with a totally positive generator. Its generators are those of
        :meth:`narrow_class_log`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 3, 'a')).narrow_class_group()
            Multiplicative Abelian group isomorphic to C2
            sage: TotallyRealFieldData(NumberField(x^2 - 34, 'a')).narrow_class_group()
            Multiplicative Abelian group isomorphic to C4
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).narrow_class_group()
            Trivial Abelian group
        """
        return AbelianGroup(list(self._narrow_class_group_invariants()))

    def narrow_class_number(self):
        r"""
        Return the narrow class number `h_F^+` of `F`.

        EXAMPLES:

        In `\QQ(\sqrt 3)` all units have norm `1`, so `h^+ = 2h = 2`. In
        `\QQ(\sqrt{10})` the unit `3 + \sqrt{10}` has norm `-1`, so
        `h^+ = h = 2`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 3, 'a')).narrow_class_number()
            2
            sage: TotallyRealFieldData(NumberField(x^2 - 10, 'a')).narrow_class_number()
            2

        TESTS:

        The narrow class number is `h_F` times the number of totally positive
        units modulo squares::

            sage: for f in [x^2 - x - 1, x^2 - 3, x^2 - 10, x^2 - 34, x^2 - 79,
            ....:           x^3 + x^2 - 2*x - 1, x^3 - 4*x + 1]:
            ....:     K = TotallyRealFieldData(NumberField(f, 'a'))
            ....:     h, hplus = K.class_number(), K.narrow_class_number()
            ....:     u = len(K.totally_positive_units_mod_squares())
            ....:     print(f, h, hplus, hplus == h * u)
            x^2 - x - 1 1 1 True
            x^2 - 3 1 2 True
            x^2 - 10 2 2 True
            x^2 - 34 2 4 True
            x^2 - 79 3 6 True
            x^3 + x^2 - 2*x - 1 1 1 True
            x^3 - 4*x + 1 1 2 True
        """
        return prod(self._narrow_class_group_invariants())

    def narrow_class_log(self, I):
        r"""
        Return the class of the ideal ``I`` in the narrow class group, as a
        tuple of exponents.

        The narrow class group is a product of cyclic groups of orders
        `c_1, \ldots, c_r` (the ``gens_orders()`` of
        :meth:`narrow_class_group`), with generators `g_1, \ldots, g_r` chosen
        by PARI. If the class of ``I`` is `g_1^{e_1} \cdots g_r^{e_r}` with
        `0 \leq e_i < c_i`, the output is `(e_1, \ldots, e_r)`.

        INPUT:

        - ``I`` -- a nonzero fractional ideal of `F`, or anything that
          ``F.ideal()`` accepts

        EXAMPLES:

        In `\QQ(\sqrt 3)` the narrow class group has order 2. The ideal
        `(2)` has the totally positive generator `2`, but `(\sqrt 3)` has no
        totally positive generator::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: K = TotallyRealFieldData(F)
            sage: K.narrow_class_log(2), K.narrow_class_log(a)
            ((0,), (1,))

        Fractional ideals work too::

            sage: K.narrow_class_log(F.ideal(a)^-1)
            (1,)

        If the narrow class number is 1, the tuple is empty::

            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).narrow_class_log(3)
            ()

        TESTS:

        In `\QQ(\sqrt{34})`, where the narrow class group is cyclic of order
        4, the two primes above 3 have inverse classes, because their product
        `(3)` has the totally positive generator 3::

            sage: F.<a> = NumberField(x^2 - 34)
            sage: K = TotallyRealFieldData(F)
            sage: P, Q = F.primes_above(3)
            sage: [(e + f) % 4 for e, f in zip(K.narrow_class_log(P), K.narrow_class_log(Q))]
            [0]
            sage: K.narrow_class_log(0)
            Traceback (most recent call last):
            ...
            ValueError: the zero ideal has no class
        """
        I = self._F.ideal(I)
        if I.is_zero():
            raise ValueError("the zero ideal has no class")
        return self._cached('narrow_class_log', I, self._narrow_class_log)

    def _narrow_class_log(self, I):
        r"""
        Return the class of the nonzero ideal ``I`` in the narrow class group,
        computed by PARI; :meth:`narrow_class_log` keeps the answers.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: TotallyRealFieldData(F)._narrow_class_log(F.ideal(a))
            (1,)
        """
        cyc = self._narrow_class_group_invariants()
        log = self._narrow_ray_class_group().bnrisprincipal(I.pari_hnf(), 0)
        return tuple(ZZ(e) % c for e, c in zip(log, cyc))

    @cached_method
    def units(self):
        r"""
        Return a system of fundamental units of `F`, as computed by Sage.

        Together with `-1` they generate the unit group `\ZZ_F^\times`.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).units()
            (w,)
            sage: TotallyRealFieldData(NumberField(x^3 + x^2 - 2*x - 1, 'a')).units()
            (-a - 1, -a^2 - a + 1)
            sage: TotallyRealFieldData(NumberField(x - 1, 'a')).units()
            ()
        """
        return tuple(self._F.units())

    def _sign_vector(self, x):
        r"""
        Return the signs of the nonzero element ``x`` as a vector over
        `\GF{2}`: the entry is 1 at the real places where ``x`` is negative.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TotallyRealFieldData(F)._sign_vector(w)
            (1, 0)
        """
        return vector(GF(2), [1 if s < 0 else 0 for s in self.signs(x)])

    @cached_method
    def _unit_sign_matrix(self):
        r"""
        Return the matrix over `\GF{2}` whose rows are the sign vectors of
        `-1` and of the fundamental units.

        These units form a basis of `\ZZ_F^\times/(\ZZ_F^\times)^2`.

        EXAMPLES:

        Over `\QQ(\sqrt 3)` the fundamental unit `2 + \sqrt 3` is totally
        positive::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - 3, 'a'))._unit_sign_matrix()
            [1 1]
            [0 0]
        """
        units = (self._F(-1),) + self.units()
        return matrix(GF(2), [self._sign_vector(u) for u in units])

    def _unit(self, exponents):
        r"""
        Return the unit `(-1)^{e_0} \varepsilon_1^{e_1} \cdots
        \varepsilon_{n-1}^{e_{n-1}}`, where the `\varepsilon_i` are the
        fundamental units and the `e_i` are the given exponents.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TotallyRealFieldData(F)._unit([1, 3])
            -2*w - 1
        """
        units = (self._F(-1),) + self.units()
        return prod((u ** ZZ(e) for u, e in zip(units, exponents)),
                    self._F.one())

    @cached_method
    def totally_positive_units_mod_squares(self):
        r"""
        Return representatives of the totally positive units modulo the squares
        of units.

        The group `U^+/U^2`, where `U = \ZZ_F^\times` and `U^+` is the
        subgroup of totally positive units, is an elementary abelian 2-group.
        Its order is `h_F^+/h_F`.

        OUTPUT: a tuple of units, the first of which is 1

        EXAMPLES:

        Over `\QQ(\sqrt 5)` the unit `w` has norm `-1`, so every totally
        positive unit is a square::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).totally_positive_units_mod_squares()
            (1,)

        Over `\QQ(\sqrt 3)` and `\QQ(\sqrt{34})` the fundamental unit has norm
        `1`. In `\QQ(\sqrt{34})` it is totally negative, and its negative
        `35 - 6\sqrt{34}` represents the nontrivial class::

            sage: TotallyRealFieldData(NumberField(x^2 - 3, 'a')).totally_positive_units_mod_squares()
            (1, a + 2)
            sage: TotallyRealFieldData(NumberField(x^2 - 34, 'a')).totally_positive_units_mod_squares()
            (1, -6*a + 35)

        TESTS:

        The cubic field of discriminant 229 has a totally positive unit that
        is not a square::

            sage: F.<a> = NumberField(x^3 - 4*x + 1)
            sage: K = TotallyRealFieldData(F)
            sage: U = K.totally_positive_units_mod_squares(); len(U)
            2
            sage: all(K.is_totally_positive(u) and u.is_unit() for u in U)
            True
            sage: U[1].is_square()
            False
        """
        basis = self._unit_sign_matrix().left_kernel().basis()
        result = []
        for coefficients in itertools.product((0, 1), repeat=len(basis)):
            exponents = sum((c * b for c, b in zip(coefficients, basis)),
                            vector(GF(2), self.degree()))
            result.append(self._unit(exponents))
        return tuple(result)

    @cached_method
    def _totally_positive_unit_products(self):
        r"""
        Return the products of the representatives of the totally positive
        units modulo squares.

        OUTPUT:

        A dictionary that maps each pair `(e, m)` of indices of
        :meth:`totally_positive_units_mod_squares` to the pair `(k, s)`
        with `\eta_e \eta_m = \eta_k s^2`, where `s` is a unit.

        EXAMPLES:

        Over `\QQ(\sqrt 3)` the product `(2 + \sqrt 3)^2` is a square::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: K = TotallyRealFieldData(NumberField(x^2 - 3, 'a'))
            sage: K.totally_positive_units_mod_squares()
            (1, a + 2)
            sage: products = K._totally_positive_unit_products()
            sage: products[0, 1], products[1, 1]
            ((1, 1), (0, a + 2))
        """
        etas = self.totally_positive_units_mod_squares()
        products = {}
        for e, eta in enumerate(etas):
            for m, mu in enumerate(etas):
                for k, eta2 in enumerate(etas):
                    q = eta * mu / eta2
                    if q.is_square():
                        products[e, m] = (k, q.sqrt())
                        break
        return products

    def normalized_ideal(self, I):
        r"""
        Return the ideal ``I``, written with generators that depend only on
        the ideal.

        Equal ideals can be written with different generators, and Sage
        prints an ideal with the generators it was made from. The objects that
        are unique for each level use this method, so that their output does
        not depend on the generators given first.

        The generators are those that PARI's ``bnfisprincipal`` finds from the
        Hermite normal form of the ideal: one small generator if the ideal is
        principal, two otherwise. The sign of a single generator is then
        chosen so that its last nonzero coordinate in the power basis is
        positive. The zero ideal is returned unchanged.

        INPUT:

        - ``I`` -- a fractional ideal of `F`, or a generator of it

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, `(-5w + 2) = (5w - 2)` and `(3w + 7) = (7w -
        4)`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: K = TotallyRealFieldData(F)
            sage: [K.normalized_ideal(g) for g in [-5*w + 2, 5*w - 2, 3*w + 7, w^5*(7*w - 4)]]
            [Fractional ideal (5*w - 2), Fractional ideal (5*w - 2),
             Fractional ideal (7*w - 4), Fractional ideal (7*w - 4)]
            sage: K.normalized_ideal(-7), K.normalized_ideal(1)
            (Fractional ideal (7), Fractional ideal (1))

        Since `w` is a unit, `(w/2) = (1/2)`::

            sage: K.normalized_ideal(w/2)
            Fractional ideal (1/2)

        A prime that is not principal::

            sage: L.<a> = NumberField(x^2 - 10)
            sage: TotallyRealFieldData(L).normalized_ideal(L.ideal(3, a + 4))
            Fractional ideal (3, a + 1)

        TESTS:

        The result depends only on the ideal, also when the unit group has
        rank 2::

            sage: C.<c> = NumberField(x^3 - x^2 - 2*x + 1)
            sage: K = TotallyRealFieldData(C)
            sage: u, v = [C(e) for e in C.unit_group().fundamental_units()]
            sage: g = c^2 + c - 2
            sage: len({K.normalized_ideal(s * u^i * v^j * g).gens()
            ....:      for s in [1, -1] for i in range(-2, 3) for j in range(-2, 3)})
            1
            sage: K.normalized_ideal(0)
            Ideal (0) of Number Field in c with defining polynomial x^3 - x^2 - 2*x + 1
        """
        F = self._F
        I = F.ideal(I)
        if I.is_zero():
            return I
        gens = F.ideal(I.basis()).gens_reduced()
        if len(gens) > 1:
            return F.ideal(gens)
        g = gens[0]
        last = next(c for c in reversed(g.list()) if c)
        return F.ideal(-g if last < 0 else g)

    def totally_positive_generator(self, I):
        r"""
        Return a totally positive generator of the ideal ``I``, or ``None``
        if it has none.

        An ideal has a totally positive generator exactly when its class in
        the narrow class group is trivial.

        INPUT:

        - ``I`` -- a nonzero fractional ideal of `F`, or anything that
          ``F.ideal()`` accepts

        ALGORITHM:

        If ``I`` is principal, take a generator `a` and look for a unit with
        the same signs as `a`. This is a linear system over `\GF{2}`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` every principal ideal has a totally positive
        generator, because the unit `w` has norm `-1`. Here
        `(\sqrt 5) = (2w - 1)`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: K = TotallyRealFieldData(F)
            sage: g = K.totally_positive_generator(2*w - 1); g
            w + 2
            sage: K.signs(g), F.ideal(g) == F.ideal(2*w - 1)
            ((1, 1), True)

        Over `\QQ(\sqrt 3)` all units have norm `1`. So `(\sqrt 3)` and the
        prime `(1 + \sqrt 3)` above 2 have no totally positive generator::

            sage: F.<a> = NumberField(x^2 - 3)
            sage: K = TotallyRealFieldData(F)
            sage: K.totally_positive_generator(a) is None
            True
            sage: K.totally_positive_generator(a + 1) is None
            True
            sage: K.totally_positive_generator(-3)
            3

        A fractional ideal::

            sage: K.totally_positive_generator(F.ideal(2/3))
            2/3

        An ideal that is not principal has no generator at all::

            sage: F.<a> = NumberField(x^2 - 10)
            sage: TotallyRealFieldData(F).totally_positive_generator(F.ideal(2, a)) is None
            True

        TESTS:

        The answer agrees with the narrow class of the ideal::

            sage: F.<a> = NumberField(x^2 - 34)
            sage: K = TotallyRealFieldData(F)
            sage: for P in F.primes_of_bounded_norm(30):
            ....:     g = K.totally_positive_generator(P)
            ....:     trivial = not any(K.narrow_class_log(P))
            ....:     assert (g is not None) == trivial
            ....:     assert g is None or (K.is_totally_positive(g) and F.ideal(g) == P)
            sage: K.totally_positive_generator(0)
            Traceback (most recent call last):
            ...
            ValueError: the zero ideal has no totally positive generator
        """
        I = self._F.ideal(I)
        if I.is_zero():
            raise ValueError("the zero ideal has no totally positive generator")
        return self._cached('totally_positive_generator', I,
                            self._totally_positive_generator)

    def _totally_positive_generator(self, I):
        r"""
        Return a totally positive generator of the nonzero ideal ``I``, or
        ``None``; :meth:`totally_positive_generator` keeps the answers.

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: TotallyRealFieldData(F)._totally_positive_generator(F.ideal(2*w - 1))
            w + 2
        """
        if not I.is_principal():
            return None
        a = I.gens_reduced()[0]
        try:
            exponents = self._unit_sign_matrix().solve_left(self._sign_vector(a))
        except ValueError:
            return None
        return a * self._unit(exponents)

    def narrow_class_primes(self, avoid=None):
        r"""
        Return a few prime ideals, not dividing ``avoid``, whose classes
        generate the narrow class group of `F`.

        The primes are taken in order of increasing norm. A prime is kept when
        it enlarges the subgroup generated by the primes kept before it. The
        list is empty when the narrow class number is 1.

        INPUT:

        - ``avoid`` -- (default: ``None``) a nonzero ideal of `\ZZ_F`, or a
          generator of it; the primes dividing it are skipped

        OUTPUT: a list of prime ideals

        EXAMPLES::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).narrow_class_primes()
            []

        In `\QQ(\sqrt 3)` the narrow class group has order 2. The prime
        above 2 generates it, and so does the prime above 3::

            sage: F.<a> = NumberField(x^2 - 3)
            sage: K = TotallyRealFieldData(F)
            sage: K.narrow_class_primes()
            [Fractional ideal (a + 1)]
            sage: K.narrow_class_primes(avoid=2)
            [Fractional ideal (a)]

        In `\QQ(\sqrt{34})` the narrow class group is cyclic of order 4. The
        prime above 2 is skipped, because it has the totally positive
        generator `6 - \sqrt{34}`::

            sage: F.<a> = NumberField(x^2 - 34)
            sage: TotallyRealFieldData(F).narrow_class_primes()
            [Fractional ideal (3, a + 1)]

        TESTS:

        The classes of the primes generate the narrow class group::

            sage: for f in [x^2 - 3, x^2 - 10, x^2 - 34, x^2 - 79, x^3 - 4*x + 1]:
            ....:     F = NumberField(f, 'a')
            ....:     K = TotallyRealFieldData(F)
            ....:     cyc = K.narrow_class_group().gens_orders()
            ....:     L = ZZ^len(cyc)
            ....:     relations = [c * L.gen(i) for i, c in enumerate(cyc)]
            ....:     for avoid in [None, 2 * 3 * 5]:
            ....:         P = K.narrow_class_primes(avoid)
            ....:         logs = [L(K.narrow_class_log(p)) for p in P]
            ....:         assert L.span(relations + logs) == L
            ....:         assert avoid is None or all(p.is_coprime(F.ideal(avoid)) for p in P)
            sage: K.narrow_class_primes(0)
            Traceback (most recent call last):
            ...
            ValueError: the ideal to avoid must be nonzero
        """
        cyc = self._narrow_class_group_invariants()
        F = self._F
        avoid = F.ideal(1) if avoid is None else F.ideal(avoid)
        if avoid.is_zero():
            raise ValueError("the ideal to avoid must be nonzero")
        L = ZZ ** len(cyc)
        relations = [c * L.gen(i) for i, c in enumerate(cyc)]
        primes, logs = [], []
        index = prod(cyc)
        low, high = 0, 100
        while index > 1:
            for P in F.primes_of_bounded_norm(high):
                if P.norm() <= low or avoid.valuation(P) != 0:
                    continue
                log = L(self.narrow_class_log(P))
                new_index = L.span(relations + logs + [log]).index_in(L)
                if new_index < index:
                    primes.append(P)
                    logs.append(log)
                    index = new_index
                    if index == 1:
                        break
            low, high = high, 2 * high
        return primes

    def _eisenstein_coefficients(self, M):
        r"""
        Return the list `[c_0, c_1, \ldots, c_M]` of coefficients used by
        :meth:`zeta_minus_one`, with `c_0 = 0`.

        Here `c_m` is the sum of `\sigma_1(\nu \mathfrak d)` over the totally
        positive `\nu \in \mathfrak d^{-1}` with `\mathrm{Tr}(\nu) = m`, where
        `\mathfrak d` is the different of `F`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, `\mathfrak d = (\sqrt 5)`. The totally positive
        elements of trace 1 in `\mathfrak d^{-1}` are
        `\nu = \frac12 \pm \frac{1}{2\sqrt 5}`, and both give the unit ideal
        `\nu \mathfrak d`, so `c_1 = 2`. Those of trace 2 are
        `\nu = 1 + b/\sqrt 5` with `|b| \leq 2`. The ideals
        `\nu \mathfrak d = (\sqrt 5 + b)` are the prime `(\sqrt 5)` of norm 5,
        the prime `(2)` of norm 4 twice, and the unit ideal twice, so
        `c_2 = 6 + 5 + 5 + 1 + 1 = 18`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w'))._eisenstein_coefficients(2)
            [0, 2, 18]

        These are the coefficients of `E_4/120 = 1/120 + 2q + 18q^2 + \cdots`,
        and `\zeta_F(-1) = 4/120 = 1/30`.

        ALGORITHM:

        A totally positive `\nu` of trace `m` has
        `\mathrm{Tr}(\nu^2) < m^2`. The elements of trace `m` are
        `\nu = m v_1 + \lambda`, where `v_1` has trace 1 and `\lambda` runs
        through the lattice `\Lambda_0` of the elements of trace 0, and on
        them `\mathrm{Tr}(\nu^2) = |\lambda - t_m|^2 + m^2/n` for a point
        `t_m`, where `|\cdot|^2` is the form `\mathrm{Tr}(x^2)`. So for each
        `m` PARI's ``qfcvp`` finds the `\lambda` with
        `|\lambda - t_m|^2 < m^2(1 - 1/n)`, and only those with positive
        real embeddings are kept, then checked exactly. Searching all the
        elements with `\mathrm{Tr}(\nu^2) \leq M^2` instead visits many more:
        about 2 million for a field of degree 6 and discriminant 300125,
        against about 200000 here.

        TESTS:

        Over a field of degree 3, the coefficients agree with those found
        by searching all the short vectors, as before::

            sage: K = TotallyRealFieldData(NumberField(x^3 - x^2 - 2*x + 1, 'v'))
            sage: c = K._eisenstein_coefficients(3)
            sage: different = K.different()
            sage: basis = (different ** -1).basis()
            sage: G = matrix(QQ, [[(b * d).trace() for d in basis] for b in basis])
            sage: from hilbert_modular_forms.enumeration import short_vectors
            sage: d = [0] * 4
            sage: for norm, v in short_vectors(G, 9):
            ....:     nu = sum(vi * b for vi, b in zip(v, basis))
            ....:     nu = nu if nu.trace() > 0 else -nu
            ....:     if 0 < nu.trace() <= 3 and K.is_totally_positive(nu):
            ....:         d[ZZ(nu.trace())] += sum(J.norm() for J in divisors(K.field().ideal(nu) * different))
            sage: c == d
            True
        """
        F = self._F
        n = F.degree()
        different = self.different()
        basis = (different ** -1).basis()
        G = matrix(QQ, [[(b * c).trace() for c in basis] for b in basis])
        traces = [ZZ(b.trace()) for b in basis]
        # v1 has trace 1 (the traces of d^(-1) generate ZZ), and the columns
        # of K span the elements of trace 0.
        _, coefficients = _bezout(traces)
        v1 = vector(ZZ, coefficients)
        K = matrix(ZZ, [traces]).right_kernel_matrix().LLL().transpose()
        GK = K.transpose() * G * K
        h = K.transpose() * G * v1
        center = -GK.inverse() * h
        # the minimum of Tr(nu^2) for nu of trace 1, that is 1/n
        base = v1 * G * v1 + center * h
        targets = [m * center for m in range(1, M + 1)]
        bounds = [m ** 2 * (1 - base) + QQ((1, 100)) for m in range(1, M + 1)]
        # qfcvp needs an integral Gram matrix
        den = GK.denominator()
        GK = (den * GK).change_ring(ZZ)
        bounds = [den * b for b in bounds]
        E = matrix([[e(b) for b in basis] for e in F.embeddings(RealField(128))])
        if not _TOTALLY_POSITIVE:
            _TOTALLY_POSITIVE.append(pari(_TOTALLY_POSITIVE_GP))
        found = _TOTALLY_POSITIVE[0](GK, K, pari(v1).Col(), E, targets, bounds)
        c = [ZZ.zero()] * (M + 1)
        sigma = {}
        for column in found:
            v = [ZZ(t) for t in column]
            m = sum(vi * ti for vi, ti in zip(v, traces))
            nu = sum(vi * b for vi, b in zip(v, basis))
            if not (0 < m <= M and (nu ** 2).trace() < m ** 2
                    and self.is_totally_positive(nu)):
                continue
            a = F.ideal(nu) * different
            if a not in sigma:
                sigma[a] = prod((P.norm() ** (e + 1) - 1) // (P.norm() - 1)
                                for P, e in a.factor())
            c[m] += sigma[a]
        return c

    @cached_method
    def zeta_minus_one(self):
        r"""
        Return the value `\zeta_F(-1)` of the Dedekind zeta function of `F`.

        It is a nonzero rational number, of sign `(-1)^n` where `n = [F:\QQ]`.

        ALGORITHM:

        Siegel's formula [Sie1969]. Let `\mathfrak d` be the different of `F`,
        and for an ideal `\mathfrak a` of `\ZZ_F` let `\sigma_1(\mathfrak a)`
        be the sum of the norms of the ideals that divide it. If `n \geq 2`,
        the Hilbert Eisenstein series of parallel weight 2,

        .. MATH::

            G(z) = 2^{-n} \zeta_F(-1) + \sum_{\nu \in \mathfrak d^{-1},\ \nu \gg 0}
            \sigma_1(\nu \mathfrak d)\, e^{2 \pi i \mathrm{Tr}(\nu z)},

        is a Hilbert modular form for `\mathrm{SL}_2(\ZZ_F)`. On the diagonal
        `z = (\tau, \ldots, \tau)` it becomes an elliptic modular form of
        weight `2n` for `\mathrm{SL}_2(\ZZ)`, with constant term
        `2^{-n} \zeta_F(-1)` and `m`-th coefficient

        .. MATH::

            c_m = \sum_{\nu \in \mathfrak d^{-1},\ \nu \gg 0,\ \mathrm{Tr}(\nu) = m}
            \sigma_1(\nu \mathfrak d).

        If the modular forms of weight `2n` form a space of dimension `d`,
        then `c_1, \ldots, c_d` determine the form, and so its constant term.
        The coefficient `c_{d+1}` is computed too, as a check. A totally
        positive `\nu` of trace `m` has `\mathrm{Tr}(\nu^2) < m^2`, so these
        `\nu` are found as short vectors of the lattice `\mathfrak d^{-1}`.
        This search takes longer as the degree and the discriminant grow.

        For a real quadratic field of discriminant `D` this is Zagier's
        formula [Zag1976]

        .. MATH::

            \zeta_F(-1) = \frac{1}{60} \sum_{b^2 < D,\ b \equiv D \bmod 2}
            \sigma_1\Bigl(\frac{D - b^2}{4}\Bigr).

        For `\QQ`, a field of degree 1, the value is `\zeta(-1) = -1/12`.

        EXAMPLES:

        For `\QQ(\sqrt 5)`, Zagier's formula has the terms `b = \pm 1`, and it
        gives `\frac{1}{60}(\sigma_1(1) + \sigma_1(1)) = \frac{1}{30}`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: TotallyRealFieldData(NumberField(x^2 - x - 1, 'w')).zeta_minus_one()
            1/30
            sage: TotallyRealFieldData(NumberField(x^2 - 2, 'a')).zeta_minus_one()
            1/12
            sage: TotallyRealFieldData(NumberField(x^2 - 10, 'a')).zeta_minus_one()
            7/6

        The real subfield of `\QQ(\zeta_7)`, of degree 3, and `\QQ`::

            sage: TotallyRealFieldData(NumberField(x^3 + x^2 - 2*x - 1, 'a')).zeta_minus_one()
            -1/21
            sage: TotallyRealFieldData(NumberField(x - 1, 'a')).zeta_minus_one()
            -1/12

        TESTS:

        The values in the test data::

            sage: from hilbert_modular_forms.tests.known_values import FIELDS, ZETA_MINUS_ONE
            sage: for name, value in ZETA_MINUS_ONE.items():
            ....:     f = FIELDS[name]
            ....:     F = NumberField(QQ['x'](f.polynomial), f.generator)
            ....:     z = TotallyRealFieldData(F).zeta_minus_one()
            ....:     print(name, z, z == QQ(value))
            Q(sqrt5) 1/30 True
            Q(sqrt2) 1/12 True

        Agreement with the numerical values of PARI's ``lfun``, which uses the
        functional equation, a different method. The quartic field has the
        smallest discriminant, 725, among totally real quartic fields::

            sage: for f in [x^2 - 3, x^2 - 13, x^2 - x - 16, x^3 - 3*x - 1,
            ....:           x^3 - x^2 - 3*x + 1, x^4 - x^3 - 3*x^2 + x + 1]:
            ....:     z = TotallyRealFieldData(NumberField(f, 'a')).zeta_minus_one()
            ....:     L = pari.lfun(pari.lfuncreate(f), -1).sage()
            ....:     print(f, z, abs(z - L) < 1e-12)
            x^2 - 3 1/6 True
            x^2 - 13 1/6 True
            x^2 - x - 16 8/3 True
            x^3 - 3*x - 1 -1/9 True
            x^3 - x^2 - 3*x + 1 -1/3 True
            x^4 - x^3 - 3*x^2 + x + 1 2/15 True
        """
        n = self.degree()
        if n == 1:
            return QQ((-1, 12))
        k = 2 * n
        d = dimension_modular_forms(1, k)
        f = victor_miller_basis(k, d + 2)
        c = self._eisenstein_coefficients(d + 1)
        # The restricted Eisenstein series is a_0 f_0 + c_1 f_1 + ... +
        # c_{d-1} f_{d-1}, because f_i = q^i + O(q^d) (Victor Miller basis).
        # Compare the coefficients of q^d to find a_0.
        a0 = (c[d] - sum(c[i] * f[i][d] for i in range(1, d))) / f[0][d]
        if c[d + 1] != a0 * f[0][d + 1] + sum(c[i] * f[i][d + 1]
                                              for i in range(1, d)):
            raise ArithmeticError("the Eisenstein series over "
                                  f"{self._F} is not a modular form; "
                                  "this is a bug")
        return 2 ** n * a0

    def eichler_mass(self, D=1, N=1):
        r"""
        Return the mass of an Eichler order of level ``N`` in the totally
        definite quaternion algebra over `F` of discriminant ``D``.

        Let `B` be the quaternion algebra over `F` ramified exactly at the
        real places and at the primes dividing ``D``, and let `\mathcal O` be
        an Eichler order of level `\mathfrak N` in `B`. The mass of
        `\mathcal O` is the sum, over the classes of right ideals `I` of
        `\mathcal O`, of `1/[\mathcal O_L(I)^\times : \ZZ_F^\times]`, where
        `\mathcal O_L(I)` is the left order of `I`. By Eichler's mass formula
        [KV2010, (5.1), (5.2) and Remark 5.2] it equals

        .. MATH::

            2^{1-n} |\zeta_F(-1)|\, h_F
            \prod_{\mathfrak p \mid D} (N\mathfrak p - 1) \cdot
            N\mathfrak N \prod_{\mathfrak p \mid \mathfrak N}
            \Bigl(1 + \frac{1}{N\mathfrak p}\Bigr),

        where `n = [F:\QQ]` and `h_F` is the class number of `F`. A search for
        the ideal classes can stop when their contributions add up to the mass.

        INPUT:

        - ``D`` -- (default: 1) a squarefree ideal of `\ZZ_F`, or a generator
          of it. The number of primes dividing it must have the same parity
          as `n`, because `B` is ramified at an even number of places.
        - ``N`` -- (default: 1) an ideal of `\ZZ_F` coprime to ``D``, or a
          generator of it

        OUTPUT: a positive rational number

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, the icosian ring has mass `1/60`::

            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: K = TotallyRealFieldData(F)
            sage: K.eichler_mass()
            1/60

        At the level `(5w - 3)`, a prime of norm 31, the mass is `32/60`. It
        is the sum of `1/\#\Gamma_x` over the orbits `x` of the unit group
        `\Gamma \cong A_5` on `\mathbb P^1(\ZZ_F/(5w - 3))`. There are two
        orbits, of sizes 12 and 20, with stabilizers of orders 5 and 3::

            sage: K.eichler_mass(N=5*w - 3)
            8/15
            sage: 1/5 + 1/3
            8/15

        A level that is not squarefree, `(2)^2` with `N(2) = 4`::

            sage: K.eichler_mass(N=4)
            1/3

        Over `\QQ`, as a field of degree 1, the formula is the classical
        `\frac{1}{12} \prod_{p \mid D} (p - 1) \cdot N \prod_{p \mid N}
        (1 + 1/p)`. Sage's Brandt modules give the indices
        `[\mathcal O_i^\times : \ZZ^\times]` for the classes (as their
        monodromy weights), and the masses agree::

            sage: Q = TotallyRealFieldData(NumberField(x - 1, 'a'))
            sage: Q.eichler_mass(11)
            5/6
            sage: BrandtModule(11).monodromy_weights()
            (2, 3)

        A field of odd degree needs a ramified prime. Over the real subfield
        of `\QQ(\zeta_7)` the prime above 7 will do::

            sage: E.<b> = NumberField(x^3 + x^2 - 2*x - 1)
            sage: TotallyRealFieldData(E).eichler_mass(E.prime_above(7))
            1/14

        TESTS:

        Agreement with Sage's Brandt modules over `\QQ`, also for Eichler
        orders (Sage allows only a prime discriminant)::

            sage: for D, N in [(2, 1), (37, 1), (43, 1), (2, 7), (5, 13), (7, 10)]:
            ....:     weights = BrandtModule(D, N).monodromy_weights()
            ....:     print(D, N, Q.eichler_mass(D, N), Q.eichler_mass(D, N) == sum(1/e for e in weights))
            2 1 1/12 True
            37 1 3 True
            43 1 7/2 True
            2 7 2/3 True
            5 13 14/3 True
            7 10 9 True

        Agreement with the orbit data over `\QQ(\sqrt 5)`::

            sage: from hilbert_modular_forms.tests.known_values import ORBITS
            sage: for o in ORBITS:
            ....:     N = F.ideal([F(g) for g in o.level])
            ....:     print(o.level, K.eichler_mass(N=N), K.eichler_mass(N=N) == sum(QQ(s) / o.unit_group_order for s in o.orbit_sizes))
            ('5*w - 3',) 8/15 True
            ('3*w + 7',) 31/30 True

        The mass of the maximal order in the test data::

            sage: from hilbert_modular_forms.tests.known_values import MAXIMAL_ORDERS
            sage: QQ(MAXIMAL_ORDERS[0].mass) == K.eichler_mass()
            True

        Wrong input::

            sage: K.eichler_mass(D=2)
            Traceback (most recent call last):
            ...
            ValueError: over Number Field in w with defining polynomial x^2 - x - 1 the discriminant must be divisible by an even number of primes
            sage: K.eichler_mass(D=4*3)
            Traceback (most recent call last):
            ...
            ValueError: the discriminant must be squarefree
            sage: K.eichler_mass(D=6, N=2)
            Traceback (most recent call last):
            ...
            ValueError: the level must be coprime to the discriminant
            sage: K.eichler_mass(N=1/2)
            Traceback (most recent call last):
            ...
            ValueError: the discriminant and the level must be nonzero integral ideals
            sage: K.eichler_mass(D=6)
            2/5
        """
        F = self._F
        D = F.ideal(D)
        N = F.ideal(N)
        if (D.is_zero() or N.is_zero()
                or not D.is_integral() or not N.is_integral()):
            raise ValueError("the discriminant and the level must be nonzero "
                             "integral ideals")
        D_factors = D.factor()
        if any(e > 1 for _, e in D_factors):
            raise ValueError("the discriminant must be squarefree")
        n = self.degree()
        if (n + len(D_factors)) % 2:
            parity = "an even" if n % 2 == 0 else "an odd"
            raise ValueError(f"over {F} the discriminant must be divisible "
                             f"by {parity} number of primes")
        if not D.is_coprime(N):
            raise ValueError("the level must be coprime to the discriminant")
        mass = QQ(2) ** (1 - n) * abs(self.zeta_minus_one()) * self.class_number()
        for P, _ in D_factors:
            mass *= P.norm() - 1
        for P, e in N.factor():
            q = P.norm()
            mass *= q ** (e - 1) * (q + 1)
        return mass
