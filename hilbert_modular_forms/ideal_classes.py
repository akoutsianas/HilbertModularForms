r"""
Classes of right ideals of quaternion orders

Let `\mathcal O` be a maximal order, or an Eichler order, in a totally
definite quaternion algebra `B` over a totally real field `F`. Two right
ideals `I` and `J` of `\mathcal O` are in the same class when `J = \alpha I`
for some `\alpha \in B^\times`. There are finitely many classes. Their
representatives `I_1, \ldots, I_h`, the left orders
`\mathcal O_i = \mathcal O_L(I_i)` and the finite groups
`\Gamma_i = \mathcal O_i^\times/\ZZ_F^\times` are the data from which the
definite method builds spaces of Hilbert modular forms.

The class :class:`RightIdealClasses` finds the classes by a search through
neighbours, and stops when the masses `1/\#\Gamma_i` add up to Eichler's mass
formula ([KV2010]_, Section 7).

EXAMPLES:

Over `\QQ(\sqrt{10})` a maximal order has 4 classes [Voi2021]_. Their unit
groups have orders 2, 3, 4 and 12, and `1/2 + 1/3 + 1/4 + 1/12 = 7/6` is the
mass::

    sage: from hilbert_modular_forms import definite_quaternion_algebra, maximal_order
    sage: x = polygen(QQ, 'x')
    sage: F.<a> = NumberField(x^2 - 10)
    sage: C = maximal_order(definite_quaternion_algebra(F)).right_ideal_classes()
    sage: C.cardinality()
    4
    sage: sorted(G.order() for G in C.unit_groups())
    [2, 3, 4, 12]
    sage: C.mass()
    7/6

REFERENCES:

- [DD2008] L. Dembélé and S. Donnelly, *Computing Hilbert modular forms over
  fields with nontrivial class group*, ANTS VIII (2008), arXiv:0711.3863.
- [KV2010] M. Kirschmer and J. Voight, *Algorithmic enumeration of ideal
  classes for quaternion orders*, SIAM J. Comput. 39 (2010),
  arXiv:0808.3833.
- [Voi2021] J. Voight, *Quaternion algebras*, Graduate Texts in Mathematics
  288, Springer, 2021.
"""

from collections import deque

from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject


class RightIdealClasses(SageObject):
    r"""
    The classes of right ideals of an order `\mathcal O` in a totally
    definite quaternion algebra.

    INPUT:

    - ``O`` -- a maximal order, or an Eichler order made by
      :meth:`~hilbert_modular_forms.quaternion.QuaternionOrderNF.eichler_order`
    - ``avoid`` -- a nonzero ideal of `\ZZ_F`; the norms of the
      representatives are coprime to it

    The usual way to get the classes is ``O.right_ideal_classes()``.

    ALGORITHM:

    Start with the class of `\mathcal O` itself, and look at the
    `P`-neighbours of each class found, for a few primes `P`: the smallest
    prime coprime to ``avoid`` and to the discriminant of `\mathcal O`, and
    primes whose classes generate the narrow class group of `F`
    (:meth:`~hilbert_modular_forms.field.TotallyRealFieldData.narrow_class_primes`).
    By strong approximation these neighbours reach every class. Each
    neighbour is compared with the classes found so far: first by the narrow
    class of its norm and by the theta series of its left order, then by the
    equivalence test of [KV2010]_. The search stops when
    `\sum_i 1/\#\Gamma_i` equals Eichler's mass formula.

    EXAMPLES:

    Over `\QQ(\sqrt 5)`, the Eichler orders of level `\mathfrak N` have the
    class numbers of [KV2010]_, Tables 8.2 and 8.3: one class for the norms
    4, 5, 9 and 11, and two classes for the norms 31 and 36::

        sage: from hilbert_modular_forms import maximal_order
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
        sage: for N in [2, 2*w - 1, 3, 3*w - 1, 5*w - 3, 6]:
        ....:     C = O.eichler_order(N).right_ideal_classes()
        ....:     print(F.ideal(N).norm(), C.cardinality())
        4 1
        5 1
        9 1
        11 1
        31 2
        36 2

    Over `\QQ`, as a field of degree 1, the results agree with Sage's Brandt
    modules. The unit groups of the classes have the orders that Sage calls
    monodromy weights::

        sage: Q = NumberField(x - 1, 'a')
        sage: for p, M in [(11, 1), (23, 1), (2, 7), (5, 13)]:
        ....:     B = QuaternionAlgebra(Q, *QuaternionAlgebra(p).invariants())
        ....:     C = maximal_order(B).eichler_order(M).right_ideal_classes()
        ....:     ours = sorted(G.order() for G in C.unit_groups())
        ....:     print(p, M, ours, ours == sorted(BrandtModule(p, M).monodromy_weights()))
        11 1 [2, 3] True
        23 1 [1, 2, 3] True
        2 7 [3, 3] True
        5 13 [1, 1, 1, 1, 3, 3] True

    TESTS:

    All the class numbers of Eichler orders over `\QQ(\sqrt 5)` in the test
    data ([KV2010]_, every norm up to 99 with class number 1 or 2)::

        sage: from hilbert_modular_forms.tests.known_values import EICHLER_CLASS_NUMBERS_QSQRT5
        sage: ideals = F.ideals_of_bdd_norm(99)
        sage: all(O.eichler_order(ideals[n][0]).right_ideal_classes().cardinality() == h
        ....:     for n, h in EICHLER_CLASS_NUMBERS_QSQRT5.items())
        True

    The orbits of the unit group `A_5` of the icosian ring on
    `\mathbb P^1(\ZZ_F/\mathfrak N)`, from the test data. Since the icosian
    ring has one class, the classes of the Eichler order of level
    `\mathfrak N` match these orbits, and their unit groups are the
    stabilizers of the points::

        sage: from hilbert_modular_forms.tests.known_values import ORBITS
        sage: for o in ORBITS:
        ....:     E = O.eichler_order(F.ideal([F(g) for g in o.level]))
        ....:     orders = sorted(G.order() for G in E.right_ideal_classes().unit_groups())
        ....:     print(o.level, orders, orders == sorted(o.unit_group_order // s for s in o.orbit_sizes))
        ('5*w - 3',) [3, 5] True
        ('3*w + 7',) [2, 3, 5] True

    The maximal orders in the test data::

        sage: from hilbert_modular_forms import definite_quaternion_algebra
        sage: from hilbert_modular_forms.tests.known_values import FIELDS, MAXIMAL_ORDERS
        sage: for m in MAXIMAL_ORDERS:
        ....:     f = FIELDS[m.field]
        ....:     L = NumberField(QQ['x'](f.polynomial), f.generator)
        ....:     C = maximal_order(definite_quaternion_algebra(L)).right_ideal_classes()
        ....:     orders = sorted(G.order() for G in C.unit_groups())
        ....:     print(m.field, C.cardinality() == m.class_number,
        ....:           m.unit_group_orders is None or orders == sorted(m.unit_group_orders),
        ....:           m.mass is None or C.mass() == QQ(m.mass))
        Q(sqrt5) True True True
        Q(sqrt10) True True True
        Q(sqrt85) True True True

    The orders of odd degree in the test data: over the real subfield of
    `\QQ(\zeta_7)`, the algebra ramified at the prime above 7 has one class,
    with the dihedral group of order 14 as unit group::

        sage: from hilbert_modular_forms import definite_quaternion_algebra
        sage: K.<b> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: O7 = maximal_order(definite_quaternion_algebra(K, K.primes_above(7)))
        sage: C = O7.right_ideal_classes()
        sage: C.cardinality(), C.unit_groups()[0].as_permutation_group().structure_description()
        (1, 'D7')

    An order that is not known to be an Eichler order::

        sage: from hilbert_modular_forms import QuaternionOrderNF
        sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
        sage: QuaternionOrderNF(B, [1, i, j, k]).right_ideal_classes()
        Traceback (most recent call last):
        ...
        ValueError: the order must be maximal, or an Eichler order made by eichler_order()
    """
    def __init__(self, O, avoid):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: TestSuite(C).run(skip='_test_pickling')
        """
        O._check_definite()
        level = O.eichler_level()
        if level is None:
            raise ValueError("the order must be maximal, or an Eichler order "
                             "made by eichler_order()")
        C = O._coordinates
        F = C.field
        K = C.field_data
        self._order = O
        self._field_data = K
        self._mass_target = K.eichler_mass(O.algebra().discriminant(), level)
        avoid = F.ideal(avoid) * O.discriminant()
        self._primes = self._neighbour_primes(avoid)
        self._representatives = []
        self._norm_classes = []
        self._left_orders = []
        self._unit_groups = []
        self._invariants = []
        self._search()

    def _neighbour_primes(self, avoid):
        r"""
        Return the primes used for the neighbours: the smallest prime coprime
        to ``avoid``, and primes coprime to ``avoid`` whose classes generate
        the narrow class group.

        EXAMPLES:

        `\QQ(\sqrt{10})` has narrow class number 2, and the prime above 2
        generates its narrow class group::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C._neighbour_primes(F.ideal(1))
            [Fractional ideal (2, a)]
            sage: C._neighbour_primes(F.ideal(2))
            [Fractional ideal (3, a + 1)]
        """
        K = self._field_data
        F = K.field()
        bound = 100
        while True:
            candidates = [P for P in F.primes_of_bounded_norm(bound)
                          if avoid.valuation(P) == 0]
            if candidates:
                break
            bound *= 2
        first = min(candidates, key=lambda P: P.norm())
        primes = [first]
        for P in K.narrow_class_primes(avoid):
            if P != first:
                primes.append(P)
        return primes

    def _invariant(self, left_order):
        r"""
        Return an invariant of the class of an ideal with the given left
        order: the start of the theta series of the left order.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: O.right_ideal_classes()._invariant(O)
            (1, 0, 120, 240)
        """
        n = self._field_data.degree()
        return tuple(left_order.theta_series(n + 1).list())

    def _add(self, J):
        r"""
        Add the class of the right ideal ``J`` to the classes found.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C._unit_groups[0].order()
            60
        """
        left_order = J.left_order()
        self._representatives.append(J)
        self._norm_classes.append(self._field_data.narrow_class_log(J.norm()))
        self._left_orders.append(left_order)
        self._unit_groups.append(left_order.unit_group())
        self._invariants.append(None)

    def _find(self, J):
        r"""
        Return ``(i, alpha)`` with ``J == alpha * I_i`` for a class found so
        far, or ``None``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: C = O.right_ideal_classes()
            sage: i0, alpha = C._find(O.right_ideal([2, 1 + i]))
            sage: i0, alpha * C[0] == O.right_ideal([2, 1 + i])
            (0, True)
        """
        norm_class = self._field_data.narrow_class_log(J.norm())
        candidates = [m for m, c in enumerate(self._norm_classes) if c == norm_class]
        if len(candidates) > 1:
            invariant = self._invariant(J.left_order())
            for m in candidates:
                if self._invariants[m] is None:
                    self._invariants[m] = self._invariant(self._left_orders[m])
            candidates = [m for m in candidates if self._invariants[m] == invariant]
        for m in candidates:
            alpha = self._representatives[m].is_equivalent(J)
            if alpha is not None:
                return m, alpha
        return None

    def _search(self):
        r"""
        Find the classes, by a breadth-first search through neighbours.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C.primes()
            [Fractional ideal (2, a)]
            sage: all(ZZ(I.norm().norm()).is_power_of(2) for I in C)
            True
        """
        self._add(self._order.unit_ideal())
        target = self._mass_target
        mass = QQ(1) / self._unit_groups[0].order()
        queue = deque([0])
        while mass < target:
            if not queue:
                raise RuntimeError(f"the neighbours give only the mass {mass} "
                                   f"of the mass {target}")
            I = self._representatives[queue.popleft()]
            for P in self._primes:
                for J in I.neighbours(P):
                    if self._find(J) is None:
                        self._add(J)
                        mass += QQ(1) / self._unit_groups[-1].order()
                        queue.append(len(self._representatives) - 1)
                        if mass >= target:
                            break
                if mass >= target:
                    break
        if mass != target:
            raise RuntimeError(f"the classes found have mass {mass}, more "
                               f"than the mass {target}")

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            The 1 class of right ideals of an order in Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
        """
        h = self.cardinality()
        word = "class" if h == 1 else "classes"
        return (f"The {h} {word} of right ideals of an order in "
                f"{self._order.algebra()}")

    def quaternion_order(self):
        r"""
        Return the order `\mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.right_ideal_classes().quaternion_order() is O
            True
        """
        return self._order

    def primes(self):
        r"""
        Return the primes whose neighbours were used to find the classes.

        The norms of the representatives are products of these primes.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.right_ideal_classes().primes()
            [Fractional ideal (2)]
            sage: O.right_ideal_classes(avoid=2).primes()
            [Fractional ideal (3)]
        """
        return list(self._primes)

    def representatives(self):
        r"""
        Return the representatives `I_1, \ldots, I_h` of the classes.

        The first one is the order itself, as a right ideal.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -23))
            sage: R = O.right_ideal_classes().representatives()
            sage: len(R), R[0] == O
            (3, True)
            sage: [I.norm() for I in R]
            [Fractional ideal (1), Fractional ideal (2), Fractional ideal (4)]
        """
        return tuple(self._representatives)

    def cardinality(self):
        r"""
        Return the number of classes.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -23))
            sage: O.right_ideal_classes().cardinality()
            3
        """
        return len(self._representatives)

    def __len__(self):
        r"""
        Return the number of classes.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -23))
            sage: len(O.right_ideal_classes())
            3
        """
        return len(self._representatives)

    def __iter__(self):
        r"""
        Iterate over the representatives.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: [I.norm() for I in O.right_ideal_classes()]
            [Fractional ideal (1), Fractional ideal (2)]
        """
        return iter(self._representatives)

    def __getitem__(self, m):
        r"""
        Return the ``m``-th representative.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.right_ideal_classes()[1].norm()
            Fractional ideal (2)
        """
        return self._representatives[m]

    def left_orders(self):
        r"""
        Return the left orders `\mathcal O_i` of the representatives.

        EXAMPLES:

        Over `\QQ` with the algebra ramified at 11, the two left orders are
        the two types of maximal orders; their theta series differ::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: [P.theta_series(3) for P in O.right_ideal_classes().left_orders()]
            [1 + 4*q + 4*q^2 + 8*q^3 + O(q^4), 1 + 6*q + 6*q^3 + O(q^4)]

        Sage's Brandt module gives the same two theta series::

            sage: [J.left_order().unit_ideal().theta_series(4) for J in BrandtModule(11).right_ideals()]
            [1 + 4*q + 4*q^2 + 8*q^3 + O(q^4), 1 + 6*q + 6*q^3 + O(q^4)]
        """
        return tuple(self._left_orders)

    def unit_groups(self):
        r"""
        Return the unit groups `\Gamma_i = \mathcal O_i^\times / \ZZ_F^\times`
        of the left orders.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: [G.order() for G in O.right_ideal_classes().unit_groups()]
            [2, 3]
        """
        return tuple(self._unit_groups)

    def mass(self):
        r"""
        Return the mass `\sum_i 1/\#\Gamma_i` of the classes.

        It equals the mass given by Eichler's mass formula
        (:meth:`~hilbert_modular_forms.field.TotallyRealFieldData.eichler_mass`).

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 21)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C.cardinality(), C.mass()
            (8, 3)
        """
        return sum(QQ(1) / G.order() for G in self._unit_groups)

    def find(self, J):
        r"""
        Return the class of the right ideal ``J``: a pair ``(i, alpha)``
        with `J = \alpha I_i`.

        INPUT:

        - ``J`` -- a right ideal of the order (its right order must be the
          order)

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: O = maximal_order(B)
            sage: C = O.right_ideal_classes()
            sage: J = O.right_ideal([3, 1 + a + i + j])
            sage: m, alpha = C.find(J)
            sage: alpha * C[m] == J
            True
            sage: C.find(O.right_ideal([5, 1 + 2*i + j]))[0] == 0
            True

        TESTS::

            sage: C.find(O.left_ideal([3, 1 + a + i + j]))
            Traceback (most recent call last):
            ...
            ValueError: the ideal is not a right ideal of the order
        """
        if J.right_order() != self._order:
            raise ValueError("the ideal is not a right ideal of the order")
        result = self._find(J)
        if result is None:
            raise RuntimeError("the class of the ideal was not found")
        return result

    def central_operator(self, a):
        r"""
        Return the permutation of the classes given by `I \mapsto
        \mathfrak a I`, for a fractional ideal `\mathfrak a` of `F`.

        OUTPUT:

        A tuple whose entry `i` is the position of the class of
        `\mathfrak a I_i`.

        EXAMPLES:

        Over `\QQ(\sqrt{85})` the prime `(3, w)` above 3 is not principal.
        It swaps two pairs of the 8 classes and fixes the other 4. Its square
        is principal, so it fixes every class. On the functions on these
        classes, the permutation is the action of the center, which
        [DD2008]_ uses to separate the forms with trivial central
        character::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 21)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: P = F.ideal(3, w)
            sage: P.is_principal()
            False
            sage: sigma = C.central_operator(P)
            sage: sorted(sigma) == list(range(8))
            True
            sage: [m for m in range(8) if sigma[m] == m].__len__()
            4
            sage: all(sigma[sigma[m]] == m for m in range(8))
            True
            sage: C.central_operator(P^2)
            (0, 1, 2, 3, 4, 5, 6, 7)

        Over `\QQ(\sqrt{10})` the prime `(2, a)` above 2 is not principal
        either, but it fixes every class: the two-sided ideal
        `(2, a)\mathcal O` is principal, generated by an element of reduced
        norm 2::

            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C.central_operator(F.ideal(2, a))
            (0, 1, 2, 3)
        """
        F = self._field_data.field()
        a = F.ideal(a)
        return tuple(self.find(I * a)[0] for I in self._representatives)
