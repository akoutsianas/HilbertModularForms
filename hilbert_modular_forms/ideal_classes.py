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

from sage.libs.pari import pari
from sage.matrix.constructor import matrix
from sage.misc.misc_c import prod
from sage.modules.free_module_element import vector
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject

from hilbert_modular_forms.enumeration import vectors_with_values


# The search of RightIdealClasses._neighbours_by_lines, for one pair of
# classes (i, j) and one prime P with residue field of order q = p^f. Psi is
# the d x 4f matrix over F_p whose row k holds the four entries of s(y_k) mod
# P, for the Z-basis y_k of I_i I_j^{-1} and a splitting s at P; Mg[r] is the
# matrix of multiplication by g^(r-1) on F_P = F_p^f. The point m < q is the
# line (1 : t), with t = sum of the base p digits of m times g^r, and m = q is
# the line (0 : 1). For each point the elements y with im(s(y)) in the line
# form a lattice U of index q^2; the elements of reduced norm nu*eta are its
# vectors of value bounds[e] for the Gram matrix G[e], and there are no
# shorter vectors. The output holds, for each point, such a vector in the
# coordinates of I_i I_j^{-1}, or 0 when there is none.
_LINE_SEARCH_GP = r"""
(Psi, p, f, Mg, points, G, bounds) ->
my(d = matsize(Psi)[1], q = p^f, P11 = Psi[, 1..f], P12 = Psi[, f+1..2*f],
   P21 = Psi[, 2*f+1..3*f], P22 = Psi[, 3*f+1..4*f], result = vector(#points));
for (s = 1, #points,
  my(m = points[s], W, K, U, T);
  if (m == q,
    W = matconcat([P11, P12]),
    T = sum(r = 1, f, ((m \ p^(r - 1)) % p) * Mg[r]);
    W = matconcat([P11 * T - P21, P12 * T - P22]));
  K = matkermod(W~, p);
  if (matsize(K)[2] != d - 2 * f,
    error("the conditions of a line are not independent"));
  U = mathnfmodid(K, p);
  for (e = 1, #G,
    my(A = U~ * G[e] * U, v = qfminim(A, bounds[e], , 1));
    if (#v,
      if (v[2]~ * A * v[2] != bounds[e], error("a vector of the wrong length"));
      result[s] = U * v[2];
      break)));
result
"""

_LINE_SEARCH = []


def _line_search():
    r"""
    Return the GP function that searches the lattices of the lines, compiled
    once.

    EXAMPLES::

        sage: from hilbert_modular_forms.ideal_classes import _line_search
        sage: _line_search() is _line_search()
        True
    """
    if not _LINE_SEARCH:
        _LINE_SEARCH.append(pari(_LINE_SEARCH_GP))
    return _LINE_SEARCH[0]


def _residue_coordinates(k, c):
    r"""
    Return the coordinates of the residue of ``c`` in the finite field ``k``,
    in the basis `1, g, \ldots, g^{f-1}` of powers of its generator `g`.

    EXAMPLES::

        sage: from hilbert_modular_forms.ideal_classes import _residue_coordinates
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: k = F.residue_field(F.ideal(2))
        sage: _residue_coordinates(k, w), _residue_coordinates(k, 3)
        ([0, 1], [1, 0])
    """
    f = k.degree()
    x = k(c)
    if f == 1:
        return [ZZ(x)]
    coefficients = [ZZ(a) for a in x.polynomial().list()]
    return coefficients + [0] * (f - len(coefficients))



class RightIdealClasses(SageObject):
    r"""
    The classes of right ideals of an order `\mathcal O` in a totally
    definite quaternion algebra.

    INPUT:

    - ``O`` -- a maximal order, or an Eichler order made by
      :meth:`~hilbert_modular_forms.quaternion.QuaternionOrderNF.eichler_order`
    - ``avoid`` -- a nonzero ideal of `\ZZ_F`; the norms of the
      representatives are coprime to it

    - ``representatives`` -- (default: ``None``) a list of right ideals of
      `\mathcal O`, one in each class, as saved by
      :func:`~hilbert_modular_forms.storage.save_ideal_classes`; then they
      are used instead of a search, after a check that their masses add up
      to Eichler's mass formula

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
    def __init__(self, O, avoid, representatives=None):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: TestSuite(C).run(skip='_test_pickling')

        Given representatives must have the right mass. Over `\QQ(\sqrt{10})`
        there are 4 classes, so 3 of them are not enough::

            sage: from hilbert_modular_forms.ideal_classes import RightIdealClasses
            sage: F.<a> = NumberField(x^2 - 10)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: C = O.right_ideal_classes()
            sage: RightIdealClasses(O, 1, list(C)).cardinality()
            4
            sage: RightIdealClasses(O, 1, list(C)[:3])
            Traceback (most recent call last):
            ...
            ValueError: the representatives do not have the mass of the order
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
        if representatives is None:
            self._search()
            return
        for J in representatives:
            self._add(J)
        if self.mass() != self._mass_target:
            raise ValueError("the representatives do not have the mass of the order")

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
        order: the start of the theta series of the left order, up to the
        length of :meth:`_theta_length`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: O.right_ideal_classes()._invariant(O)
            (1, 0, 120, 240)
        """
        return tuple(left_order.theta_series(self._theta_length()).list())

    def _theta_length(self):
        r"""
        Return the length of the theta series in :meth:`_invariant`: the
        least `m \geq n + 1` such that the order has about 64 elements with
        `\mathrm{Tr}(\mathrm{nrd}(x)) \leq m`.

        By the geometry of numbers there are about
        `V_{4n} m^{2n} / \sqrt D` such elements, where `V_{4n}` is the volume
        of the unit ball in dimension `4n` and `D` is the determinant of the
        form `\mathrm{Tr}(\mathrm{nrd}(x))` on the order. A theta series
        with fewer terms is often the same for orders that are not
        conjugate, and then :meth:`_find` has to compare the ideal with many
        classes.

        EXAMPLES:

        For the maximal order over `\QQ(\sqrt 5)` the length is
        `n + 1 = 3`. For an Eichler order of level of norm `31 \cdot 61` the
        determinant is `1891^2` times larger, and the length is 15; the
        theta series of length 3 would be the same for 32 of its 36
        classes::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: O.right_ideal_classes()._theta_length()
            3
            sage: N = F.primes_above(31)[0] * F.primes_above(61)[0]
            sage: O.eichler_order(N).right_ideal_classes()._theta_length()   # long time
            15
        """
        if '_theta_bound' not in self.__dict__:
            from sage.functions.other import factorial
            from sage.rings.real_mpfr import RR
            from sage.symbolic.constants import pi
            n = self._field_data.degree()
            O = self._order
            D = RR(O._gram_matrix(O._check_nu(1)).det())
            ball = RR(pi) ** (2 * n) / factorial(2 * n)
            m = n + 1
            while ball * RR(m) ** (2 * n) / D.sqrt() < 64:
                m += 1
            self._theta_bound = m
        return self._theta_bound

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

    def hecke_data(self, P, algorithm=None):
        r"""
        Return the `P`-neighbours of the representatives, as elements of
        `B`: for each class `i`, the pairs `(j, \alpha)` such that
        `\alpha I_j` is a `P`-neighbour of `I_i`.

        This is all the definite method needs for the Hecke operator `T_P`,
        at every level coprime to `P`. It is computed once for each prime.

        The `P`-neighbours of `I_i` are the right ideals `J \subset I_i`
        with `\mathrm{nrd}(J) = P\,\mathrm{nrd}(I_i)`. When `B` is split at
        `P` there are `N(P) + 1` of them. When `B` ramifies at `P`, there is
        only one: `I_i \mathfrak P`, where `\mathfrak P` is the two-sided
        ideal of `\mathcal O` of reduced norm `P`, because `\mathcal O_P` is
        the maximal order of a division algebra.

        INPUT:

        - ``P`` -- a prime ideal of `\ZZ_F` that does not divide the level
          of the order (for an Eichler order)

        - ``algorithm`` -- (default: ``None``) ``'lines'``, ``'vectors'``,
          or ``None`` to use ``'lines'`` where it applies (see below)

        OUTPUT:

        A tuple whose entry `i` is a tuple of pairs `(j, \alpha)`, one for
        each `P`-neighbour `J` of `I_i`, with `J = \alpha I_j`.

        ALGORITHM:

        A right ideal `\alpha I_j` is a `P`-neighbour of `I_i` exactly when
        `\alpha \in I_i I_j^{-1}` and `\mathrm{nrd}(\alpha)` generates
        `P\,\mathrm{nrd}(I_i)/\mathrm{nrd}(I_j)`, and `\alpha` is unique up
        to right multiplication by `\mathcal O_j^\times`. As in
        :meth:`~hilbert_modular_forms.quaternion.QuaternionIdealNF.is_equivalent`,
        these `\alpha` are the shortest vectors of `I_i I_j^{-1}` for the
        form `\mathrm{Tr}(\mathrm{nrd}(x)/\nu)`, where `\nu` is a totally
        positive generator of this ideal. There are two ways to find them:

        - ``'vectors'`` (:meth:`_neighbour_vectors`): find all of them at
          once in `I_i I_j^{-1}`, and keep one of each coset
          `\alpha\,\mathcal O_j^\times`. The search goes through about
          `N(P)^2` vectors, so it is slow when `N(P)` is large, but it works
          at every prime.

        - ``'lines'`` (:meth:`_neighbours_by_lines`): find them one
          neighbour at a time. When `I_i` and `I_j` are trivial at `P`, the
          neighbours of `I_i` correspond to the lines `\ell` in
          `(\ZZ_F/P)^2`: under a splitting `s` of `\mathcal O` at `P`, the
          neighbour of `\ell` is `J_\ell = \{x \in I_i : s(x) \bmod P
          \text{ has image in } \ell\}`. The `\alpha` with
          `\alpha I_j = J_\ell` lie in the lattice of the
          `y \in I_i I_j^{-1}` with `s(y) \bmod P` of image in `\ell`, of
          index `N(P)^2`, and they are its shortest vectors; when `J_\ell` is
          not equivalent to `I_j`, this lattice has no vector that short. So
          each neighbour costs a small search, and the work grows like
          `N(P)`. This applies when `B` is split at `P` and the norms of all
          the representatives are prime to the prime number below `P`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` there is a single class, so all 5 neighbours
        at the prime `(2)` come back to it, through elements of reduced
        norm 2::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: C = O.right_ideal_classes()
            sage: data = C.hecke_data(F.ideal(2))
            sage: len(data), len(data[0])
            (1, 5)
            sage: all(j == 0 and alpha.reduced_norm() == 2 for j, alpha in data[0])
            True

        The ideals `\alpha I_j` are the neighbours that
        :meth:`~hilbert_modular_forms.quaternion.QuaternionIdealNF.neighbours`
        finds. Over `\QQ(\sqrt{10})`, at a prime above 3::

            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: P = F.ideal(3, a + 1)
            sage: data = C.hecke_data(P)
            sage: all(set(alpha * C[j] for j, alpha in data[i]) == set(C[i].neighbours(P))
            ....:     for i in range(4))
            True

        The norms of the representatives are prime to 3, so both algorithms
        apply at `P`, and they find the same neighbours::

            sage: [I.norm() for I in C]
            [Fractional ideal (1),
             Fractional ideal (2, a),
             Fractional ideal (2, a),
             Fractional ideal (2)]
            sage: lines, vectors = C.hecke_data(P, 'lines'), C.hecke_data(P, 'vectors')
            sage: all(set(alpha * C[j] for j, alpha in lines[i])
            ....:     == set(alpha * C[j] for j, alpha in vectors[i]) for i in range(4))
            True

        With ``'lines'`` large primes are fast. Over `\QQ(\sqrt 5)`, at a
        prime of norm 401::

            sage: K.<w> = NumberField(x^2 - x - 1)
            sage: C5 = maximal_order(QuaternionAlgebra(K, -1, -1)).right_ideal_classes()
            sage: data = C5.hecke_data(K.primes_above(401)[0])
            sage: len(data[0]), all(alpha.reduced_norm().norm() == 401 for _, alpha in data[0])
            (402, True)

        Over `\QQ`, as a field of degree 1, with `B` ramified at 37, each of
        the three classes has a single neighbour at 37::

            sage: Q = NumberField(x - 1, 'b')
            sage: B = QuaternionAlgebra(Q, *QuaternionAlgebra(37).invariants())
            sage: C37 = maximal_order(B).right_ideal_classes()
            sage: [len(pairs) for pairs in C37.hecke_data(37)]
            [1, 1, 1]

        TESTS::

            sage: C.hecke_data(F.ideal(3))
            Traceback (most recent call last):
            ...
            ValueError: Fractional ideal (3) is not a prime ideal
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: O.eichler_order(F.ideal(3, a + 1)).right_ideal_classes().hecke_data(F.ideal(3, a + 1))
            Traceback (most recent call last):
            ...
            ValueError: the prime must not divide the level of the order

        The algorithm ``'lines'`` does not apply at the prime above 2 here,
        because the representatives have norms `(2)` and `(2, a)`::

            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: C.hecke_data(F.ideal(2, a), 'lines')
            Traceback (most recent call last):
            ...
            ValueError: the algorithm 'lines' does not apply at this prime
            sage: C.hecke_data(F.ideal(3, a + 1), 'fast')
            Traceback (most recent call last):
            ...
            ValueError: the algorithm must be 'lines' or 'vectors'
        """
        vectors = self._hecke_vectors(P, algorithm)
        P = self._field_data.field().ideal(P)
        data = self.__dict__.setdefault('_hecke_data', {})
        if algorithm is None and P in data:
            return data[P]
        C = self._order._coordinates
        result = tuple(tuple((j, C.element(v)) for j, v in pairs) for pairs in vectors)
        if algorithm is None:
            data[P] = result
        return result

    def _hecke_vectors(self, P, algorithm=None):
        r"""
        Return the data of :meth:`hecke_data`, with each element `\alpha`
        given by its coordinate vector in `B` (see
        :class:`~hilbert_modular_forms.quaternion._Coordinates`).

        The Hecke matrices need only these vectors, and turning them into
        elements of `B` takes time. They are computed once for each prime,
        unless ``algorithm`` is given.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: C = O.right_ideal_classes()
            sage: j, v = C._hecke_vectors(F.ideal(2))[0][0]
            sage: len(v), O._coordinates.element(v).reduced_norm()
            (8, 2)
            sage: O._coordinates.element(v) == C.hecke_data(F.ideal(2))[0][0][1]
            True
        """
        F = self._field_data.field()
        P = F.ideal(P)
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
        if not P.is_coprime(self._order.eichler_level()):
            raise ValueError("the prime must not divide the level of the order")
        if algorithm not in (None, 'lines', 'vectors'):
            raise ValueError("the algorithm must be 'lines' or 'vectors'")
        if algorithm == 'lines' and not self._lines_apply(P):
            raise ValueError("the algorithm 'lines' does not apply at this prime")
        data = self.__dict__.setdefault('_hecke_vector_data', {})
        if algorithm is None and P in data:
            return data[P]
        if algorithm is None:
            if self._lines_apply(P) and self._lines_are_faster(P):
                algorithm = 'lines'
            else:
                algorithm = 'vectors'
            default = True
        else:
            default = False
        if algorithm == 'vectors':
            result = self._neighbours_by_vectors(P)
        else:
            result = self._neighbours_by_lines(P)
        if default:
            data[P] = result
        return result

    def _lines_apply(self, P):
        r"""
        Return whether the algorithm ``'lines'`` of :meth:`hecke_data`
        applies at the prime `P`: when `B` is split at `P` and the norms of
        the representatives are prime to the prime number below `P`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: [C._lines_apply(P) for P in [F.ideal(2, a), F.ideal(3, a + 1), F.ideal(7)]]
            [False, True, True]
        """
        if not P.is_coprime(self._order.algebra().discriminant()):
            return False
        if '_norm_product' not in self.__dict__:
            self._norm_product = prod(ZZ(I.norm().norm()) for I in self._representatives)
        return self._norm_product % ZZ(P.smallest_integer()) != 0

    def _expected_neighbours(self, P):
        r"""
        Return the number of `P`-neighbours of each class: `N(P) + 1`, or 1
        when `B` ramifies at `P`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: B = QuaternionAlgebra(Q, *QuaternionAlgebra(37).invariants())
            sage: C = maximal_order(B).right_ideal_classes()
            sage: C._expected_neighbours(Q.ideal(37)), C._expected_neighbours(Q.ideal(5))
            (1, 6)
        """
        if P.is_coprime(self._order.algebra().discriminant()):
            return P.norm() + 1
        return 1

    def _candidates(self, P):
        r"""
        Return, for each class `i`, the pairs `(j, \nu)` with `\nu` a
        totally positive generator of
        `P\,\mathrm{nrd}(I_i)/\mathrm{nrd}(I_j)`, for the classes `j`
        where there is one: these are the classes that can hold a
        `P`-neighbour of `I_i`.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` the narrow class group has order 2, and the
        neighbours of `I_i` at the prime `(7)` lie in the classes whose norm
        is in the same narrow class as the norm of `I_i`::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: [[j for j, nu in pairs] for pairs in C._candidates(F.ideal(7))]
            [[0, 3], [1, 2], [1, 2], [0, 3]]
        """
        K = self._field_data
        reps = self._representatives
        result = []
        for I in reps:
            pairs = []
            for j, J in enumerate(reps):
                nu = K.totally_positive_generator(P * I.norm() / J.norm())
                if nu is not None:
                    pairs.append((j, nu))
            result.append(pairs)
        return result

    def _cost_estimates(self, P):
        r"""
        Return estimates of the work of the two algorithms of
        :meth:`hecke_data` at `P`, in the same units.

        OUTPUT:

        A pair: the number of vectors that the algorithm ``'vectors'`` goes
        through, and 100 times the number of searches that the algorithm
        ``'lines'`` makes. Timings show that one search of ``'lines'`` costs
        about as much as going through 100 vectors with ``'vectors'``, in
        degrees 2 and 3.

        ALGORITHM:

        For each pair of classes `(i, j)` in :meth:`_candidates`, the
        algorithm ``'vectors'`` goes through the vectors of
        `L = I_i I_j^{-1}` with `\mathrm{Tr}(\mathrm{nrd}(x)/\nu) \le n`,
        one of each pair `\pm x`. By the geometry of numbers there are about
        `V_{4n} n^{2n} / \sqrt{D_L}` of them, where `V_{4n}` is the volume of
        the unit ball in dimension `4n` and `D_L` is the determinant of the
        form on `L`. This determinant is `D/N(P)^4`, where `D` is the
        determinant of the form `\mathrm{Tr}(\mathrm{nrd}(x))` on the order,
        so it is the same for all pairs.

        The algorithm ``'lines'`` makes, for each neighbour of `I_i`, one
        search for each class that it tries, in increasing order of the size
        `w_j` of their unit groups; it stops at the class of the neighbour.
        A neighbour lies in the class `j` with frequency about
        `w_j^{-1} / \sum_k w_k^{-1}`, where the sum runs over the candidates
        of `I_i`, so the expected number of searches follows.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` there is one class. At a prime of norm 11,
        ``'vectors'`` goes through about 2500 vectors, and ``'lines'`` makes
        12 searches, which cost about as much as 1200 vectors. The first
        number grows like `N(P)^2` and the second like `N(P)`, so at a prime
        of norm 401 ``'lines'`` is about 80 times cheaper::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: [round(e) for e in C._cost_estimates(F.primes_above(11)[0])]
            [2514, 1200]
            sage: [round(e) for e in C._cost_estimates(F.primes_above(401)[0])]
            [3341542, 40200]
        """
        from sage.functions.other import factorial
        from sage.rings.real_mpfr import RR
        from sage.symbolic.constants import pi
        n = self._order._coordinates.n
        q = P.norm()
        candidates = self._candidates(P)
        D = RR(self._pair(0, 0)['forms'][0].det())
        ball = RR(pi) ** (2 * n) / factorial(2 * n) * RR(n) ** (2 * n)
        vectors = ball * RR(q) ** 2 / (2 * D.sqrt()) * sum(len(c) for c in candidates)
        searches = 0
        for c in candidates:
            weights = sorted((QQ(1) / self._unit_groups[j].order() for j, _ in c),
                             reverse=True)
            searches += sum(k * w for k, w in enumerate(weights, 1)) / sum(weights)
        return vectors, RR(100 * (q + 1) * searches)

    def _lines_are_faster(self, P):
        r"""
        Return whether the algorithm ``'lines'`` of :meth:`hecke_data` is
        expected to be faster than ``'vectors'`` at `P` (see
        :meth:`_cost_estimates`).

        EXAMPLES:

        Over `\QQ(\sqrt 5)`, ``'lines'`` is faster from norm 9 on::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: [(P.norm(), C._lines_are_faster(P)) for P in F.primes_of_bounded_norm(12)]
            [(4, False), (5, False), (9, True), (11, True), (11, True)]
        """
        vectors, lines = self._cost_estimates(P)
        return lines < vectors

    def _pair(self, i, j):
        r"""
        Return the data of the lattice `L = I_i I_j^{-1}` that
        :meth:`hecke_data` uses, computed once for each pair of classes.

        OUTPUT:

        A dictionary with the lattice ``'lattice'``, its basis matrix
        ``'basis'`` in the coordinates of `B`, the coordinates
        ``'order_coordinates'`` of this basis in the basis of the order, and
        the Gram matrices ``'forms'`` of the forms
        `x \mapsto \mathrm{Tr}(g^r \mathrm{nrd}(x))` on `L`, for
        `r = 0, \ldots, n - 1`, where `g` generates `F`. The form
        `\mathrm{Tr}(c\,\mathrm{nrd}(x))` is the sum of the
        ``'forms'`` with the coordinates of `c` in the power basis of `g`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: pair = C._pair(1, 2)
            sage: pair['lattice'] == C[1] * C[2].inverse()
            True
            sage: c = 3 - a/5
            sage: sum(t * A for t, A in zip(c.list(), pair['forms'])) == pair['lattice']._gram_matrix(1/c)
            True
        """
        cache = self.__dict__.setdefault('_pair_cache', {})
        if (i, j) in cache:
            return cache[i, j]
        O = self._order
        C = O._coordinates
        L = self._representatives[i] * self._representatives[j].inverse()
        H = L.basis_matrix()
        g = C.field.gen()
        forms = []
        for r in range(C.n):
            A = H * C.gram_matrix(g ** (-r)) * H.transpose()
            A.set_immutable()
            forms.append(A)
        result = {'lattice': L, 'basis': H,
                  'order_coordinates': H * O._inverse_basis_matrix(),
                  'forms': forms}
        cache[i, j] = result
        return result

    def _neighbours_by_vectors(self, P):
        r"""
        Return the data of :meth:`_hecke_vectors` at `P`, found with the
        algorithm ``'vectors'``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: [len(pairs) for pairs in C._neighbours_by_vectors(F.ideal(2))]
            [5]
        """
        expected = self._expected_neighbours(P)
        result = []
        for i, candidates in enumerate(self._candidates(P)):
            pairs = []
            for j, nu in candidates:
                pairs.extend((j, v) for v in self._neighbour_vectors(i, j, nu))
            if len(pairs) != expected:
                raise RuntimeError(f"found {len(pairs)} neighbours instead of "
                                   f"{expected}")
            result.append(tuple(pairs))
        return tuple(result)

    def _neighbours_by_lines(self, P):
        r"""
        Return the data of :meth:`_hecke_vectors` at `P`, found with the
        algorithm ``'lines'``.

        The prime `P` must be one where it applies (see
        :meth:`_lines_apply`).

        EXAMPLES:

        The two algorithms give the same Brandt matrix::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: P = F.ideal(7)
            sage: lines = C._neighbours_by_lines(P)
            sage: vectors = C._neighbours_by_vectors(P)
            sage: [sorted(j for j, _ in pairs) for pairs in lines] == [sorted(j for j, _ in pairs) for pairs in vectors]
            True
            sage: element = C.quaternion_order()._coordinates.element
            sage: all(F.ideal(element(v).reduced_norm()) * C[j].norm() == P * C[i].norm()
            ....:     for i, pairs in enumerate(lines) for j, v in pairs)
            True
        """
        K = self._field_data
        F = K.field()
        O = self._order
        C = O._coordinates
        n = C.n
        p = ZZ(P.smallest_integer())
        f = P.residue_class_degree()
        q = P.norm()
        k = F.residue_field(P)
        splitting = O.local_splitting(P)
        rows = []
        for y in O.basis():
            M = splitting(y)
            row = []
            for s in range(2):
                for t in range(2):
                    row.extend(_residue_coordinates(k, M[s, t]))
            rows.append(row)
        psi_order = matrix(GF(p), rows)
        g = k.gen()
        Mg = [pari(matrix(ZZ, [_residue_coordinates(k, g ** (m + r)) for m in range(f)]))
              for r in range(f)]
        Mg = pari(Mg)
        etas = K.totally_positive_units_mod_squares()
        search = _line_search()
        result = []
        for i, candidates in enumerate(self._candidates(P)):
            remaining = list(range(q + 1))
            pairs = []
            candidates.sort(key=lambda pair: self._unit_groups[pair[0]].order())
            for j, nu in candidates:
                if not remaining:
                    break
                pair = self._pair(i, j)
                psi = pair['order_coordinates'].change_ring(GF(p)) * psi_order
                forms, bounds = [], []
                for eta in etas:
                    c = (nu * eta) ** -1
                    G = sum(t * A for t, A in zip(c.list(), pair['forms']))
                    den = G.denominator()
                    forms.append(pari((den * G).change_ring(ZZ)))
                    bounds.append(n * den)
                found = search(pari(psi.change_ring(ZZ)), p, f, Mg, pari(remaining),
                               pari(forms), pari(bounds))
                left = []
                for m, v in zip(remaining, found):
                    if v.type() == 't_COL':
                        alpha = vector(QQ, [ZZ(c) for c in v]) * pair['basis']
                        alpha.set_immutable()
                        pairs.append((j, alpha))
                    else:
                        left.append(m)
                remaining = left
            if remaining:
                raise RuntimeError(f"no class was found for {len(remaining)} "
                                   f"neighbours")
            result.append(tuple(pairs))
        return tuple(result)

    def _unit_actions(self, j):
        r"""
        Return the right actions of the units of `\mathcal O_j` that
        :meth:`_neighbour_vectors` uses.

        OUTPUT:

        A list of triples `(e, k, R)`, one for each `u \in \Gamma_j` and each
        representative `\eta_e` of the totally positive units modulo squares.
        Here `\eta_e\,\mathrm{nrd}(u) = \eta_k s^2` with a unit `s`, and `R` is
        the matrix of right multiplication by `u/s` on the coordinates in
        `B`. It maps the elements of reduced norm `\nu\eta_e` to those of
        reduced norm `\nu\eta_k`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 3)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: actions = C._unit_actions(0)
            sage: len(actions), C._unit_groups[0].order()
            (48, 24)
            sage: sorted(set((e, k) for e, k, _ in actions))
            [(0, 0), (0, 1), (1, 0), (1, 1)]
        """
        cache = self.__dict__.setdefault('_unit_action_cache', {})
        if j in cache:
            return cache[j]
        K = self._field_data
        etas = K.totally_positive_units_mod_squares()
        products = K._totally_positive_unit_products()
        C = self._order._coordinates
        actions = []
        for u in self._unit_groups[j]:
            m = etas.index(u.reduced_norm())
            for e in range(len(etas)):
                k, s = products[e, m]
                actions.append((e, k, C.right_matrix(C.vector(u / s))))
        cache[j] = actions
        return actions

    def _neighbour_vectors(self, i, j, nu):
        r"""
        Return representatives of the elements `\alpha \in I_i I_j^{-1}`
        with `\mathrm{nrd}(\alpha) = \nu\eta`, for the totally positive units
        `\eta` modulo squares, up to right multiplication by
        `\mathcal O_j^\times`, as coordinate vectors in `B`.

        INPUT:

        - ``i``, ``j`` -- the numbers of two classes
        - ``nu`` -- a totally positive element of `F`

        ALGORITHM:

        The elements are found as coordinate vectors in the `\ZZ`-basis of
        `L = I_i I_j^{-1}`: they are the vectors with
        `\mathrm{Tr}(g^s \mathrm{nrd}(x)/(\nu\eta)) = \mathrm{Tr}(g^s)` for
        `s = 0, \ldots, n - 1`, where `g` generates `F`
        (:func:`~hilbert_modular_forms.enumeration.vectors_with_values`). The
        Gram matrices of these forms are sums of the forms of :meth:`_pair`.
        A unit `u \in \Gamma_j` maps `\alpha` with
        `\mathrm{nrd}(\alpha) = \nu\eta` to `\alpha u \varepsilon^{-1}`,
        where `\varepsilon \in \ZZ_F^\times` makes the reduced norm equal to
        `\nu\eta'` for a representative `\eta'`; on the coordinates this is
        an integer matrix. The orbits are followed on the coordinates.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
            sage: C = O.right_ideal_classes()
            sage: vectors = C._neighbour_vectors(0, 0, 3)
            sage: len(vectors), all(O._coordinates.element(v).reduced_norm() == 3 for v in vectors)
            (10, True)
        """
        pair = self._pair(i, j)
        C = self._order._coordinates
        n = C.n
        g = C.field.gen()
        traces = [(g ** s).trace() for s in range(n)]
        H = pair['basis']
        d = H.nrows()
        if 'actions' not in pair:
            H_inverse = pair['lattice']._inverse_basis_matrix()
            pair['actions'] = [(e, k, [[int(c) for c in row] for row in (H * R * H_inverse).rows()])
                               for e, k, R in self._unit_actions(j)]
        actions = pair['actions']
        etas = self._field_data.totally_positive_units_mod_squares()
        covered = set()
        chosen = []
        for e, eta in enumerate(etas):
            y = (nu * eta) ** -1
            grams = [sum(t * A for t, A in zip((g ** s * y).list(), pair['forms']))
                     for s in range(n)]
            for v in vectors_with_values(grams, traces):
                if (e, v) in covered:
                    continue
                chosen.append(v)
                for e1, e2, R in actions:
                    if e1 != e:
                        continue
                    image = [sum(v[k] * R[k][t] for k in range(d)) for t in range(d)]
                    if next(c for c in image if c) < 0:
                        image = [-c for c in image]
                    covered.add((e2, tuple(image)))
        if not chosen:
            return []
        result = (matrix(QQ, chosen) * H).rows()
        for v in result:
            v.set_immutable()
        return result

    def brandt_matrix(self, P):
        r"""
        Return the Brandt matrix of the prime ``P``: its entry `(i, j)` is
        the number of `P`-neighbours of `I_i` in the class of `I_j`.

        Each row adds up to `N(P) + 1`, or to 1 when `B` ramifies at `P`.
        On the functions on the classes, written as row vectors of values,
        the Hecke operator `T_P` acts by the transpose of this matrix. Sage's
        ``BrandtModule`` uses this matrix itself, for the action on formal
        sums of classes.

        INPUT:

        - ``P`` -- a prime ideal of `\ZZ_F` that does not divide the level
          of the order (for an Eichler order)

        EXAMPLES:

        Over `\QQ(\sqrt{10})` the prime `P = (2, \sqrt{10})` is not
        narrowly principal. The two functions that depend only on the narrow
        class of the reduced norm give the eigenvalues `N(P) + 1 = 3` and
        `-3`, and the factor `x^2 - 2` belongs to the two Hilbert cusp forms
        of level 1. The test data have the same characteristic polynomial::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: C = maximal_order(QuaternionAlgebra(F, -1, -1)).right_ideal_classes()
            sage: T = C.brandt_matrix(F.ideal(2, a))
            sage: [sum(row) for row in T]
            [3, 3, 3, 3]
            sage: T.charpoly().factor()
            (x - 3) * (x + 3) * (x^2 - 2)
            sage: from hilbert_modular_forms.tests.known_values import BRANDT_MATRICES
            sage: b = [b for b in BRANDT_MATRICES if b.field == 'Q(sqrt10)'][0]
            sage: T.charpoly() == matrix(QQ, b.matrix).charpoly()
            True

        At a prime above 3 the eigenvalues of the cusp forms are again
        `\pm\sqrt 2`::

            sage: C.brandt_matrix(F.ideal(3, a + 1)).charpoly().factor()
            (x - 4) * (x + 4) * (x^2 - 2)

        Over `\QQ`, as a field of degree 1, it has the characteristic
        polynomial of Sage's Brandt matrices::

            sage: Q = NumberField(x - 1, 'b')
            sage: for p, M, q in [(11, 1, 2), (23, 1, 3), (2, 7, 5), (5, 13, 3)]:
            ....:     B = QuaternionAlgebra(Q, *QuaternionAlgebra(p).invariants())
            ....:     C = maximal_order(B).eichler_order(M).right_ideal_classes()
            ....:     T = C.brandt_matrix(q)
            ....:     print(p, M, q, T.charpoly() == BrandtModule(p, M).hecke_matrix(q).charpoly())
            11 1 2 True
            23 1 3 True
            2 7 5 True
            5 13 3 True

        With `B` ramified at 37, the matrix at 37 swaps two classes and fixes
        the third. Its eigenvalues are 1 for the constant function, and `-1`
        and 1 for the elliptic curves ``37a`` and ``37b``, whose coefficients
        `a_{37}` are `-1` and 1::

            sage: B = QuaternionAlgebra(Q, *QuaternionAlgebra(37).invariants())
            sage: C = maximal_order(B).right_ideal_classes()
            sage: C.brandt_matrix(37).charpoly().factor()
            (x + 1) * (x - 1)^2
            sage: [EllipticCurve(label).ap(37) for label in ['37a', '37b']]
            [-1, 1]
        """
        h = self.cardinality()
        T = matrix(ZZ, h, h)
        for i, pairs in enumerate(self._hecke_vectors(P)):
            for j, _ in pairs:
                T[i, j] += 1
        T.set_immutable()
        return T
