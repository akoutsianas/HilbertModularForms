r"""
Unit groups of orders in totally definite quaternion algebras

Let `\mathcal O` be an order in a totally definite quaternion algebra over a
totally real field `F`. Its unit group modulo the units of `\ZZ_F`,

.. MATH::

    \Gamma = \mathcal O^\times / \ZZ_F^\times,

is a finite group. In the definite method for Hilbert modular forms, the
groups `\Gamma_i` of the left orders of the ideal classes act on
`\mathbb P^1(\ZZ_F/\mathfrak N)`, and the space of forms is built from their
orbits.

EXAMPLES:

The unit group of the icosian ring is the alternating group `A_5`::

    sage: from hilbert_modular_forms import maximal_order
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: G = maximal_order(QuaternionAlgebra(F, -1, -1)).unit_group(); G
    Unit group of order 60 of an order in Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, modulo the units of Z_F
    sage: G.as_permutation_group().structure_description()
    'A5'
"""

from sage.groups.perm_gps.permgroup import PermutationGroup
from sage.misc.cachefunc import cached_method
from sage.structure.sage_object import SageObject


def _projective_key(x):
    r"""
    Return a key that is the same for `x` and `cx`, for every nonzero `c`
    in the base field.

    The key is the tuple of coefficients of `x` divided by its first nonzero
    coefficient.

    EXAMPLES::

        sage: from hilbert_modular_forms.unit_group import _projective_key
        sage: B.<i,j,k> = QuaternionAlgebra(QQ, -1, -1)
        sage: _projective_key(3*i - 6*k)
        (0, 1, 0, -2)
        sage: _projective_key(3*i - 6*k) == _projective_key(-i + 2*k)
        True
    """
    coefficients = x.coefficient_tuple()
    for c in coefficients:
        if c:
            return tuple(t / c for t in coefficients)
    raise ValueError("0 is not a unit")


class QuaternionUnitGroup(SageObject):
    r"""
    The finite group `\mathcal O^\times / \ZZ_F^\times` of an order
    `\mathcal O` in a totally definite quaternion algebra.

    INPUT:

    - ``O`` -- an order in a totally definite quaternion algebra over a
      totally real field `F`

    The usual way to get this group is ``O.unit_group()``.

    ALGORITHM:

    A unit `u` of `\mathcal O` has a totally positive unit
    `\mathrm{nrd}(u)` as reduced norm. Dividing `u` by a unit of `\ZZ_F`
    changes `\mathrm{nrd}(u)` by a square, so each class of
    `\mathcal O^\times/\ZZ_F^\times` contains, up to sign, exactly one `u`
    with `\mathrm{nrd}(u) = \eta`, where `\eta` runs over representatives of
    the totally positive units modulo squares. These `u` are the elements of
    `\mathcal O` with `\mathrm{Tr}_{F/\QQ}(\mathrm{nrd}(u)/\eta) = n`, the
    smallest possible value, so they are found as short vectors.

    EXAMPLES:

    Over `\QQ(\sqrt 2)` the unit group is the symmetric group `S_4`, and over
    `\QQ` (a field of degree 1), for the algebra ramified at 11, it has
    order 2::

        sage: from hilbert_modular_forms import maximal_order
        sage: x = polygen(QQ, 'x')
        sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 2, 'a'), -1, -1))
        sage: O.unit_group().order()
        24
        sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)).unit_group()
        sage: G.list()
        (1, i)

    Over `\QQ(\sqrt 3)` there is a totally positive unit `2 + \sqrt 3` that
    is not a square, and half of the elements have reduced norm
    `2 + \sqrt 3`. The group can be the dihedral group of order 24, the
    symmetry group of the regular 12-gon, which GAP calls ``D12``: it has
    elements of order 12, which needs `\sqrt 3 \in F`. The algebra has two
    classes of right ideals, and the other one has the unit group `S_4`::

        sage: F.<a> = NumberField(x^2 - 3)
        sage: O = maximal_order(QuaternionAlgebra(F, -1, -1))
        sage: sorted(set(u.reduced_norm() for u in O.unit_group()))
        [1, a + 2]
        sage: C = O.right_ideal_classes()
        sage: sorted(G.as_permutation_group().group_id() for G in C.unit_groups())
        [[24, 6], [24, 12]]
        sage: [SymmetricGroup(4).group_id(), DihedralGroup(12).group_id()]
        [[24, 12], [24, 6]]

    TESTS::

        sage: G = O.unit_group()
        sage: TestSuite(G).run(skip='_test_pickling')
        sage: maximal_order(QuaternionAlgebra(F, -1, 3)).unit_group()
        Traceback (most recent call last):
        ...
        ValueError: the quaternion algebra must be totally definite
    """
    def __init__(self, O):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)).unit_group()
            sage: G.order()
            12
        """
        O._check_definite()
        C = O._coordinates
        n = C.n
        self._order = O
        one = O.algebra().one()
        elements = [one]
        index = {_projective_key(one): 0}
        for eta in C.field_data.totally_positive_units_mod_squares():
            for value, u in O.short_vectors(n, eta):
                if value != n:
                    continue
                key = _projective_key(u)
                if key not in index:
                    index[key] = len(elements)
                    elements.append(u)
        self._elements = tuple(elements)
        self._index = index

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)).unit_group()
            Unit group of order 2 of an order in Quaternion Algebra (-1, -11) with base ring Number Field in a with defining polynomial x - 1, modulo the units of Z_F
        """
        return (f"Unit group of order {self.order()} of an order in "
                f"{self._order.algebra()}, modulo the units of Z_F")

    def quaternion_order(self):
        r"""
        Return the order `\mathcal O` whose units ``self`` consists of.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11))
            sage: O.unit_group().quaternion_order() is O
            True
        """
        return self._order

    def order(self):
        r"""
        Return the number of elements of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -3)).unit_group().order()
            6
        """
        return len(self._elements)

    cardinality = order

    def __len__(self):
        r"""
        Return the number of elements of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: len(maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -3)).unit_group())
            6
        """
        return len(self._elements)

    def list(self):
        r"""
        Return a representative of each element of ``self``, starting with 1.

        Each representative is a unit `u` of the order whose reduced norm is
        one of the totally positive units of
        :meth:`~hilbert_modular_forms.field.TotallyRealFieldData.totally_positive_units_mod_squares`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -3)).unit_group()
            sage: G.list()[0], all(u.reduced_norm() == 1 for u in G.list())
            (1, True)
        """
        return self._elements

    def __iter__(self):
        r"""
        Iterate over the representatives of the elements of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)).unit_group()
            sage: list(G)
            [1, i]
        """
        return iter(self._elements)

    def __getitem__(self, m):
        r"""
        Return the ``m``-th representative.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)).unit_group()
            sage: G[1]
            i
        """
        return self._elements[m]

    def index(self, u):
        r"""
        Return the position in :meth:`list` of the class of the unit ``u``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: G = maximal_order(QuaternionAlgebra(F, -1, -1)).unit_group()
            sage: u = G[5] * G[7]
            sage: G[G.index(u)] in [u, -u]
            True
            sage: G.index(-w * u) == G.index(u)
            True
            sage: G.index(2 + G[1])
            Traceback (most recent call last):
            ...
            ValueError: the element is not a unit of the order
        """
        try:
            return self._index[_projective_key(u)]
        except KeyError:
            raise ValueError("the element is not a unit of the order")

    @cached_method
    def _generator_indices(self):
        r"""
        Return the positions of a few elements that generate ``self``.

        An element is taken, in the order of :meth:`list`, when it is not in
        the subgroup generated by the ones taken before.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)).unit_group()
            sage: H = PermutationGroup([G.permutation(G[m]) for m in G._generator_indices()])
            sage: H.order() == G.order()
            True
        """
        elements = self._elements
        generators = []
        subgroup = {0}
        for m in range(len(elements)):
            if m in subgroup:
                continue
            generators.append(m)
            queue = list(subgroup)
            while queue:
                h = queue.pop()
                for g in generators:
                    for product in (elements[g] * elements[h], elements[h] * elements[g]):
                        p = self.index(product)
                        if p not in subgroup:
                            subgroup.add(p)
                            queue.append(p)
            if len(subgroup) == len(elements):
                break
        return tuple(generators)

    def gens(self):
        r"""
        Return a few elements that generate ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: G = maximal_order(QuaternionAlgebra(F, -1, -1)).unit_group()
            sage: len(G.gens()) <= 3
            True
            sage: H = PermutationGroup([G.permutation(g) for g in G.gens()])
            sage: H.order()
            60
        """
        return tuple(self._elements[m] for m in self._generator_indices())

    def permutation(self, u):
        r"""
        Return the permutation of :meth:`list` given by left multiplication
        by the unit ``u``.

        OUTPUT:

        A list of the images of `1, 2, \ldots, m`, where `m` is the order of
        ``self`` and the element in position `r` of :meth:`list` is number
        `r + 1`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -11)).unit_group()
            sage: G.permutation(G[1])
            [2, 1]
        """
        return [self.index(u * x) + 1 for x in self._elements]

    @cached_method
    def as_permutation_group(self):
        r"""
        Return ``self`` as a permutation group, acting on itself by left
        multiplication.

        The element in position `r` of :meth:`list` is the point `r + 1`.

        EXAMPLES::

            sage: from hilbert_modular_forms import maximal_order
            sage: x = polygen(QQ, 'x')
            sage: G = maximal_order(QuaternionAlgebra(NumberField(x - 1, 'a'), -1, -1)).unit_group()
            sage: G.as_permutation_group().structure_description()
            'A4'
        """
        return PermutationGroup([self.permutation(g) for g in self.gens()],
                                domain=range(1, self.order() + 1))
