r"""
Quaternionic modular forms

Let `B` be a totally definite quaternion algebra over a totally real field
`F`, with discriminant `\mathfrak D`, let `\mathcal O` be a maximal order of
`B`, and let `\mathfrak N` be an ideal of `\ZZ_F` coprime to `\mathfrak D`.
The quaternionic modular forms of weight 2 and level `\mathfrak N` are the
functions on the finite set

.. MATH::

    X = B^\times \backslash \widehat B^\times /
    \widehat{\mathcal O}_0(\mathfrak N)^\times,

where `\mathcal O_0(\mathfrak N)` is an Eichler order of level `\mathfrak N`
in `\mathcal O`. By the Jacquet--Langlands correspondence, the Hecke
operators `T_\mathfrak n`, for `\mathfrak n` coprime to
`\mathfrak D\mathfrak N`, have on the cuspidal part the eigenvalues of the
Hilbert cusp forms of level `\mathfrak D\mathfrak N` that are new at the
primes of `\mathfrak D`. When `\mathfrak D = (1)`, which is possible exactly
when `F` has even degree, they give all of `S_2(\mathfrak N)`.

The set `X` is computed as in [DV2013]_, Section 4. Let `I_1, \ldots, I_h`
be integral representatives of the classes of right ideals of `\mathcal O`,
with norms coprime to `\mathfrak N`, and let `\Gamma_i =
\mathcal O_L(I_i)^\times/\ZZ_F^\times`. Then

.. MATH::

    X = \bigsqcup_{i=1}^h \Gamma_i \backslash \mathbb P^1(\ZZ_F/\mathfrak N),

where `\Gamma_i` acts through a splitting `\mathcal O/\mathfrak N\mathcal O
\cong M_2(\ZZ_F/\mathfrak N)`; the left order of `I_i` agrees with
`\mathcal O` at the primes dividing `\mathfrak N`, so the same splitting
serves for all `i`. If `\alpha I_j` is a `P`-neighbour of `I_i` (see
:meth:`~hilbert_modular_forms.ideal_classes.RightIdealClasses.hecke_data`),
then the point `(i, x)` has the neighbour `(j, \alpha^{-1} x)`, and

.. MATH::

    (T_P f)(i, x) = \sum_{(j, \alpha)} f(j, \alpha^{-1} x)

is a sum over the `N(P) + 1` neighbours.

A form is written as the row vector of its values at the points of `X`
returned by :meth:`~QuaternionicModularForms.points`, and the Hecke
matrices act on the right on these vectors. In weight 2 each column of
`T_P` adds up to `N(P) + 1`.

In a weight `k = (k_1, \ldots, k_n)` other than parallel weight 2, the
forms take values in the representation `W_k` of `B^\times`
(:class:`~hilbert_modular_forms.weight.WeightRepresentation`), and
`f(i, \gamma x) = f(i, x)\rho(\gamma)^{-1}` for `\gamma \in \Gamma_i`.
So a form is given by its values at one point `x` of each orbit, which lie
in the invariants `W_k^{\Gamma_x}` of the stabilizer, and the space is the
sum of these invariants ([Dem2005]_, Definition 3.2). The Hecke operators
become

.. MATH::

    (T_P f)(i, x) = \sum_{(j, \alpha)} f(j, \alpha^{-1} x)\,
    \rho(\bar\alpha).

Here `\rho(\bar\alpha)` is `\rho(\alpha)^{-1}` times the scalar
`N(\mathrm{nrd}\,\alpha)^{w-2}`, with `w = \max_i k_i`. This scalar makes
the eigenvalues those of the usual normalization of Hilbert modular forms,
with `|a_P| \leq 2 N(P)^{(w-1)/2}` and `T_{P^2} = T_P^2 - N(P)^{w-1}` when
`P` is principal. In parallel weight the matrices are rational; in other
weights they have entries in the field of
:meth:`~hilbert_modular_forms.weight.WeightRepresentation.base_ring`. There is
no Eisenstein part in these weights: all the forms are cuspidal.

EXAMPLES:

Over `\QQ(\sqrt 5)` at the level `(5w - 3)` of norm 31, the set `X` has two
points: the unit group `A_5` of the icosian ring has two orbits on the 32
points of `\mathbb P^1(\mathbf F_{31})`, with stabilizers of orders 5 and 3.
The matrix of `T_{(2)}` is Dembélé's matrix ([Dem2005]_, Example 3.4) up to
transposition and the order of the points. Its eigenvalues are 5, for the
constant function, and `-3`, the eigenvalue of the Hilbert cusp form of
level `(5w - 3)`::

    sage: from hilbert_modular_forms import QuaternionicModularForms, definite_quaternion_algebra
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: B = definite_quaternion_algebra(F)
    sage: M = QuaternionicModularForms(B, 5*w - 3); M
    Quaternionic modular forms of weight 2 and level Fractional ideal (5*w - 3) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 2
    sage: M.stabilizer_orders()
    (5, 3)
    sage: T = M.hecke_matrix(2); T
    [0 3]
    [5 2]
    sage: T.charpoly().factor()
    (x - 5) * (x + 3)
    sage: M.cuspidal_subspace().dimension()
    1

In weight `(2, 4)` the representation has dimension 3, and the units act
on it as rotations. At the level `(w + 3)` of norm 11 there is one point,
whose stabilizer has order 5 and fixes the line of its axis, so the
dimension is 1, as in [Dem2005]_, Example 3.5. At the level `(5w - 3)` the
two stabilizers fix one line each::

    sage: QuaternionicModularForms(B, 5*w - 3, [2, 4]).dimension()
    2
    sage: M = QuaternionicModularForms(B, w + 3, [2, 4])
    sage: M.stabilizer_orders(), M.dimension()
    ((5,), 1)

REFERENCES:

- [Dem2005] L. Dembélé, *Explicit computations of Hilbert modular forms on
  `\QQ(\sqrt 5)`*, Experiment. Math. 14 (2005), 457--466.
- [DV2013] L. Dembélé and J. Voight, *Explicit methods for Hilbert modular
  forms*, in: Elliptic curves, Hilbert modular forms and Galois deformations,
  Birkhäuser (2013), 135--198, arXiv:1010.5727.
"""

from sage.matrix.constructor import matrix
from sage.matrix.special import identity_matrix
from sage.misc.cachefunc import cached_method
from sage.modules.free_module import VectorSpace
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

from hilbert_modular_forms.field import TotallyRealFieldData
from hilbert_modular_forms.projective_line import ProjectiveLineNF
from hilbert_modular_forms.quaternion import maximal_order
from hilbert_modular_forms.weight import WeightRepresentation, weight_tuple


class QuaternionicModularForms(UniqueRepresentation, SageObject):
    r"""
    The space `M_k^B(\mathfrak N)` of quaternionic modular forms of weight
    `k` and level `\mathfrak N` on a totally definite quaternion algebra
    `B`.

    INPUT:

    - ``B`` -- a totally definite quaternion algebra over a totally real
      field `F`
    - ``N`` -- a nonzero integral ideal of `\ZZ_F` coprime to the
      discriminant of `B`, or a generator of it
    - ``k`` -- (default: 2) the weight: an integer (parallel weight) or a
      list with one entry for each real place of `F`, in the order of
      ``F.real_embeddings()``. All entries must be even; odd weights are
      not available yet.

    The space is made once for each ``(B, N, k)``. It uses the maximal order
    ``maximal_order(B)`` and its classes of right ideals, which all levels
    share.

    EXAMPLES:

    Over `\QQ(\sqrt 5)` at the level `(3w + 7)` of norm 61, there are three
    points, with stabilizers of orders 5, 3 and 2. The characteristic
    polynomial of `T_{(2)}` is that of [DV2013]_, Example 4.4::

        sage: from hilbert_modular_forms import QuaternionicModularForms, definite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: M = QuaternionicModularForms(definite_quaternion_algebra(F), 3*w + 7)
        sage: M.dimension(), M.stabilizer_orders()
        (3, (5, 3, 2))
        sage: M.hecke_matrix(2).charpoly().factor()
        (x - 5) * (x^2 + 2*x - 4)

    Over `\QQ`, as a field of degree 1, the spaces are Sage's Brandt
    modules. In weight 2 they are::

        sage: Q = NumberField(x - 1, 'b')
        sage: for p, N, q in [(11, 1, 2), (23, 1, 3), (2, 7, 5), (5, 13, 3)]:
        ....:     B = QuaternionAlgebra(Q, *QuaternionAlgebra(p).invariants())
        ....:     M = QuaternionicModularForms(B, N)
        ....:     print(p, N, M.dimension(), M.hecke_matrix(q).charpoly() == BrandtModule(p, N).hecke_matrix(q).charpoly())
        11 1 2 True
        23 1 3 True
        2 7 2 True
        5 13 6 True

    In higher weight, the Jacquet--Langlands correspondence gives the
    classical newforms of level `pN` and weight `k` that are new at `p`,
    and no Eisenstein series::

        sage: for p, N, k in [(11, 1, 4), (11, 1, 6), (5, 2, 4), (7, 1, 8), (2, 3, 4)]:
        ....:     B = QuaternionAlgebra(Q, *QuaternionAlgebra(p).invariants())
        ....:     M = QuaternionicModularForms(B, N, k)
        ....:     S = CuspForms(p * N, k).new_subspace(p)
        ....:     q = next(q for q in primes(3, 20) if (p * N) % q)
        ....:     print(p, N, k, M.dimension(), S.dimension(), M.hecke_matrix(q).charpoly() == S.hecke_polynomial(q))
        11 1 4 2 2 True
        11 1 6 4 4 True
        5 2 4 3 3 True
        7 1 8 3 3 True
        2 3 4 1 1 True

    The points of `X` are the classes of right ideals of the Eichler order
    of level `\mathfrak N`, and `T_P` is their Brandt matrix. Over
    `\QQ(\sqrt 5)`, computed both ways::

        sage: from hilbert_modular_forms import maximal_order
        sage: B = definite_quaternion_algebra(F)
        sage: O = maximal_order(B)
        sage: for N, P in [(2, 3), (5*w - 3, 2), (3*w + 7, 2*w - 1)]:
        ....:     M = QuaternionicModularForms(B, N)
        ....:     C = O.eichler_order(N).right_ideal_classes()
        ....:     print(M.hecke_matrix(P).charpoly() == C.brandt_matrix(P).charpoly())
        True
        True
        True

    TESTS::

        sage: QuaternionicModularForms(B, 5*w - 3) is QuaternionicModularForms(B, F.ideal(5*w - 3))
        True
        sage: QuaternionicModularForms(B, 2, 3)
        Traceback (most recent call last):
        ...
        NotImplementedError: only even weights are available so far
        sage: QuaternionicModularForms(QuaternionAlgebra(Q, -1, -11), 11)
        Traceback (most recent call last):
        ...
        ValueError: the level must be coprime to the discriminant of the quaternion algebra
    """
    @staticmethod
    def __classcall__(cls, B, N, k=2):
        r"""
        Normalize the input, so that equal input gives the same object.

        TESTS::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: QuaternionicModularForms(B, 2) is QuaternionicModularForms(B, F.ideal(2), [2, 2])
            True

        The level is written with generators that depend only on the ideal
        (see :meth:`~hilbert_modular_forms.field.TotallyRealFieldData.normalized_ideal`)::

            sage: QuaternionicModularForms(B, 3*w + 7).level()
            Fractional ideal (7*w - 4)
        """
        F = B.base_ring()
        N = TotallyRealFieldData(F).normalized_ideal(N)
        k = weight_tuple(F, k)
        return super().__classcall__(cls, B, N, k)

    def __init__(self, B, N, k):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3)
            sage: TestSuite(M).run()
        """
        if any(t % 2 for t in k):
            raise NotImplementedError("only even weights are available so far")
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if not N.is_coprime(B.discriminant()):
            raise ValueError("the level must be coprime to the discriminant "
                             "of the quaternion algebra")
        F = B.base_ring()
        O = maximal_order(B)
        O._check_definite()
        self._algebra = B
        self._order = O
        self._level = N
        self._weight = k
        self._weight_representation = WeightRepresentation(B, k)
        if self._weight_representation.is_trivial():
            self._weight_representation = None
        self._field_data = TotallyRealFieldData(F)
        classes = O.right_ideal_classes()
        if not all(I.norm().is_coprime(N) for I in classes):
            radical = F.ideal(1)
            for P, _ in N.factor():
                radical *= P
            classes = O.right_ideal_classes(avoid=radical)
        self._classes = classes
        self._projective_line = ProjectiveLineNF(N)
        if N.is_one():
            self._splitting = None
            self._scales = [F.one()] * len(classes)
        else:
            self._splitting = O.local_splitting(N)
            self._scales = [I.norm().element_1_mod(N) for I in classes]
        if self._weight_representation is None:
            self._compute_points()
        else:
            self._compute_points_with_weight()

    def _compute_points(self):
        r"""
        Compute the orbits of the groups `\Gamma_i` on the projective line.

        This sets ``self._points``, a list of pairs ``(i, m)``: a class and
        the number of a point of the projective line, one for each orbit;
        ``self._stabilizer_orders``; and ``self._point_index``, whose entry
        ``i`` maps the number of every point of the projective line to the
        position of its orbit in ``self._points``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 2)
            sage: M._points, M._point_index
            ([(0, 0)], [[0, 0, 0, 0, 0]])
        """
        P1 = self._projective_line
        self._points = []
        self._stabilizer_orders = []
        self._point_index = []
        for i, G in enumerate(self._classes.unit_groups()):
            if self._splitting is None:
                orbits = [[0]]
            else:
                orbits = P1.orbits([self._matrix(i, g) for g in G.gens()])
            index = [None] * P1.cardinality()
            for orbit in orbits:
                for m in orbit:
                    index[m] = len(self._points)
                self._points.append((i, orbit[0]))
                self._stabilizer_orders.append(G.order() // len(orbit))
            self._point_index.append(index)

    def _compute_points_with_weight(self):
        r"""
        Compute the orbits of the groups `\Gamma_i` on the projective line,
        and the invariants of their stabilizers, in a weight other than
        parallel weight 2.

        Besides what :meth:`_compute_points` sets, this sets
        ``self._elements``, the list of the elements of each `\Gamma_i`;
        ``self._transversal``, whose entry ``i`` maps the number of every
        point `y` of the projective line to the position of an element
        `\gamma` of `\Gamma_i` with `y = \gamma x`, where `x` is the point
        of its orbit in ``self._points``; ``self._invariants``, the echelon
        basis matrices of the invariants `W_k^{\Gamma_x}` of the
        stabilizers; and ``self._offsets``, the positions of the first
        coordinate of each point in the vectors of the space.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` at the level `(w + 3)`, of norm 11, the 12
        points of the projective line form one orbit of `A_5`, whose
        stabilizer of order 5 fixes a line of `W_{(2, 4)}`::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), w + 3, [2, 4])
            sage: M._points, M._offsets, [E.nrows() for E in M._invariants]
            ([(0, 0)], [0, 1], [1])
            sage: G = M._elements[0]
            sage: P1 = M.projective_line()
            sage: all(P1.apply(M._matrix(0, G[g]), 0) == y
            ....:     for y, g in enumerate(M._transversal[0]))
            True
        """
        P1 = self._projective_line
        W = self._weight_representation
        self._points = []
        self._stabilizer_orders = []
        self._point_index = []
        self._elements = []
        self._transversal = []
        self._invariants = []
        for i, G in enumerate(self._classes.unit_groups()):
            elements = G.list()
            if self._splitting is None:
                local = None
            else:
                local = [P1._local_matrices(self._matrix(i, g)) for g in elements]
            index = [None] * P1.cardinality()
            transversal = [None] * P1.cardinality()
            for m in range(P1.cardinality()):
                if index[m] is not None:
                    continue
                stabilizer = []
                for position, g in enumerate(elements):
                    y = 0 if local is None else P1._image(local[position], m)
                    if index[y] is None:
                        index[y] = len(self._points)
                        transversal[y] = position
                    if y == m:
                        stabilizer.append(g)
                self._points.append((i, m))
                self._stabilizer_orders.append(len(stabilizer))
                E = W.invariants(stabilizer).echelonized_basis_matrix()
                E.set_immutable()
                self._invariants.append(E)
            self._point_index.append(index)
            self._transversal.append(transversal)
            self._elements.append(elements)
        self._offsets = [0]
        for E in self._invariants:
            self._offsets.append(self._offsets[-1] + E.nrows())

    def _matrix(self, i, x):
        r"""
        Return the matrix of an element ``x`` of the left order of `I_i`
        modulo `\mathfrak N`.

        If `\mathfrak b = \mathrm{nrd}(I_i)`, then `\mathfrak b
        \mathcal O_L(I_i) = I_i \bar I_i \subseteq \mathcal O`, so `dx \in
        \mathcal O` for an element `d \in \mathfrak b` with
        `d \equiv 1 \pmod{\mathfrak N}`, and its image under the splitting of
        `\mathcal O` is the image of `x`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 3)
            sage: G = M.ideal_classes().unit_groups()
            sage: [H.order() for H in G]
            [4, 2, 12, 3]
            sage: N = F.ideal(3)
            sage: g = G[2].gens()
            sage: all((M._matrix(2, u) * M._matrix(2, v) - M._matrix(2, u * v)).apply_map(N.reduce) == 0
            ....:     for u in g for v in g)
            True
        """
        return self._splitting(self._scales[i] * x)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: QuaternionicModularForms(QuaternionAlgebra(Q, -1, -11), 1)
            Quaternionic modular forms of weight 2 and level Fractional ideal (1) on Quaternion Algebra (-1, -11) with base ring Number Field in b with defining polynomial x - 1, of dimension 2
        """
        k = self._weight
        weight = k[0] if len(set(k)) == 1 else k
        return (f"Quaternionic modular forms of weight {weight} and level "
                f"{self._level} on {self._algebra}, of dimension "
                f"{self.dimension()}")

    def algebra(self):
        r"""
        Return the quaternion algebra `B`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: QuaternionicModularForms(B, 3).algebra() is B
            True
        """
        return self._algebra

    def base_field(self):
        r"""
        Return the totally real field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'b')
            sage: QuaternionicModularForms(QuaternionAlgebra(Q, -1, -11), 3).base_field() is Q
            True
        """
        return self._algebra.base_ring()

    def level(self):
        r"""
        Return the level `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: QuaternionicModularForms(B, 3).level()
            Fractional ideal (3)
        """
        return self._level

    def weight(self):
        r"""
        Return the weight, as a tuple with one entry for each real place.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 2).weight()
            (2, 2)
        """
        return self._weight

    def quaternion_order(self):
        r"""
        Return the maximal order `\mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: QuaternionicModularForms(B, 3).quaternion_order() is maximal_order(B)
            True
        """
        return self._order

    def ideal_classes(self):
        r"""
        Return the classes of right ideals of `\mathcal O` that are used.

        Their representatives have norms coprime to the level.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` the usual representatives have norms
        `(2, \sqrt{10})^e`, so at the level `(2, \sqrt{10})` other
        representatives are used::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: QuaternionicModularForms(B, 1).ideal_classes().primes()
            [Fractional ideal (2, a)]
            sage: C = QuaternionicModularForms(B, F.ideal(2, a)).ideal_classes()
            sage: C.primes()
            [Fractional ideal (3, a + 1)]
            sage: all(I.norm().is_coprime(F.ideal(2, a)) for I in C)
            True
        """
        return self._classes

    def projective_line(self):
        r"""
        Return the projective line `\mathbb P^1(\ZZ_F/\mathfrak N)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3).projective_line().cardinality()
            32
        """
        return self._projective_line

    def dimension(self):
        r"""
        Return the dimension: in weight 2 the number of points of `X`, and
        in general the sum of the dimensions of the invariants
        `W_k^{\Gamma_x}` of the stabilizers of the points.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` the stabilizers of the points add up to the mass
        `N(\mathfrak N) \prod_{P \mid \mathfrak N}(1 + 1/N(P)) / 60` of
        Eichler's formula. At the level `(11)`, the projective line has
        `12 \cdot 12 = 144` points, and the points of `X` have stabilizers
        of orders 1, 2 and 3::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 11)
            sage: M.dimension()
            4
            sage: sum(1/QQ(e) for e in M.stabilizer_orders()) == 144/60
            True

        In weight `(2, 4)` at the level `(30)` of norm 900, two of the 26
        points have stabilizers of order 2, each with invariants of dimension
        1, and the other 24 have trivial stabilizers, so the dimension is
        `24 \cdot 3 + 1 + 1 = 74` ([Dem2005]_, Example 3.7)::

            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 30, [2, 4])
            sage: sorted(M.stabilizer_orders()), M.dimension()
            ([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2], 74)
        """
        if self._weight_representation is None:
            return len(self._points)
        return self._offsets[-1]

    def base_ring(self):
        r"""
        Return the field of the values of the forms and of the entries of
        the Hecke matrices.

        It is `\QQ` in parallel weight, and otherwise the field of
        :meth:`~hilbert_modular_forms.weight.WeightRepresentation.base_ring`;
        over a quadratic field in non-parallel weight this is `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: QuaternionicModularForms(B, 1, 4).base_ring()
            Rational Field
            sage: QuaternionicModularForms(B, w + 3, [2, 4]).base_ring() is F
            True
        """
        if self._weight_representation is None:
            return QQ
        return self._weight_representation.base_ring()

    def weight_representation(self):
        r"""
        Return the representation `W_k` in which the forms take their
        values.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1, [2, 4]).weight_representation()
            Weight representation of weight (2, 4) and dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
        """
        return WeightRepresentation(self._algebra, self._weight)

    def free_module(self):
        r"""
        Return the vector space `K^m` of the forms, where `K` is
        :meth:`base_ring`.

        In weight 2, a form is the vector of its values at the `m` points of
        `X`; in general, of the coordinates of its values at the points of
        `X` in the echelon bases of the invariants of the stabilizers.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3).free_module()
            Vector space of dimension 2 over Rational Field
        """
        return VectorSpace(self.base_ring(), self.dimension())

    def basis(self):
        r"""
        Return the standard basis of :meth:`free_module`. In weight 2 these
        are the forms that take the value 1 at one point of `X` and 0 at the
        others.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3).basis()
            [(1, 0), (0, 1)]
        """
        return self.free_module().basis()

    def points(self):
        r"""
        Return the points of `X`, as pairs ``(i, (c, d))``: a class of right
        ideals and a representative `(c : d)` of an orbit of `\Gamma_i` on
        `\mathbb P^1(\ZZ_F/\mathfrak N)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3).points()
            [(0, (0, 1)), (0, (5*w, 1))]
        """
        P1 = self._projective_line
        return [(i, P1[m]) for i, m in self._points]

    def stabilizer_orders(self):
        r"""
        Return the orders of the stabilizers of the points of `X`.

        The stabilizer of `(i, x)` is the subgroup of `\Gamma_i` that fixes
        `x`; its order is `\#\Gamma_i` divided by the size of the orbit.

        EXAMPLES:

        Over `\QQ` with the algebra ramified at 11, these are the orders that
        Sage's Brandt module calls monodromy weights::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: QuaternionicModularForms(B, 1).stabilizer_orders()
            (2, 3)
            sage: BrandtModule(11).monodromy_weights()
            (2, 3)
        """
        return tuple(self._stabilizer_orders)

    def inner_product_matrix(self):
        r"""
        Return the matrix of the inner product `\langle f, g\rangle =
        \sum_x f(x) g(x)/\#\Gamma_x`.

        The Hecke operators `T_\mathfrak n` with `\mathfrak n` trivial in the
        class group are self-adjoint for this inner product.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3)
            sage: D = M.inner_product_matrix(); D
            [1/5   0]
            [  0 1/3]
            sage: T = M.hecke_matrix(2)
            sage: T * D == D * T.transpose()
            True

        TESTS::

            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1, 4).inner_product_matrix()
            Traceback (most recent call last):
            ...
            NotImplementedError: the inner product is only available in parallel weight 2
        """
        if self._weight_representation is not None:
            raise NotImplementedError("the inner product is only available in "
                                      "parallel weight 2")
        D = matrix(QQ, self.dimension(), self.dimension(),
                   {(m, m): QQ(1) / e for m, e in enumerate(self._stabilizer_orders)})
        D.set_immutable()
        return D

    def _check_coprime(self, n):
        r"""
        Return ``n`` as an ideal, after checking that it is a nonzero
        integral ideal coprime to the level and to the discriminant.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3)
            sage: M._check_coprime(5*w - 3)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be coprime to the level and to the discriminant
        """
        n = self.base_field().ideal(n)
        if n.is_zero() or not n.is_integral():
            raise ValueError("the ideal must be a nonzero integral ideal")
        if not n.is_coprime(self._level * self._algebra.discriminant()):
            raise ValueError("the ideal must be coprime to the level and to "
                             "the discriminant")
        return n

    def _point_map(self, pairs):
        r"""
        Return the matrix of the operator `f \mapsto \sum f(j, \alpha^{-1}
        x)`, where for a point `(i, x)` the sum runs over the pairs
        `(j, \alpha)` in ``pairs[i]``.

        The element `\alpha` must lie in `\mathfrak a I_i I_j^{-1}` for an
        integral ideal `\mathfrak a` coprime to the level, and its reduced
        norm must be coprime to the level. Then `d\bar\alpha \in \mathcal O`
        for an element `d \in \mathrm{nrd}(I_j)` with `d \equiv 1
        \pmod{\mathfrak N}`, and `\alpha^{-1}` acts on the projective line as
        its image.

        EXAMPLES:

        With one pair for each class, the identity map gives the identity
        matrix::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: M = QuaternionicModularForms(B, 5*w - 3)
            sage: M._point_map([[(0, B.one())]])
            [1 0]
            [0 1]
        """
        if self._weight_representation is not None:
            return self._point_map_with_weight(pairs)
        P1 = self._projective_line
        m = self.dimension()
        T = matrix(ZZ, m, m, sparse=True)
        local = {}
        for target, (i, x) in enumerate(self._points):
            for position, (j, alpha) in enumerate(pairs[i]):
                if self._splitting is None:
                    y = 0
                else:
                    key = (i, position)
                    if key not in local:
                        M = self._matrix(j, alpha.conjugate())
                        local[key] = P1._local_matrices(M)
                    y = P1._image(local[key], x)
                T[self._point_index[j][y], target] += 1
        return T.dense_matrix().change_ring(QQ)

    def _point_map_with_weight(self, pairs):
        r"""
        Return the matrix of the operator `f \mapsto \sum f(j, \alpha^{-1}
        x)\rho(\bar\alpha)`, in a weight other than parallel weight 2.

        See :meth:`_point_map` for ``pairs``. If `\alpha^{-1} x = \gamma y`,
        where `y` is the point of its orbit in ``self._points`` and `\gamma
        \in \Gamma_j`, then `f(j, \alpha^{-1} x) = f(j, y)\rho(\bar\gamma)`,
        since `\rho(\gamma)^{-1} = \rho(\bar\gamma)` for the units
        `\gamma`. The block of the matrix from the point `y` to the point
        `x` is `E_y \rho(\bar\gamma)\rho(\bar\alpha)`, restricted to the
        pivot columns of `E_x`, where `E_x` and `E_y` are the echelon bases
        of the invariants.

        EXAMPLES:

        With one pair for each class, the identity map gives the identity
        matrix::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: M = QuaternionicModularForms(B, 11, 4)
            sage: M._point_map([[(0, B.one())]]) == 1
            True
        """
        P1 = self._projective_line
        W = self._weight_representation
        K = W.base_ring()
        m = self.dimension()
        offsets = self._offsets
        blocks = {}
        local = {}
        units = {}
        for target, (i, x) in enumerate(self._points):
            E = self._invariants[target]
            if not E.nrows():
                continue
            pivots = E.pivots()
            for position, (j, alpha) in enumerate(pairs[i]):
                key = (i, position)
                if key not in local:
                    if self._splitting is None:
                        L = None
                    else:
                        L = P1._local_matrices(self._matrix(j, alpha.conjugate()))
                    local[key] = (L, W.action(alpha.conjugate()))
                L, A = local[key]
                y = 0 if L is None else P1._image(L, x)
                source = self._point_index[j][y]
                D = self._invariants[source]
                if not D.nrows():
                    continue
                g = self._transversal[j][y]
                if (j, g) not in units:
                    units[j, g] = W.action(self._elements[j][g].conjugate())
                block = (D * units[j, g] * A).matrix_from_columns(pivots)
                if (source, target) in blocks:
                    blocks[source, target] += block
                else:
                    blocks[source, target] = block
        T = matrix(K, m, m)
        for (source, target), block in blocks.items():
            T.set_block(offsets[source], offsets[target], block)
        return T

    @cached_method
    def _hecke_matrix_prime(self, P):
        r"""
        Return the matrix of `T_P` for a prime `P` coprime to the level and
        to the discriminant.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3)
            sage: M._hecke_matrix_prime(F.ideal(3))
            [5 3]
            [5 7]
        """
        T = self._point_map(self._classes.hecke_data(P))
        T.set_immutable()
        return T

    @cached_method
    def central_operator(self, a):
        r"""
        Return the matrix of the central operator `S_\mathfrak a`, for an
        integral ideal `\mathfrak a` of `\ZZ_F` coprime to the level.

        It maps a function `f` to `x \mapsto f(x\mathfrak a)`; on the points
        of `X` it comes from `I \mapsto \mathfrak a I` on the right ideals.
        In weight 2 it is a permutation matrix, and it depends only on the
        class of `\mathfrak a` in the class group of `F`. In general it is
        normalized like the Hecke operators (see the top of this module), so
        that a principal ideal `\mathfrak a` acts as `N(\mathfrak a)^{w-2}`,
        where `w` is the largest entry of the weight.

        EXAMPLES:

        Over `\QQ(\sqrt{85})` the prime `(3, w)` is not principal, and at the
        level `(2)` it permutes the points of `X` nontrivially::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 21)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 2)
            sage: S = M.central_operator(F.ideal(3, w))
            sage: S == 1, S^2 == 1
            (False, True)
            sage: M.central_operator(F.ideal(3)) == 1
            True

        In parallel weight 4, the square of `(3, w)` is a principal ideal of
        norm 9, so `S_{(3, w)}^2` is `9^2 = 81`, as is `S_{(3)}`::

            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1, 4)
            sage: S = M.central_operator(F.ideal(3, w))
            sage: S^2 == 81, M.central_operator(F.ideal(3)) == 81
            (True, True)
        """
        a = self._check_coprime(a)
        classes = self._classes
        pairs = [[classes.find(I * a)] for I in classes]
        S = self._point_map(pairs)
        S.set_immutable()
        return S

    def hecke_matrix(self, n):
        r"""
        Return the matrix of the Hecke operator `T_\mathfrak n`, for an
        ideal `\mathfrak n` coprime to the level and to the discriminant.

        In parallel weight 2 the matrix has rational entries, like the Hecke
        matrices of Sage's modular forms; in general its entries lie in
        :meth:`base_ring`. It acts on the right on the vectors of values of
        the forms. For a prime `P` it comes from the neighbours of the classes of right
        ideals; for prime powers it follows from `T_{P^{e+1}} = T_P T_{P^e} -
        N(P) S_P T_{P^{e-1}}`, where `S_P` is the central operator, and
        `T_{\mathfrak m\mathfrak n} = T_\mathfrak m T_\mathfrak n` when
        `\mathfrak m` and `\mathfrak n` are coprime.

        INPUT:

        - ``n`` -- a nonzero integral ideal of `\ZZ_F`, or a generator of it

        EXAMPLES:

        Over `\QQ(\sqrt 5)` the class group is trivial, so `T_{(4)} =
        T_{(2)}^2 - 4`; and the Hecke operators commute::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 3*w + 7)
            sage: T2, T3 = M.hecke_matrix(2), M.hecke_matrix(3)
            sage: M.hecke_matrix(4) == T2^2 - 4
            True
            sage: T2 * T3 == T3 * T2 == M.hecke_matrix(6)
            True
            sage: M.hecke_matrix(1) == 1
            True

        In parallel weight 2 the columns add up to `\sigma(\mathfrak n) = \sum_{\mathfrak d \mid
        \mathfrak n} N(\mathfrak d)`, the eigenvalue of the constant
        function::

            sage: set(sum(T) for T in M.hecke_matrix(4).columns())
            {21}

        TESTS::

            sage: M.hecke_matrix(3*w + 7)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be coprime to the level and to the discriminant
        """
        n = self._check_coprime(n)
        m = self.dimension()
        T = identity_matrix(self.base_ring(), m)
        for P, e in n.factor():
            T *= self._hecke_matrix_prime_power(P, e)
        T.set_immutable()
        return T

    @cached_method
    def _hecke_matrix_prime_power(self, P, e):
        r"""
        Return the matrix of `T_{P^e}`.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 5*w - 3)
            sage: M._hecke_matrix_prime_power(F.ideal(2), 2)
            [11  6]
            [10 15]
        """
        m = self.dimension()
        if e == 0:
            return identity_matrix(self.base_ring(), m)
        T = self._hecke_matrix_prime(P)
        if e == 1:
            return T
        S = self.central_operator(P)
        result = T * self._hecke_matrix_prime_power(P, e - 1) - \
            P.norm() * S * self._hecke_matrix_prime_power(P, e - 2)
        result.set_immutable()
        return result

    @cached_method
    def trivial_character_subspace(self):
        r"""
        Return the subspace of the forms with trivial central character: the
        forms on which every central operator `S_\mathfrak a` acts as
        `N(\mathfrak a)^{w-2}`, where `w` is the largest entry of the
        weight (so in weight 2, the functions fixed by every central
        operator).

        The central character of a form on `X` is a character of the class
        group of `F`. When the class number of `F` is 1, every form has
        trivial central character.

        EXAMPLES:

        Over `\QQ(\sqrt{85})`, which has class number 2, two of the 8
        classes of the maximal order are swapped with two others by the
        prime `(3, w)`, so two of the 8 dimensions are lost::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 21)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1)
            sage: M.dimension(), M.trivial_character_subspace().dimension()
            (8, 6)

        In parallel weight 4::

            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1, 4)
            sage: M.dimension(), M.trivial_character_subspace().dimension()
            (28, 16)
        """
        V = self.free_module()
        K = self._field_data
        if K.class_number() == 1:
            return V
        w = max(self._weight)
        for a in K.narrow_class_primes(self._level * self._algebra.discriminant()):
            S = self.central_operator(a) - a.norm() ** (w - 2)
            V = V.intersection(S.left_kernel())
        return V

    def _norm_classes(self):
        r"""
        Return the narrow class of the norm of the class of each point of
        `X`, and the list of these classes without repetition.

        EXAMPLES::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: M = QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1)
            sage: M._norm_classes()
            ([(0,), (1,), (1,), (0,)], [(0,), (1,)])
        """
        K = self._field_data
        classes = [K.narrow_class_log(I.norm()) for I in self._classes]
        values = [classes[i] for i, _ in self._points]
        return values, sorted(set(values))

    @cached_method
    def eisenstein_subspace(self):
        r"""
        Return the Eisenstein subspace: the forms that factor through the
        reduced norm.

        They are the functions of the narrow class of `\mathrm{nrd}(I_i)`
        alone, where `(i, x)` is the point. There is one such function for
        each narrow ideal class, so the dimension is the narrow class number
        `h_F^+`. They correspond to no cusp forms: `T_P` multiplies them by
        `N(P) + 1` and moves them by the narrow class of `P`. In weights
        other than parallel weight 2 there are no such forms, and the
        subspace is 0.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` the narrow class group is trivial, so only the
        constant functions are left::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 3*w + 7).eisenstein_subspace()
            Vector space of degree 3 and dimension 1 over Rational Field
            Basis matrix:
            [1 1 1]

        Over `\QQ(\sqrt 3)` the narrow class number is 2::

            sage: F.<a> = NumberField(x^2 - 3)
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1).eisenstein_subspace().dimension()
            2
            sage: QuaternionicModularForms(QuaternionAlgebra(F, -1, -1), 1, 4).eisenstein_subspace().dimension()
            0
        """
        if self._weight_representation is not None:
            return self.free_module().zero_submodule()
        values, norm_classes = self._norm_classes()
        V = self.free_module()
        return V.subspace([[1 if v == c else 0 for v in values] for c in norm_classes])

    @cached_method
    def cuspidal_subspace(self):
        r"""
        Return the cuspidal subspace: the orthogonal complement of the
        Eisenstein subspace, for :meth:`inner_product_matrix`. In weights
        other than parallel weight 2 it is the whole space.

        It is stable under the Hecke operators. By the Jacquet--Langlands
        correspondence, it has the Hecke eigenvalues of the Hilbert cusp
        forms for `\Gamma_0(\mathfrak D\mathfrak N)` with trivial
        nebentypus that are new at the primes dividing `\mathfrak D`. When
        the class group of `F` is not trivial, these include forms whose
        central character is a nontrivial character of the class group, as
        in Magma and the LMFDB; the forms with trivial central character are
        those in :meth:`trivial_character_subspace`.

        EXAMPLES:

        Over `\QQ(\sqrt{10})` at level 1, there are 4 points and 2 narrow
        classes, so the cuspidal subspace has dimension 2::

            sage: from hilbert_modular_forms import QuaternionicModularForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: M = QuaternionicModularForms(B, 1)
            sage: S = M.cuspidal_subspace(); S.dimension()
            2
            sage: M.hecke_matrix(F.ideal(3, a + 1)).restrict(S).charpoly()
            x^2 - 2

        At the level `(3)` the cuspidal subspace has dimension 18, the
        dimension of `S_2(3)` in Magma and the LMFDB. Four of these
        dimensions belong to forms whose central character is the
        nontrivial character of the class group, so 14 are left with
        trivial central character::

            sage: M = QuaternionicModularForms(B, 3)
            sage: S = M.cuspidal_subspace(); S.dimension()
            18
            sage: S.intersection(M.trivial_character_subspace()).dimension()
            14

        The forms split into the Eisenstein and the cuspidal subspaces::

            sage: E = M.eisenstein_subspace()
            sage: E + S == M.free_module(), E.intersection(S).dimension()
            (True, 0)
        """
        if self._weight_representation is not None:
            return self.free_module()
        values, norm_classes = self._norm_classes()
        weights = self._stabilizer_orders
        Z = matrix(QQ, [[QQ(1) / e if v == c else 0 for c in norm_classes]
                        for v, e in zip(values, weights)])
        return Z.left_kernel()
