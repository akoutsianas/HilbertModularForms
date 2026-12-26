r"""
Hilbert modular forms from the homology of Shimura curves

Let `B` be a quaternion algebra over a totally real field `F`, split at
exactly one real place and ramified at the others, with discriminant `D`.
Let `\mathcal O` be a maximal order, `\Gamma = \mathcal O^1/\{\pm 1\}` (see
:mod:`~hilbert_modular_forms.fuchsian_group`), and `\Gamma_0(\mathfrak N)
\subset \Gamma` the group of an Eichler order of level `\mathfrak N`, coprime
to `D`. When `F` has strict class number 1, the space of Hilbert cusp forms
of parallel weight 2 and level `D\mathfrak N` that are new at the primes of
`D` is isomorphic, as a module for the Hecke operators `T_\mathfrak p` with
`\mathfrak p \nmid D\mathfrak N` and the Atkin--Lehner operators, to the
`+1` part of `H^1(\Gamma_0(\mathfrak N), \QQ)` for an involution
`W_\infty` (complex conjugation). This is the Jacquet--Langlands
correspondence together with the Eichler--Shimura isomorphism (Greenberg and
Voight, Theorems 2.9 and 3.8). Phase 9 of the plan uses it for the levels
that the definite method cannot reach, for example all levels over a field
of odd degree.

This module computes the dual space `H_1(\Gamma_0(\mathfrak N), \QQ)`. By
Shapiro's lemma it is `H_1(\Gamma, \QQ[X])` for the set `X =
\mathbf P^1(\ZZ_F/\mathfrak N) = \Gamma/\Gamma_0(\mathfrak N)`, so the
fundamental domain is needed only once, for the maximal order.

ALGORITHM:

Let `g_1, \ldots, g_m` be the generators of `\Gamma` given by its fundamental
domain. The group acts on `X` through `\mathcal O \to M_2(\ZZ_F/\mathfrak N)`,
on column vectors. The *symbols* `(x, g_i)`, for `x \in X`, span the chains,
with the rule

.. MATH::

    (x, \gamma\delta) = (\delta x, \gamma) + (x, \delta),
    \qquad (x, \gamma^{-1}) = -(\gamma^{-1}x, \gamma),

which writes `(x, \gamma)` in symbols for any word `\gamma`. Each relation
`r = 1` of the presentation and each `x` give the relation `(x, r) = 0`. The
quotient by these relations is computed by sparse elimination; the symbols
that are left are a basis. The homology is the kernel of the boundary
`\partial (x, \gamma) = [\gamma x] - [x]`.

For a prime `\mathfrak p = (\pi) \nmid D\mathfrak N`, let `\alpha_a`, `a \in
\mathbf P^1(\ZZ_F/\mathfrak p)`, be elements of reduced norm `\pi`, one for
each right ideal of norm `\mathfrak p`, and write `\gamma\alpha_a =
\alpha_{\gamma a} \delta_a(\gamma)` with `\delta_a(\gamma) \in \Gamma` (see
:meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._hecke_representatives`).
Then

.. MATH::

    T_\mathfrak p (x, \gamma) = \sum_a (\alpha_a^{\iota} x, \delta_a(\gamma)),

where `\alpha^\iota` is the adjugate matrix modulo `\mathfrak N`. This is the
transpose of the operator `(f \mid T_\mathfrak p)(\gamma) = \sum_a
f(\delta_a(\gamma)) \alpha_a^\iota` on cocycles; Greenberg and Voight's
formula (3.4) is the same in weight 2 with trivial coefficients, where the
action of `\alpha_a` does not matter, but on `\QQ[X]` it does. Complex
conjugation is `W_\infty(x, \gamma) = (\mu x, \mu\gamma\mu^{-1})` for a unit
`\mu` of `\mathcal O` whose reduced norm is negative at the split place.

The operators at the primes of `D\mathfrak N` have the same shape:

- at a prime `\mathfrak q \mid \mathfrak N`, `U_\mathfrak q` is the sum
  above without the one term in which `\alpha_a^\iota x` is not a point of
  `X` (see :meth:`ShimuraCurveHomology._hecke_terms`);
- for the largest power `\mathfrak Q` of a prime that divides `\mathfrak N`,
  `W_\mathfrak Q` keeps, for each `x`, only the term of the element of
  reduced norm `\pi^e` whose image modulo `\mathfrak Q` is the image of
  `x` (see :meth:`ShimuraCurveHomology._atkin_lehner_terms`). Greenberg and
  Voight's formula (3.7) conjugates by an element that normalizes
  `\Gamma_0(\mathfrak N)`; here the level is in the coefficients, and this
  element does not normalize `\Gamma`;
- at a prime `\mathfrak p \mid D`, `U_\mathfrak p` is conjugation by an
  element `\varpi` of reduced norm `\pi`, which normalizes `\mathcal O`,
  and `W_\mathfrak p = -U_\mathfrak p`.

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

REFERENCES:

- Matthew Greenberg and John Voight, *Computing systems of Hecke eigenvalues
  associated to Hilbert modular forms*, Math. Comp. 80 (2011),
  arXiv:0904.3908.
- Kenneth S. Brown, *Cohomology of groups*, Springer, 1982 (Shapiro's lemma).
"""

# ****************************************************************************
#       Distributed under the terms of the GNU General Public License (GPL)
#                  https://www.gnu.org/licenses/
# ****************************************************************************

from collections import defaultdict

import numpy as np

from sage.arith.functions import lcm
from sage.matrix.constructor import matrix
from sage.misc.cachefunc import cached_method
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation


def _eliminate(relations, count):
    r"""
    Return a basis of the quotient of `\QQ^{count}` by the span of
    ``relations``, by sparse Gauss--Jordan elimination.

    INPUT:

    - ``relations`` -- an iterable of dictionaries ``{index: coefficient}``
      with integer coefficients
    - ``count`` -- the number of basis vectors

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
    """
    pivots = {}
    uses = defaultdict(set)
    for relation in relations:
        reduced = defaultdict(QQ)
        for s, c in relation.items():
            if s in pivots:
                for t, e in pivots[s].items():
                    reduced[t] += c * e
            else:
                reduced[s] += c
        reduced = {s: c for s, c in reduced.items() if c}
        if not reduced:
            continue
        p = min(reduced, key=lambda s: (len(uses[s]), abs(reduced[s]) != 1, -s))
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


class ShimuraCurveHomology(UniqueRepresentation, SageObject):
    r"""
    The homology `H_1(\Gamma_0(\mathfrak N), \QQ)` of the Shimura curve
    `X_0^D(\mathfrak N)`, with its Hecke operators and complex conjugation.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real field, split at the
      first real place and ramified at the others (see
      :func:`~hilbert_modular_forms.quaternion.indefinite_quaternion_algebra`),
      and a division algebra
    - ``N`` -- (default: 1) the level, a nonzero integral ideal coprime to the
      discriminant of ``B``, or a generator of it
    - ``center`` -- (optional) the center of the fundamental domain, as for
      :class:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup`

    EXAMPLES:

    The example of Greenberg and Voight, the cubic field of discriminant 1101
    at level 1: the curve has genus 1, and the Hecke eigenvalues are those
    of the elliptic curve of their Table 7.2::

        sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
        sage: H = ShimuraCurveHomology(indefinite_quaternion_algebra(F))
        sage: H.dimension(), H.plus_dimension()  # long time
        (2, 1)
        sage: [H.hecke_matrix_plus(p)[0, 0] for p in [w - 2, w - 3, w - 1, w^2 + w - 7]]  # long time
        [0, -3, -1, -3]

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
    """
    @staticmethod
    def __classcall__(cls, B, N=1, center=None):
        r"""
        Normalize the input, so that equal input gives the same object.

        TESTS::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5) is ShimuraCurveHomology(B, -5)
            True
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        N = TotallyRealFieldData(B.base_ring()).normalized_ideal(N)
        if center is not None:
            center = (float(center[0]), float(center[1]))
        return super().__classcall__(cls, B, N, center)

    def __init__(self, B, N, center):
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
        """
        from hilbert_modular_forms.fuchsian_group import ArithmeticFuchsianGroup
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        from hilbert_modular_forms.quaternion import maximal_order
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if not N.is_coprime(B.discriminant()):
            raise ValueError("the level must be coprime to the discriminant")
        self._algebra = B
        self._level = N
        self._group = ArithmeticFuchsianGroup(maximal_order(B), center)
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
        """
        return f"Homology of the Shimura curve of level {self._level} of {self._algebra}"

    def group(self):
        r"""
        Return the group `\Gamma` of the maximal order.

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

    @cached_method
    def _splitting(self):
        r"""
        Return the map `\mathcal O \to M_2(\ZZ_F/\mathfrak N)` through which
        `\Gamma` acts on `X`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)._splitting()(1)
            [1 0]
            [0 1]
        """
        return self._group.order().local_splitting(self._level)

    @cached_method
    def _generator_permutations(self):
        r"""
        Return, for each generator `g` of `\Gamma`, the permutations of `X`
        given by `g` and by `g^{-1}`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: perms = ShimuraCurveHomology(B, 5)._generator_permutations()
            sage: all(sorted(p) == list(range(6)) and all(q[p] == range(6)) for p, q in perms)
            True
        """
        G = self._group
        R = G._arithmetic
        phi = self._splitting()
        result = []
        for g in G._presentation_data()[0]:
            perm = self._images(phi(R.element(g)))
            inverse = np.empty_like(perm)
            inverse[perm] = np.arange(len(perm))
            result.append((perm, inverse))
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
            sage: H = ShimuraCurveHomology(B)
            sage: [(list(s), e) for s, e in H._expand([1, -2], np.zeros(1, dtype=int))]
            [([1], -1), ([0], 1)]
        """
        d = self._projective_line.cardinality()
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
            sage: ShimuraCurveHomology(B)._quotient()[0]
            []
        """
        d = self._projective_line.cardinality()
        relators = self._group._presentation_data()[2]
        m = len(self._group._presentation_data()[0])
        start = np.arange(d)
        relations = []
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
            sage: P, denominator = ShimuraCurveHomology(B)._projection()
            sage: P.shape, denominator
            ((7, 2), 1)
        """
        from scipy.sparse import csr_matrix
        free, column, pivots = self._quotient()
        d = self._projective_line.cardinality()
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
    def _homology_basis(self):
        r"""
        Return the matrix whose rows are a basis of the homology, in the
        coordinates of the free symbols.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7])
            sage: ShimuraCurveHomology(B)._homology_basis().nrows()
            2
        """
        free, column, pivots = self._quotient()
        d = self._projective_line.cardinality()
        perms = self._generator_permutations()
        boundary = matrix(QQ, len(free), d, sparse=True)
        for t, s in enumerate(free):
            i, x = divmod(s, d)
            boundary[t, int(perms[i][0][x])] += 1
            boundary[t, x] -= 1
        basis = boundary.left_kernel().basis_matrix().dense_matrix()
        if basis.nrows():
            basis = (basis.denominator() * basis).change_ring(ZZ).saturation().LLL()
        return basis.change_ring(QQ)

    def dimension(self):
        r"""
        Return the dimension of the homology: twice the genus of the curve.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: [ShimuraCurveHomology(B, N).dimension() for N in [1, 5, 7, 11, 13]]
            [0, 2, 2, 6, 2]
        """
        return self._homology_basis().nrows()

    def _operator(self, terms):
        r"""
        Return the matrix of an operator on the homology, in the basis of
        :meth:`_homology_basis`, acting on row vectors.

        INPUT:

        - ``terms`` -- a list with one entry for each generator `g_i`: the
          list of the pairs ``(images, word)`` such that the operator sends
          `(x, g_i)` to the sum of the `(\mathrm{images}[x], \mathrm{word})`
          over the pairs with `\mathrm{images}[x] \ne -1`

        EXAMPLES:

        The identity::

            sage: import numpy as np
            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: m = len(H.group().generators())
            sage: H._operator([[(np.arange(6), [i + 1])] for i in range(m)]) == 1
            True
        """
        from scipy.sparse import csr_matrix
        free, column, pivots = self._quotient()
        basis = self._homology_basis()
        if not basis.nrows():
            return matrix(QQ, 0, 0)
        d = self._projective_line.cardinality()
        m = len(terms)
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
                for symbols, sign in self._expand(word, targets[keep]):
                    rows.append(kept)
                    cols.append(symbols)
                    data.append(np.full(len(kept), sign, dtype=np.int64))
        if not data:
            return matrix(QQ, basis.nrows(), basis.nrows())
        raw = csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(len(free), m * d))
        P, denominator = self._projection()
        image = (raw @ P).tocoo()
        on_free = matrix(QQ, len(free), len(free), sparse=True)
        for r, c, v in zip(image.row, image.col, image.data):
            if v:
                on_free[int(r), int(c)] += QQ((int(v), denominator))
        return basis.solve_left(basis * on_free)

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
        P = self._group.base_field().ideal(P)
        if not P.is_prime():
            raise ValueError(f"{P} is not a prime ideal")
        return P

    def _hecke_terms(self, P):
        r"""
        Return the terms, in the format of :meth:`_operator`, of `T_\mathfrak
        p` or `U_\mathfrak p`, for a prime `\mathfrak p` that does not divide
        the discriminant.

        The operator sends `(x, g)` to the sum of the `(\alpha_a^\iota x,
        \delta_a(g))` with `\alpha_a^\iota x \in X`. If `\mathfrak p` does not
        divide the level, this is every `a`. If it does, the term of `a` is
        left out when `\alpha_a^\iota x \equiv 0 \pmod{\mathfrak p}`, which
        happens for one `a`: the `N\mathfrak p` terms that are left give
        `U_\mathfrak p`. Over `\QQ`, with `x = \infty`, these are the matrices
        `\begin{pmatrix} 1 & j \\ 0 & p \end{pmatrix}`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: [sum(images[0] >= 0 for images, _ in H._hecke_terms(p)[0]) for p in [5, 7]]
            [5, 8]
        """
        P = self._check_prime(P)
        G = self._group
        R = G._arithmetic
        F = G.base_field()
        _, alphas, _ = G._hecke_representatives(P)
        words = G._hecke_words(P)
        phi = self._splitting()
        images = []
        for alpha in alphas:
            M = phi(R.element(alpha))
            images.append(self._images(matrix(F, 2, 2, [M[1, 1], -M[0, 1], -M[1, 0], M[0, 0]])))
        return [[(images[a], words[i][a]) for a in range(len(alphas))]
                for i in range(len(words))]

    def _conjugation_terms(self, v):
        r"""
        Return the terms, in the format of :meth:`_operator`, of the action of
        an element `v` of the order that normalizes `\Gamma`: `(x, g) \mapsto
        (vx, vgv^{-1})`.

        INPUT:

        - ``v`` -- the coordinates of `v`, as a tuple

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 5)
            sage: v = tuple(H.group()._arithmetic.vector(B(1)))
            sage: H._operator(H._conjugation_terms(v)) == 1
            True
        """
        G = self._group
        R = G._arithmetic
        images = self._images(self._splitting()(R.element(np.array(v, dtype=np.int64))))
        return [[(images, word)] for word in G._conjugation_words(v)]

    def _atkin_lehner_terms(self, P):
        r"""
        Return the terms, in the format of :meth:`_operator`, of the
        Atkin--Lehner operator `W_\mathfrak Q`, where `\mathfrak Q =
        \mathfrak p^e` is the largest power of the prime `\mathfrak p` that
        divides the level.

        Let `x_\mathfrak Q \in \mathbf P^1(\ZZ_F/\mathfrak Q)` be the image of
        `x \in X` and `\alpha = \alpha_{x_\mathfrak Q}` the element of
        :meth:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup._hecke_representatives`
        with `e` whose image modulo `\mathfrak Q` is `x_\mathfrak Q`. Then
        `W_\mathfrak Q (x, g) = (\tilde x, \delta_{x_\mathfrak Q}(g))`, where
        `\tilde x` is the kernel of `\alpha` modulo `\mathfrak Q` and
        `\alpha^\iota x` modulo `\mathfrak N/\mathfrak Q`. Over `\QQ`, with `x
        = \infty`, this is the map `z \mapsto -1/(Qz)`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: H = ShimuraCurveHomology(B, 25)
            sage: terms = H._atkin_lehner_terms(5)
            sage: len(terms[0]), sorted(sum(images >= 0) for images, _ in terms[0]) == [1] * 30
            (30, True)
        """
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        P = self._check_prime(P)
        G = self._group
        R = G._arithmetic
        F = G.base_field()
        N = self._level
        e = N.valuation(P)
        Q = P ** e
        _, alphas, _ = G._hecke_representatives(P, e)
        words = G._hecke_words(P, e)
        P1 = self._projective_line
        PQ = ProjectiveLineNF(Q)
        j = [R0 for R0, _ in P1._factors].index(P)
        phi = self._splitting()
        d = P1.cardinality()
        local = [list(P1._local_indices(m)) for m in range(d)]
        points = defaultdict(list)
        for m, t in enumerate(local):
            points[t[j]].append(m)

        def column(M):
            if M[0, 0] in P and M[1, 0] in P:
                return PQ.index(M[0, 1], M[1, 1])
            return PQ.index(M[0, 0], M[1, 0])

        terms = [[] for _ in words]
        covered = 0
        for a, alpha in enumerate(alphas):
            M = phi(R.element(alpha))
            adjugate = matrix(F, 2, 2, [M[1, 1], -M[0, 1], -M[1, 0], M[0, 0]])
            target = column(adjugate)
            matrices = P1._local_matrices(adjugate)
            images = np.full(d, -1, dtype=np.int64)
            for m in points[column(M)]:
                t = list(local[m])
                for i, (L, data) in enumerate(zip(P1._local, matrices)):
                    t[i] = target if i == j else L.image(data, t[i])
                images[m] = P1._number(t)
                covered += 1
            for i, row in enumerate(words):
                terms[i].append((images, row[a]))
        if covered != d:
            raise RuntimeError("the representatives do not match the points")
        return terms

    @cached_method
    def hecke_matrix(self, P):
        r"""
        Return the matrix of the Hecke operator `T_\mathfrak p` on the
        homology, acting on row vectors.

        At a prime that divides the level it is `U_\mathfrak p`. At a prime
        `\mathfrak p` of the discriminant it is the action of an element
        `\varpi` of reduced norm `\pi`, a generator of `\mathfrak p`: on the
        forms that correspond to Hilbert newforms of level divisible by
        `\mathfrak p`, it is `U_\mathfrak p` (see
        :mod:`~hilbert_modular_forms.quaternionic_forms` for the definite
        case).

        INPUT:

        - ``P`` -- a prime ideal with a totally positive generator, or a
          generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7])
            sage: H = ShimuraCurveHomology(B)
            sage: H.hecke_matrix(3).charpoly(), H.hecke_matrix(7).charpoly()
            (x^2 + 4*x + 4, x^2 - 2*x + 1)
        """
        P = self._check_prime(P)
        if P.divides(self._algebra.discriminant()):
            v = tuple(int(c) for c in self._group._ramified_element(P))
            terms = self._conjugation_terms(v)
        else:
            terms = self._hecke_terms(P)
        T = self._operator(terms)
        T.set_immutable()
        return T

    @cached_method
    def atkin_lehner_matrix(self, P):
        r"""
        Return the matrix of the Atkin--Lehner operator `W_\mathfrak Q` on the
        homology, acting on row vectors, where `\mathfrak Q` is the largest
        power of the prime ``P`` that divides the level, or ``P`` if it
        divides the discriminant.

        At a prime of the discriminant, `W_\mathfrak p = -U_\mathfrak p`, as
        for the Hilbert newforms of weight 2 that are new at `\mathfrak p`.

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
        """
        P = self._check_prime(P)
        if P.divides(self._algebra.discriminant()):
            W = -self.hecke_matrix(P)
        elif P.divides(self._level):
            W = self._operator(self._atkin_lehner_terms(P))
        else:
            raise ValueError("the prime must divide the level or the discriminant")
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
        v = tuple(int(c) for c in self._group._conjugation_element())
        W = self._operator(self._conjugation_terms(v))
        W.set_immutable()
        return W

    @cached_method
    def _plus_basis(self):
        r"""
        Return the matrix whose rows are a basis of the `+1` part of the
        homology for `W_\infty`, in the basis of :meth:`_homology_basis`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ShimuraCurveHomology(B, 5)._plus_basis().nrows()
            1
        """
        W = self.star_involution_matrix()
        basis = (W - 1).left_kernel().basis_matrix()
        if basis.nrows():
            basis = (basis.denominator() * basis).change_ring(ZZ).saturation().LLL()
        return basis.change_ring(QQ)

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
        T = basis.solve_left(basis * T)
        T.set_immutable()
        return T
