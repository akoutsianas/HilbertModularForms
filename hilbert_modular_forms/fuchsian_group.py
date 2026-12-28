r"""
Arithmetic Fuchsian groups of quaternion algebras

Let `B` be a quaternion algebra over a totally real field `F` of degree `n`
that is split at exactly one real place `v_1` and ramified at the other real
places, as returned by
:func:`~hilbert_modular_forms.quaternion.indefinite_quaternion_algebra`, and
let `\mathcal O` be a maximal order of `B`. Through the embedding
`\iota\colon B \to M_2(\RR)` at `v_1`, the group

.. MATH::

    \Gamma = \mathcal O^1/\{\pm 1\}

of the units of reduced norm 1 acts on the upper half-plane `\mathcal H`.
When `B` is a division algebra, `\Gamma` is a cocompact Fuchsian group, and
`\Gamma\backslash\mathcal H` is the Shimura curve `X^D(1)` of discriminant
`D = \operatorname{disc}(B)`. Phase 9 of the plan computes Hilbert modular
forms from the cohomology of these curves (Greenberg and Voight).

This module computes a fundamental domain for `\Gamma`, a presentation, the
signature, and solves the word problem: it writes any element of `\Gamma` as
a word in the generators.

ALGORITHM:

This follows Voight's paper on fundamental domains. Fix a point `p` of
`\mathcal H` whose stabilizer is trivial, and send it to the center `0` of
the unit disc `\mathcal D`. For `g \in \Gamma` with `g(0) \ne 0`, the
*isometric circle* `I(g)` is the geodesic of the points at the same distance
from `0` and from `g^{-1}(0)`. The *exterior domain* of a finite set `G` is
the intersection of the half-planes on the side of `0`. For `G = \Gamma` it
is the Dirichlet domain `D(0)`, which is a fundamental domain.

- In the Klein model of the disc, `I(g)` is the chord `\langle w, c_g\rangle
  = 1`, where `c_g` is the center of the circle `I(g)` in the plane. So the
  exterior domain is the polar of the convex hull of the centers: its sides
  come from the extreme points of the hull, and its vertices from the edges.
- Elements that cut off a point `z`, that is `g` with `d(g z, 0) < d(z, 0)`,
  are found by enumerating short vectors of the lattice `\mathcal O \cong
  \ZZ^{4n}` for the positive definite quadratic form

  .. MATH::

      N_{z, \lambda}(\gamma) = \|h_z^{-1}\iota(\gamma)\|^2
      + 2 \lambda \sum_{v \ne v_1} v(\operatorname{nrd}(\gamma)),

  where `h_z \in SL_2(\RR)` sends `i` to `z`, the first term is the sum of
  the squares of the entries, and `\lambda > 0` is a weight. For `\gamma
  \in \mathcal O^1` it equals `2\cosh d(z, \gamma i) + 2\lambda(n-1)`. This
  is Voight's absolute reduced norm, centered at the point `z` (his Remark
  4.9), with a weight on the ramified places. To find the `\gamma` with
  `d(z, \gamma i) \le \rho`, the search takes `\lambda = \cosh \rho`: then
  the ellipsoid `N_{z, \lambda} \le 2n \cosh\rho` has the smallest volume,
  and the number of lattice points in it grows like `\cosh^2 \rho` instead
  of `\cosh^{2n}\rho` for `\lambda = 1`. The search starts at `0`, and then
  cuts off the vertices of the current domain, nearest first.
- The domain is complete when its area equals the coarea of `\Gamma`, which
  is known exactly from `\zeta_F(-1)` (see :meth:`ArithmeticFuchsianGroup.coarea`).
  A smaller set `G` gives a larger domain, so the equality proves that the
  domain is `D(0)`.
- The sides are paired by the elements `g`, which map `I(g)` onto
  `I(g^{-1})`. An element of order 2 maps its side onto itself; following
  Voight, this side is cut into two sides at the fixed point. The cycles of
  the vertices give the relations (Poincaré's theorem), and the Euler
  characteristic gives the genus.
- The word problem is solved by reduction (Voight's Algorithm 4.3): apply
  the side-pairing element that brings `\gamma(0)` closest to `0`, until
  `\gamma(0) = 0`, that is `\gamma = \pm 1`.

The geometry is computed in floating point, but the elements are exact. The
relations are checked in `\mathcal O`, and the area is compared with the
exact coarea, so a numerical error would raise an error instead of giving a
wrong answer.

EXAMPLES:

Over `\QQ`, as a field of degree 1, the algebra of discriminant 6 gives a
group of signature `(0; 2, 2, 3, 3)`::

    sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
    sage: x = polygen(QQ, 'x')
    sage: Q = NumberField(x - 1, 'a')
    sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(Q, [2, 3])))
    sage: G.signature()
    (0, (2, 2, 3, 3))
    sage: G.coarea()
    1/3

REFERENCES:

- John Voight, *Computing fundamental domains for Fuchsian groups*, J.
  Théor. Nombres Bordeaux 21 (2009), arXiv:0802.0196.
- Matthew Greenberg and John Voight, *Computing systems of Hecke eigenvalues
  associated to Hilbert modular forms*, Math. Comp. 80 (2011),
  arXiv:0904.3908.
- Svetlana Katok, *Fuchsian groups*, University of Chicago Press, 1992.
"""

# ****************************************************************************
#       Distributed under the terms of the GNU General Public License (GPL)
#                  https://www.gnu.org/licenses/
# ****************************************************************************

import math

import numpy as np

from sage.libs.pari import pari
from sage.matrix.constructor import matrix
from sage.misc.cachefunc import cached_method
from sage.misc.misc_c import prod
from sage.rings.complex_double import CDF
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.rings.real_mpfr import RealField
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

#: The default center `p = x + iy` of the Dirichlet domain, in the upper
#: half-plane of the embedding of :class:`_OrderArithmetic`. It should be a
#: generic point: its stabilizer must be trivial.
DEFAULT_CENTER = (0.0731, 1.1347)

# Relative tolerance of the geometric tests
_TOLERANCE = 1e-9

# The largest distance between the image of an end of a side and the end of
# the partner side, in the unit disc, for sides that are paired
_PAIRING_TOLERANCE = 1e-6

# The largest number of lattice vectors that one search may return
_MAX_VECTORS = 5 * 10 ** 5


def _disc_to_half_plane(z):
    r"""
    Return the point of the upper half-plane that corresponds to the point
    ``z`` of the unit disc, with `0` going to `i`.

    EXAMPLES::

        sage: from hilbert_modular_forms.fuchsian_group import _disc_to_half_plane
        sage: _disc_to_half_plane(0)
        1j
        sage: abs(_disc_to_half_plane(0.5) - 3j) < 1e-12
        True
    """
    z = complex(z)
    return 1j * (1 + z) / (1 - z)


def _disc_coefficients(mats):
    r"""
    Return the arrays `A`, `B` with `\begin{pmatrix} A & B \\ \bar B & \bar
    A\end{pmatrix}`, the matrices of the unit disc that correspond to the real
    matrices ``mats`` of determinant 1.

    The disc is the image of the upper half-plane under `z \mapsto (z -
    i)/(z + i)`.

    EXAMPLES:

    The translation `z \mapsto z + 2` of the upper half-plane::

        sage: import numpy as np
        sage: from hilbert_modular_forms.fuchsian_group import _disc_coefficients
        sage: A, B = _disc_coefficients(np.array([[[1., 2.], [0., 1.]]]))
        sage: A[0], B[0]
        ((1+1j), -1j)
    """
    a, b, c, d = mats[:, 0, 0], mats[:, 0, 1], mats[:, 1, 0], mats[:, 1, 1]
    return ((a + d) + 1j * (b - c)) / 2, ((a - d) - 1j * (b + c)) / 2


def _act_on_disc(mat, z):
    r"""
    Return the image of the point ``z`` of the unit disc under the real
    matrix ``mat`` of determinant 1.

    EXAMPLES:

    The matrix of `z \mapsto 2z` in the upper half-plane sends `i` to
    `2i`, which is `1/3` in the disc::

        sage: import numpy as np
        sage: from hilbert_modular_forms.fuchsian_group import _act_on_disc
        sage: m = np.array([[2**0.5, 0], [0, 2**-0.5]])
        sage: abs(_act_on_disc(m, 0) - 1/3) < 1e-12
        True
    """
    A, B = _disc_coefficients(mat.reshape(1, 2, 2))
    A, B = A[0], B[0]
    return (A * z + B) / (B.conjugate() * z + A.conjugate())


def _convex_hull(points):
    r"""
    Return the indices of the extreme points of the convex hull of
    ``points``, in counterclockwise order.

    Points on an edge of the hull, up to a relative tolerance, are not
    extreme.

    INPUT:

    - ``points`` -- a list of complex numbers

    EXAMPLES::

        sage: from hilbert_modular_forms.fuchsian_group import _convex_hull
        sage: _convex_hull([complex(z) for z in [0, 2, 2+2*I, 2*I, 1+I, 1]])
        [0, 1, 2, 3]
    """
    order = sorted(range(len(points)), key=lambda t: (points[t].real, points[t].imag))

    def turns_left(o, a, b):
        u, v = points[a] - points[o], points[b] - points[o]
        cross = u.real * v.imag - u.imag * v.real
        return cross > _TOLERANCE * abs(u) * abs(v)

    lower, upper = [], []
    for t in order:
        while len(lower) >= 2 and not turns_left(lower[-2], lower[-1], t):
            lower.pop()
        lower.append(t)
    for t in reversed(order):
        while len(upper) >= 2 and not turns_left(upper[-2], upper[-1], t):
            upper.pop()
        upper.append(t)
    return lower[:-1] + upper[:-1]


def _free_arcs(mats):
    r"""
    Return the arcs of the unit circle that are not covered by the isometric
    circles of the real matrices ``mats``.

    The isometric circle of an element `g` meets the unit circle at right
    angles, and covers the arc between the two points of intersection on
    the side away from `0`. The exterior domain is compact exactly when
    these arcs cover the whole circle.

    INPUT:

    - ``mats`` -- an array of shape `(m, 2, 2)` of real matrices of
      determinant 1, none of them `\pm 1`

    OUTPUT: a list of pairs `(\theta_1, \theta_2)` with `\theta_1 <
    \theta_2`: the arcs of the points `e^{i\theta}` with `\theta_1 < \theta <
    \theta_2`

    EXAMPLES:

    A single circle leaves one free arc, of length more than `\pi`::

        sage: import numpy as np
        sage: from hilbert_modular_forms.fuchsian_group import _free_arcs
        sage: [(t1, t2)] = _free_arcs(np.array([[[2., 0.], [0., 0.5]]]))
        sage: bool(t2 - t1 > np.pi)
        True
    """
    A, B = _disc_coefficients(mats)
    centers = -np.conj(A) / np.conj(B)
    intervals = []
    two_pi = 2 * math.pi
    for c in centers:
        phi = math.atan2(c.imag, c.real) % two_pi
        delta = math.acos(min(1.0, 1 / abs(c)))
        lo, hi = phi - delta, phi + delta
        if lo < 0:
            intervals += [(lo + two_pi, two_pi), (0.0, hi)]
        elif hi > two_pi:
            intervals += [(lo, two_pi), (0.0, hi - two_pi)]
        else:
            intervals.append((lo, hi))
    intervals.sort()
    arcs = []
    reach = 0.0
    for lo, hi in intervals:
        if lo > reach:
            arcs.append((reach, lo))
        reach = max(reach, hi)
    if reach < two_pi:
        arcs.append((reach, two_pi))
    # join the arcs at 0 and at 2 pi
    if len(arcs) >= 2 and arcs[0][0] == 0.0 and arcs[-1][1] == two_pi:
        arcs = [(arcs[-1][0], arcs[0][1] + two_pi)] + arcs[1:-1]
    return arcs


def _exterior_domain(mats):
    r"""
    Return the exterior domain of the elements with the real matrices
    ``mats``, in the unit disc.

    INPUT:

    - ``mats`` -- an array of shape `(m, 2, 2)` of real matrices of
      determinant 1, none of them `\pm 1`

    OUTPUT: a dictionary with the keys

    - ``'compact'`` -- whether the domain is a compact polygon in the disc
    - ``'sides'`` -- the indices of the matrices whose isometric circles
      contain the sides, in counterclockwise order
    - ``'ends'`` -- for each side, the pair of its start and its end, as
      points of the unit disc; an end may lie on the unit circle (a vertex
      at infinity)
    - ``'vertices'`` -- the vertices: the vertex number `t` is the end of side
      `t` and the start of side `t + 1`
    - ``'angles'`` -- the interior angles at the vertices
    - ``'area'`` -- the hyperbolic area

    The last three are present only when the domain is compact.

    ALGORITHM:

    In the Klein model, the half-plane of the isometric circle with center
    `c` is `\langle w, c\rangle \le 1`. Four extra half-planes `|\Re w| \le
    2` and `|\Im w| \le 2`, which contain the disc, make the polygon
    bounded. Its sides come from the extreme points of the convex hull of
    the centers and of the four points `\pm 1/2`, `\pm i/2`, and are then
    cut by the unit circle.

    EXAMPLES:

    The three rotations of order 2 about the points at distance `0.4` from
    `0` in the directions `1`, `\omega` and `\omega^2` leave a hyperbolic
    triangle; its angles add up to less than `\pi`::

        sage: import numpy as np
        sage: from hilbert_modular_forms.fuchsian_group import _exterior_domain
        sage: def rotation(t, r=0.4):
        ....:     c, s = np.cos(t), np.sin(t)
        ....:     k = np.array([[c, -s], [s, c]])
        ....:     h = np.array([[np.exp(r/2), 0], [0, np.exp(-r/2)]])
        ....:     j = np.array([[0., -1.], [1., 0.]])
        ....:     return k @ h @ j @ np.linalg.inv(h) @ k.T
        sage: E = _exterior_domain(np.array([rotation(t) for t in [0, 2*np.pi/3, 4*np.pi/3]]))
        sage: E['compact'], len(E['sides'])
        (True, 3)
        sage: bool(0 < E['area'] < np.pi), bool(abs(E['area'] - (np.pi - sum(E['angles']))) < 1e-12)
        (True, True)

    At distance 1 the three sides do not meet: each of them has an end on the
    unit circle. Two of the rotations leave a domain with two sides::

        sage: E = _exterior_domain(np.array([rotation(t, 1.0) for t in [0, 2*np.pi/3, 4*np.pi/3]]))
        sage: E['compact'], len(E['sides'])
        (False, 3)
        sage: E = _exterior_domain(np.array([rotation(t) for t in [0, np.pi/2]]))
        sage: E['compact'], len(E['sides'])
        (False, 2)
        sage: [[round(abs(z), 6) for z in ends] for ends in E['ends']]
        [[1.0, 1.0], [1.0, 1.0]]

    TESTS:

    Where two sides lie on nearly the same circle, the angle at their vertex
    is close to `\pi`. It must still be accurate, or the angles of a cycle of
    vertices do not add up to `2\pi`. This happens for one of the four pieces
    over `\QQ(\sqrt{30})` for the algebra ramified at a prime of norm 7::

        sage: from hilbert_modular_forms import ShimuraCurveHomology, indefinite_quaternion_algebra
        sage: x = polygen(QQ, 'x')
        sage: F.<a> = NumberField(x^2 - 30)
        sage: B = indefinite_quaternion_algebra(F, [F.ideal(7, a + 3)])
        sage: C = ShimuraCurveHomology(B).components()[1]
        sage: C.narrow_class_ideal(), C.group().signature()
        (Fractional ideal (a + 5), (15, (2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2)))
    """
    A, B = _disc_coefficients(mats)
    centers = -np.conj(A) / np.conj(B)
    radii = 1 / np.abs(B)
    m = len(centers)
    points = [complex(c) for c in centers] + [0.5, 0.5j, -0.5, -0.5j]
    hull = _convex_hull(points)
    k = len(hull)
    corners = []
    for t in range(k):
        c, d = points[hull[t]], points[hull[(t + 1) % k]]
        det = c.real * d.imag - c.imag * d.real
        corners.append(complex((d.imag - c.imag) / det, (c.real - d.real) / det))
    sides, ends = [], []
    for t in range(k):
        if hull[t] >= m:
            continue
        # the segment from corners[t - 1] to corners[t], cut by the circle
        p, q = corners[t - 1], corners[t]
        u = q - p
        a2 = abs(u) ** 2
        b2 = p.real * u.real + p.imag * u.imag
        c2 = abs(p) ** 2 - 1
        disc = b2 * b2 - a2 * c2
        if disc <= 0:
            continue
        root = math.sqrt(disc)
        s1, s2 = max(0.0, (-b2 - root) / a2), min(1.0, (-b2 + root) / a2)
        if s1 >= s2:
            continue
        sides.append(hull[t])
        pair = []
        for s in (s1, s2):
            w = p + s * u
            r2 = abs(w) ** 2
            pair.append(w / (1 + math.sqrt(max(0.0, 1 - r2))))
        ends.append(tuple(pair))
    compact = len(sides) == k and all(abs(w) < 1 - _TOLERANCE for w in corners)
    result = {'compact': compact, 'sides': sides, 'ends': ends}
    if not compact:
        return result
    vertices = [e[1] for e in ends]
    angles = []
    for t in range(k):
        # the angle between the circles of sides t and t + 1: the half-angle
        # formula for the triangle of the two centers and the vertex, whose
        # sides are the two radii and the distance d of the centers. It does
        # not use the computed vertex, which is not accurate enough when the
        # two circles nearly agree.
        s, u = sides[t], sides[(t + 1) % k]
        d = abs(points[s] - points[u])
        difference, total = radii[s] - radii[u], radii[s] + radii[u]
        between = 2 * math.atan2(
            math.sqrt(max(0.0, (d - difference) * (d + difference))),
            math.sqrt(max(0.0, (total - d) * (total + d))))
        angles.append(math.pi - between)
    result.update(vertices=vertices, angles=angles,
                  area=(k - 2) * math.pi - sum(angles))
    return result


class _OrderArithmetic(SageObject):
    r"""
    Exact arithmetic in a maximal order `\mathcal O` of an indefinite
    quaternion algebra, on integer coordinates in a reduced `\ZZ`-basis,
    together with the real data of the embedding at the split real place.

    The basis is LLL-reduced for the absolute reduced norm `N_0` centered at
    the point ``center`` (see the module documentation), so that small
    elements have small coordinates. The embedding `\iota` is conjugated so
    that ``center`` becomes `i`.

    INPUT:

    - ``O`` -- a maximal order (or any order) of an algebra that is split at
      the first real place of the field and ramified at the others
    - ``center`` -- a pair `(x, y)` with `y > 0`: the point `x + iy` of the
      upper half-plane

    EXAMPLES::

        sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
        sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic, DEFAULT_CENTER
        sage: x = polygen(QQ, 'x')
        sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
        sage: R = _OrderArithmetic(maximal_order(B), DEFAULT_CENTER)
        sage: g = R.element(R.vector(B([1, 1, 0, 0])) * 3); g
        3 + 3*i
        sage: v = R.vector(g)
        sage: R.element(R.multiply(v, R.conjugate(v))) == g.reduced_norm()
        True
    """
    def __init__(self, O, center):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(QuaternionAlgebra(NumberField(x^2 - 5, 'a'), -1, -1))
            sage: _OrderArithmetic(O, (0, 1))
            Traceback (most recent call last):
            ...
            ValueError: the algebra must be split at the first real place and ramified at the others
        """
        C = O._coordinates
        B, F, n = C.algebra, C.field, C.n
        a, b = C.invariants
        K = C.field_data
        signs_a, signs_b = K.signs(a), K.signs(b)
        if (signs_a[0] < 0 and signs_b[0] < 0) or any(
                signs_a[t] > 0 or signs_b[t] > 0 for t in range(1, n)):
            raise ValueError("the algebra must be split at the first real place "
                             "and ramified at the others")
        self._order = O
        self._coordinates = C
        self._places = sorted(F.embeddings(RealField(212)), key=lambda phi: phi(F.gen()))
        self.degree = n
        self.dimension = dim = 4 * n
        R = RealField(212)
        places = sorted(F.embeddings(R), key=lambda phi: phi(F.gen()))
        v1 = places[0]
        one = matrix(R, 2, 2, 1)
        if signs_a[0] > 0:
            s, t = v1(a).sqrt(), v1(b).abs().sqrt()
            mi = matrix(R, [[s, 0], [0, -s]])
            mj = matrix(R, [[0, t], [t if signs_b[0] > 0 else -t, 0]])
        else:
            s, t = v1(b).sqrt(), v1(a).abs().sqrt()
            mj = matrix(R, [[s, 0], [0, -s]])
            mi = matrix(R, [[0, t], [-t, 0]])
        x0, y0 = R(center[0]), R(center[1])
        h = matrix(R, [[y0.sqrt(), x0 / y0.sqrt()], [0, 1 / y0.sqrt()]])
        units = [h.inverse() * m * h for m in (one, mi, mj, mi * mj)]
        powers = [[phi(F.gen()) ** l for l in range(n)] for phi in places]
        # the real coordinates of the power basis coordinates of B
        rows = []
        for e in range(4):
            for l in range(n):
                row = [powers[0][l] * x for x in units[e].list()]
                for p in range(1, n):
                    phi = places[p]
                    scale = [R(1), phi(a).abs().sqrt(), phi(b).abs().sqrt(),
                             (phi(a) * phi(b)).abs().sqrt()][e]
                    block = [R(0)] * 4
                    block[e] = R(2).sqrt() * scale * powers[p][l]
                    row += block
                rows.append(row)
        real = matrix(R, rows)
        # the real matrix at the split place of every element of B, from its
        # coordinates; it does not depend on the order
        self._split_map = np.array([[float(t) for t in row[:4]] for row in real.rows()])
        basis = O.basis_matrix()
        L = basis.change_ring(R) * real
        gram = L * L.transpose()
        T = pari.qflllgram(pari.matrix(dim, dim, [gram[i, j] for i in range(dim)
                                                for j in range(dim)]))
        T = matrix(ZZ, dim, dim, [ZZ(T[j][i]) for i in range(dim) for j in range(dim)])
        basis = T.transpose() * basis
        self._basis_matrix = basis
        self._inverse = basis.inverse()
        L = basis.change_ring(R) * real
        self._real = np.array([[float(t) for t in row] for row in L.rows()])
        self._split = self._real[:, :4]
        self.basis = [C.element(r) for r in basis.rows()]
        self._structure = np.array([[self.vector(u * v) for v in self.basis]
                                    for u in self.basis], dtype=np.int64)
        self._bound = int(np.abs(self._structure).sum(axis=(0, 1)).max())
        self._conjugation = np.array([self.vector(u.conjugate()) for u in self.basis],
                                     dtype=np.int64)
        self.one = self.vector(B.one())
        trace = [[(u * v.conjugate()).reduced_trace().trace() for v in self.basis]
                 for u in self.basis]
        self._trace_form = np.array(trace, dtype=np.int64)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: _OrderArithmetic(maximal_order(B), (0, 1))
            Arithmetic of Order of Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1 generated over Z_F by (1/2 + 1/2*i + 1/2*j + 1/2*k, i, j, k)
        """
        return f"Arithmetic of {self._order}"

    def vector(self, x):
        r"""
        Return the integer coordinates of the element ``x`` of the order.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.element(R.vector(B.one()))
            1
            sage: R.vector(B([1/3, 0, 0, 0]))
            Traceback (most recent call last):
            ...
            ValueError: the element is not in the order
        """
        v = self._coordinates.vector(self._coordinates.algebra(x)) * self._inverse
        if v.denominator() != 1:
            raise ValueError("the element is not in the order")
        return np.array([int(t) for t in v], dtype=object if
                        max(abs(t) for t in v) >= 2 ** 62 else np.int64)

    def element(self, v):
        r"""
        Return the element of the algebra with the coordinates ``v``.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.element(R.one)
            1
        """
        return sum((int(t) * u for t, u in zip(v, self.basis)),
                   self._coordinates.algebra.zero())

    def multiply(self, u, v):
        r"""
        Return the coordinates of the product of the elements with the
        coordinates ``u`` and ``v``.

        The product is computed with 64-bit integers when they cannot
        overflow, and with Python integers otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.element(R.multiply(R.vector(i), R.vector(j))) == k
            True
            sage: big = R.vector(2^40 * (1 + j))
            sage: R.element(R.multiply(big, big)) == 2^80 * (1 + j)^2
            True
        """
        size = int(max(abs(int(t)) for t in u)) * int(max(abs(int(t)) for t in v))
        if size * self._bound < 2 ** 62:
            return np.einsum('i,j,ijk->k', np.asarray(u, dtype=np.int64),
                             np.asarray(v, dtype=np.int64), self._structure)
        u = np.asarray(u, dtype=object)
        v = np.asarray(v, dtype=object)
        return np.einsum('i,j,ijk->k', u, v, self._structure.astype(object))

    def left_matrix(self, u):
        r"""
        Return the integer matrix `L` with ``self.multiply(u, v) == v @ L``.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: u, v = R.vector(1 + i), R.vector(j)
            sage: all(R.multiply(u, v) == v @ R.left_matrix(u))
            True
        """
        return np.einsum('i,ijk->jk', np.asarray(u, dtype=np.int64), self._structure)

    def conjugate(self, u):
        r"""
        Return the coordinates of the conjugate of the element with the
        coordinates ``u``.

        For an element of reduced norm 1, this is its inverse.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.element(R.conjugate(R.vector(1 + i)))
            1 - i
        """
        if np.asarray(u).dtype == object:
            return np.asarray(u, dtype=object) @ self._conjugation.astype(object)
        return np.asarray(u, dtype=np.int64) @ self._conjugation

    def is_plus_minus_one(self, u):
        r"""
        Return whether the element with the coordinates ``u`` is `1` or `-1`.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.is_plus_minus_one(-R.one), R.is_plus_minus_one(2 * R.one)
            (True, False)
        """
        u = [int(t) for t in u]
        one = [int(t) for t in self.one]
        return u == one or u == [-t for t in one]

    def key(self, u):
        r"""
        Return a tuple that is the same for ``u`` and ``-u``.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.key(R.one) == R.key(-R.one)
            True
        """
        u = tuple(int(t) for t in u)
        for t in u:
            if t:
                return u if t > 0 else tuple(-s for s in u)
        return u

    def real_matrix(self, u):
        r"""
        Return the real matrix `\iota(u)` (conjugated so that the center is
        `i`), as a `2 \times 2` NumPy array.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.real_matrix(R.vector(i))
            array([[ 1.73205081,  0.        ],
                   [ 0.        , -1.73205081]])
        """
        return (np.asarray(u, dtype=float) @ self._split).reshape(2, 2)

    def real_matrix_of(self, x):
        r"""
        Return the real matrix `\iota(x)` of an element ``x`` of the algebra,
        which need not lie in the order, as a `2 \times 2` NumPy array.

        The embedding is that of :meth:`real_matrix`. It depends only on the
        algebra and the center, so the arithmetic of every order of the
        algebra with the same center gives the same matrix.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.real_matrix_of(i/2)
            array([[ 0.8660254,  0.       ],
                   [ 0.       , -0.8660254]])
        """
        v = np.array([float(t) for t in self._coordinates.vector(x)])
        return (v @ self._split_map).reshape(2, 2)

    def real_matrices(self, U):
        r"""
        Return the real matrices of the rows of ``U``, as an array of shape
        `(m, 2, 2)`.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: R.real_matrices(np.array([R.one, R.vector(j)])).shape
            (2, 2, 2)
        """
        return (np.asarray(U, dtype=float) @ self._split).reshape(-1, 2, 2)

    def gram_matrix(self, z, weight=1):
        r"""
        Return the Gram matrix of the absolute reduced norm `N_z` centered at
        the point ``z`` of the unit disc, in the basis of ``self``, with the
        weight ``weight`` on the ramified real places.

        This is the quadratic form

        .. MATH::

            N_z(\gamma) = \|h_z^{-1}\iota(\gamma)\|^2 + 2\lambda \sum_{v \ne
            v_1} v(\operatorname{nrd}(\gamma)),

        where `\lambda` is ``weight``. For `\gamma` of reduced norm 1,
        `N_z(\gamma) = 2 \cosh d(z, \gamma 0) + 2\lambda(n - 1)`.

        EXAMPLES:

        Over `\QQ` the identity has `N_0(1) = 2`::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: v = R.one.astype(float)
            sage: round(v @ R.gram_matrix(0) @ v, 10)
            2.0
        """
        w = _disc_to_half_plane(z)
        x, y = w.real, w.imag
        s = math.sqrt(y)
        a, b, c, d = (self._split[:, t] for t in range(4))
        cols = [(a - x * c) / s, (b - x * d) / s, s * c, s * d]
        L = np.column_stack(cols + [math.sqrt(weight) * self._real[:, 4:]])
        return L @ L.T

    def norm_one_vectors(self, V):
        r"""
        Return the rows of the integer matrix ``V`` that are the coordinates
        of elements of reduced norm 1, other than `\pm 1`.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: g = 2 + i
            sage: g.reduced_norm()
            1
            sage: [R.element(v) for v in R.norm_one_vectors(np.array([R.one, R.vector(g), R.vector(i)]))]
            [2 + i]
        """
        if not len(V):
            return []
        V = np.asarray(V, dtype=np.int64)
        values = np.einsum('mi,ij,mj->m', V, self._trace_form, V)
        one = [int(t) for t in self.one]
        result = []
        for v in V[values == 2 * self.degree]:
            if self.is_plus_minus_one(v):
                continue
            if [int(t) for t in self.multiply(v, self.conjugate(v))] == one:
                result.append(v)
        return result

    def places(self, x):
        r"""
        Return the images of the element ``x`` of the field under the real
        places, in the order of ``F.real_embeddings()``, as floats.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - 2)
            sage: R = _OrderArithmetic(maximal_order(indefinite_quaternion_algebra(F, [F.ideal(w)])), (0, 1))
            sage: [round(t, 6) for t in R.places(w)]
            [-1.414214, 1.414214]
        """
        F = self._coordinates.field
        return [float(phi(F(x))) for phi in self._places]

    def elements_of_norm(self, V, nu):
        r"""
        Return the rows of the integer matrix ``V`` that are the coordinates
        of elements of reduced norm ``nu``.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: [R.element(v) for v in R.elements_of_norm(np.array([R.vector(1 + i), R.vector(j)]), -2)]
            [1 + i]
        """
        if not len(V):
            return []
        F = self._coordinates.field
        nu = F(nu)
        target = [int(t) for t in self.vector(nu)]
        V = np.asarray(V, dtype=np.int64)
        values = np.einsum('mi,ij,mj->m', V, self._trace_form, V)
        result = []
        for v in V[values == 2 * int(nu.trace())]:
            if [int(t) for t in self.multiply(v, self.conjugate(v))] == target:
                result.append(v)
        return result

    def ideal_basis(self, generators):
        r"""
        Return an integer matrix whose rows are the coordinates of a basis of
        the right ideal of the order generated by the elements with the
        coordinates ``generators``.

        The basis is reduced with LLL for the form of :meth:`gram_matrix` at
        `0`.

        EXAMPLES:

        The right ideal `5\mathcal O` has index `5^4` in `\mathcal O`::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: abs(matrix(ZZ, R.ideal_basis([R.vector(B(5))])).det())
            625
        """
        rows = np.vstack([self.left_matrix(g) for g in generators])
        dim = self.dimension
        M = pari.matrix(dim, len(rows), [int(rows[j, i]) for i in range(dim)
                                         for j in range(len(rows))])
        H = pari.mathnf(M)
        basis = np.array([[int(H[j][i]) for i in range(dim)] for j in range(dim)],
                         dtype=object)
        return self._reduced_basis(basis)

    def _reduced_basis(self, basis):
        r"""
        Return the basis with the integer coordinates ``basis`` (the rows of
        an array) of a sublattice of the order, reduced with LLL for the
        form of :meth:`gram_matrix` at `0`.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: V = R._reduced_basis(np.array([[1, 5, 0, 0], [0, 1, 0, 0], [0, 0, 1, 7], [0, 0, 0, 1]], dtype=object))
            sage: abs(matrix(ZZ, V).det())
            1
        """
        dim = self.dimension
        basis = np.asarray(basis, dtype=object)
        G = self.gram_matrix(0)
        gram = basis.astype(float) @ G @ basis.astype(float).T
        U = pari.qflllgram(pari.matrix(dim, dim, [float(gram[i, j]) for i in range(dim)
                                                  for j in range(dim)]))
        U = np.array([[int(U[j][i]) for j in range(dim)] for i in range(dim)], dtype=object)
        return np.array(U.T @ basis, dtype=np.int64)

    def sublattice_basis(self, rows):
        r"""
        Return a pair ``(m, V)`` for a lattice `L` of the algebra: the smallest
        positive integer `m` such that `mL` lies in the order, and an integer
        matrix whose rows are the coordinates of a basis of `mL`, reduced
        with LLL for the form of :meth:`gram_matrix` at `0`.

        INPUT:

        - ``rows`` -- a matrix whose rows are the coordinates, for the
          algebra (as in
          :meth:`~hilbert_modular_forms.quaternion.QuaternionLatticeNF.basis_matrix`),
          of a `\ZZ`-basis of `L`

        EXAMPLES:

        The lattice `\frac 12 \mathcal O`::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: O = maximal_order(B)
            sage: R = _OrderArithmetic(O, (0, 1))
            sage: m, V = R.sublattice_basis(O.basis_matrix() / 2)
            sage: m, abs(matrix(ZZ, V).det())
            (2, 1)
        """
        M = matrix(QQ, rows) * self._inverse
        m = M.denominator()
        basis = np.array([[int(t) for t in row] for row in (m * M).rows()], dtype=object)
        return ZZ(m), self._reduced_basis(basis)

    def short_vectors(self, z, rho, nu=1, basis=None):
        r"""
        Return the coordinates of some elements `\gamma` of the order, up to
        sign, as the rows of an integer matrix: among them are all the
        elements of reduced norm ``nu`` with `d(z, \gamma 0) \le` ``rho``.

        If ``basis`` is given, an integer matrix whose rows are the
        coordinates of a basis of a sublattice, such as
        :meth:`ideal_basis`, only the elements of the sublattice are
        returned. For a right ideal of norm `(\nu)` the search is then as
        fast as for `\nu = 1`.

        The reduced norm ``nu`` must be positive at the ramified real places.
        If it is negative at the split place, `\gamma` acts on the upper
        half-plane by an orientation reversing map, and the distance is
        that of this map.

        ALGORITHM:

        These are the vectors with `N_z(\gamma) \le 2 \cosh \rho +
        2\lambda(n - 1)` for the weight `\lambda = \cosh \rho` on the ramified
        places (see :meth:`gram_matrix`). Elements of reduced norm 1 have
        `\sum_{v \ne v_1} v(\operatorname{nrd}(\gamma)) = n - 1`, so any weight
        finds them all; this one makes the number of lattice vectors grow
        like `\cosh^2 \rho` instead of `\cosh^{2n} \rho`.

        EXAMPLES::

            sage: from hilbert_modular_forms import indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _OrderArithmetic
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: R = _OrderArithmetic(maximal_order(B), (0, 1))
            sage: V = R.short_vectors(0, 1)
            sage: any(R.is_plus_minus_one(v) for v in V)
            True
        """
        if nu == 1:
            split, ramified = 1.0, self.degree - 1
        else:
            values = self.places(nu)
            split, ramified = abs(values[0]), sum(values[1:])
        # This weight makes the volume of the ellipsoid, and so the number of
        # lattice points, smallest.
        weight = (self.degree - 1) * split * math.cosh(rho) / ramified if ramified else 1.0
        bound = (2 * split * math.cosh(rho) + 2 * weight * ramified) * (1 + _TOLERANCE)
        G = self.gram_matrix(z, weight)
        if basis is not None:
            G = basis.astype(float) @ G @ basis.astype(float).T
        dim = self.dimension
        Gp = pari.matrix(dim, dim, [float(G[i, j]) for i in range(dim) for j in range(dim)])
        result = pari.qfminim(Gp, float(bound), _MAX_VECTORS, 2)
        count = int(result[0])
        if count >= 2 * _MAX_VECTORS:
            raise RuntimeError("too many lattice vectors")
        if not count:
            return np.zeros((0, dim), dtype=np.int64)
        V = np.array(result[2].mattranspose().sage(), dtype=np.int64)
        return V if basis is None else V @ basis


class ArithmeticFuchsianGroup(UniqueRepresentation, SageObject):
    r"""
    The group `\Gamma = \mathcal O^1/\{\pm 1\}` of the units of reduced norm 1
    of a maximal order `\mathcal O`, modulo `\pm 1`, acting on the upper
    half-plane.

    The quaternion algebra must be split at the first real place of its
    field (in the order of ``F.real_embeddings()``) and ramified at the other
    real places, as the algebras of
    :func:`~hilbert_modular_forms.quaternion.indefinite_quaternion_algebra`,
    and it must be a division algebra, so that `\Gamma` is cocompact.

    INPUT:

    - ``O`` -- a maximal order of such an algebra
    - ``center`` -- (optional) a pair `(x, y)` with `y > 0`: the center
      `x + iy` of the Dirichlet domain, in the upper half-plane of the
      embedding at the split place; it must have a trivial stabilizer. The
      default is :data:`DEFAULT_CENTER`.

    EXAMPLES:

    The real subfield of `\QQ(\zeta_7)` gives the `(2, 3, 7)` triangle
    group, whose coarea `1/42` is the smallest one of all Fuchsian groups::

        sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^3 + x^2 - 2*x - 1)
        sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(F)))
        sage: G.coarea(), G.signature()
        (1/42, (0, (2, 3, 7)))

    The domain has five sides: two are paired by an element of order 7 and
    two by an element of order 3, while the fifth is cut in two by the fixed
    point of an element of order 2. The relations come from the cycles of
    vertices: the three elliptic points and one cycle of three vertices.
    They hold exactly, up to sign, in `\mathcal O^1`::

        sage: g = G.generators()
        sage: len(g), sorted(len(r) for r in G.relations())
        (3, [2, 3, 3, 7])
        sage: [prod(g[abs(t) - 1]^sign(t) for t in r) in [1, -1] for r in G.relations()]
        [True, True, True, True]

    Every element is a word in the generators::

        sage: gamma = g[0] * g[1]^2 * g[2]
        sage: word = G.word(gamma); word
        [...]
        sage: prod(g[abs(t) - 1]^sign(t) for t in word) in [gamma, -gamma]
        True

    TESTS::

        sage: Q = NumberField(x - 1, 'a')
        sage: ArithmeticFuchsianGroup(maximal_order(QuaternionAlgebra(Q, -1, 1)))
        Traceback (most recent call last):
        ...
        ValueError: the quaternion algebra must be a division algebra
    """
    @staticmethod
    def __classcall__(cls, O, center=None):
        r"""
        Normalize the input, so that equal input gives the same group.

        TESTS::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import DEFAULT_CENTER
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: ArithmeticFuchsianGroup(O) is ArithmeticFuchsianGroup(O, DEFAULT_CENTER)
            True
        """
        if center is None:
            center = DEFAULT_CENTER
        center = (float(center[0]), float(center[1]))
        return super().__classcall__(cls, O, center)

    def __init__(self, O, center):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: ArithmeticFuchsianGroup(O, (0, -1))
            Traceback (most recent call last):
            ...
            ValueError: the center must lie in the upper half-plane
        """
        if center[1] <= 0:
            raise ValueError("the center must lie in the upper half-plane")
        B = O.algebra()
        if B.discriminant().is_one() and B.base_ring().degree() == 1:
            raise ValueError("the quaternion algebra must be a division algebra")
        self._order = O
        self._center = center
        self._arithmetic = _OrderArithmetic(O, center)

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: ArithmeticFuchsianGroup(O)
            Group of units of reduced norm 1 modulo +-1 of Order of Quaternion Algebra (3, -1) with base ring Number Field in a with defining polynomial x - 1 generated over Z_F by (1/2 + 1/2*i + 1/2*j + 1/2*k, i, j, k)
        """
        return f"Group of units of reduced norm 1 modulo +-1 of {self._order}"

    def order(self):
        r"""
        Return the maximal order `\mathcal O`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: ArithmeticFuchsianGroup(O).order() is O
            True
        """
        return self._order

    def algebra(self):
        r"""
        Return the quaternion algebra of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3])
            sage: ArithmeticFuchsianGroup(maximal_order(B)).algebra() is B
            True
        """
        return self._order.algebra()

    def base_field(self):
        r"""
        Return the totally real field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))).base_field() is Q
            True
        """
        return self._order.base_field()

    @cached_method
    def coarea(self):
        r"""
        Return the area of `\Gamma\backslash\mathcal H` divided by `2\pi`.

        By Shimizu's formula it is

        .. MATH::

            2^{2-n} |\zeta_F(-1)| \prod_{\mathfrak p \mid D} (N\mathfrak p - 1),

        where `D` is the discriminant of the algebra. For a group of
        signature `(g; e_1, \ldots, e_t)` it is also `2g - 2 + \sum_i (1 -
        1/e_i)`.

        EXAMPLES:

        The cubic field of discriminant 1101 of Greenberg and Voight, whose
        group has the signature `(1; 2, 2, 3, 3, 3, 3, 3)`::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
            sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(F)))
            sage: G.coarea(), 2*1 - 2 + 2*(1 - 1/2) + 5*(1 - 1/3)
            (13/3, 13/3)
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        F = self.base_field()
        D = self.algebra().discriminant()
        phi = prod((P.norm() - 1 for P, _ in D.factor()), ZZ.one())
        zeta = TotallyRealFieldData(F).zeta_minus_one()
        return QQ(2) ** (2 - F.degree()) * abs(zeta) * phi

    def _search(self, z, rho):
        r"""
        Return the coordinates of the elements `\gamma \ne \pm 1` of reduced
        norm 1 with `d(z, \gamma 0) \le` ``rho``, up to sign, and maybe a few
        more.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: R = G._arithmetic
            sage: all(R.element(v).reduced_norm() == 1 for v in G._search(0, 2))
            True
        """
        R = self._arithmetic
        return R.norm_one_vectors(R.short_vectors(z, rho))

    def _domain(self):
        r"""
        Return the elements whose isometric circles bound the Dirichlet
        domain, and the exterior domain data.

        See the module documentation for the algorithm.

        OUTPUT: a pair ``(elements, domain)``: the list of the coordinates of
        the side-pairing elements, one for each side in counterclockwise
        order, and the dictionary of :func:`_exterior_domain`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: elements, domain = ArithmeticFuchsianGroup(O)._domain()
            sage: len(elements) == len(domain['vertices']), domain['compact']
            (True, True)

        TESTS:

        Over `\QQ(\sqrt{10})`, for the algebra ramified at a prime above 3,
        the second curve of level `(2, \sqrt{10})` belongs to the ideal `(5,
        \sqrt{10})`. Its domain once had the right area up to `4 \cdot
        10^{-9}`, but a tiny piece was not cut off, so that four sides were
        not paired. The two curves belong to the same ideal class, so their
        groups have the same signature::

            sage: from hilbert_modular_forms import ShimuraCurveHomology
            sage: F.<a> = NumberField(x^2 - 10)
            sage: B = indefinite_quaternion_algebra(F, [F.ideal(3, a + 2)])
            sage: H = ShimuraCurveHomology(B, F.ideal(2, a))
            sage: [C.narrow_class_ideal() for C in H.components()]
            [Fractional ideal (1), Fractional ideal (5, a)]
            sage: [C.group().signature() for C in H.components()]
            [(0, (2, 2, 2, 2, 2, 2, 3, 3)), (0, (2, 2, 2, 2, 2, 2, 3, 3))]
        """
        if '_domain_data' in self.__dict__:
            return self._domain_data
        R = self._arithmetic
        n = R.degree
        target = float(self.coarea())
        elements = {}

        def add(v):
            for u in (v, R.conjugate(v)):
                elements.setdefault(R.key(u), np.asarray(u, dtype=np.int64))

        def exterior():
            keys = list(elements)
            data = _exterior_domain(R.real_matrices(np.array([elements[k] for k in keys])))
            data['keys'] = [keys[t] for t in data['sides']]
            return data

        # first the elements that move the center a little
        rho = 1.0
        while True:
            vectors = R.short_vectors(0, rho)
            for v in R.norm_one_vectors(vectors):
                add(v)
            if len(vectors) > 20000 or (len(elements) >= 3 and exterior()['compact']):
                break
            rho += 0.5
        searched = set()
        pairing_rounds = 0
        ray = [1.0]
        while True:
            data = exterior()
            elements = {k: elements[k] for k in data['keys']}
            # a tiny missing piece hardly changes the area, so the sides must
            # also be paired
            area_found = data['compact'] and \
                abs(data['area'] / (2 * math.pi) - target) < 1e-7 * max(1, target)
            if area_found and self._pairing_error([elements[k] for k in data['keys']],
                                                  data) < _PAIRING_TOLERANCE:
                break
            if pairing_rounds < 50:
                new = self._pairing_step([elements[k] for k in data['keys']], data)
                if new:
                    for v in new:
                        add(v)
                    pairing_rounds += 1
                    continue
            pairing_rounds = 0
            if data['compact']:
                found = self._cut_vertices(data, elements, searched, add)
                if not found and area_found:
                    raise RuntimeError("the sides of the domain are not paired")
                if not found:
                    raise RuntimeError("the area of the domain is %s instead of %s"
                                       % (data['area'] / (2 * math.pi), target))
            elif not self._cut_vertices(data, elements, searched, add, ray[0]):
                if self._cut_free_arc(elements, add, ray[0]):
                    ray[0] = max(1.0, ray[0] - 1)
                else:
                    ray[0] += 0.25
        result = ([elements[k] for k in data['keys']], data)
        self._domain_data = result
        return result

    def _pairing_error(self, elements, data):
        r"""
        Return the largest distance, in the unit disc, between the image of
        an end of a side under the element of the side and the matching end
        of the partner side; infinity if a side has no partner.

        INPUT:

        - ``elements`` -- the coordinates of the elements of the sides
        - ``data`` -- the dictionary of :func:`_exterior_domain` for them,
          for a compact exterior domain

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: elements, data = G._domain()
            sage: G._pairing_error(elements, data) < 1e-12
            True
        """
        R = self._arithmetic
        position = {key: t for t, key in enumerate(data['keys'])}
        corners = data['vertices']
        error = 0.0
        for t, g in enumerate(elements):
            s = position.get(R.key(R.conjugate(g)))
            if s is None:
                return math.inf
            start, end = corners[t - 1], corners[t]
            ends = (end, start) if s == t else (corners[s], corners[s - 1])
            m = R.real_matrix(g)
            error = max(error, abs(_act_on_disc(m, start) - ends[0]),
                        abs(_act_on_disc(m, end) - ends[1]))
        return error

    def _pairing_step(self, elements, data):
        r"""
        Return new elements that cut off the ends of the sides that are not
        paired.

        For a side on `I(g)` with an end `P`, the point `g(P)` lies on
        `I(g^{-1})`; if it is outside the exterior domain, then reducing it
        gives `h \in \langle G\rangle` with `h g(P)` closer to `0`, and `hg`
        cuts off `P` (Voight's Algorithm 4.7, Step 5). An end on the unit
        circle is replaced by a point of the side close to it.

        INPUT:

        - ``elements`` -- the coordinates of the elements of the sides
        - ``data`` -- the dictionary of :func:`_exterior_domain` for them

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: elements, data = G._domain()
            sage: G._pairing_step(elements, data)
            []
        """
        R = self._arithmetic
        mats = R.real_matrices(np.array(elements))
        A, B = _disc_coefficients(mats)
        Ac, Bc = np.conj(A), np.conj(B)
        new = {}
        known = {R.key(g) for g in elements}
        for t, (start, end) in enumerate(data['ends']):
            g = elements[t]
            for z, other in ((start, end), (end, start)):
                if abs(z) > 1 - 1e-6:
                    # a point of the side close to the end at infinity
                    w, v = 2 * z / (1 + abs(z) ** 2), 2 * other / (1 + abs(other) ** 2)
                    w = w + 1e-3 * (v - w) / abs(v - w)
                    z = w / (1 + math.sqrt(max(0.0, 1 - abs(w) ** 2)))
                point = (A[t] * z + B[t]) / (Bc[t] * z + Ac[t])
                current = g
                moved = False
                while True:
                    images = (A * point + B) / (Bc * point + Ac)
                    s = int(np.argmin(np.abs(images)))
                    if not abs(images[s]) < abs(point) * (1 - _TOLERANCE):
                        break
                    point = images[s]
                    current = R.multiply(elements[s], current)
                    moved = True
                if moved and not R.is_plus_minus_one(current):
                    key = R.key(current)
                    if key not in known:
                        new[key] = current
        return list(new.values())

    def _cut_vertices(self, data, elements, searched, add, limit=None):
        r"""
        Search for elements that cut off a vertex of the exterior domain
        ``data``, nearest vertex first, and add the elements found at the
        first vertex that can be cut off.

        Only the vertices inside the disc, at distance at most ``limit``
        from `0` if it is given, are tried. Return whether a vertex was cut
        off.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: elements, data = G._domain()
            sage: G._cut_vertices(data, elements, set(), [].append)
            False
        """
        R = self._arithmetic
        n = R.degree
        keys = data['keys']
        k = len(keys)
        corners = []
        for t in range(k):
            z = data['ends'][t][1]
            # a vertex where side t meets side t + 1 inside the disc
            if abs(z) < 1 - 1e-6 and abs(data['ends'][(t + 1) % k][0] - z) < 1e-9:
                corners.append((abs(z), z, (keys[t], keys[(t + 1) % k])))
        corners.sort(key=lambda c: c[0])
        for r, z, vertex_key in corners:
            if limit is not None and 2 * math.atanh(r) > limit:
                break
            if vertex_key in searched:
                continue
            searched.add(vertex_key)
            if self._cut_point(z, 2 * math.atanh(r), add):
                return True
        return False

    def _cut_point(self, z, rho, add):
        r"""
        Search for the elements `\gamma` with `d(z, \gamma 0) \le` ``rho``,
        add them all, and return whether one of them cuts off the point
        ``z``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: found = []
            sage: G._cut_point(0.9, 2.5, found.append), len(found) > 0
            (True, True)
        """
        R = self._arithmetic
        found = False
        for v in self._search(z, rho):
            add(v)
            if not found:
                for u in (v, R.conjugate(v)):
                    if abs(_act_on_disc(R.real_matrix(u), z)) < abs(z) * (1 - _TOLERANCE):
                        found = True
        return found

    def _cut_free_arc(self, elements, add, rho):
        r"""
        Search for elements that cut off the point at distance ``rho`` from
        `0` on the ray through the middle of the largest free arc of the
        exterior domain of ``elements``.

        All the elements found are added. Return whether the point was cut
        off.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: found = {}
            sage: G._cut_free_arc({}, lambda v: found.setdefault(len(found), v), 3.0)
            True
        """
        R = self._arithmetic
        n = R.degree
        if elements:
            arcs = _free_arcs(R.real_matrices(np.array(list(elements.values()))))
        else:
            arcs = [(0.0, 2 * math.pi)]
        arcs.sort(key=lambda arc: arc[0] - arc[1])
        theta = (arcs[0][0] + arcs[0][1]) / 2
        z = math.tanh(rho / 2) * complex(math.cos(theta), math.sin(theta))
        return self._cut_point(z, rho, add)

    @cached_method
    def _side_pairing(self):
        r"""
        Return the sides of the fundamental domain with their pairing.

        An element of order 2 maps its side onto itself; this side is cut in
        two at the fixed point, which becomes a vertex with angle `\pi`.

        OUTPUT: a dictionary with the keys

        - ``'vertices'`` -- the vertices in the unit disc, in
          counterclockwise order; side `t` goes from vertex `t` to vertex
          `t + 1`
        - ``'angles'`` -- the interior angles at the vertices
        - ``'elements'`` -- the coordinates of the element `g_t` of side `t`,
          which maps it onto side `\sigma(t)`
        - ``'partner'`` -- the list of the `\sigma(t)`

        EXAMPLES:

        Over `\QQ` with discriminant 6, the domain has eight sides, and two of
        them are cut in two by the fixed points of elements of order 2::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: S = ArithmeticFuchsianGroup(O)._side_pairing()
            sage: len(S['vertices']), sorted(S['angles'])[-2:] == [pi.n(), pi.n()]
            (10, True)
        """
        R = self._arithmetic
        elements, data = self._domain()
        k = len(elements)
        keys = data['keys']
        position = {key: t for t, key in enumerate(keys)}
        corners = data['vertices']
        vertices, angles, side_elements, partner_of = [], [], [], []
        first_side = []
        for t in range(k):
            g = elements[t]
            start, end = corners[t - 1], corners[t]
            s = position.get(R.key(R.conjugate(g)))
            if s is None:
                raise RuntimeError("a side of the domain is not paired")
            m = R.real_matrix(g)
            if s == t:
                # rotation of order 2 about the midpoint of the side
                ends = (end, start)
                fixed = self._fixed_point(m)
            else:
                ends = (corners[s], corners[s - 1])
                fixed = None
            images = (_act_on_disc(m, start), _act_on_disc(m, end))
            if any(abs(images[e] - ends[e]) > _PAIRING_TOLERANCE for e in range(2)):
                raise RuntimeError("the sides of the domain are not paired")
            first_side.append(len(vertices))
            vertices.append(start)
            angles.append(data['angles'][t - 1])
            side_elements.append(g)
            if fixed is not None:
                vertices.append(fixed)
                angles.append(math.pi)
                side_elements.append(g)
            partner_of.append(s)
        K = len(vertices)
        partner = [None] * K
        for t in range(k):
            u = first_side[t]
            s = partner_of[t]
            if s == t:
                partner[u], partner[u + 1] = u + 1, u
            else:
                partner[u] = first_side[s]
        return {'vertices': vertices, 'angles': angles, 'elements': side_elements,
                'partner': partner}

    @staticmethod
    def _fixed_point(m):
        r"""
        Return the fixed point in the unit disc of the elliptic real matrix
        ``m`` of determinant 1.

        EXAMPLES::

            sage: import numpy as np
            sage: from hilbert_modular_forms.fuchsian_group import ArithmeticFuchsianGroup
            sage: m = np.array([[0., -1.], [1., 0.]])
            sage: abs(ArithmeticFuchsianGroup._fixed_point(m)) < 1e-12
            True
        """
        (a, b), (c, d) = m
        root = complex(0, math.sqrt(max(0.0, 4 - (a + d) ** 2)))
        w = ((a - d) + root) / (2 * c)
        if w.imag < 0:
            w = ((a - d) - root) / (2 * c)
        return (w - 1j) / (w + 1j)

    @cached_method
    def _presentation_data(self):
        r"""
        Return the generators, the letters of the sides and the relations.

        One generator is chosen for each pair of paired sides. The letter of
        side `t` is `\pm(j + 1)`, with sign `+` when side `t` gives the
        generator `j` and `-` when its partner does.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: gens, letters, relations, orders = ArithmeticFuchsianGroup(O)._presentation_data()
            sage: len(gens), sorted(orders)
            (5, [1, 1, 2, 2, 3, 3])
        """
        R = self._arithmetic
        S = self._side_pairing()
        partner, elements = S['partner'], S['elements']
        K = len(partner)
        gens, letters = [], [None] * K
        for t in range(K):
            if letters[t] is None:
                gens.append(elements[t])
                letters[t] = len(gens)
                letters[partner[t]] = -len(gens)
        seen = set()
        relations, orders = [], []
        for t in range(K):
            if t in seen:
                continue
            cycle = [t]
            while True:
                u = (partner[cycle[-1]] + 1) % K
                if u == t:
                    break
                cycle.append(u)
            seen.update(cycle)
            total = sum(S['angles'][u] for u in cycle)
            e = 2 * math.pi / total
            order = round(e)
            if order < 1 or abs(e - order) > 1e-6:
                raise RuntimeError("the angles of a cycle add up to %s" % total)
            word = [letters[u] for u in reversed(cycle)] * order
            relations.append(word)
            orders.append(order)
        for word in relations:
            v = R.one
            for t in word:
                g = gens[abs(t) - 1]
                v = R.multiply(v, g if t > 0 else R.conjugate(g))
            if not R.is_plus_minus_one(v):
                raise RuntimeError("a relation does not hold")
        return gens, letters, relations, orders

    def generators(self):
        r"""
        Return the generators of `\Gamma`: one side-pairing element for each
        pair of paired sides of the fundamental domain.

        They are elements of the quaternion algebra, of reduced norm 1,
        defined up to sign.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: g = ArithmeticFuchsianGroup(O).generators()
            sage: len(g), all(u in O and u.reduced_norm() == 1 for u in g)
            (5, True)
        """
        R = self._arithmetic
        return [R.element(g) for g in self._presentation_data()[0]]

    def relations(self):
        r"""
        Return the relations among the generators, as lists of integers in
        Tietze notation: `j` stands for the generator number `j` (counted
        from 1) and `-j` for its inverse.

        There is one relation for each cycle of vertices of the fundamental
        domain: `h = 1` for an accidental cycle, and `h^e = 1` for an
        elliptic cycle of order `e`. The relations hold up to sign in
        `\mathcal O^1`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: g = G.generators()
            sage: [prod(g[abs(t) - 1]^sign(t) for t in r) in [1, -1] for r in G.relations()]
            [True, True, True, True, True, True]
        """
        return [list(r) for r in self._presentation_data()[2]]

    def presentation(self):
        r"""
        Return ``self`` as a finitely presented group.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: P = ArithmeticFuchsianGroup(O).presentation()
            sage: P.abelian_invariants()
            (2, 3)
        """
        from sage.groups.free_group import FreeGroup
        gens = self._presentation_data()[0]
        free = FreeGroup(len(gens))
        return free / [free(r) for r in self.relations()]

    def signature(self):
        r"""
        Return the signature `(g; e_1, \ldots, e_t)` of ``self``: the genus of
        `\Gamma\backslash\mathcal H` and the orders of the elliptic points.

        EXAMPLES:

        The examples of Greenberg and Voight, the cubic fields of
        discriminant 1101, 1369 and 961::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: for f in [x^3 - x^2 - 9*x + 12, x^3 - x^2 - 12*x - 11, x^3 - x^2 - 10*x + 8]:  # long time
            ....:     B = indefinite_quaternion_algebra(NumberField(f, 'w'))
            ....:     print(ArithmeticFuchsianGroup(maximal_order(B)).signature())
            (1, (2, 2, 3, 3, 3, 3, 3))
            (1, (2, 2, 2, 3, 3, 3))
            (2, (2, 2, 2, 2, 3))

        The cubic field of discriminant 2057 of Voight's ANTS paper has the
        totally positive unit `-w^2 + 2w + 12`, which is not a square. So
        `\mathcal O^1/\{\pm 1\}` has index 2 in Voight's group `\mathcal
        O^\times_+/\ZZ_F^\times`, of signature `(1; 2^5, 3^2)`, and its
        coarea is twice as large, `2 \cdot 23/6`. Each point of order 3 gives
        two points, as do three of the five points of order 2::

            sage: F.<w> = NumberField(x^3 - 11*x - 11)
            sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(F)))
            sage: G.signature(), G.coarea()  # long time
            ((2, (2, 2, 2, 2, 2, 2, 3, 3, 3, 3)), 23/3)
        """
        S = self._side_pairing()
        gens, letters, relations, orders = self._presentation_data()
        cycles = len(orders)
        pairs = len(S['partner']) // 2
        genus = (1 - cycles + pairs) // 2
        if 1 - cycles + pairs != 2 * genus:
            raise RuntimeError("the Euler characteristic is not even")
        elliptic = tuple(sorted(e for e in orders if e > 1))
        if 2 * genus - 2 + sum(1 - QQ((1, e)) for e in elliptic) != self.coarea():
            raise RuntimeError("the signature does not match the coarea")
        return (genus, elliptic)

    def genus(self):
        r"""
        Return the genus of the Shimura curve `\Gamma\backslash\mathcal H`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 7]))
            sage: ArithmeticFuchsianGroup(O).genus()
            1
        """
        return self.signature()[0]

    def fundamental_domain(self):
        r"""
        Return the vertices of the Dirichlet domain, in the unit disc, in
        counterclockwise order.

        The center of the domain is `0`. The disc is the image of the upper
        half-plane of the embedding at the split place under `z \mapsto (z -
        p)/(z - \bar p)`, where `p` is the center given to the group.
        A side with an element of order 2 is cut in two at the fixed point,
        which is also a vertex.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: V = ArithmeticFuchsianGroup(O).fundamental_domain()
            sage: len(V), all(abs(z) < 1 for z in V)
            (10, True)
        """
        return [CDF(z) for z in self._side_pairing()['vertices']]

    def plot(self, **options):
        r"""
        Return a picture of the fundamental domain in the unit disc.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: ArithmeticFuchsianGroup(O).plot()
            Graphics object consisting of 3 graphics primitives
        """
        from sage.plot.circle import circle
        from sage.plot.hyperbolic_polygon import hyperbolic_polygon
        V = self.fundamental_domain()
        options.setdefault('model', 'PD')
        return circle((0, 0), 1, color='black') + hyperbolic_polygon(V, **options)

    def _letters_of_sides(self):
        r"""
        Return the side-pairing elements of the unsplit sides with their
        letters and real matrices, for the reduction.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: elements, letters, mats, lefts = ArithmeticFuchsianGroup(O)._letters_of_sides()
            sage: sorted(letters)
            [-5, -3, -2, 1, 2, 3, 4, 5]
        """
        if '_reduction_data' in self.__dict__:
            return self._reduction_data
        R = self._arithmetic
        S = self._side_pairing()
        letters = self._presentation_data()[1]
        elements, side_letters = [], []
        seen = set()
        for t, g in enumerate(S['elements']):
            key = R.key(g)
            if key in seen:
                continue
            seen.add(key)
            elements.append(g)
            side_letters.append(letters[t])
        mats = R.real_matrices(np.array(elements))
        lefts = [R.left_matrix(g) for g in elements]
        self._reduction_data = (elements, side_letters, mats, lefts)
        return self._reduction_data

    def _reduce(self, v):
        r"""
        Return a word for the element with the coordinates ``v``.

        OUTPUT: the list of letters of a word whose product is `\pm v`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: G._reduce(G._arithmetic.one)
            []
        """
        R = self._arithmetic
        elements, letters, mats, lefts = self._letters_of_sides()
        current = np.asarray(v)
        m = R.real_matrix(current)
        size = float((m * m).sum())
        word = []
        while True:
            products = mats @ m
            sizes = (products * products).sum(axis=(1, 2))
            t = int(np.argmin(sizes))
            if not sizes[t] < size * (1 - 1e-12):
                break
            if current.dtype != object and \
                    int(np.abs(current).max()) * int(np.abs(lefts[t]).sum(axis=0).max()) < 2 ** 62:
                current = current @ lefts[t]
            else:
                current = R.multiply(elements[t], current)
            m = R.real_matrix(current)
            size = float((m * m).sum())
            word.append(-letters[t])
        if not R.is_plus_minus_one(current):
            raise RuntimeError("the reduction did not end at 1")
        return word

    def word(self, gamma):
        r"""
        Return a word in the generators that is equal to ``gamma`` up to sign.

        INPUT:

        - ``gamma`` -- an element of the order of reduced norm 1

        OUTPUT: a list of integers in Tietze notation, as in :meth:`relations`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: G = ArithmeticFuchsianGroup(maximal_order(B))
            sage: gamma = 2 + i; w = G.word(gamma)
            sage: g = G.generators()
            sage: prod(g[abs(t) - 1]^sign(t) for t in w) in [gamma, -gamma]
            True

        TESTS::

            sage: G.word(2*i)
            Traceback (most recent call last):
            ...
            ValueError: the element must have reduced norm 1
        """
        gamma = self.algebra()(gamma)
        if gamma.reduced_norm() != 1:
            raise ValueError("the element must have reduced norm 1")
        return self._reduce(self._arithmetic.vector(gamma))

    def _reduce_point(self, z):
        r"""
        Return `(u, u(z))` with `u \in \Gamma` such that `u(z)` lies in the
        fundamental domain, for a point ``z`` of the unit disc.

        `u` is given by its coordinates.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: from hilbert_modular_forms.fuchsian_group import _act_on_disc
            sage: x = polygen(QQ, 'x')
            sage: O = maximal_order(indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: u, w = G._reduce_point(0.99)
            sage: bool(abs(w) < 0.9), bool(abs(_act_on_disc(G._arithmetic.real_matrix(u), 0.99) - w) < 1e-6)
            (True, True)
        """
        R = self._arithmetic
        elements, letters, mats, lefts = self._letters_of_sides()
        A, B = _disc_coefficients(mats)
        Ac, Bc = np.conj(A), np.conj(B)
        u = R.one
        point = complex(z)
        while True:
            images = (A * point + B) / (Bc * point + Ac)
            s = int(np.argmin(np.abs(images)))
            if not abs(images[s]) < abs(point) * (1 - _TOLERANCE):
                return u, point
            point = complex(images[s])
            u = R.multiply(elements[s], u)

    def _balanced_generator(self, pi):
        r"""
        Return `\pi \eta^2`, for a unit `\eta` of `\ZZ_F` such that the values
        of `\pi \eta^2` at the ramified real places are about equal.

        The number of lattice points that :meth:`_element_of_norm` meets is
        about proportional to `\pi_1 (\pi_2 + \cdots + \pi_n)^{n-1}`, where
        `\pi_v` is the value at the `v`-th real place. For a given norm this
        is smallest when `\pi_2 = \cdots = \pi_n`, but it does not change
        when `\pi_1` is divided by `t^{n-1}` and the other values are
        multiplied by `t`. So the search also keeps the logarithms of the
        values close to their mean, `\log N(\pi)/n`, by a small penalty; at
        this mean both costs are smallest. Without it, the values, and the
        coefficients of `\pi\eta^2`, can become huge.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 - x^2 - 9*x + 12)
            sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(F)))
            sage: pi = 8*w^2 + 15*w - 31
            sage: [round(t, 2) for t in G._arithmetic.places(pi)]
            [0.04, 6.87, 67.09]
            sage: b = G._balanced_generator(pi)
            sage: F.ideal(b) == F.ideal(pi), (b/pi).is_square()
            (True, True)
            sage: [round(t, 2) for t in G._arithmetic.places(b)]
            [108.94, 0.86, 0.2]

        The sum of the values at the ramified places, which bounds the
        search, goes from about 74 to about 1.

        TESTS:

        Over the field 3.3.321.1 of the LMFDB, a first version of this search,
        without the penalty, drifted to a generator of this prime of norm 3
        with coefficients of about `10^{51}`::

            sage: K.<v> = NumberField(x^3 - x^2 - 4*x + 1)
            sage: H = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(K)))
            sage: b = H._balanced_generator(-2*v + 5)
            sage: K.ideal(b) == K.ideal(-2*v + 5), max(abs(c) for c in b.list()) < 10
            (True, True)
        """
        import itertools
        from hilbert_modular_forms.field import TotallyRealFieldData
        F = self.base_field()
        units = [F(u) ** 2 for u in TotallyRealFieldData(F).units()]
        if not units:
            return pi
        R = self._arithmetic
        logs = np.array([[math.log(abs(t)) for t in R.places(u)] for u in units])
        start = np.array([math.log(abs(t)) for t in R.places(pi)])
        center = start.mean()

        def cost(e):
            values = start + np.asarray(e) @ logs
            volume = values[0] + (len(values) - 1) * math.log(np.exp(values[1:]).sum())
            return volume + 0.05 * ((values - center) ** 2).sum()

        best = tuple([0] * len(units))
        steps = [e for e in itertools.product([-1, 0, 1], repeat=len(units)) if any(e)]
        improved = True
        while improved:
            improved = False
            for step in steps:
                e = tuple(a + b for a, b in zip(best, step))
                if cost(e) < cost(best) - 1e-9:
                    best, improved = e, True
                    break
        return pi * prod((u ** a for u, a in zip(units, best)), F.one())

    @cached_method
    def _element_of_norm(self, nu, P=None):
        r"""
        Return the coordinates of a small element of the order of reduced norm
        ``nu``.

        INPUT:

        - ``nu`` -- an element of the field that is positive at the ramified
          real places, and a reduced norm of the order (for example a unit,
          or a totally positive generator of an ideal)
        - ``P`` -- (optional) a prime ideal that does not divide the
          discriminant, such that `(\nu)` is a power `P^e`; if it is given,
          the element is not in `P\mathcal O`

        If ``P`` is given, the element is searched in the right ideal `\nu
        \mathcal O + e_{11} \mathcal O` of norm `P^e`, where `e_{11}` is a
        matrix unit modulo `P^e`; each of its elements of reduced norm `\nu`
        generates it. This lattice has index `N(P)^{2e}` in `\mathcal O`, so
        the search does not take longer when `N(P)` grows.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: O = maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: G._arithmetic.element(G._element_of_norm(5)).reduced_norm()
            5
            sage: G._arithmetic.element(G._element_of_norm(-1)).reduced_norm()
            -1
            sage: alpha = G._arithmetic.element(G._element_of_norm(25, Q.ideal(5)))
            sage: alpha.reduced_norm(), alpha/5 in O
            (25, False)
        """
        R = self._arithmetic
        basis = None
        if P is not None:
            F = self.base_field()
            e = F.ideal(nu).valuation(P)
            phi = self._order.local_splitting(P)
            unit = self._order.local_splitting(P ** e).matrix_units()[0][0]
            basis = R.ideal_basis([R.vector(self.algebra()(nu)), R.vector(unit)])
        rho = 1.0
        while rho < 40:
            for v in R.elements_of_norm(R.short_vectors(0, rho, nu, basis), nu):
                if P is None or not all(c in P for c in phi(R.element(v)).list()):
                    return v
            rho += 0.5
        raise RuntimeError("no element of reduced norm %s was found" % nu)

    @cached_method
    def _lattice_element_of_norm(self, L, nu):
        r"""
        Return a small element of reduced norm ``nu`` of the lattice ``L``, as
        an element of the algebra.

        INPUT:

        - ``L`` -- a lattice of the algebra, such as a product of ideals (a
          :class:`~hilbert_modular_forms.quaternion.QuaternionLatticeNF`);
          it need not lie in the order of ``self``
        - ``nu`` -- an element of the field that is positive at the ramified
          real places

        The search is that of :meth:`_element_of_norm`, in the lattice `mL`
        of the order, for the smallest integer `m` with `mL \subseteq
        \mathcal O`. It is fast when the reduced norm of `L` is the ideal
        `(\nu)`, as for the operators between the pieces of a Shimura curve
        (see :mod:`~hilbert_modular_forms.shimura_curve`): then the
        elements found are, up to units of reduced norm 1, the generators of
        `L`.

        EXAMPLES:

        Over the cubic field of discriminant 2057, of narrow class number 2,
        the prime `\mathfrak p = (w + 2)` of norm 3 has no totally positive
        generator: `w + 2` is negative at the split real place and positive
        at the others. A right ideal `J` of norm `\mathfrak p` is generated
        by an element of reduced norm `w + 2`, but not by an element of
        totally positive reduced norm::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 - 11*x - 11)
            sage: O = maximal_order(indefinite_quaternion_algebra(F))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: P = F.ideal(w + 2)
            sage: J = O.right_ideal([w + 2, O.local_splitting(P).matrix_units()[0][0]])
            sage: g = G._lattice_element_of_norm(J, w + 2); g in J, g.reduced_norm(), g * O == J
            (True, w + 2, True)

        TESTS:

        The reduced norms of `B` are positive at the ramified real places::

            sage: G._lattice_element_of_norm(J, -w - 2)
            Traceback (most recent call last):
            ...
            ValueError: the reduced norm must be positive at the ramified real places
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        R = self._arithmetic
        nu = self.base_field()(nu)
        if any(s < 0 for s in TotallyRealFieldData(self.base_field()).signs(nu)[1:]):
            raise ValueError("the reduced norm must be positive at the ramified real places")
        m, basis = R.sublattice_basis(L.basis_matrix())
        target = m ** 2 * nu
        rho = 1.0
        while rho < 40:
            found = R.elements_of_norm(R.short_vectors(0, rho, target, basis), target)
            if found:
                return R.element(found[0]) / m
            rho += 0.5
        raise RuntimeError("no element of reduced norm %s was found in the lattice" % nu)

    def _reduce_on_the_right(self, x):
        r"""
        Return `x u^{-1}`, for the `u \in \Gamma` that brings the point
        `x^{-1}(0)` into the fundamental domain.

        For an element `x` of the algebra of totally positive reduced norm,
        the product `x u^{-1}` moves the center less than `x`, so it is
        smaller; it generates the same right ideal `x u^{-1} \mathcal O = x
        \mathcal O`, where `\mathcal O` is the order of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: B = indefinite_quaternion_algebra(NumberField(x - 1, 'a'), [2, 3]); i, j, k = B.gens()
            sage: G = ArithmeticFuchsianGroup(maximal_order(B))
            sage: g = G.generators()
            sage: y = (2 + j) * g[0] * g[1]^3
            sage: z = G._reduce_on_the_right(y)
            sage: z.reduced_norm(), (y^-1 * z).reduced_norm(), y^-1 * z in G.order()
            (5, 1, True)
        """
        R = self._arithmetic
        z = _act_on_disc(R.real_matrix_of(x.conjugate()), 0)
        u, _ = self._reduce_point(z)
        return x * R.element(R.conjugate(u))

    @cached_method
    def _hecke_representatives(self, P, e=1):
        r"""
        Return the data of the Hecke operators at the prime `\mathfrak p` that
        do not depend on the level.

        Let `\pi` be a totally positive generator of `\mathfrak p^e`. The
        elements of `\mathcal O` of reduced norm `\pi` that are not in
        `\mathfrak p \mathcal O` form cosets `\alpha_a \mathcal O^1`, one for
        each right ideal `\alpha_a \mathcal O` of norm `\mathfrak p^e` that is
        not contained in `\mathfrak p \mathcal O`, that is for each point `a`
        of `\mathbf P^1(\ZZ_F/\mathfrak p^e)`: the image of `\alpha_a` modulo
        `\mathfrak p^e`, which is a free submodule of rank 1. For `\gamma \in
        \Gamma` we have `\gamma \alpha_a = \alpha_{\gamma a}
        \delta_a(\gamma)` with `\delta_a(\gamma) \in \mathcal O^1`. With `e =
        1` these are the `N\mathfrak p + 1` cosets of `T_\mathfrak p`.

        ALGORITHM:

        One element `\alpha` is found by a lattice search. The others are
        products `w\alpha` with words `w` in the generators, found by a
        breadth-first search on the points. Each `\alpha_a` is then made
        small: if `u \in \Gamma` brings the point `\alpha_a^{-1}(0)` into the
        fundamental domain, then `\alpha_a u^{-1}` generates the same right
        ideal and moves `0` less.

        INPUT:

        - ``P`` -- a prime ideal that does not divide the discriminant and
          has a totally positive generator
        - ``e`` -- (default: 1) a positive integer

        OUTPUT: a triple ``(pi, alphas, permutations)``: the generator `\pi`,
        the coordinates of the `\alpha_a` in the order of the points of
        ``ProjectiveLineNF(P^e)``, and for each generator `g` of ``self`` the
        list of the numbers of the points `ga`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: O = maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: pi, alphas, perms = G._hecke_representatives(Q.ideal(5))
            sage: pi, len(alphas), [G._arithmetic.element(a).reduced_norm() for a in alphas]
            (5, 6, [5, 5, 5, 5, 5, 5])

        For `\mathfrak p^2 = (25)` there are 30 points::

            sage: pi, alphas, perms = G._hecke_representatives(Q.ideal(5), 2)
            sage: pi, len(alphas), any(G._arithmetic.element(a)/5 in O for a in alphas)
            (25, 30, False)
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        from hilbert_modular_forms.projective_line import ProjectiveLineNF
        R = self._arithmetic
        F = self.base_field()
        P = F.ideal(P)
        if not P.is_prime() or not P.is_coprime(self.algebra().discriminant()):
            raise ValueError("P must be a prime ideal that does not divide the discriminant")
        pi = TotallyRealFieldData(F).totally_positive_generator(P ** e)
        if pi is None:
            raise NotImplementedError("the prime must have a totally positive generator")
        pi = self._balanced_generator(pi)
        P1 = ProjectiveLineNF(P ** e)
        phi = self._order.local_splitting(P ** e)

        def point(v):
            M = phi(R.element(v))
            if M[0, 0] in P and M[1, 0] in P:
                return P1.index(M[0, 1], M[1, 1])
            return P1.index(M[0, 0], M[1, 0])

        gens = self._presentation_data()[0]
        perms = [P1.permutation(phi(R.element(g))) for g in gens]
        inverses = []
        for perm in perms:
            inverse = [0] * len(perm)
            for a, b in enumerate(perm):
                inverse[b] = a
            inverses.append(inverse)
        alpha = self._element_of_norm(pi, P)
        alphas = {point(alpha): alpha}
        queue = [point(alpha)]
        while queue:
            a = queue.pop(0)
            for g, perm, inverse in zip(gens, perms, inverses):
                for b, h in ((perm[a], g), (inverse[a], R.conjugate(g))):
                    if b not in alphas:
                        alphas[b] = R.multiply(h, alphas[a])
                        queue.append(b)
        result = []
        for a in range(P1.cardinality()):
            v = alphas[a]
            z = _act_on_disc(R.real_matrix(R.conjugate(v)), 0)
            u, _ = self._reduce_point(z)
            result.append(R.multiply(v, R.conjugate(u)))
        return pi, result, perms

    @cached_method
    def _hecke_words(self, P, e=1):
        r"""
        Return the words of the elements `\delta_a(g) = \alpha_{ga}^{-1} g
        \alpha_a` of :meth:`_hecke_representatives`, for the generators `g`.

        OUTPUT: a list with one entry for each generator `g`: the list of the
        words of the `\delta_a(g)`, in the order of the points `a`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: O = maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: words = G._hecke_words(Q.ideal(5))
            sage: len(words), len(words[0])
            (5, 6)
        """
        R = self._arithmetic
        B = self.algebra()
        pi, alphas, perms = self._hecke_representatives(P, e)
        gens = self._presentation_data()[0]
        result = []
        for g, perm in zip(gens, perms):
            row = []
            for a, alpha in enumerate(alphas):
                product = R.multiply(R.multiply(R.conjugate(alphas[perm[a]]), g), alpha)
                delta = R.vector(R.element(product) / B(pi))
                row.append(self._reduce(delta))
            result.append(row)
        return result

    @cached_method
    def _conjugation_element(self):
        r"""
        Return the coordinates of a unit `\mu` of the order whose reduced norm
        is negative at the split real place.

        Conjugation by `\mu` gives the action of complex conjugation on the
        homology of the Shimura curve. Such a unit exists if there is a
        unit of `\ZZ_F` that is negative at the split place and positive at
        the other real places, for example when the strict class number of
        `F` is 1.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^3 + x^2 - 2*x - 1)
            sage: G = ArithmeticFuchsianGroup(maximal_order(indefinite_quaternion_algebra(F)))
            sage: mu = G._arithmetic.element(G._conjugation_element())
            sage: from hilbert_modular_forms import TotallyRealFieldData
            sage: mu.reduced_norm().is_unit(), TotallyRealFieldData(F).signs(mu.reduced_norm())
            (True, (-1, 1, 1))
        """
        import itertools
        from hilbert_modular_forms.field import TotallyRealFieldData
        F = self.base_field()
        K = TotallyRealFieldData(F)
        wanted = (-1,) + (1,) * (F.degree() - 1)
        units = K.units()
        for signs in itertools.product([0, 1], repeat=len(units)):
            u = prod((v for v, e in zip(units, signs) if e), F.one())
            for v in (u, -u):
                if K.signs(v) == wanted:
                    return self._element_of_norm(v)
        raise NotImplementedError("there is no unit of the field that is negative "
                                  "only at the split real place")

    @cached_method
    def _ramified_element(self, P):
        r"""
        Return the coordinates of an element `\varpi` of the order whose
        reduced norm is a totally positive generator of the prime ``P`` of
        the discriminant.

        `\varpi` generates the two-sided ideal of `\mathcal O` above ``P``, so
        it normalizes `\mathcal O` and `\Gamma`.

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: O = maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: v = G._arithmetic.element(G._ramified_element(Q.ideal(3)))
            sage: v.reduced_norm(), all(v * b * v^-1 in O for b in O.basis())
            (3, True)
        """
        from hilbert_modular_forms.field import TotallyRealFieldData
        F = self.base_field()
        P = F.ideal(P)
        if not P.is_prime() or P.is_coprime(self.algebra().discriminant()):
            raise ValueError("P must be a prime ideal that divides the discriminant")
        pi = TotallyRealFieldData(F).totally_positive_generator(P)
        if pi is None:
            raise NotImplementedError("the prime must have a totally positive generator")
        return self._element_of_norm(self._balanced_generator(pi))

    @cached_method
    def _conjugation_words(self, v=None):
        r"""
        Return the words of the elements `v g v^{-1}`, for the generators `g`.

        INPUT:

        - ``v`` -- (default: :meth:`_conjugation_element`) the coordinates,
          as a tuple, of an element of the order that normalizes the group,
          such as those of :meth:`_ramified_element`

        EXAMPLES::

            sage: from hilbert_modular_forms import ArithmeticFuchsianGroup, indefinite_quaternion_algebra, maximal_order
            sage: x = polygen(QQ, 'x')
            sage: Q = NumberField(x - 1, 'a')
            sage: O = maximal_order(indefinite_quaternion_algebra(Q, [2, 3]))
            sage: G = ArithmeticFuchsianGroup(O)
            sage: len(G._conjugation_words()) == len(G.generators())
            True
            sage: v = tuple(G._ramified_element(Q.ideal(2)))
            sage: len(G._conjugation_words(v)) == len(G.generators())
            True
        """
        R = self._arithmetic
        B = self.algebra()
        if v is None:
            v = self._conjugation_element()
        v = np.array(v, dtype=np.int64)
        norm = R.element(v).reduced_norm()
        words = []
        for g in self._presentation_data()[0]:
            product = R.multiply(R.multiply(v, g), R.conjugate(v))
            words.append(self._reduce(R.vector(R.element(product) / B(norm))))
        return words
