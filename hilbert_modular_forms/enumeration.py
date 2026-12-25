r"""
Short vectors of positive definite quadratic forms

An order or an ideal of a totally definite quaternion algebra over a totally
real field `F` is a lattice, and the quadratic form
`x \mapsto \mathrm{Tr}_{F/\QQ}\, \mathrm{nrd}(x)` makes it a positive definite
`\ZZ`-lattice. Its units, the isomorphisms between ideals and its theta series
are all found among its vectors of small norm. This module finds these
vectors with PARI's ``qfminim``, which implements the Fincke--Pohst algorithm.
When only the vectors of one exact reduced norm are wanted, as for the Hecke
operators, they are picked out one at a time with PARI's ``forqfvec``.

EXAMPLES:

The hexagonal lattice `A_2` has 6 vectors of norm 2, so 3 up to sign::

    sage: from hilbert_modular_forms.enumeration import short_vectors
    sage: short_vectors(matrix(QQ, [[2, -1], [-1, 2]]), 2)
    [(2, (0, 1)), (2, (1, 0)), (2, (1, 1))]
"""

from sage.libs.pari import pari
from sage.matrix.constructor import matrix
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ


def short_vectors(gram, bound):
    r"""
    Return the nonzero integer vectors of norm at most ``bound``, up to sign.

    The norm of `x \in \ZZ^d` is `x G x^T`, where `G` is the Gram matrix
    ``gram``. Of each pair `\pm x` only one vector is returned: the one whose
    first nonzero coordinate is positive.

    INPUT:

    - ``gram`` -- a symmetric positive definite matrix with rational entries
    - ``bound`` -- a rational number

    OUTPUT:

    A list of pairs ``(norm, x)``, sorted by the norm and then by `x`, where
    `x` is an immutable vector over `\ZZ` and ``norm`` is the rational number
    `x G x^T`.

    ALGORITHM:

    The Gram matrix is scaled to have integral entries, and PARI's ``qfminim``
    enumerates the vectors (the Fincke--Pohst algorithm, after an LLL
    reduction). The norms are then computed again exactly.

    EXAMPLES:

    The form `x^2 + xy + y^2` has rational Gram matrix, and 3 pairs of
    vectors of norm 1::

        sage: from hilbert_modular_forms.enumeration import short_vectors
        sage: short_vectors(matrix(QQ, [[1, 1/2], [1/2, 1]]), 1)
        [(1, (0, 1)), (1, (1, -1)), (1, (1, 0))]

    The bound may be any rational number. For `x^2 + 3y^2`, the vectors
    `(1, \pm 1)` and `(2, 0)` have norm 4, so the bound `7/2` leaves them
    out::

        sage: short_vectors(diagonal_matrix(QQ, [1, 3]), 7/2)
        [(1, (1, 0)), (3, (0, 1))]
        sage: short_vectors(diagonal_matrix(QQ, [1, 3]), 4)
        [(1, (1, 0)), (3, (0, 1)), (4, (1, -1)), (4, (1, 1)), (4, (2, 0))]

    A bound below the minimum gives no vectors::

        sage: short_vectors(matrix(QQ, [[2, -1], [-1, 2]]), 3/2)
        []

    The root lattice `E_8` has 240 vectors of norm 2 and 2160 of norm 4. Up
    to sign this gives 120 and 1080::

        sage: G = matrix(QQ, CartanMatrix(['E', 8]))
        sage: from collections import Counter
        sage: sorted(Counter(N for N, x in short_vectors(G, 4)).items())
        [(2, 120), (4, 1080)]

    TESTS:

    The norms are correct, the vectors are immutable and their first nonzero
    coordinate is positive::

        sage: G = matrix(QQ, [[2, 1/3, 0], [1/3, 3, -1], [0, -1, 5/2]])
        sage: v = short_vectors(G, 12)
        sage: all(N == x * G * x for N, x in v)
        True
        sage: all(x.is_immutable() and next(c for c in x if c) > 0 for N, x in v)
        True

    The result agrees with a search through a box. A vector of norm at most
    12 has coordinates of size at most 3 here, because the form is at least
    `(5/4)(x^2 + y^2 + z^2)`::

        sage: import itertools
        sage: box = [vector(ZZ, c) for c in itertools.product(range(-3, 4), repeat=3)]
        sage: found = sorted((x * G * x, tuple(x)) for x in box
        ....:                if x and x * G * x <= 12 and next(c for c in x if c) > 0)
        sage: found == [(N, tuple(x)) for N, x in v]
        True

    Zero, negative and empty input::

        sage: short_vectors(matrix(QQ, [[1]]), 0)
        []
        sage: short_vectors(matrix(QQ, [[1]]), -1)
        []
        sage: short_vectors(matrix(QQ, 0, 0), 5)
        []

    The Gram matrix must be symmetric::

        sage: short_vectors(matrix(QQ, [[1, 0], [1, 1]]), 1)
        Traceback (most recent call last):
        ...
        ValueError: the Gram matrix must be symmetric
    """
    V, norms = short_vector_matrix(gram, bound)
    result = []
    for norm, x in zip(norms, V.columns()):
        if next(c for c in x if c) < 0:
            x = -x
        x.set_immutable()
        result.append((norm, x))
    result.sort(key=lambda pair: (pair[0], tuple(pair[1])))
    return result


def short_vector_matrix(gram, bound):
    r"""
    Return the short vectors of :func:`short_vectors` as the columns of an
    integer matrix, with the list of their norms.

    This avoids making one Sage vector for each short vector, which matters
    when there are many. The vectors are in PARI's order, and their signs
    are not normalized.

    INPUT:

    - ``gram`` -- a symmetric positive definite matrix with rational entries
    - ``bound`` -- a rational number

    OUTPUT: a pair ``(V, norms)``

    EXAMPLES::

        sage: from hilbert_modular_forms.enumeration import short_vector_matrix
        sage: V, norms = short_vector_matrix(matrix(QQ, [[1, 0], [0, 3]]), 3)
        sage: V.ncols(), sorted(norms)
        (2, [1, 3])
        sage: V, norms = short_vector_matrix(matrix(QQ, [[1, 0], [0, 3]]), 1/2)
        sage: V.dimensions(), norms
        ((2, 0), [])

    TESTS::

        sage: short_vector_matrix(matrix(QQ, [[1, 2], [3, 4]]), 1)
        Traceback (most recent call last):
        ...
        ValueError: the Gram matrix must be symmetric
    """
    G = matrix(QQ, gram)
    if not G.is_square() or G != G.transpose():
        raise ValueError("the Gram matrix must be symmetric")
    bound = QQ(bound)
    d = G.nrows()
    if d == 0 or bound <= 0:
        return matrix(ZZ, d, 0), []

    # Integral Gram matrix: the norms of integer vectors become integers, so
    # "norm <= bound" means "norm <= floor(bound)" after scaling.
    den = G.denominator()
    Gint = (den * G).change_ring(ZZ)
    V = pari(Gint).qfminim((den * bound).floor())[2].sage()
    if V.ncols() == 0:
        return matrix(ZZ, d, 0), []
    V = matrix(ZZ, V)
    norms = vector(ZZ, [1] * d) * V.elementwise_product(Gint * V)
    return V, [norm / den for norm in norms]

# The GP function of vectors_with_values, compiled once.
_WALK = []


def vectors_with_values(grams, values):
    r"""
    Return the integer vectors `x`, up to sign, with `x G_s x^T = t_s` for
    all `s`, where the `G_s` are the matrices ``grams`` and the `t_s` the
    numbers ``values``.

    The first form must be positive definite, and it bounds the search.
    PARI's ``forqfvec`` visits its short vectors one at a time, and only
    those that satisfy all the conditions are kept. So the memory needed
    grows with the number of solutions, not with the number of short vectors,
    which can be many millions.

    INPUT:

    - ``grams`` -- a nonempty list of symmetric matrices of the same size with
      rational entries; the first one positive definite
    - ``values`` -- a list of rational numbers, one for each matrix

    OUTPUT:

    A list of tuples of integers, each with a positive first nonzero entry.

    EXAMPLES:

    The vectors with `x^2 + y^2 = 5` are `(1, \pm 2)` and `(2, \pm 1)`, up to
    sign; asking also for `x^2 - y^2 = 3` leaves `(2, \pm 1)`::

        sage: from hilbert_modular_forms.enumeration import vectors_with_values
        sage: A = matrix(QQ, [[1, 0], [0, 1]])
        sage: B = matrix(QQ, [[1, 0], [0, -1]])
        sage: sorted(vectors_with_values([A], [5]))
        [(1, -2), (1, 2), (2, -1), (2, 1)]
        sage: sorted(vectors_with_values([A, B], [5, 3]))
        [(2, -1), (2, 1)]
        sage: vectors_with_values([A], [7]), vectors_with_values([A], [-1])
        ([], [])

    The conditions may have rational entries::

        sage: sorted(vectors_with_values([A/2, B/3], [5/2, 1]))
        [(2, -1), (2, 1)]

    TESTS::

        sage: vectors_with_values([matrix(QQ, [[1, 2], [3, 4]])], [1])
        Traceback (most recent call last):
        ...
        ValueError: the Gram matrices must be symmetric
    """
    forms, targets = [], []
    for G, value in zip(grams, values):
        G = matrix(QQ, G)
        if G != G.transpose():
            raise ValueError("the Gram matrices must be symmetric")
        den = G.denominator()
        forms.append(pari((den * G).change_ring(ZZ)))
        targets.append(den * QQ(value))
    bound = targets[0].floor()
    if bound <= 0:
        return []
    if not _WALK:
        _WALK.append(pari("(G, b, T, H, S) -> my(L = List()); "
                          "forqfvec(v, G, b, if(qfeval(G, v) == T && "
                          "sum(s = 1, #H, qfeval(H[s], v) != S[s]) == 0, listput(L, v))); "
                          "Vec(L)"))
    result = []
    for column in _WALK[0](forms[0], bound, targets[0], forms[1:], targets[1:]):
        v = tuple(int(c) for c in column)
        if next(c for c in v if c) < 0:
            v = tuple(-c for c in v)
        result.append(v)
    return result
