r"""
Known values for testing

This module collects published values that the package will be tested against:
dimensions of spaces of Hilbert cusp forms, Brandt matrices, Hecke eigenvalues,
orbit sizes, class numbers, masses and values of zeta functions. Each value
carries its source.

The values are plain Python data (strings, integers, fractions and tuples), so
importing this module creates no Sage objects. A field is named by a key of
:data:`FIELDS`. An ideal is a tuple of generators, written as strings in the
generator of the field: for example ``('5*w - 3',)`` over `\QQ(\sqrt 5)`, or
``('3', 'a + 1')`` over `\QQ(\sqrt{10})`. A prime that the source gives only by
its norm is given by that norm.

Points to keep in mind when using the values:

- Each value is checked again against its source before a doctest of the
  package uses it.
- A Brandt matrix depends on the local splitting and on the order of the orbits
  (or of the ideal classes). So tests compare characteristic polynomials, never
  raw matrices. Some sources make the rows add up to `N(\mathfrak p) + 1`,
  others the columns; each entry says which.
- The LMFDB tells Galois conjugate ideals apart. Over `\QQ(\sqrt 5)`, with
  `w = (1 + \sqrt 5)/2`, the level `(5w - 3) = (5 + 2w)` has the label ``31.2``
  and the level `(5w - 2)` has the label ``31.1``.
- A non-parallel weight such as `(2, 4)` depends on the order of the real
  places.

EXAMPLES:

The two levels of norm 31 over `\QQ(\sqrt 5)`::

    sage: from hilbert_modular_forms.tests.known_values import DIMENSIONS
    sage: [(d.level, d.dimension) for d in DIMENSIONS
    ....:  if d.field == 'Q(sqrt5)' and d.level_norm == 31]
    [(('5*w - 3',), 1), (('5*w - 2',), 1)]

The Brandt matrix of `T_{(2)}` at the level `(5w - 3)`, as printed by Dembélé.
Its eigenvalues are `5 = N(2) + 1` (the Eisenstein part) and `-3` (the cusp
form)::

    sage: from hilbert_modular_forms.tests.known_values import BRANDT_MATRICES
    sage: B = BRANDT_MATRICES[0]
    sage: B.level, B.prime, B.matrix, B.charpoly_factors
    (('5*w - 3',), ('2',), ((2, 3), (5, 0)), ((1, -5), (1, 3)))

All values pass the checks of :func:`check_consistency`::

    sage: from hilbert_modular_forms.tests.known_values import check_consistency
    sage: check_consistency()
    []
"""

from dataclasses import dataclass
from fractions import Fraction


# ----------------------------------------------------------------------------
# The kinds of data
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class Field:
    r"""
    A totally real number field, given by a defining polynomial in ``x``.
    """
    polynomial: str
    generator: str
    degree: int
    discriminant: int
    class_number: int | None = None
    note: str = ""


@dataclass(frozen=True)
class Dimension:
    r"""
    The dimension of a space of Hilbert cusp forms `S_k(\mathfrak N)` for
    `\Gamma_0(\mathfrak N)` with trivial character.

    ``dimension`` is ``None`` when only the new part is known.
    ``newform_dimensions`` gives the dimensions of the Galois orbits of
    newforms. ``old_parts`` lists pairs ``(d, c)``: a space of newforms of
    dimension ``d`` at a lower level that appears ``c`` times in the old part.
    """
    field: str
    level: tuple
    level_norm: int
    weight: object
    dimension: int | None
    new_dimension: int | None = None
    newform_dimensions: tuple | None = None
    old_parts: tuple = ()
    algebra: str = ""
    source: str = ""
    note: str = ""


@dataclass(frozen=True)
class BrandtMatrix:
    r"""
    The matrix of a Hecke operator `T_\mathfrak p` on the functions on the
    ideal classes of an Eichler order, or equivalently on the orbits of the
    unit groups on `\mathbf P^1(\mathcal O_F/\mathfrak N)`.

    ``sums`` says whether the ``'rows'`` or the ``'columns'`` add up to
    `N(\mathfrak p) + 1`. ``charpoly_factors`` lists the coefficients of the
    factors of the characteristic polynomial, highest degree first: for example
    ``((1, -5), (1, 3))`` means `(x - 5)(x + 3)`.
    """
    field: str
    level: tuple
    level_norm: int
    prime: tuple
    prime_norm: int
    matrix: tuple
    sums: str
    charpoly_factors: tuple
    algebra: str = ""
    source: str = ""
    note: str = ""


@dataclass(frozen=True)
class Orbits:
    r"""
    The orbits of the unit group `\mathcal O^\times/\mathcal O_F^\times` of a
    maximal order on `\mathbf P^1(\mathcal O_F/\mathfrak N)`, a set with
    ``points`` points.
    """
    field: str
    level: tuple
    level_norm: int
    points: int
    unit_group_order: int
    orbit_sizes: tuple
    source: str = ""
    note: str = ""


@dataclass(frozen=True)
class Eigenvalues:
    r"""
    Hecke eigenvalues of a newform, as pairs ``(prime, eigenvalue)``, with the
    eigenvalue written as a string. ``atkin_lehner`` lists pairs
    ``(prime, sign)``.
    """
    field: str
    level: tuple
    level_norm: int
    label: str
    eigenvalues: tuple
    atkin_lehner: tuple = ()
    source: str = ""
    note: str = ""


@dataclass(frozen=True)
class MaximalOrder:
    r"""
    A maximal order of a totally definite quaternion algebra: its number of
    right ideal classes and, when known, the orders of the groups
    `\mathcal O_i^\times/\mathcal O_F^\times` and the mass
    `\sum_i 1/\#(\mathcal O_i^\times/\mathcal O_F^\times)`.
    """
    field: str
    algebra: str
    class_number: int
    unit_group_orders: tuple | None = None
    mass: Fraction | None = None
    source: str = ""
    note: str = ""


# ----------------------------------------------------------------------------
# Sources
# ----------------------------------------------------------------------------

DEMBELE_2005 = ("Dembélé, Explicit computations of Hilbert modular forms on "
                "Q(sqrt5), Experiment. Math. 14 (2005)")
DEMBELE_VOIGHT = ("Dembélé and Voight, Explicit methods for Hilbert modular "
                  "forms (arXiv:1010.5727)")
DEMBELE_DONNELLY = ("Dembélé and Donnelly, Computing Hilbert modular forms over "
                    "fields with nontrivial class group (arXiv:0711.3863)")
KIRSCHMER_VOIGHT = ("Kirschmer and Voight, Algorithmic enumeration of ideal "
                    "classes for quaternion orders (arXiv:0808.3833)")
GREENBERG_VOIGHT = ("Greenberg and Voight, Computing systems of Hecke "
                    "eigenvalues associated to Hilbert modular forms "
                    "(arXiv:0904.3908)")
VOIGHT_ANTS_IX = ("Voight, Computing automorphic forms on Shimura curves over "
                  "fields with arbitrary class number (ANTS IX, arXiv:1004.5340)")
VOIGHT_SLIDES = "Voight, slides of a talk at the CRM (2010)"
VOIGHT_BOOK = "Voight, Quaternion Algebras (Graduate Texts in Mathematics 288)"
BOBER_ET_AL = ("Bober et al., A database of elliptic curves over Q(sqrt5) "
               "(ANTS X, arXiv:1202.6612)")
MAGMA = "Magma handbook, chapter on Hilbert modular forms"
PSAGE = "psage (William Stein), psage/modform/hilbert/sqrt5"
LMFDB = "LMFDB, Hilbert modular forms over 2.2.5.1"
SAGE = "Sage 10.10, BrandtModule"


# ----------------------------------------------------------------------------
# Fields
# ----------------------------------------------------------------------------

#: The fields used below, by name.
FIELDS = {
    'Q': Field('x - 1', 'a', 1, 1, class_number=1,
               note="the rational numbers as a field of degree 1, to compare "
                    "with Sage's BrandtModule"),
    'Q(sqrt5)': Field('x^2 - x - 1', 'w', 2, 5, class_number=1,
                      note="w = (1 + sqrt(5))/2 and N(a + b*w) = a^2 + a*b - b^2"),
    'Q(sqrt2)': Field('x^2 - 2', 'a', 2, 8),
    'Q(sqrt10)': Field('x^2 - 10', 'a', 2, 40),
    'Q(sqrt65)': Field('x^2 - x - 16', 'w', 2, 65,
                       note="w = (1 + sqrt(65))/2"),
    'Q(sqrt85)': Field('x^2 - x - 21', 'w', 2, 85,
                       note="w = (1 + sqrt(85))/2"),
    'Q(zeta7)+': Field('x^3 + x^2 - 2*x - 1', 'a', 3, 49,
                       note="the real subfield of Q(zeta_7)"),
    'cubic 2057': Field('x^3 - 11*x - 11', 'w', 3, 2057),
}

#: The values `\zeta_F(-1)`. Source: recomputed in Sage during the research.
ZETA_MINUS_ONE = {
    'Q(sqrt5)': Fraction(1, 30),
    'Q(sqrt2)': Fraction(1, 12),
}


# ----------------------------------------------------------------------------
# Dimensions of spaces of cusp forms
# ----------------------------------------------------------------------------

_MAGMA_VIA_PSAGE = "Magma, as listed in the file todo.txt of " + PSAGE

#: Dimensions of spaces of Hilbert cusp forms.
DIMENSIONS = [
    # Q(sqrt5), parallel weight 2
    Dimension('Q(sqrt5)', ('5*w - 3',), 31, 2, 1, new_dimension=1,
              newform_dimensions=(1,),
              source=DEMBELE_2005 + ", Example 3.4; " + DEMBELE_VOIGHT
                     + ", Example 6.3; " + LMFDB + ", 31.2-a",
              note="(5w - 3) = (5 + 2w) is the LMFDB level 31.2"),
    Dimension('Q(sqrt5)', ('5*w - 2',), 31, 2, 1, new_dimension=1,
              newform_dimensions=(1,),
              source=LMFDB + ", 31.1-a; " + PSAGE,
              note="the LMFDB level 31.1, Galois conjugate to (5w - 3)"),
    Dimension('Q(sqrt5)', ('3*w + 7',), 61, 2, 2, new_dimension=2,
              newform_dimensions=(2,),
              source=DEMBELE_VOIGHT + ", Example 4.4; " + LMFDB + ", 61.1-a",
              note="one Galois orbit, with Hecke field Q(sqrt5)"),
    Dimension('Q(sqrt5)', ('8 + 2*w',), 76, 2, 2, newform_dimensions=(1, 1),
              source=LMFDB + ", 76.1-a and 76.1-b, compared with orbit counts "
                             "during the research",
              note="either ideal of norm 76; the two are Galois conjugate"),
    Dimension('Q(sqrt5)', ('11',), 121, 2, 3, new_dimension=3,
              newform_dimensions=(1, 2),
              source=LMFDB + ", 121.1-a and 121.1-b, compared with orbit "
                             "counts during the research"),
    Dimension('Q(sqrt5)', ('10*w - 6',), 124, 2, 3, new_dimension=1,
              old_parts=((1, 2),),
              source=LMFDB + ", compared with orbit counts during the research",
              note="10w - 6 = 2(5w - 3); the old part is the form of level "
                   "(5w - 3), twice"),
    Dimension('Q(sqrt5)', ('17',), 289, 2, 5, new_dimension=5,
              newform_dimensions=(1, 4),
              source=VOIGHT_SLIDES,
              note="the 4-dimensional orbit has Hecke field t^4 - 6t^2 - 2t + 5"),
    # Q(sqrt5), parallel weight 2, rational levels
    Dimension('Q(sqrt5)', ('3',), 9, 2, 0, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('7',), 49, 2, 1, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('9',), 81, 2, 1, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('11',), 121, 2, 3, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('27',), 729, 2, 13, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('31',), 961, 2, 19, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('49',), 2401, 2, 41, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('61',), 3721, 2, 67, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('81',), 6561, 2, 121, source=_MAGMA_VIA_PSAGE),
    Dimension('Q(sqrt5)', ('99',), 9801, 2, 215, source=_MAGMA_VIA_PSAGE),
    # Q(sqrt5), weight (2, 4)
    Dimension('Q(sqrt5)', ('3 + w',), 11, (2, 4), 1, source=DEMBELE_2005,
              note="check the order of the real places used by the source"),
    Dimension('Q(sqrt5)', ('7 + 2*w',), 59, (2, 4), 3, source=DEMBELE_2005,
              note="check the order of the real places used by the source"),
    Dimension('Q(sqrt5)', ('30',), 900, (2, 4), 74, source=DEMBELE_2005),
    # Q(sqrt2)
    Dimension('Q(sqrt2)', ('11',), 121, 2, 6, new_dimension=6,
              newform_dimensions=(1, 5), source=MAGMA + " (example H149E6)"),
    # Q(sqrt10)
    Dimension('Q(sqrt10)', ('1',), 1, 2, 2, new_dimension=2, source=MAGMA),
    Dimension('Q(sqrt10)', ('3', 'a + 1'), 3, 2, 4, new_dimension=0,
              old_parts=((2, 2),), source=MAGMA,
              note="either prime above 3; the old part is S_2(1), twice"),
    Dimension('Q(sqrt10)', ('3',), 9, 2, 18, new_dimension=10,
              old_parts=((2, 4),), source=MAGMA,
              note="the old part is S_2(1), four times; the primes above 3 "
                   "have no newforms. The 18 include 4 new forms whose "
                   "central character is the nontrivial character of the "
                   "class group (computed in phase 3)"),
    # Odd degree: only new parts are known
    Dimension('Q(zeta7)+', ('3',), 27, 2, None, new_dimension=1,
              algebra="definite, ramified at 3 and at the 3 real places",
              source=MAGMA),
    Dimension('Q(sqrt65)', ('5', 'w + 2'), 5, 2, None, new_dimension=10,
              newform_dimensions=(2, 2, 3, 3),
              source=VOIGHT_ANTS_IX + ", Example 2",
              note="the definite and the indefinite method agree. The 10 "
                   "count all central characters; 4 of them have trivial "
                   "central character (computed in phase 3)"),
    Dimension('cubic 2057', ('1',), 1, 2, 2, source=VOIGHT_ANTS_IX,
              note="needs the indefinite method (odd degree)"),
]

#: Over these fields, `\dim S_2(\mathfrak N) = 0` for every level of norm at
#: most the given bound. Source: Dembélé--Voight, Example 6.3.
ZERO_DIMENSION_UP_TO_NORM = {'Q(sqrt5)': 30}


# ----------------------------------------------------------------------------
# Brandt matrices
# ----------------------------------------------------------------------------

#: Brandt matrices, that is, matrices of Hecke operators on the quaternion side
#: (Eisenstein part included).
BRANDT_MATRICES = [
    BrandtMatrix('Q(sqrt5)', ('5*w - 3',), 31, ('2',), 4,
                 ((2, 3), (5, 0)), 'rows', ((1, -5), (1, 3)),
                 source=DEMBELE_2005 + ", Example 3.4"),
    BrandtMatrix('Q(sqrt5)', ('5*w - 3',), 31, ('2*w - 1',), 5,
                 ((3, 3), (5, 1)), 'rows', ((1, -6), (1, 2)),
                 source=DEMBELE_2005 + ", Example 3.4",
                 note="2w - 1 = sqrt(5)"),
    BrandtMatrix('Q(sqrt5)', ('5*w - 3',), 31, ('3',), 9,
                 ((7, 3), (5, 5)), 'rows', ((1, -10), (1, -2)),
                 source=DEMBELE_2005 + ", Example 3.4"),
    BrandtMatrix('Q(sqrt5)', ('5*w - 2',), 31, ('2',), 4,
                 ((0, 5), (3, 2)), 'rows', ((1, -5), (1, 3)),
                 source=PSAGE + ", doctests",
                 note="the same as Dembélé's matrix with the orbits swapped"),
    BrandtMatrix('Q(sqrt5)', ('3*w + 7',), 61, ('2',), 4,
                 ((1, 5, 3), (2, 0, 0), (2, 0, 2)), 'columns',
                 ((1, -5), (1, 2, -4)),
                 source=DEMBELE_VOIGHT + ", Example 4.4"),
    BrandtMatrix('Q(sqrt10)', ('1',), 1, ('2', 'a'), 2,
                 ((0, 0, 0, 1), (0, 0, 3, 2), (0, 2, 0, 0), (3, 1, 0, 0)),
                 'columns', ((1, -3), (1, 3), (1, 0, -2)),
                 source=VOIGHT_BOOK,
                 note="x - 3 and x + 3 belong to the Eisenstein part (two "
                      "narrow ideal classes) and x^2 - 2 to S_2(1); the "
                      "matrix is not yet checked against the book"),
    BrandtMatrix('Q', ('1',), 1, ('2',), 2,
                 ((1, 2), (3, 0)), 'rows', ((1, -3), (1, 2)),
                 algebra="ramified at 11 and at the real place",
                 source=SAGE + "(11).hecke_matrix(2)",
                 note="-2 is a_2 of the elliptic curve 11a"),
    BrandtMatrix('Q', ('1',), 1, ('2',), 2,
                 ((1, 2, 0), (1, 1, 1), (0, 3, 0)), 'rows',
                 ((1, -3), (1, 1, -1)),
                 algebra="ramified at 23 and at the real place",
                 source=SAGE + "(23).hecke_matrix(2)",
                 note="x^2 + x - 1 belongs to the newform of level 23"),
]


# ----------------------------------------------------------------------------
# Orbits, maximal orders and class numbers
# ----------------------------------------------------------------------------

#: Orbits of the unit group of the icosian ring on projective lines.
ORBITS = [
    Orbits('Q(sqrt5)', ('5*w - 3',), 31, 32, 60, (12, 20),
           source=DEMBELE_2005 + "; " + BOBER_ET_AL),
    Orbits('Q(sqrt5)', ('3*w + 7',), 61, 62, 60, (30, 20, 12),
           source=DEMBELE_VOIGHT + ", Examples 4.4 and 4.6 (recomputed in "
                                   "Sage during the research)",
           note="stabilizers of orders 2, 3, 5; Example 4.6 prints them in "
                "the wrong order"),
]

#: Maximal orders of the quaternion algebra ramified only at the real places.
MAXIMAL_ORDERS = [
    MaximalOrder('Q(sqrt5)', "ramified only at the 2 real places; (-1, -1)", 1,
                 unit_group_orders=(60,), mass=Fraction(1, 60),
                 source=DEMBELE_VOIGHT + ", Examples 4.4 and 4.6; "
                        + DEMBELE_2005,
                 note="the icosian ring; O^x/Z_F^x is the alternating group A_5"),
    MaximalOrder('Q(sqrt10)', "ramified only at the 2 real places", 4,
                 source=VOIGHT_BOOK, note="not yet checked against the book"),
    MaximalOrder('Q(sqrt85)', "ramified only at the 2 real places", 8,
                 source=DEMBELE_DONNELLY,
                 note="the functions on these 8 classes include forms with "
                      "nontrivial central character"),
]

#: A basis of the icosian ring, a maximal order of `B = (-1, -1)` over
#: `\QQ(\sqrt 5)`, with `w = (1 + \sqrt 5)/2`, `i^2 = j^2 = -1` and `k = ij`.
#: Source: Bober et al. (arXiv:1202.6612), checked with exact arithmetic during
#: the research. The paper writes `\bar w = 1 - w`. Text copied from the PDF
#: loses the bars, and with `w` in place of `\bar w` the span is not an order.
ICOSIAN_BASIS = (
    '(1 - (1 - w)*i + w*j)/2',
    '(-(1 - w)*i + j + w*k)/2',
    '(w*i - (1 - w)*j + k)/2',
    '(i + w*j - (1 - w)*k)/2',
)

#: Class numbers of the Eichler orders of level `\mathfrak N` in the quaternion
#: algebra over `\QQ(\sqrt 5)` ramified only at the real places, by the norm of
#: `\mathfrak N`. Source: Kirschmer--Voight, Tables 8.2 and 8.3. Only the norms
#: with class number 1 or 2 are listed. Below 100, all ideals of the same norm
#: are Galois conjugate, so they have the same class number.
EICHLER_CLASS_NUMBERS_QSQRT5 = {
    **{n: 1 for n in (1, 4, 5, 9, 11, 16, 19, 20, 25, 29, 44, 59)},
    **{n: 2 for n in (31, 36, 41, 45, 49, 55, 64, 71, 79, 80, 81, 89, 95, 99)},
}


# ----------------------------------------------------------------------------
# Hecke eigenvalues
# ----------------------------------------------------------------------------

#: Hecke eigenvalues of newforms.
EIGENVALUES = [
    Eigenvalues('Q(sqrt5)', ('5*w - 2',), 31, '2.2.5.1-31.1-a',
                ((('2',), '-3'), (('2*w - 1',), '-2'), (('3',), '2'),
                 (('3*w - 2',), '4'), (('3*w - 1',), '-4'), (('7',), '2'),
                 (('5*w - 2',), '-1')),
                atkin_lehner=((('5*w - 2',), 1),),
                source=LMFDB,
                note="(5w - 2) divides the level: its value is the eigenvalue "
                     "of U_p"),
    Eigenvalues('Q(sqrt5)', ('5*w - 3',), 31, '2.2.5.1-31.2-a',
                ((('2',), '-3'), (('2*w - 1',), '-2'), (('3',), '2'),
                 (('3*w - 2',), '-4'), (('3*w - 1',), '4')),
                source=LMFDB + "; " + DEMBELE_2005 + ", Example 3.4",
                note="the research gives the last two as a_(3+w) = -4 and "
                     "a_(4-w) = 4; (3 + w) = (3w - 2) and (4 - w) = (3w - 1)"),
    Eigenvalues('Q(sqrt5)', ('3*w + 7',), 61, 'Dembélé-Voight, Example 4.4',
                ((('2',), '2*w - 2'),),
                source=DEMBELE_VOIGHT + ", Example 4.4",
                note="one of the two conjugate eigenforms; Hecke field "
                     "Q(sqrt5)"),
    Eigenvalues('Q(sqrt2)', ('11',), 121, 'the rational newform',
                ((7, '-2'), (17, '-2'), (23, '-1'), (31, '7')),
                source=MAGMA + " (example H149E6)",
                note="primes by their norms (all split). The values are "
                     "a_7, a_17, a_23, a_31 of the elliptic curve 11a, so this "
                     "is probably its base change, and then both primes of "
                     "each norm give the same value"),
    Eigenvalues('Q(zeta7)+', ('3',), 27, 'the newform of level 3',
                ((7, '-5'), (8, '-4'), (13, '1')),
                source=MAGMA,
                note="primes by their norms; all three primes of norm 13 give "
                     "1; computed with the definite algebra ramified at 3"),
]

#: Test cases for the Shimura-curve method (phase 9): the discriminant of a
#: cubic field, what is computed there, and the source.
INDEFINITE_EXAMPLES = (
    (1101, "S_2 of level 1", GREENBERG_VOIGHT),
    (2057, "x^3 - 11*x - 11; dim S_2(1) = 2", VOIGHT_ANTS_IX),
    (257, "class number 1 and narrow class number 2",
     DEMBELE_VOIGHT + ", Example 9.4"),
)


# ----------------------------------------------------------------------------
# Consistency checks
# ----------------------------------------------------------------------------

def _poly_mul(p, q):
    r"""
    Return the product of two polynomials given by their coefficients, highest
    degree first.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _poly_mul
        sage: _poly_mul([1, -5], [1, 3])
        [1, -2, -15]
    """
    product = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            product[i + j] += a * b
    return product


def _poly_eval(p, x):
    r"""
    Return the value at ``x`` of a polynomial given by its coefficients,
    highest degree first.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _poly_eval
        sage: _poly_eval([1, -2, -15], 5)
        0
    """
    value = 0
    for c in p:
        value = value * x + c
    return value


def characteristic_polynomial(matrix):
    r"""
    Return the coefficients of `\det(x I - A)`, highest degree first, for a
    square matrix `A` with rational entries.

    This uses the Faddeev--LeVerrier recursion with exact fractions, so it
    needs only Python. Integral coefficients are returned as integers.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import characteristic_polynomial
        sage: characteristic_polynomial([[2, 3], [5, 0]])
        [1, -2, -15]
        sage: characteristic_polynomial([[1, 5, 3], [2, 0, 0], [2, 0, 2]])
        [1, -3, -14, 20]
        sage: characteristic_polynomial([[1/2, 0], [0, 1/3]])
        [1, Fraction(-5, 6), Fraction(1, 6)]
    """
    A = [[Fraction(str(a)) for a in row] for row in matrix]
    n = len(A)
    coefficients = [Fraction(1)]
    M = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        c = coefficients[-1]
        M = [[sum(A[i][l] * M[l][j] for l in range(n)) + (c if i == j else 0)
              for j in range(n)] for i in range(n)]
        trace = sum(A[i][l] * M[l][i] for i in range(n) for l in range(n))
        coefficients.append(-trace / k)
    return [int(c) if c.denominator == 1 else c for c in coefficients]


def _ideal(generators):
    r"""
    Return a short description of an ideal (or of a prime given by its norm).

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _ideal
        sage: _ideal(('3', 'a + 1'))
        '(3, a + 1)'
        sage: _ideal(13)
        'a prime of norm 13'
    """
    if isinstance(generators, tuple):
        return '(' + ', '.join(generators) + ')'
    return f'a prime of norm {generators}'


def check_brandt_matrix(entry):
    r"""
    Return the problems found in one :class:`BrandtMatrix`.

    Its rows (or columns) must add up to `N(\mathfrak p) + 1`, and its
    characteristic polynomial must be the product of the given factors.

    EXAMPLES::

        sage: from dataclasses import replace
        sage: from hilbert_modular_forms.tests.known_values import BRANDT_MATRICES, check_brandt_matrix
        sage: B = BRANDT_MATRICES[0]
        sage: check_brandt_matrix(B)
        []

    A wrong entry is caught::

        sage: for problem in check_brandt_matrix(replace(B, matrix=((2, 3), (4, 0)))):
        ....:     print(problem)
        Q(sqrt5), level (5*w - 3), prime (2): the rows do not add up to 5
        Q(sqrt5), level (5*w - 3), prime (2): the characteristic polynomial is not the product of the given factors
    """
    name = (f"{entry.field}, level {_ideal(entry.level)}, "
            f"prime {_ideal(entry.prime)}")
    problems = []
    rows = [list(row) for row in entry.matrix]
    lines = rows if entry.sums == 'rows' else [list(c) for c in zip(*rows)]
    if any(sum(line) != entry.prime_norm + 1 for line in lines):
        problems.append(f"{name}: the {entry.sums} do not add up to "
                        f"{entry.prime_norm + 1}")
    product = [1]
    for factor in entry.charpoly_factors:
        product = _poly_mul(product, list(factor))
    if characteristic_polynomial(entry.matrix) != product:
        problems.append(f"{name}: the characteristic polynomial is not the "
                        "product of the given factors")
    return problems


def check_consistency():
    r"""
    Return the list of inconsistencies found in the data of this module.

    These checks are made:

    - the rows (or columns) of each Brandt matrix add up to
      `N(\mathfrak p) + 1`, and its characteristic polynomial is the product of
      the given factors;
    - each rational Hecke eigenvalue is a root of the characteristic polynomial
      of the Brandt matrix with the same level and prime;
    - the newforms ``31.1-a`` and ``31.2-a`` over `\QQ(\sqrt 5)` are Galois
      conjugate: conjugation `w \mapsto 1 - w` swaps their levels, fixes the
      primes `(2)`, `(2w - 1)`, `(3)` and swaps `(3w - 2)` and `(3w - 1)`;
    - the orbit sizes add up to the number of points of the projective line
      and divide the order of the unit group;
    - over `\QQ(\sqrt 5)` in parallel weight 2, `\dim S_2(\mathfrak N)` is the
      class number of the Eichler order of level `\mathfrak N` minus 1, and the
      number of orbits is that class number (the maximal order has one class,
      and the narrow class number of `\QQ(\sqrt 5)` is 1);
    - the dimension is the new dimension plus the old parts, the dimensions of
      the newforms add up to the new dimension, and two entries for the same
      space agree;
    - the mass equals `\sum_i 1/\#(\mathcal O_i^\times/\mathcal O_F^\times)`
      and Eichler's formula `2^{1-n} |\zeta_F(-1)| h_F`.

    OUTPUT: a list of strings, one for each failed check. It is empty when all
    checks pass.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import check_consistency
        sage: check_consistency()
        []
    """
    problems = []

    # Brandt matrices
    for entry in BRANDT_MATRICES:
        problems += check_brandt_matrix(entry)

    # Rational eigenvalues are roots of the Brandt characteristic polynomials
    for brandt in BRANDT_MATRICES:
        charpoly = characteristic_polynomial(brandt.matrix)
        for form in EIGENVALUES:
            if (form.field, form.level) != (brandt.field, brandt.level):
                continue
            for prime, value in form.eigenvalues:
                if prime != brandt.prime:
                    continue
                try:
                    value = Fraction(value)
                except ValueError:  # not a rational number
                    continue
                if _poly_eval(charpoly, value) != 0:
                    problems.append(
                        f"{form.label}: the eigenvalue {value} at "
                        f"{_ideal(prime)} is not an eigenvalue of the Brandt "
                        f"matrix")

    # The newforms 31.1-a and 31.2-a are Galois conjugate
    conjugate = {('2',): ('2',), ('2*w - 1',): ('2*w - 1',), ('3',): ('3',),
                 ('3*w - 2',): ('3*w - 1',), ('3*w - 1',): ('3*w - 2',)}
    forms = {form.label: dict(form.eigenvalues) for form in EIGENVALUES}
    first, second = forms['2.2.5.1-31.1-a'], forms['2.2.5.1-31.2-a']
    for prime, value in first.items():
        image = conjugate.get(prime)
        if image in second and second[image] != value:
            problems.append(f"31.1-a and 31.2-a are not conjugate at "
                            f"{_ideal(prime)}")

    # Orbits
    for entry in ORBITS:
        name = f"{entry.field}, level {_ideal(entry.level)}"
        if sum(entry.orbit_sizes) != entry.points:
            problems.append(f"{name}: the orbit sizes do not add up to "
                            f"{entry.points}")
        if any(entry.unit_group_order % size for size in entry.orbit_sizes):
            problems.append(f"{name}: an orbit size does not divide "
                            f"{entry.unit_group_order}")

    # Eichler class numbers over Q(sqrt5)
    class_numbers = EICHLER_CLASS_NUMBERS_QSQRT5
    for entry in DIMENSIONS:
        if (entry.field == 'Q(sqrt5)' and entry.weight == 2
                and entry.level_norm in class_numbers
                and entry.dimension != class_numbers[entry.level_norm] - 1):
            problems.append(f"Q(sqrt5), level {_ideal(entry.level)}: the "
                            f"dimension does not match the class number")
    for entry in ORBITS:
        if (entry.field == 'Q(sqrt5)' and entry.level_norm in class_numbers
                and len(entry.orbit_sizes) != class_numbers[entry.level_norm]):
            problems.append(f"Q(sqrt5), level {_ideal(entry.level)}: the "
                            f"number of orbits does not match the class number")
    for field, bound in ZERO_DIMENSION_UP_TO_NORM.items():
        for entry in DIMENSIONS:
            if (entry.field == field and entry.weight == 2
                    and entry.level_norm <= bound and entry.dimension != 0):
                problems.append(f"{field}, level {_ideal(entry.level)}: the "
                                f"dimension should be 0")
        if field == 'Q(sqrt5)' and any(class_numbers[n] != 1
                                       for n in class_numbers if n <= bound):
            problems.append(f"{field}: a level of norm at most {bound} has "
                            f"class number 2")

    # Dimensions
    seen = {}
    for entry in DIMENSIONS:
        name = f"{entry.field}, level {_ideal(entry.level)}"
        if entry.new_dimension is not None:
            if (entry.newform_dimensions is not None
                    and sum(entry.newform_dimensions) != entry.new_dimension):
                problems.append(f"{name}: the newforms do not add up to the "
                                f"new dimension")
            old = sum(d * c for d, c in entry.old_parts)
            if (entry.dimension is not None
                    and entry.dimension != entry.new_dimension + old):
                problems.append(f"{name}: the dimension is not new + old")
        key = (entry.field, entry.level, entry.weight)
        if key in seen and seen[key] != entry.dimension:
            problems.append(f"{name}: two entries give different dimensions")
        seen[key] = entry.dimension

    # Masses
    for entry in MAXIMAL_ORDERS:
        name = f"{entry.field}, maximal order"
        if entry.unit_group_orders is not None:
            if len(entry.unit_group_orders) != entry.class_number:
                problems.append(f"{name}: one unit group order per class is "
                                f"needed")
            if (entry.mass is not None and entry.mass
                    != sum(Fraction(1, e) for e in entry.unit_group_orders)):
                problems.append(f"{name}: the mass is not the sum of the "
                                f"1/#(O_i^x/Z_F^x)")
        field = FIELDS[entry.field]
        zeta = ZETA_MINUS_ONE.get(entry.field)
        if (entry.mass is not None and zeta is not None
                and field.class_number is not None
                and entry.mass != (Fraction(2) ** (1 - field.degree)
                                   * abs(zeta) * field.class_number)):
            problems.append(f"{name}: the mass does not match Eichler's "
                            f"formula")

    return problems
