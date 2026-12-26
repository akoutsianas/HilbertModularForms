r"""
Known values for testing

This module collects published values that the package will be tested against:
dimensions of spaces of Hilbert cusp forms, the dimensions of newforms, Brandt
matrices, Hecke eigenvalues, orbit sizes, class numbers, masses and values of
zeta functions. Each value carries its source.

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

import re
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
class EigenvalueColumn:
    r"""
    A column of a table of Hecke eigenvalues that gives the level of each
    newform only by its norm, up to Galois conjugation: the eigenvalues of
    one newform, as pairs ``(prime, eigenvalue)`` as in :class:`Eigenvalues`.
    At the primes that divide the level, the value is the eigenvalue of
    `U_\mathfrak p`. The weight is parallel weight 2 unless ``weight`` says
    otherwise.
    """
    field: str
    level_norm: int
    label: str
    eigenvalues: tuple
    source: str = ""
    note: str = ""
    weight: object = 2


@dataclass(frozen=True)
class EllipticCurveData:
    r"""
    An elliptic curve over a real quadratic field from the LMFDB, with its
    reduction at the primes that divide its conductor.

    By modularity, the curve has the Hecke eigenvalues of a newform of
    parallel weight 2 with rational eigenvalues and trivial central
    character, whose level is the conductor: at a prime `P` of good
    reduction, `a(P) = N(P) + 1 - \#E(\ZZ_F/P)`. ``ainvs`` are the
    Weierstrass coefficients `a_1, a_2, a_3, a_4, a_6`. ``bad_primes`` lists
    triples ``(prime, a, sign)``: ``a`` is 1, `-1` or 0 when the reduction
    at the prime is split multiplicative, nonsplit multiplicative or
    additive, and ``sign`` is the local root number. These are the
    coefficient `a(P)` of the newform and its Atkin--Lehner sign at `P`.
    """
    field: str
    label: str
    conductor: tuple
    conductor_norm: int
    ainvs: tuple
    bad_primes: tuple
    source: str = ""
    note: str = ""


@dataclass(frozen=True)
class Newforms:
    r"""
    The newforms of parallel weight 2 at one level: the label of the level in
    the source, and the dimensions of the Galois orbits of newforms, in the
    order of their labels (``a``, ``b``, ...). An empty tuple means that
    there are no newforms.
    """
    field: str
    level: tuple
    level_norm: int
    label: str
    dimensions: tuple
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
LMFDB_QSQRT10 = "LMFDB, Hilbert modular forms over 2.2.40.1"
LMFDB_CURVES = ("LMFDB, elliptic curves over number fields: the data files of the "
                "repository JohnCremona/ecnf-data on GitHub, from which the LMFDB "
                "makes its tables (downloaded on 25 December 2026)")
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
    'Q(sqrt2)': Field('x^2 - 2', 'a', 2, 8, class_number=1),
    'Q(sqrt3)': Field('x^2 - 3', 'a', 2, 12, class_number=1,
                      note="the narrow class number is 2"),
    'Q(sqrt13)': Field('x^2 - x - 3', 'w', 2, 13, class_number=1,
                       note="w = (1 + sqrt(13))/2"),
    'Q(sqrt17)': Field('x^2 - x - 4', 'w', 2, 17, class_number=1,
                       note="w = (1 + sqrt(17))/2"),
    'Q(sqrt10)': Field('x^2 - 10', 'a', 2, 40, class_number=2),
    'Q(sqrt65)': Field('x^2 - x - 16', 'w', 2, 65, class_number=2,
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
              source=DEMBELE_VOIGHT + ", Example 4.4; " + LMFDB + ", 61.2-a",
              note="one Galois orbit, with Hecke field Q(sqrt5). (3w + 7) = "
                   "(-3w - 7) is the LMFDB level 61.2; 61.1 is its conjugate "
                   "(3w - 10)"),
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
              newform_dimensions=(2, 2, 6),
              source=VOIGHT_ANTS_IX + ", Example 2",
              note="the definite and the indefinite method agree. The 10 "
                   "count all central characters; 4 of them have trivial "
                   "central character (computed in phase 3). The other 6 "
                   "make one Galois orbit over Q: in the characteristic "
                   "polynomial of T_P that Voight prints for P above 2, "
                   "(T^2 - 2T - 1) "
                   "(T^2 + 2T - 1) (T^6 + 11T^4 + 31T^2 + 9), the factor of "
                   "degree 6 is irreducible over Q. He gives the dimensions "
                   "2, 2, 3, 3: his 3, 3 match the two cubic factors of it over "
                   "Q(sqrt(-1)). We list the orbits over Q, as the LMFDB does"),
    Dimension('cubic 2057', ('1',), 1, 2, 2, source=VOIGHT_ANTS_IX,
              note="the Shimura curve is a union of two curves of genus 1, "
                   "one for each narrow ideal class (phase 10). The group "
                   "O^1/{+-1} of each maximal order has genus 2 and index 2 "
                   "in Voight's group O^x_+/Z_F^x of signature (1; 2^5, 3^2)"),
]

#: Over these fields, `\dim S_2(\mathfrak N) = 0` for every level of norm at
#: most the given bound. Source: Dembélé--Voight, Example 6.3.
ZERO_DIMENSION_UP_TO_NORM = {'Q(sqrt5)': 30}


# ----------------------------------------------------------------------------
# Newforms
# ----------------------------------------------------------------------------

_LMFDB_NOTE = "fetched from the LMFDB on 24 December 2026"

#: Newforms of parallel weight 2. Over `\QQ(\sqrt 5)` the table lists every
#: level of norm at most 100 that has newforms (see
#: :data:`NEWFORMS_COMPLETE_UP_TO_NORM`). The generators are those of the
#: LMFDB, up to sign.
NEWFORMS = [
    # Q(sqrt5): the LMFDB labels 31.1 to 100.1
    Newforms('Q(sqrt5)', ('5*w - 2',), 31, '31.1', (1,), LMFDB, _LMFDB_NOTE),
    Newforms('Q(sqrt5)', ('5*w - 3',), 31, '31.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('6',), 36, '36.1', (1,), LMFDB, "base change"),
    Newforms('Q(sqrt5)', ('6*w - 5',), 41, '41.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('6*w - 1',), 41, '41.2', (1,), LMFDB,
             "(6w - 1) = (w - 7)"),
    Newforms('Q(sqrt5)', ('6*w - 3',), 45, '45.1', (1,), LMFDB, "base change"),
    Newforms('Q(sqrt5)', ('7',), 49, '49.1', (1,), LMFDB, "base change"),
    Newforms('Q(sqrt5)', ('w + 7',), 55, '55.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('w - 8',), 55, '55.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('3*w - 10',), 61, '61.1', (2,), LMFDB),
    Newforms('Q(sqrt5)', ('3*w + 7',), 61, '61.2', (2,), LMFDB),
    Newforms('Q(sqrt5)', ('8',), 64, '64.1', (1,), LMFDB, "base change"),
    Newforms('Q(sqrt5)', ('8*w - 7',), 71, '71.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 1',), 71, '71.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 6',), 76, '76.1', (1, 1), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 2',), 76, '76.2', (1, 1), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 5',), 79, '79.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 3',), 79, '79.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('8*w - 4',), 80, '80.1', (1,), LMFDB, "base change"),
    Newforms('Q(sqrt5)', ('9',), 81, '81.1', (1,), LMFDB,
             "base change, with complex multiplication"),
    Newforms('Q(sqrt5)', ('10*w + 1',), 89, '89.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('10*w - 11',), 89, '89.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('2*w - 11',), 95, '95.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('2*w + 9',), 95, '95.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('9*w - 6',), 99, '99.1', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('9*w - 3',), 99, '99.2', (1,), LMFDB),
    Newforms('Q(sqrt5)', ('10',), 100, '100.1', (1, 1), LMFDB, "base change"),
    # Q(sqrt10): all central characters
    Newforms('Q(sqrt10)', ('2', 'a'), 2, '2.1', (), LMFDB_QSQRT10, _LMFDB_NOTE),
    Newforms('Q(sqrt10)', ('3', 'a + 1'), 3, '3.1', (), LMFDB_QSQRT10,
             "either prime above 3"),
    Newforms('Q(sqrt10)', ('3',), 9, '9.1', (2, 2, 3, 3), LMFDB_QSQRT10,
             "a is not a base change, b, c and d are"),
    Newforms('Q(sqrt10)', ('a + 1',), 9, '9.2', (2, 2, 2), LMFDB_QSQRT10,
             "the LMFDB writes the generator as -w - 1"),
    Newforms('Q(sqrt10)', ('a - 1',), 9, '9.3', (2, 2, 2), LMFDB_QSQRT10),
]

#: Over these fields, :data:`NEWFORMS` lists every level of norm at most the
#: given bound that has newforms.
NEWFORMS_COMPLETE_UP_TO_NORM = {'Q(sqrt5)': 100}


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
           note="the points (1:0), (1:1) and (23:1) have stabilizers of "
                "orders 2, 3 and 5; Example 4.6 gives 2, 5 and 3 (checked "
                "with the matrices of the paper on 25 December 2026)"),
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

#: The first 24 primes of `\QQ(\sqrt 5)`, in the order of the LMFDB, as
#: pairs ``(generator, norm)``. The generators are those of the LMFDB, up to
#: sign.
LMFDB_PRIMES_QSQRT5 = (
    ('2', 4), ('2*w - 1', 5), ('3', 9), ('3*w - 2', 11), ('3*w - 1', 11),
    ('4*w - 3', 19), ('4*w - 1', 19), ('w + 5', 29), ('w - 6', 29),
    ('5*w - 2', 31), ('5*w - 3', 31), ('6*w - 5', 41), ('w - 7', 41),
    ('7', 49), ('2*w - 9', 59), ('7*w - 5', 59), ('3*w - 10', 61),
    ('3*w + 7', 61), ('8*w - 7', 71), ('w - 9', 71), ('8*w - 5', 79),
    ('3*w - 11', 79), ('10*w + 1', 89), ('10*w - 11', 89))


def _lmfdb_eigenvalues(values):
    r"""
    Return the pairs ``(prime, eigenvalue)`` for a list of eigenvalues at the
    primes of :data:`LMFDB_PRIMES_QSQRT5`.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _lmfdb_eigenvalues
        sage: _lmfdb_eigenvalues([-3, -2])
        ((('2',), '-3'), (('2*w - 1',), '-2'))
    """
    return tuple(((p,), str(v)) for (p, _), v in zip(LMFDB_PRIMES_QSQRT5, values))


#: Hecke eigenvalues of newforms.
EIGENVALUES = [
    Eigenvalues('Q(sqrt5)', ('5*w - 2',), 31, '2.2.5.1-31.1-a',
                _lmfdb_eigenvalues([-3, -2, 2, 4, -4, -4, 4, -2, -2, -1, 8,
                                    -6, -6, 2, 12, -4, 6, -2, 0, -8, 0, 16,
                                    -6, 10]),
                atkin_lehner=((('5*w - 2',), 1),),
                source=LMFDB,
                note="(5w - 2) divides the level: its value is the eigenvalue "
                     "of U_p. " + _LMFDB_NOTE),
    Eigenvalues('Q(sqrt5)', ('w - 7',), 41, '2.2.5.1-41.2-a',
                _lmfdb_eigenvalues([-2, -1, -4, 5, -2, 6, -1, 2, 9, 4, -10,
                                    0, -1, -6, 4, -3, -8, 6, -12, 9, -4, -11,
                                    -1, -8]),
                atkin_lehner=((('w - 7',), 1),),
                source=LMFDB,
                note="(w - 7) = (6w - 1) divides the level: its value is the "
                     "eigenvalue of U_p. " + _LMFDB_NOTE),
    Eigenvalues('Q(sqrt5)', ('6*w - 3',), 45, '2.2.5.1-45.1-a',
                _lmfdb_eigenvalues([-3, 1, 1, -4, -4, 4, 4, -2, -2, 0, 0, 10,
                                    10, -14, -4, -4, -2, -2, -8, -8, 0, 0, -6,
                                    -6]),
                atkin_lehner=((('2*w - 1',), -1), (('3',), -1)),
                source=LMFDB,
                note="the base change of the elliptic curve 15a: at each prime "
                     "P that does not divide the level, the value is "
                     "N(P) + 1 - #E(Z_F/P) for E = 15a1 (checked in Sage). "
                     "(2w - 1) and (3) divide the level: their values are the "
                     "eigenvalues of U_p. " + _LMFDB_NOTE),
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


#: The primes of Table 3 of [Dembélé 2005], in its order, as pairs
#: ``(generator, norm)``. The paper writes `\omega_5` for `w`. The two primes
#: of each split norm are swapped by the conjugation `w \mapsto 1 - w`.
DEMBELE_TABLE_3_PRIMES = (
    ('2', 4), ('w + 2', 5), ('3', 9), ('w + 3', 11), ('-w + 4', 11),
    ('w + 4', 19), ('-w + 5', 19), ('w + 5', 29), ('-w + 6', 29),
    ('2*w + 5', 31), ('-2*w + 7', 31), ('w + 6', 41), ('-w + 7', 41),
    ('7', 49), ('2*w + 7', 59), ('-2*w + 9', 59), ('3*w + 7', 61),
    ('-3*w + 10', 61), ('w + 8', 71), ('-w + 9', 71), ('3*w + 8', 79),
    ('-3*w + 11', 79), ('w + 9', 89), ('-w + 10', 89))


def _dembele_column(level_norm, label, values, note=""):
    r"""
    Return the column of Table 3 of [Dembélé 2005] with the eigenvalues
    ``values`` at the primes of :data:`DEMBELE_TABLE_3_PRIMES`.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _dembele_column
        sage: _dembele_column(31, 'f', [-3, -2]).eigenvalues
        ((('2',), '-3'), (('w + 2',), '-2'))
    """
    eigenvalues = tuple(((p,), str(v)) for (p, _), v
                        in zip(DEMBELE_TABLE_3_PRIMES, values))
    return EigenvalueColumn('Q(sqrt5)', level_norm, label, eigenvalues,
                            source=DEMBELE_2005 + ", Table 3", note=note)


#: Table 3 of [Dembélé 2005]: the newforms over `\QQ(\sqrt 5)` at the levels
#: of norm 31 to 100, up to Galois conjugation, with their eigenvalues at the
#: primes of :data:`DEMBELE_TABLE_3_PRIMES`. The paper gives each level only by
#: its norm, and calls the newforms of one level ``f``, or ``f1`` and ``f2``.
#: Copied from the printed table on 24 December 2026. All 456 values agree
#: with the package: 427 at the primes that do not divide the level, and 29 at
#: the primes that divide it, where they are the eigenvalues of `U_P`. The
#: columns of norm 31, 41 and 45 agree with the LMFDB at all 24 primes (see
#: :func:`check_consistency`).
DEMBELE_TABLE_3 = [
    _dembele_column(31, 'f', [-3, -2, 2, -4, 4, 4, -4, -2, -2, -1, 8, -6, -6,
                              2, 12, -4, 6, -2, -8, 0, 16, 0, 10, -6]),
    _dembele_column(36, 'f', [-1, -4, -1, 2, 2, 0, 0, 0, 0, -8, -8, 2, 2, 10,
                              -10, -10, 2, 2, 12, 12, 0, 0, 10, 10]),
    _dembele_column(41, 'f', [-2, -1, -4, -2, 5, -1, 6, 9, 2, 4, -10, -1, 0,
                              -6, 4, -3, -8, 6, 9, -12, -11, -4, -8, -1]),
    _dembele_column(45, 'f', [-3, 1, 1, -4, -4, 4, 4, -2, -2, 0, 0, 10, 10,
                              -14, -4, -4, -2, -2, -8, -8, 0, 0, -6, -6]),
    _dembele_column(49, 'f', [0, -4, 5, -3, -3, 0, 0, 5, 5, 2, 2, 2, 2, -1,
                              -10, -10, -8, -8, -8, -8, 5, 5, 0, 0]),
    _dembele_column(55, 'f', [-1, -1, -2, -1, 0, 8, -4, -6, 6, 8, -4, -6, 6,
                              14, -12, 0, -10, 2, 0, 0, 8, -4, -18, 6]),
    _dembele_column(61, 'f',
                    ['2*w - 2', '-3*w + 1', '-w - 2', '4*w - 2', '-w',
                     '3*w - 6', 'w + 1', '-2*w + 6', '-5*w + 1', '5*w - 1',
                     '-2*w + 8', '-4*w - 6', '2*w + 4', '-4*w + 2',
                     '10*w - 6', '-7*w + 7', -1, 0, '4*w - 4', '-3*w + 5',
                     '4*w + 4', '-2*w - 6', '-3*w - 8', '-2*w + 4'],
                    note="the Hecke field is Q(sqrt5): here w is (1 + sqrt5)/2 "
                         "in the Hecke field, not in the base field"),
    _dembele_column(64, 'f', [0, -2, 2, -4, -4, 4, 4, -2, -2, 0, 0, 2, 2, 10,
                              12, 12, -10, -10, 8, 8, -16, -16, -6, -6]),
    _dembele_column(71, 'f', [-1, 0, -2, 0, 0, -4, 2, -6, 6, 8, 2, 12, 6, -4,
                              6, -12, -10, -4, -1, 6, 14, -4, 18, 6]),
    _dembele_column(76, 'f1', [-1, 1, -5, -3, 2, -1, 5, -10, 5, -3, 7, 2, 2,
                               0, 10, 0, 12, -8, 7, -8, 5, 15, -15, 0]),
    _dembele_column(76, 'f2', [1, -3, 1, 3, -6, 1, -7, -6, 3, 5, 5, 6, 6, -4,
                               6, -12, 8, 8, -9, 0, -1, -1, 9, 0]),
    _dembele_column(79, 'f', [1, -2, -2, -4, 0, 4, 8, 6, -2, -8, 0, 2, -2, -2,
                              -4, 4, 14, 10, -16, 12, 8, -1, -14, 18]),
    _dembele_column(80, 'f', [0, -1, -2, 0, 0, -4, -4, 6, 6, -4, -4, 6, 6,
                              -10, 12, 12, 2, 2, -12, -12, 8, 8, -6, -6]),
    _dembele_column(81, 'f', [-1, 0, 0, 0, 0, -4, -4, 0, 0, 8, 8, 0, 0, 14, 0,
                              0, 2, 2, 0, 0, -16, -16, 0, 0]),
    _dembele_column(89, 'f', [-1, 0, 4, 0, -6, -4, 2, 6, 6, -4, -4, 0, 6, -4,
                              12, 0, 14, -4, 0, 12, 2, -16, -1, 6]),
    _dembele_column(95, 'f', [-1, 1, -2, 0, 0, 1, -4, 6, -6, 8, -4, -6, -6, 2,
                              12, 12, 14, -10, 0, 12, -16, 8, -6, 6]),
    _dembele_column(99, 'f', [1, -2, 1, 1, -4, 4, -4, 6, -2, -8, 8, -6, 2, 2,
                              12, 12, -2, -2, 8, -8, 8, 16, 2, -14]),
    _dembele_column(100, 'f1', [-1, 0, 5, -3, -3, -5, -5, 0, 0, 2, 2, -3, -3,
                                10, 0, 0, 2, 2, 12, 12, 10, 10, -15, -15]),
    _dembele_column(100, 'f2', [1, 0, -5, -3, -3, 5, 5, 0, 0, 2, 2, -3, -3,
                                -10, 0, 0, 2, 2, 12, 12, -10, -10, 15, 15]),
]

#: Tables 1 and 2 of [Dembélé 2005]: the newforms of weight `(2, 4)` over
#: `\QQ(\sqrt 5)` at the levels `(3 + w)` of norm 11 (Example 3.5, one newform)
#: and `(7 + 2w)` of norm 59 (Example 3.6, three newforms), with their
#: eigenvalues in `\ZZ[w]`, where `w = (1 + \sqrt 5)/2`. The paper writes the
#: prime of norm 5 as `\sqrt 5`, here `2w - 1`. It does not say which real
#: place has the weight 2. Its values are, as elements of `\ZZ[w]`, the
#: eigenvalues of the package's forms of weight `(4, 2)` at the same levels
#: and primes; this is the weight `(2, 4)` in the order of
#: ``F.real_embeddings()`` if the paper's `w` is read as the real number
#: `(1 + \sqrt 5)/2` (the package reads its values through the first real
#: embedding, `w \mapsto (1 - \sqrt 5)/2`). Copied from the printed tables on
#: 24 December 2026; all 21 values agree with the package.
DEMBELE_WEIGHT_2_4 = [
    EigenvalueColumn('Q(sqrt5)', 11, 'f', (
        (('2',), '4*w - 12'), (('2*w - 1',), '-10*w'), (('3',), '12*w - 6'),
        (('-w + 4',), '30*w + 2'), (('w + 4',), '-88*w - 16'),
        (('-w + 5',), '-30*w + 70')),
        source=DEMBELE_2005 + ", Table 1", weight=(2, 4)),
    EigenvalueColumn('Q(sqrt5)', 59, 'f1', (
        (('2',), '-14'), (('2*w - 1',), '-w - 17'), (('3',), '24*w - 21'),
        (('w + 3',), '14*w - 23'), (('-w + 4',), '-53*w + 28')),
        source=DEMBELE_2005 + ", Table 2", weight=(2, 4)),
    EigenvalueColumn('Q(sqrt5)', 59, 'f2', (
        (('2',), '4*w'), (('2*w - 1',), '-4*w + 2'), (('3',), '-12*w + 30'),
        (('w + 3',), '-12*w + 4'), (('-w + 4',), '16*w + 4')),
        source=DEMBELE_2005 + ", Table 2", weight=(2, 4)),
    EigenvalueColumn('Q(sqrt5)', 59, 'f3', (
        (('2',), '-4*w + 6'), (('2*w - 1',), '3*w + 11'), (('3',), '12*w - 45'),
        (('w + 3',), '30*w + 1'), (('-w + 4',), '-21*w - 30')),
        source=DEMBELE_2005 + ", Table 2", weight=(2, 4)),
]

#: Elliptic curves from the LMFDB over seven real quadratic fields, with
#: small conductors. Each gives a newform of parallel weight 2 with rational
#: eigenvalues and trivial central character; the bad primes give its
#: coefficients and Atkin--Lehner signs there (see :class:`EllipticCurveData`).
#: The curves are chosen to have all kinds of reduction, both signs, some
#: complex multiplication, base change, and fields with class number 2. The
#: field generator is that of :data:`FIELDS`, which is the generator of the
#: LMFDB. On 25 December 2026 the package was compared with all the curves of
#: the data files up to these norms of the conductor: 300 over `\QQ(\sqrt 5)`,
#: 100 over `\QQ(\sqrt 2)`, `\QQ(\sqrt 3)`, `\QQ(\sqrt{13})` and
#: `\QQ(\sqrt{17})`, 50 over `\QQ(\sqrt{10})` and 30 over `\QQ(\sqrt{65})`.
#: There were 532 isogeny classes at 295 levels. At each of these levels the
#: number of rational newforms with trivial central character was the number
#: of classes, each class agreed with one newform at the primes of norm at
#: most 50, and all 991 values of `a(P)` and all 991 signs at the bad primes
#: agreed.
LMFDB_ELLIPTIC_CURVES = [
    EllipticCurveData('Q(sqrt5)', '2.2.5.1-31.1-a1', ('5*w - 2',), 31,
                      ('1', 'w + 1', 'w', 'w', '0'),
                      ((('5*w - 2',), -1, 1),),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt5)', '2.2.5.1-36.1-a1', ('6',), 36,
                      ('w + 1', 'w', 'w', '0', '0'),
                      ((('2',), -1, 1), (('3',), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt5)', '2.2.5.1-80.1-a1', ('-8*w + 4',), 80,
                      ('0', '1', '0', '-36', '-140'),
                      ((('-2*w + 1',), -1, 1), (('2',), 0, 1)),
                      source=LMFDB_CURVES,
                      note="the base change of the curves 20.a2 and 100.a2 over Q"),
    EllipticCurveData('Q(sqrt5)', '2.2.5.1-81.1-a1', ('9',), 81,
                      ('1', '-1', 'w', '-2*w', 'w'),
                      ((('3',), 0, 1),),
                      source=LMFDB_CURVES,
                      note="CM by the order of discriminant -15"),
    EllipticCurveData('Q(sqrt2)', '2.2.8.1-28.1-a1', ('-4*a + 2',), 28,
                      ('a', '-a + 1', '0', '-9*a - 18', '-320*a - 467'),
                      ((('a',), 0, -1), (('-2*a + 1',), 1, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt2)', '2.2.8.1-32.1-a1', ('4*a',), 32,
                      ('a', '1', '0', '15*a - 22', '46*a - 69'),
                      ((('a',), 0, 1),),
                      source=LMFDB_CURVES,
                      note="CM by the order of discriminant -64"),
    EllipticCurveData('Q(sqrt2)', '2.2.8.1-34.1-a1', ('a + 6',), 34,
                      ('a + 1', 'a - 1', 'a', '-16*a + 19', '-25*a + 31'),
                      ((('a',), -1, 1), (('-3*a - 1',), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt3)', '2.2.12.1-9.1-a1', ('3',), 9,
                      ('a + 1', 'a - 1', 'a', '25*a - 45', '72*a - 127'),
                      ((('a',), 0, 1),),
                      source=LMFDB_CURVES,
                      note="CM by the order of discriminant -36"),
    EllipticCurveData('Q(sqrt3)', '2.2.12.1-24.1-a1', ('2*a + 6',), 24,
                      ('a + 1', '1', '0', '1035*a - 1791', '-23450*a + 40617'),
                      ((('a + 1',), 0, 1), (('a',), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt3)', '2.2.12.1-33.1-b1', ('a + 6',), 33,
                      ('a', 'a + 1', '1', '-727*a + 1262', '19515*a - 33800'),
                      ((('a',), 1, -1), (('2*a + 1',), 1, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt13)', '2.2.13.1-4.1-a1', ('2',), 4,
                      ('1', '1', 'w', '-29*w + 2', '-52*w - 106'),
                      ((('2',), -1, 1),),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt13)', '2.2.13.1-27.1-a1', ('-3*w',), 27,
                      ('1', 'w - 1', '1', '-w + 1', '-2'),
                      ((('-w',), 0, -1), (('-w + 1',), 1, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt13)', '2.2.13.1-36.1-a1', ('6',), 36,
                      ('w + 1', '0', 'w + 1', '1023*w - 2390', '24243*w - 55924'),
                      ((('-w',), 1, -1), (('-w + 1',), 1, -1), (('2',), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt17)', '2.2.17.1-8.3-a1', ('-w - 3',), 8,
                      ('w + 1', '-w', 'w + 1', '4*w + 7', '-34*w - 53'),
                      ((('-w - 1',), 0, 1),),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt17)', '2.2.17.1-16.1-a1', ('4',), 16,
                      ('0', 'w + 1', '0', '-38*w - 77', '-268*w - 444'),
                      ((('-w + 2',), 0, -1), (('-w - 1',), 0, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt17)', '2.2.17.1-18.1-a1', ('-3*w + 6',), 18,
                      ('1', 'w', 'w', '304*w - 779', '4017*w - 10293'),
                      ((('-w + 2',), 1, -1), (('3',), 1, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt10)', '2.2.40.1-6.1-b1', ('a + 2',), 6,
                      ('1', '-a + 1', 'a + 1', '314*a - 2006', '8873*a - 39813'),
                      ((('2', 'a'), 1, -1), (('3', 'a + 2'), 1, -1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt10)', '2.2.40.1-12.1-b1', ('6', '2*a + 2'), 12,
                      ('a', '-a', 'a', '-5*a - 11', '50*a + 161'),
                      ((('2', 'a'), 0, -1), (('3', 'a + 1'), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt10)', '2.2.40.1-18.2-d1', ('18', 'a + 8'), 18,
                      ('a', '-a', 'a', '10*a - 39', '-21*a + 66'),
                      ((('2', 'a'), 1, -1), (('3', 'a + 2'), 0, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt65)', '2.2.65.1-1.1-a1', ('1',), 1,
                      ('w', 'w', '0', '-11741*w - 41459', '-1744313*w - 6159394'),
                      (),
                      source=LMFDB_CURVES,
                      note="good reduction at every prime"),
    EllipticCurveData('Q(sqrt65)', '2.2.65.1-8.1-a1', ('4', '2*w'), 8,
                      ('w', '-w + 1', 'w', '-3*w + 4', '-2*w + 4'),
                      ((('2', 'w'), 0, -1), (('2', 'w + 1'), -1, 1)),
                      source=LMFDB_CURVES),
    EllipticCurveData('Q(sqrt65)', '2.2.65.1-10.2-a1', ('-w + 3',), 10,
                      ('w', '-w', 'w', '13*w - 80', '107*w - 512'),
                      ((('2', 'w + 1'), 1, -1), (('5', 'w + 2'), 1, -1)),
                      source=LMFDB_CURVES),
]

#: Test cases for the Shimura-curve method (phase 9): the discriminant of a
#: cubic field, what is computed there, and the source.
INDEFINITE_EXAMPLES = (
    (1101, "S_2 of level 1", GREENBERG_VOIGHT),
    (2057, "x^3 - 11*x - 11; dim S_2(1) = 2", VOIGHT_ANTS_IX),
    (257, "class number 1 and narrow class number 2",
     DEMBELE_VOIGHT + ", Example 9.4"),
)

#: The Hecke eigenvalues at the level 1 of the three examples of
#: Greenberg--Voight, Section 7 (phase 9): over the cubic fields of
#: discriminant 1101 (Table 7.2), 1369 (Table 7.3) and 961 (Table 7.4). For
#: each discriminant: the polynomial of the field, with root ``w``; whether
#: the primes are given by a generator or by their norm; and for each prime
#: the characteristic polynomial of `T_P` on `S_2(1)`, from the highest
#: degree. For 1101 and 1369 the tables give the eigenvalue `a(P)`, so the
#: polynomial is `x - a(P)`; in Tables 7.3 and 7.4 the value holds at each
#: prime of the given norm. The polynomials of 1101 and 1369 are those of the
#: paper. The paper gives none for 961; this field is the cubic subfield of
#: `\QQ(\zeta_{31})`.
GREENBERG_VOIGHT_TABLES = {
    1101: ('x^3 - x^2 - 9*x + 12', 'generator', (
        ('w - 2', (1, 0)), ('w - 3', (1, 3)), ('w - 1', (1, 1)),
        ('w^2 + w - 7', (1, 3)), ('w + 1', (1, 6)), ('w^2 - 2*w - 1', (1, -6)),
        ('2*w^2 - 19', (1, -3)), ('w^2 - 5', (1, 0)), ('3*w - 5', (1, -4)),
        ('w^2 + 2*w - 7', (1, 0)), ('w^2 - 11', (1, -9)), ('3*w - 7', (1, 9)))),
    1369: ('x^3 - x^2 - 12*x - 11', 'norm', (
        (8, (1, 5)), (11, (1, 2)), (23, (1, 4)), (27, (1, 0)), (29, (1, -9)),
        (31, (1, 10)), (37, (1, 11)), (43, (1, -2)), (47, (1, -6)))),
    961: ('x^3 - x^2 - 10*x + 8', 'norm', (
        (2, (1, 2, -1)), (23, (1, 8, 16)), (27, (1, -4, -28)), (29, (1, 8, 8)),
        (31, (1, 20, 100)), (47, (1, -8, -16)))),
}

#: Table 1 of Voight's paper at ANTS IX (phase 10): the Hecke eigenvalues of
#: the two newforms `f` and `g` of parallel weight 2 and level 1 over the cubic
#: field of discriminant 2057, of narrow class number 2. The first entry is
#: the polynomial of the field, with root ``w``; then, for each prime, a
#: generator, its norm, `a_P(f)` and `a_P(g)`. The form `g` is the twist of `f`
#: by the character of the narrow class group. The table prints the generator
#: of the prime of norm 9 as `2w + 7`, which has norm 123; the only prime of
#: norm 9 is `(w^2 - 2w - 7)`, which is used here.
VOIGHT_TABLE_1 = ('x^3 - 11*x - 11', (
    ('w + 2', 3, 2, -2), ('w + 3', 5, 1, 1), ('2', 8, -5, -5),
    ('w^2 - 2*w - 7', 9, -2, 2), ('w', 11, 0, 0), ('w^2 - w - 8', 17, -5, 5),
    ('w - 3', 17, -5, -5), ('2*w^2 - 5*w - 10', 23, 2, -2),
    ('w^2 - 3*w - 2', 25, -9, -9), ('w^2 - 6', 29, 9, -9), ('w + 4', 31, -2, -2),
    ('2*w^2 - 3*w - 16', 37, -3, 3), ('w^2 - 2*w - 9', 41, -5, 5),
    ('w^2 + w - 3', 49, -10, 10)))

#: Example 9.4 of Dembélé and Voight (phase 10): the Hecke eigenvalues of the
#: two newforms `f` and `g` of parallel weight 2 and level `(w)^2` over the
#: cubic field of discriminant 257, of class number 1 and narrow class number
#: 2. The entries are the polynomial of the field, with root ``w``, the
#: generators of the level, and for each prime its norm, `a_P(f)` and
#: `a_P(g)`; the paper gives the primes only by their norm. At the prime
#: `(w)` of norm 3, which divides the level, the paper gives `-1` for both
#: forms: this is the Atkin--Lehner sign. The eigenvalue of `U_{(w)}` is 0,
#: since the elliptic curves `E_f` and `E_g` of the paper have additive
#: reduction (type `I_4^*`) at `(w)`.
DEMBELE_VOIGHT_EXAMPLE_9_4 = ('x^3 - x^2 - 4*x + 3', ('w^2',), (
    (3, -1, -1), (7, 4, -4), (8, 3, 3), (9, -4, 4), (19, -4, -4), (25, -8, 8),
    (37, 4, -4), (41, -6, -6), (43, -8, 8), (47, 0, 0), (49, 4, -4),
    (53, 12, -12), (61, -8, 8), (61, 2, 2), (61, 4, -4)))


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


def _qsqrt5_element(text):
    r"""
    Return the pair ``(a, b)`` of integers with ``text`` equal to `a + bw`,
    for a string such as ``'2*w + 5'``, ``'-w + 4'`` or ``'7'`` in the
    generator `w = (1 + \sqrt 5)/2` of `\QQ(\sqrt 5)`.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _qsqrt5_element
        sage: _qsqrt5_element('-3*w + 10'), _qsqrt5_element('w'), _qsqrt5_element('-7')
        ((10, -3), (0, 1), (-7, 0))
    """
    a = b = 0
    for term in re.findall(r'[+-]?[^+-]+', text.replace(' ', '')):
        if term.endswith('w'):
            c = term[:-1].rstrip('*')
            b += int(c + '1') if c in ('', '+', '-') else int(c)
        else:
            a += int(term)
    return a, b


def _qsqrt5_norm(x):
    r"""
    Return the norm of the element `a + bw` of `\ZZ[w]`, given as ``(a, b)``,
    where `w = (1 + \sqrt 5)/2`: it is `a^2 + ab - b^2`.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _qsqrt5_norm
        sage: _qsqrt5_norm((5, 2)), _qsqrt5_norm((-3, 5))
        (31, -31)
    """
    a, b = x
    return a * a + a * b - b * b


def _qsqrt5_conjugate(x):
    r"""
    Return the Galois conjugate `(a + b) - bw` of `a + bw`, as a pair.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.known_values import _qsqrt5_conjugate
        sage: _qsqrt5_conjugate((3, 1))
        (4, -1)
    """
    a, b = x
    return a + b, -b


def _qsqrt5_same_ideal(x, y):
    r"""
    Return whether the nonzero elements ``x`` and ``y`` of `\ZZ[w]`, given
    as pairs, generate the same ideal: whether `x/y` is a unit.

    EXAMPLES:

    The prime `(w + 3)` of Dembélé's Table 3 is the prime `(3w - 2)` of the
    LMFDB::

        sage: from hilbert_modular_forms.tests.known_values import _qsqrt5_same_ideal
        sage: _qsqrt5_same_ideal((3, 1), (-2, 3)), _qsqrt5_same_ideal((3, 1), (-1, 3))
        (True, False)
    """
    n = _qsqrt5_norm(y)
    if abs(_qsqrt5_norm(x)) != abs(n):
        return False
    # x/y is integral when x * conj(y) is divisible by N(y)
    a, b = x
    c, d = _qsqrt5_conjugate(y)
    return (a * c + b * d) % n == 0 and (a * d + b * c + b * d) % n == 0


def _agree_up_to_conjugation(first, second):
    r"""
    Return whether two lists of Hecke eigenvalues over `\QQ(\sqrt 5)` agree,
    directly or after the conjugation `w \mapsto 1 - w` of the primes of the
    first, at the primes that they share (there must be some).

    INPUT:

    - ``first``, ``second`` -- tuples of pairs ``(prime, eigenvalue)`` as in
      :class:`Eigenvalues`, with rational eigenvalues

    EXAMPLES:

    The prime `(3w - 2)` is `(w + 3)`, and its conjugate is `(-w + 4)`. So
    the first list agrees with the second after conjugation, but not with
    the third::

        sage: from hilbert_modular_forms.tests.known_values import _agree_up_to_conjugation
        sage: first = ((('2',), '-3'), (('3*w - 2',), '4'))
        sage: second = ((('2',), '-3'), (('w + 3',), '-4'), (('-w + 4',), '4'))
        sage: third = ((('w + 3',), '-4'), (('-w + 4',), '-4'))
        sage: _agree_up_to_conjugation(first, second), _agree_up_to_conjugation(first, third)
        (True, False)
    """
    def agree(conjugate):
        common = 0
        for (p,), value in first:
            x = _qsqrt5_element(p)
            if conjugate:
                x = _qsqrt5_conjugate(x)
            for (q,), other in second:
                if _qsqrt5_same_ideal(x, _qsqrt5_element(q)):
                    if Fraction(value) != Fraction(other):
                        return False
                    common += 1
        return common > 0
    return agree(False) or agree(True)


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
      and Eichler's formula `2^{1-n} |\zeta_F(-1)| h_F`;
    - each level appears once in :data:`NEWFORMS`, the newforms have
      positive dimensions, there are none where the dimension is 0, and the
      dimensions agree with :data:`DIMENSIONS`;
    - the rational eigenvalues at the primes of :data:`LMFDB_PRIMES_QSQRT5`
      and :data:`DEMBELE_TABLE_3_PRIMES` satisfy the Ramanujan bound
      `|a_P| \leq 2\sqrt{N(P)}`;
    - the primes of :data:`DEMBELE_TABLE_3_PRIMES` have the given norms, each
      column of :data:`DEMBELE_TABLE_3` has a value at each of them, and at
      each level of norm at most 100 of :data:`NEWFORMS` there are as many
      newforms as columns of that norm, with rational eigenvalues where the
      dimension is 1 (and in `\ZZ[w]` where it is 2);
    - each LMFDB newform over `\QQ(\sqrt 5)` of :data:`EIGENVALUES` agrees
      with a column of :data:`DEMBELE_TABLE_3` of the same norm, or with its
      Galois conjugate, at all the primes they share, also those that divide
      the level;
    - the eigenvalues of :data:`DEMBELE_WEIGHT_2_4` satisfy the Ramanujan
      bound `|\sigma(a_P)| \leq 2 N(P)^{3/2}` at both real places, at primes
      of norm 4, 5, 9, 11 and 19 that do not divide the level, and the
      number of columns of each level is the dimension in
      :data:`DIMENSIONS`;
    - each curve of :data:`LMFDB_ELLIPTIC_CURVES` lies over a field of
      :data:`FIELDS` with the discriminant of its label, the norm of its
      conductor is that of the label, it has bad primes exactly when the
      norm is not 1, and at a prime of multiplicative reduction the sign is
      `-a(P)` (the local root number is `-1` exactly when the reduction is
      split);
    - in :data:`VOIGHT_TABLE_1` and :data:`DEMBELE_VOIGHT_EXAMPLE_9_4`, the
      eigenvalues satisfy the Ramanujan bound `|a_P| \leq 2\sqrt{N(P)}`, and
      the two forms have eigenvalues of the same absolute value at each
      prime, since the second form is the twist of the first by the
      character of the narrow class group.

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

    # Newforms
    seen = set()
    for entry in NEWFORMS:
        name = f"{entry.field}, level {_ideal(entry.level)}"
        if (entry.field, entry.level) in seen:
            problems.append(f"{name}: two entries for the same level")
        seen.add((entry.field, entry.level))
        if any(d < 1 for d in entry.dimensions):
            problems.append(f"{name}: a newform has dimension less than 1")
        bound = ZERO_DIMENSION_UP_TO_NORM.get(entry.field)
        if bound is not None and entry.level_norm <= bound and entry.dimensions:
            problems.append(f"{name}: there should be no newforms")
        for other in DIMENSIONS:
            if ((other.field, other.level, other.weight) == (entry.field, entry.level, 2)
                    and other.newform_dimensions is not None
                    and sorted(other.newform_dimensions) != sorted(entry.dimensions)):
                problems.append(f"{name}: the newforms do not agree with "
                                f"DIMENSIONS")

    # Dembélé's Table 3: the primes, and the newforms of NEWFORMS
    for p, norm in DEMBELE_TABLE_3_PRIMES:
        if abs(_qsqrt5_norm(_qsqrt5_element(p))) != norm:
            problems.append(f"Table 3: the prime ({p}) does not have norm "
                            f"{norm}")
    kinds = {}
    for column in DEMBELE_TABLE_3:
        name = f"Table 3, {column.level_norm} {column.label}"
        if [p for (p,), _ in column.eigenvalues] != [p for p, _ in DEMBELE_TABLE_3_PRIMES]:
            problems.append(f"{name}: the primes are not those of the table")
        # the values are rational or lie in Z[w], so the newform has
        # dimension 1 or 2
        rational = all(re.fullmatch(r'-?\d+', v) for _, v in column.eigenvalues)
        kinds.setdefault(column.level_norm, []).append(1 if rational else 2)
    norms = set()
    for entry in NEWFORMS:
        if entry.field == 'Q(sqrt5)' and entry.level_norm <= 100:
            norms.add(entry.level_norm)
            if sorted(kinds.get(entry.level_norm, [])) != sorted(entry.dimensions):
                problems.append(f"Q(sqrt5), level {_ideal(entry.level)}: the "
                                f"newforms do not agree with Table 3")
    for norm in kinds:
        if norm not in norms:
            problems.append(f"Table 3: no level of norm {norm} in NEWFORMS")

    # Dembélé's Table 3 and the LMFDB
    for form in EIGENVALUES:
        if form.field != 'Q(sqrt5)' or not form.label.startswith('2.2.5.1-'):
            continue
        if not any(_agree_up_to_conjugation(form.eigenvalues, column.eigenvalues)
                   for column in DEMBELE_TABLE_3
                   if column.level_norm == form.level_norm):
            problems.append(f"{form.label}: no column of Table 3 agrees with it")

    # The Ramanujan bound
    norms = dict(LMFDB_PRIMES_QSQRT5)
    norms.update(DEMBELE_TABLE_3_PRIMES)
    for form in EIGENVALUES + DEMBELE_TABLE_3:
        if form.field != 'Q(sqrt5)':
            continue
        for prime, value in form.eigenvalues:
            if not isinstance(prime, tuple) or prime[0] not in norms:
                continue
            try:
                value = Fraction(value)
            except ValueError:  # not a rational number
                continue
            if value ** 2 > 4 * norms[prime[0]]:
                name = form.label
                if isinstance(form, EigenvalueColumn):
                    name = f"Table 3, {form.level_norm} {form.label}"
                problems.append(f"{name}: the eigenvalue {value} at "
                                f"{_ideal(prime)} is too large")

    # Dembélé's forms of weight (2, 4)
    root5 = 5 ** 0.5
    levels = {11: (3, 1), 59: (7, 2)}
    for column in DEMBELE_WEIGHT_2_4:
        name = f"weight (2, 4), {column.level_norm} {column.label}"
        for (p,), value in column.eigenvalues:
            x = _qsqrt5_element(p)
            n = abs(_qsqrt5_norm(x))
            if n not in (4, 5, 9, 11, 19) or _qsqrt5_same_ideal(x, levels[column.level_norm]):
                problems.append(f"{name}: unexpected prime {p}")
            a, b = _qsqrt5_element(value)
            for w in ((1 + root5) / 2, (1 - root5) / 2):
                if abs(a + b * w) > 2 * n ** 1.5:
                    problems.append(f"{name}: the eigenvalue {value} at {p} is too large")
    for entry in DIMENSIONS:
        if entry.weight == (2, 4) and entry.level_norm in (11, 59):
            count = sum(1 for column in DEMBELE_WEIGHT_2_4
                        if column.level_norm == entry.level_norm)
            if count != entry.dimension:
                problems.append(f"weight (2, 4), norm {entry.level_norm}: "
                                f"{count} columns but dimension {entry.dimension}")

    # Elliptic curves from the LMFDB
    for curve in LMFDB_ELLIPTIC_CURVES:
        name = curve.label
        field = FIELDS.get(curve.field)
        field_label, level_label, _ = curve.label.split('-')
        if field is None or field_label != f"2.2.{field.discriminant}.1":
            problems.append(f"{name}: the field does not match the label")
        if int(level_label.split('.')[0]) != curve.conductor_norm:
            problems.append(f"{name}: the norm of the conductor does not "
                            f"match the label")
        if (curve.conductor_norm == 1) != (not curve.bad_primes):
            problems.append(f"{name}: the bad primes do not match the "
                            f"conductor")
        if len(curve.ainvs) != 5:
            problems.append(f"{name}: five Weierstrass coefficients are "
                            f"needed")
        for prime, a, sign in curve.bad_primes:
            if a not in (-1, 0, 1) or sign not in (-1, 1):
                problems.append(f"{name}: impossible values at {_ideal(prime)}")
            elif a and sign != -a:
                problems.append(f"{name}: the sign at {_ideal(prime)} does "
                                f"not match the multiplicative reduction")

    # Two forms and their twists over cubic fields of narrow class number 2
    rows = [(f"Voight's Table 1, norm {n}", n, a, b)
            for _, n, a, b in VOIGHT_TABLE_1[1]]
    rows += [(f"Dembele-Voight Example 9.4, norm {n}", n, a, b)
             for n, a, b in DEMBELE_VOIGHT_EXAMPLE_9_4[2]]
    for name, norm, a, b in rows:
        if max(a * a, b * b) > 4 * norm:
            problems.append(f"{name}: the Ramanujan bound fails")
        if abs(a) != abs(b):
            problems.append(f"{name}: the two forms are not twists")

    return problems
