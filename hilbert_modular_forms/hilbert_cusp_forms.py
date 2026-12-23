r"""
Hilbert cusp forms

Let `F` be a totally real number field and `\mathfrak N` a nonzero ideal of
`\ZZ_F`. This module gives the space `S_k(\mathfrak N)` of Hilbert cusp forms
of weight `k` and level `\mathfrak N` over `F`, with trivial nebentypus, and
the Hecke operators `T_\mathfrak n` on it, for the ideals `\mathfrak n`
coprime to `\mathfrak N`.

When `F` has even degree, the space is computed with the definite method, as
in Magma: there is a quaternion algebra `B` over `F` that is ramified at the
real places and at no prime, and by the Jacquet--Langlands correspondence
the Hecke operators on `S_2(\mathfrak N)` have the same matrices as those on
the cuspidal quaternionic modular forms of level `\mathfrak N` on `B` (see
:mod:`~hilbert_modular_forms.quaternionic_forms`). As in Sage's
``BrandtModule``, a form is a vector, not a `q`-expansion.

When the class group of `F` is not trivial, the space contains forms whose
central character is a nontrivial character of the class group, as in Magma
and the LMFDB. The option ``trivial_central_character=True`` keeps only the
forms with trivial central character.

So far only fields of even degree and parallel weight 2 are available.

EXAMPLES:

Over `\QQ(\sqrt 5)` the first cusp form has level `(5w - 3)`, of norm 31.
Its Hecke eigenvalue at `(2)` is `-3` ([Dem2005]_, Example 3.4). At the
level `(3w + 7)` of norm 61 there are two forms, conjugate over
`\QQ(\sqrt 5)` ([DV2013]_, Example 4.4)::

    sage: from hilbert_modular_forms import HilbertCuspForms
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: S = HilbertCuspForms(F, 5*w - 3); S
    Hilbert cusp forms of weight 2 and level (5*w - 3) over Number Field in w with defining polynomial x^2 - x - 1
    sage: S.dimension()
    1
    sage: S.hecke_matrix(2)
    [-3]
    sage: S = HilbertCuspForms(F, 3*w + 7)
    sage: S.dimension()
    2
    sage: S.hecke_polynomial(2)
    x^2 + 2*x - 4

REFERENCES:

- [Dem2005] L. Dembélé, *Explicit computations of Hilbert modular forms on
  `\QQ(\sqrt 5)`*, Experiment. Math. 14 (2005), 457--466.
- [DV2013] L. Dembélé and J. Voight, *Explicit methods for Hilbert modular
  forms*, in: Elliptic curves, Hilbert modular forms and Galois deformations,
  Birkhäuser (2013), 135--198, arXiv:1010.5727.
- [Voi2010] J. Voight, *Computing automorphic forms on Shimura curves over
  fields with arbitrary class number*, in: Algorithmic number theory (ANTS
  IX), Lecture Notes in Comput. Sci. 6197, Springer (2010), 357--371.
"""

from sage.misc.cachefunc import cached_method
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation

from hilbert_modular_forms.field import TotallyRealFieldData
from hilbert_modular_forms.quaternion import definite_quaternion_algebra
from hilbert_modular_forms.quaternionic_forms import (QuaternionicModularForms,
                                                      weight_tuple)


def HilbertCuspForms(F, N, k=2, trivial_central_character=False):
    r"""
    Return the space `S_k(\mathfrak N)` of Hilbert cusp forms of weight `k`
    and level `\mathfrak N` over the totally real field `F`.

    INPUT:

    - ``F`` -- a totally real number field. For `\QQ`, use a field of degree
      1, such as ``NumberField(x - 1, 'a')``.
    - ``N`` -- a nonzero integral ideal of `\ZZ_F`, or a generator of it
    - ``k`` -- (default: 2) the weight: an integer for parallel weight, or a
      list of integers, one for each real place, in the order of
      ``F.real_embeddings()``
    - ``trivial_central_character`` -- (default: ``False``) if ``True``,
      keep only the forms with trivial central character

    So far `F` must have even degree and the weight must be parallel weight
    2.

    OUTPUT: a :class:`HilbertCuspFormsAmbient`

    EXAMPLES:

    Over `\QQ(\sqrt 5)`, the dimensions at the levels `(c)` for some
    integers `c` are those that Magma computes; for example
    `\dim S_2((99)) = 215`::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: [HilbertCuspForms(F, c).dimension() for c in [3, 7, 9, 11, 27, 31, 61, 99]]
        [0, 1, 1, 3, 13, 19, 67, 215]

    Over `\QQ(\sqrt 2)` at the level `(11)`, of norm 121, there are 6
    forms (Magma's handbook, Example H149E6). One of them is the base change
    of the elliptic curve `X_0(11)`: at each prime `P` above a prime number
    `p` that splits, its eigenvalue is `a_p(X_0(11))`::

        sage: K.<b> = NumberField(x^2 - 2)
        sage: S = HilbertCuspForms(K, 11)
        sage: S.dimension()
        6
        sage: [S.hecke_polynomial(P).factor() for P in K.primes_above(7)]
        [(x + 2) * (x^5 - 16*x^3 + 8*x^2 + 40*x - 32),
         (x + 2) * (x^5 - 16*x^3 + 8*x^2 + 40*x - 32)]
        sage: E = EllipticCurve('11a')
        sage: all(S.hecke_polynomial(P)(E.ap(p)) == 0
        ....:     for p in [7, 17, 23, 31] for P in K.primes_above(p))
        True

    Over `\QQ(\sqrt{10})`, whose class number is 2, the dimensions at the
    levels 1, `(3, a + 1)` and `(3)` are those of Magma and the LMFDB.
    Four of the forms of level `(3)` have the nontrivial character of the
    class group as central character::

        sage: L.<a> = NumberField(x^2 - 10)
        sage: [HilbertCuspForms(L, N).dimension() for N in [1, L.ideal(3, a + 1), 3]]
        [2, 4, 18]
        sage: HilbertCuspForms(L, 3, trivial_central_character=True).dimension()
        14

    The same object is returned for equal input::

        sage: HilbertCuspForms(F, 5*w - 3) is HilbertCuspForms(F, F.ideal(5*w - 3), (2, 2))
        True

    TESTS::

        sage: HilbertCuspForms(QQ, 11)
        Traceback (most recent call last):
        ...
        TypeError: F must be a number field; for the rational numbers use a field of degree 1, such as NumberField(x - 1, 'a')
        sage: HilbertCuspForms(NumberField(x - 1, 'c'), 11)
        Traceback (most recent call last):
        ...
        NotImplementedError: only fields of even degree are available so far
        sage: HilbertCuspForms(F, 5*w - 3, 4)
        Traceback (most recent call last):
        ...
        NotImplementedError: only parallel weight 2 is available so far
        sage: HilbertCuspForms(F, 5*w - 3, (2, 3))
        Traceback (most recent call last):
        ...
        ValueError: the weights must all have the same parity
        sage: HilbertCuspForms(F, 0)
        Traceback (most recent call last):
        ...
        ValueError: the level must be a nonzero integral ideal
    """
    return HilbertCuspFormsAmbient(F, N, k, trivial_central_character)


class _DefiniteBackEnd(SageObject):
    r"""
    The definite method for Hilbert cusp forms over a field of even degree.

    The forms are the cuspidal quaternionic modular forms on the quaternion
    algebra over `F` that is ramified exactly at the real places.

    A back end gives the dimension of the space and the matrices of the
    Hecke operators in a fixed basis. :class:`HilbertCuspFormsAmbient` uses
    only these, so another method, for example on Shimura curves for fields
    of odd degree, can be added as another back end.

    INPUT:

    - ``F`` -- a totally real field of even degree
    - ``N`` -- a nonzero integral ideal of `\ZZ_F`
    - ``k`` -- the weight, as a tuple
    - ``trivial_central_character`` -- a boolean

    EXAMPLES::

        sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: E = _DefiniteBackEnd(F, F.ideal(3*w + 7), (2, 2), False); E
        Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (3*w + 7) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 3
        sage: E.dimension()
        2
        sage: E.hecke_matrix(F.ideal(2)).charpoly()
        x^2 + 2*x - 4
    """
    def __init__(self, F, N, k, trivial_central_character):
        r"""
        Initialize ``self``.

        TESTS:

        Over `\QQ(\sqrt{65})` at level 1 two of the 4 cusp forms have a
        nontrivial central character::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 16)
            sage: [_DefiniteBackEnd(F, F.ideal(1), (2, 2), c).dimension() for c in [False, True]]
            [4, 2]
        """
        M = QuaternionicModularForms(definite_quaternion_algebra(F), N, k)
        S = M.cuspidal_subspace()
        if trivial_central_character:
            S = S.intersection(M.trivial_character_subspace())
        self._forms = M
        self._subspace = S

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(1), (2, 2), False)
            Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (1) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 1
        """
        return f"Definite back end for {self._forms}"

    def quaternionic_modular_forms(self):
        r"""
        Return the space of quaternionic modular forms that ``self`` uses.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).quaternionic_modular_forms().dimension()
            2
        """
        return self._forms

    def dimension(self):
        r"""
        Return the dimension of the space of cusp forms.

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).dimension()
            1
        """
        return self._subspace.dimension()

    def hecke_matrix(self, n):
        r"""
        Return the matrix of `T_\mathfrak n` on the cusp forms, in the echelon
        basis of the cuspidal subspace.

        INPUT:

        - ``n`` -- a nonzero integral ideal coprime to the level

        EXAMPLES::

            sage: from hilbert_modular_forms.hilbert_cusp_forms import _DefiniteBackEnd
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: _DefiniteBackEnd(F, F.ideal(5*w - 3), (2, 2), False).hecke_matrix(F.ideal(3))
            [2]
        """
        T = self._forms.hecke_matrix(n).restrict(self._subspace)
        T.set_immutable()
        return T


class HilbertCuspFormsAmbient(UniqueRepresentation, SageObject):
    r"""
    The space `S_k(\mathfrak N)` of Hilbert cusp forms of weight `k` and
    level `\mathfrak N`, for `\Gamma_0(\mathfrak N)` and trivial nebentypus.

    Use :func:`HilbertCuspForms` to make such a space; see there for the
    input.

    The space is computed when it is first used. The Hecke matrices are
    computed once and kept.

    EXAMPLES:

    At the level `(5w - 3)` over `\QQ(\sqrt 5)`, the eigenvalues of the
    form are those of the LMFDB newform 2.2.5.1-31.2-a::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: S = HilbertCuspForms(F, 5*w - 3)
        sage: [S.hecke_matrix(p)[0, 0] for p in [2, 2*w - 1, 3, 3*w - 2, 3*w - 1]]
        [-3, -2, 2, -4, 4]

    The space has dimension 0 at every level of norm less than 31
    ([DV2013]_, Example 6.3)::

        sage: all(HilbertCuspForms(F, N).dimension() == 0
        ....:     for ideals in F.ideals_of_bdd_norm(30).values() for N in ideals)
        True

    Over `\QQ(\sqrt{65})`, whose class number is 2, the level 1 has 4 forms,
    two of which have a nontrivial central character. At the prime level
    `(5, w + 2)` the new forms have dimension `18 - 2 \cdot 4 = 10`, the
    dimension found by Voight with two different methods ([Voi2010]_,
    Example 2)::

        sage: K.<v> = NumberField(x^2 - x - 16)
        sage: [HilbertCuspForms(K, N).dimension() for N in [1, K.ideal(5, v + 2)]]
        [4, 18]

    TESTS::

        sage: S = HilbertCuspForms(F, 5*w - 3)
        sage: TestSuite(S).run()
        sage: loads(dumps(S)) is S
        True
    """
    @staticmethod
    def __classcall__(cls, F, N, k=2, trivial_central_character=False):
        r"""
        Normalize the input, so that equal input gives the same object.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: from hilbert_modular_forms.hilbert_cusp_forms import HilbertCuspFormsAmbient
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspFormsAmbient(F, 2) is HilbertCuspForms(F, F.ideal(2), [2, 2], 0)
            True
        """
        TotallyRealFieldData(F)
        N = F.ideal(N)
        k = weight_tuple(F, k)
        return super().__classcall__(cls, F, N, k, bool(trivial_central_character))

    def __init__(self, F, N, k, trivial_central_character):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, w/2)
            Traceback (most recent call last):
            ...
            ValueError: the level must be a nonzero integral ideal
        """
        if N.is_zero() or not N.is_integral():
            raise ValueError("the level must be a nonzero integral ideal")
        if F.degree() % 2:
            raise NotImplementedError("only fields of even degree are available so far")
        if any(t != 2 for t in k):
            raise NotImplementedError("only parallel weight 2 is available so far")
        self._field = F
        self._level = N
        self._weight = k
        self._trivial_central_character = trivial_central_character
        self._hecke_matrices = {}

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, F.ideal(3, a + 1))
            Hilbert cusp forms of weight 2 and level (3, a + 1) over Number Field in a with defining polynomial x^2 - 10
            sage: HilbertCuspForms(F, 3, trivial_central_character=True)
            Hilbert cusp forms of weight 2 and level (3) with trivial central character over Number Field in a with defining polynomial x^2 - 10
        """
        k = self._weight
        weight = k[0] if len(set(k)) == 1 else k
        character = (" with trivial central character"
                     if self._trivial_central_character else "")
        return (f"Hilbert cusp forms of weight {weight} and level "
                f"{self._level._repr_short()}{character} over {self._field}")

    def base_field(self):
        r"""
        Return the totally real field `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 2).base_field() is F
            True
        """
        return self._field

    def level(self):
        r"""
        Return the level `\mathfrak N`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).level()
            Fractional ideal (5*w - 3)
        """
        return self._level

    def weight(self):
        r"""
        Return the weight, as a tuple with one entry for each real place.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 2).weight()
            (2, 2)
        """
        return self._weight

    @cached_method
    def _back_end(self):
        r"""
        Return the back end that computes the space.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3)._back_end()
            Definite back end for Quaternionic modular forms of weight 2 and level Fractional ideal (5*w - 3) on Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1, of dimension 2
        """
        return _DefiniteBackEnd(self._field, self._level, self._weight,
                                self._trivial_central_character)

    def quaternionic_modular_forms(self):
        r"""
        Return the space of quaternionic modular forms from which ``self`` is
        computed.

        Its cuspidal subspace has the same Hecke matrices as ``self``. The
        rest is the Eisenstein subspace, whose dimension is the narrow class
        number of `F`.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: M = HilbertCuspForms(F, 5*w - 3).quaternionic_modular_forms()
            sage: M.dimension(), M.eisenstein_subspace().dimension()
            (2, 1)
        """
        return self._back_end().quaternionic_modular_forms()

    def dimension(self):
        r"""
        Return the dimension of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 1).dimension(), HilbertCuspForms(F, 5*w - 3).dimension()
            (0, 1)
        """
        return self._back_end().dimension()

    def _check_index(self, n):
        r"""
        Return ``n`` as an ideal of `\ZZ_F`, after checking that it is a
        nonzero integral ideal coprime to the level.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S._check_index(2)
            Fractional ideal (2)
            sage: S._check_index(5*w - 3)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be coprime to the level
            sage: S._check_index(w/2)
            Traceback (most recent call last):
            ...
            ValueError: the ideal must be a nonzero integral ideal
        """
        n = self._field.ideal(n)
        if n.is_zero() or not n.is_integral():
            raise ValueError("the ideal must be a nonzero integral ideal")
        if not n.is_coprime(self._level):
            raise ValueError("the ideal must be coprime to the level")
        return n

    def hecke_matrix(self, n):
        r"""
        Return the matrix of the Hecke operator `T_\mathfrak n`.

        The matrix has rational entries and acts on the right on row
        vectors. Its basis is fixed, but it has no meaning of its own, so
        only basis-free data such as the characteristic polynomial can be
        compared with other sources.

        INPUT:

        - ``n`` -- a nonzero integral ideal coprime to the level, or a
          generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T2 = S.hecke_matrix(2); T2
            [   -2  -6/5]
            [-10/3     0]
            sage: T2.is_immutable()
            True

        As for elliptic modular forms, `T_{(4)} = T_{(2)}^2 - N((2))`, and
        `T_{(6)} = T_{(2)} T_{(3)}`::

            sage: S.hecke_matrix(4) == T2^2 - 4
            True
            sage: S.hecke_matrix(6) == T2 * S.hecke_matrix(3)
            True
        """
        n = self._check_index(n)
        if n not in self._hecke_matrices:
            self._hecke_matrices[n] = self._back_end().hecke_matrix(n)
        return self._hecke_matrices[n]

    def hecke_operator(self, n):
        r"""
        Return the Hecke operator `T_\mathfrak n` on ``self``.

        INPUT:

        - ``n`` -- a nonzero integral ideal coprime to the level, or a
          generator of it

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T = S.hecke_operator(2); T
            Hecke operator T_(2) on Hilbert cusp forms of weight 2 and level (3*w + 7) over Number Field in w with defining polynomial x^2 - x - 1
            sage: T.charpoly()
            x^2 + 2*x - 4
        """
        n = self._check_index(n)
        return HilbertHeckeOperator(self, self.hecke_matrix(n), n)

    def hecke_polynomial(self, n, var='x'):
        r"""
        Return the characteristic polynomial of `T_\mathfrak n`.

        INPUT:

        - ``n`` -- a nonzero integral ideal coprime to the level, or a
          generator of it
        - ``var`` -- (default: ``'x'``) the name of the variable

        EXAMPLES:

        The eigenvalues at `(2)` of the two forms of level `(3w + 7)` over
        `\QQ(\sqrt 5)` are `-1 \pm \sqrt 5` ([DV2013]_, Example 4.4)::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: S.hecke_polynomial(2)
            x^2 + 2*x - 4
            sage: S.hecke_polynomial(F.ideal(2*w - 1), 'T')
            T^2 + T - 11
        """
        return self.hecke_matrix(n).charpoly(var)


class HilbertHeckeOperator(SageObject):
    r"""
    A Hecke operator on a space of Hilbert cusp forms.

    It is `T_\mathfrak n` for an ideal `\mathfrak n` coprime to the level,
    or a sum or product of such operators and rational numbers.

    INPUT:

    - ``space`` -- a :class:`HilbertCuspFormsAmbient`
    - ``matrix`` -- the matrix of the operator, as in
      :meth:`HilbertCuspFormsAmbient.hecke_matrix`
    - ``index`` -- (default: ``None``) the ideal `\mathfrak n` if the
      operator is `T_\mathfrak n`, and ``None`` otherwise

    The usual way to get one is ``S.hecke_operator(n)``.

    EXAMPLES:

    The operators can be added and multiplied. When `\mathfrak m` and
    `\mathfrak n` are coprime, `T_\mathfrak m T_\mathfrak n =
    T_{\mathfrak m\mathfrak n}`::

        sage: from hilbert_modular_forms import HilbertCuspForms
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: S = HilbertCuspForms(F, 3*w + 7)
        sage: T2, T3 = S.hecke_operator(2), S.hecke_operator(3)
        sage: T2 * T3
        Hecke operator T_(6) on Hilbert cusp forms of weight 2 and level (3*w + 7) over Number Field in w with defining polynomial x^2 - x - 1
        sage: T2 * T3 == S.hecke_operator(6)
        True
        sage: T2^2 - 4 == S.hecke_operator(4)
        True
        sage: A = T2 + 2*T3; A
        Hecke operator on Hilbert cusp forms of weight 2 and level (3*w + 7) over Number Field in w with defining polynomial x^2 - x - 1
        sage: A.index() is None
        True
        sage: A.matrix() == T2.matrix() + 2 * T3.matrix()
        True

    TESTS::

        sage: T2 + HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
        Traceback (most recent call last):
        ...
        ValueError: the operators act on different spaces
        sage: T2 == loads(dumps(T2))
        True
        sage: hash(T2) == hash(S.hecke_operator(2))
        True
    """
    def __init__(self, space, matrix, index=None):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 3*w + 7).hecke_operator(2)
            sage: T.matrix().is_immutable()
            True
        """
        if not matrix.is_immutable():
            matrix = matrix.__copy__()
            matrix.set_immutable()
        self._space = space
        self._matrix = matrix
        self._index = index

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<a> = NumberField(x^2 - 10)
            sage: HilbertCuspForms(F, 1).hecke_operator(F.ideal(3, a + 1))
            Hecke operator T_(3, a + 1) on Hilbert cusp forms of weight 2 and level (1) over Number Field in a with defining polynomial x^2 - 10
        """
        name = "" if self._index is None else f" T_{self._index._repr_short()}"
        return f"Hecke operator{name} on {self._space}"

    def space(self):
        r"""
        Return the space on which ``self`` acts.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2).space() is S
            True
        """
        return self._space

    def index(self):
        r"""
        Return the ideal `\mathfrak n` if ``self`` is `T_\mathfrak n`, and
        ``None`` otherwise.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2).index()
            Fractional ideal (2)
            sage: (S.hecke_operator(2) + 1).index() is None
            True
        """
        return self._index

    def matrix(self):
        r"""
        Return the matrix of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).hecke_operator(3).matrix()
            [2]
        """
        return self._matrix

    def charpoly(self, var='x'):
        r"""
        Return the characteristic polynomial of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 3*w + 7).hecke_operator(3).charpoly()
            x^2 + 5*x + 5
        """
        return self._matrix.charpoly(var)

    def eigenvalues(self):
        r"""
        Return the eigenvalues of ``self``, with multiplicity, as algebraic
        numbers.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: HilbertCuspForms(F, 5*w - 3).hecke_operator(2).eigenvalues()
            [-3]
            sage: sorted(HilbertCuspForms(F, 3*w + 7).hecke_operator(2).eigenvalues())
            [-3.236067977499790?, 1.236067977499790?]
        """
        return self._matrix.eigenvalues()

    def _check_space(self, other):
        r"""
        Check that the operator ``other`` acts on the same space as ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: T._check_space(T)
            sage: T._check_space(HilbertCuspForms(F, 3*w + 7).hecke_operator(2))
            Traceback (most recent call last):
            ...
            ValueError: the operators act on different spaces
        """
        if other._space is not self._space:
            raise ValueError("the operators act on different spaces")

    def _as_operator(self, other):
        r"""
        Return ``other`` as an operator on the space of ``self``: a rational
        number becomes a multiple of the identity.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: T._as_operator(3).matrix()
            [3]
        """
        if isinstance(other, HilbertHeckeOperator):
            return other
        return HilbertHeckeOperator(self._space, QQ(other) * self._space.hecke_matrix(1))

    def __add__(self, other):
        r"""
        Return the sum of ``self`` and ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 5*w - 3).hecke_operator(2)
            sage: (T + 3).matrix(), (3 + T).matrix()
            ([0], [0])
        """
        try:
            other = self._as_operator(other)
        except TypeError:
            return NotImplemented
        self._check_space(other)
        return HilbertHeckeOperator(self._space, self._matrix + other._matrix)

    __radd__ = __add__

    def __neg__(self):
        r"""
        Return the negative of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: (-HilbertCuspForms(F, 5*w - 3).hecke_operator(2)).matrix()
            [3]
        """
        return HilbertHeckeOperator(self._space, -self._matrix)

    def __sub__(self, other):
        r"""
        Return the difference of ``self`` and ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: (S.hecke_operator(2) - S.hecke_operator(3)).matrix()
            [-5]
            sage: (1 - S.hecke_operator(2)).matrix()
            [4]
        """
        return self + (-self._as_operator(other))

    def __rsub__(self, other):
        r"""
        Return ``other`` minus ``self``, for a rational number ``other``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: (2 - HilbertCuspForms(F, 5*w - 3).hecke_operator(2)).matrix()
            [5]
        """
        return (-self) + other

    def __mul__(self, other):
        r"""
        Return the product of ``self`` and ``other``: the operator that
        applies ``other`` first, then ``self``.

        The matrices act on the right on row vectors, so the matrix of the
        product is the product of the matrices in the other order. Hecke
        operators commute, so this matters only for the definition.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 3*w + 7)
            sage: T2, T3 = S.hecke_operator(2), S.hecke_operator(3)
            sage: (T2 * T3).matrix() == T3.matrix() * T2.matrix()
            True
            sage: (2 * T2).matrix() == (T2 * 2).matrix() == 2 * T2.matrix()
            True
            sage: (T2 * T2).index() is None
            True
        """
        try:
            other = self._as_operator(other)
        except TypeError:
            return NotImplemented
        self._check_space(other)
        index = None
        if self._index is not None and other._index is not None:
            if self._index.is_coprime(other._index):
                index = self._index * other._index
        return HilbertHeckeOperator(self._space, other._matrix * self._matrix, index)

    __rmul__ = __mul__

    def __pow__(self, e):
        r"""
        Return ``self`` to the power ``e``, a nonnegative integer.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: T = HilbertCuspForms(F, 3*w + 7).hecke_operator(2)
            sage: (T^2).matrix() == T.matrix()^2
            True
            sage: T^0 == T.space().hecke_operator(1)
            True
            sage: T^-1
            Traceback (most recent call last):
            ...
            ValueError: the exponent must be a nonnegative integer
        """
        e = ZZ(e)
        if e < 0:
            raise ValueError("the exponent must be a nonnegative integer")
        if e == 0:
            return self._space.hecke_operator(1)
        result = self
        for _ in range(e - 1):
            result = result * self
        return result

    def __eq__(self, other):
        r"""
        Return whether ``self`` and ``other`` are the same operator on the
        same space.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2) == S.hecke_operator(2)
            True
            sage: S.hecke_operator(2) == S.hecke_operator(3)
            False
            sage: S.hecke_operator(2) == 2
            False
        """
        if not isinstance(other, HilbertHeckeOperator):
            return False
        return self._space is other._space and self._matrix == other._matrix

    def __ne__(self, other):
        r"""
        Return whether ``self`` and ``other`` differ.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: S.hecke_operator(2) != S.hecke_operator(3)
            True
        """
        return not self == other

    def __hash__(self):
        r"""
        Return a hash of ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms import HilbertCuspForms
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: S = HilbertCuspForms(F, 5*w - 3)
            sage: hash(S.hecke_operator(2)) == hash(S.hecke_operator(2))
            True
        """
        return hash((self._space, self._matrix))
