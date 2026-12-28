r"""
The representation that carries the weight

Let `B` be a quaternion algebra over a totally real field `F` of degree `n`,
with real places `\tau_1, \ldots, \tau_n` in the order of
``F.real_embeddings()``, and let `k = (k_1, \ldots, k_n)` be a weight with
all `k_i \geq 2` even. Put `w = \max_i k_i`. When `B` is totally definite,
the quaternionic modular forms of weight `k` take values in the
representation

.. MATH::

    W_k = \bigotimes_{i=1}^n \mathrm{Sym}^{k_i - 2}(\mathbf C^2) \otimes
    \det{}^{(w - k_i)/2}

of `B^\times`, where `B^\times` acts on the `i`-th factor through a
splitting `B \otimes_{F, \tau_i} \mathbf C \cong M_2(\mathbf C)`
([Dem2005]_, Section 2; [DV2013]_, Section 4). Its dimension is
`\prod_i (k_i - 1)`, and the centre `F^\times` acts on it by `z \mapsto
N(z)^{w-2}`. When `B` is split at one real place and ramified at the
others, the same representation gives the coefficients of the homology of
the Shimura curves of `B` in weight `k` (see
:mod:`~hilbert_modular_forms.shimura_curve`).

When `k_i` is even, the factor `\mathrm{Sym}^{k_i - 2}` needs no splitting:
it is the space `H_m` of harmonic polynomials of degree `m = (k_i - 2)/2` on
the trace zero quaternions `B^0`, with `\gamma` acting by `P \mapsto (x
\mapsto P(\gamma x \bar\gamma))`. This space is defined over `F`. The
Laplacian is that of the reduced norm on `B^0`, which need not be definite,
so this works at the split real place of an indefinite algebra as well. So `W_k`
is defined over the Galois closure `L` of `F`, as `\bigotimes_i H_{m_i}
\otimes_{F, \sigma_i} L`, where the embeddings `\sigma_i \colon F \to L`
satisfy `\iota \circ \sigma_i = \tau_i` for a fixed real embedding `\iota`
of `L`. The Galois automorphisms of `L` that permute the places without
changing the weight act on `W_k`, and their fixed vectors give `W_k` over
the field `K` that they fix. This is the field over which the Hecke
matrices are computed:

- in parallel weight, `K = \QQ`, and the Hecke matrices are rational;
- over a quadratic field in non-parallel weight, `K = F`. An element `c`
  of `F` then stands for the complex number `\tau_1(c)`.

Weights with odd entries need a field that splits `B`; they are not
available yet.

EXAMPLES:

Over `\QQ(\sqrt 5)` the weight `(2, 4)` gives a representation of
dimension 3, defined over `F` itself. The centre acts by the norm, here
`N(w)^2 = 1`::

    sage: from hilbert_modular_forms.weight import WeightRepresentation
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: B = QuaternionAlgebra(F, -1, -1)
    sage: W = WeightRepresentation(B, [2, 4]); W
    Weight representation of weight (2, 4) and dimension 3 over Number Field in w with defining polynomial x^2 - x - 1
    sage: W.action(B(w)) == 1
    True

The action is a homomorphism::

    sage: i, j, k = B.gens()
    sage: g, h = 1 + i + w*j, w - k
    sage: W.action(g * h) == W.action(g) * W.action(h)
    True

In parallel weight 4 the dimension is 9, and the matrices are rational::

    sage: W = WeightRepresentation(B, 4)
    sage: W.dimension(), W.base_ring()
    (9, Rational Field)
    sage: W.action(g * h) == W.action(g) * W.action(h)
    True

REFERENCES:

- [Dem2005] L. Dembélé, *Explicit computations of Hilbert modular forms on
  `\QQ(\sqrt 5)`*, Experiment. Math. 14 (2005), 457--466.
- [DV2013] L. Dembélé and J. Voight, *Explicit methods for Hilbert modular
  forms*, in: Elliptic curves, Hilbert modular forms and Galois deformations,
  Birkhäuser (2013), 135--198, arXiv:1010.5727.
"""

import itertools
import math

from sage.combinat.integer_vector_weighted import WeightedIntegerVectors
from sage.matrix.constructor import matrix
from sage.misc.cachefunc import cached_method
from sage.modules.free_module import VectorSpace
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field import NumberField
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.rational_field import QQ
from sage.structure.sage_object import SageObject
from sage.structure.unique_representation import UniqueRepresentation


def weight_tuple(F, k):
    r"""
    Return the weight ``k`` as a tuple `(k_1, \ldots, k_n)`, one entry for
    each real place of `F`, after checking it.

    INPUT:

    - ``F`` -- a totally real field of degree `n`
    - ``k`` -- an integer (parallel weight) or a list of `n` integers, in
      the order of ``F.real_embeddings()``

    Every `k_i` must be at least 2, and all must have the same parity.

    EXAMPLES::

        sage: from hilbert_modular_forms.weight import weight_tuple
        sage: x = polygen(QQ, 'x')
        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: weight_tuple(F, 2), weight_tuple(F, [2, 4])
        ((2, 2), (2, 4))
        sage: weight_tuple(F, [2, 3])
        Traceback (most recent call last):
        ...
        ValueError: the weights must all have the same parity
        sage: weight_tuple(F, 1)
        Traceback (most recent call last):
        ...
        ValueError: the weights must be at least 2
        sage: weight_tuple(F, [2, 2, 2])
        Traceback (most recent call last):
        ...
        ValueError: the weight needs 2 entries, one for each real place
        sage: weight_tuple(F, 2.5)
        Traceback (most recent call last):
        ...
        ValueError: the weight must be an integer or a list of integers
    """
    n = F.degree()
    if k in ZZ:
        k = [k] * n
    try:
        k = tuple(k)
    except TypeError:
        raise ValueError("the weight must be an integer or a list of integers")
    k = tuple(ZZ(t) for t in k)
    if len(k) != n:
        raise ValueError(f"the weight needs {n} entries, one for each real place")
    if any(t < 2 for t in k):
        raise ValueError("the weights must be at least 2")
    if len(set(t % 2 for t in k)) > 1:
        raise ValueError("the weights must all have the same parity")
    return k


class WeightRepresentation(UniqueRepresentation, SageObject):
    r"""
    The representation `W_k` of `B^\times` that carries the weight `k`.

    INPUT:

    - ``B`` -- a quaternion algebra over a totally real field `F`, for
      example totally definite, or split at one real place and ramified at
      the others
    - ``k`` -- the weight: an integer (parallel weight) or a list with one
      even integer `k_i \geq 2` for each real place of `F`

    The group acts on the right, on row vectors: :meth:`action` is a
    homomorphism, `\rho(gh) = \rho(g)\rho(h)`.

    EXAMPLES:

    Over `\QQ`, as a field of degree 1, the representation of weight `k` is
    `\mathrm{Sym}^{k-2}`, of dimension `k - 1`. An element `\gamma` acts with
    determinant `\mathrm{nrd}(\gamma)^{(k-1)(k-2)/2}`::

        sage: from hilbert_modular_forms.weight import WeightRepresentation
        sage: x = polygen(QQ, 'x')
        sage: Q = NumberField(x - 1, 'b')
        sage: B.<i,j,k> = QuaternionAlgebra(Q, -1, -11)
        sage: W = WeightRepresentation(B, 6)
        sage: g = 1 + i + j
        sage: W.dimension(), W.action(g).det() == g.reduced_norm()^10
        (5, True)

    Over the biquadratic field `\QQ(\sqrt 2, \sqrt 3)` the weight
    `(4, 2, 2, 4)` is defined over `\QQ(\sqrt 6)`, and the matrices are
    read through :meth:`complex_embedding`. Here the trace of `1 + ai` is
    `528 - 192\sqrt 6`::

        sage: L.<a> = NumberField(x^4 - 10*x^2 + 1)
        sage: B.<i,j,k> = QuaternionAlgebra(L, -1, -1)
        sage: W = WeightRepresentation(B, [4, 2, 2, 4])
        sage: W.dimension(), W.base_ring().is_isomorphic(QuadraticField(6))
        (9, True)
        sage: g, h = 1 + i + a*j, a - k
        sage: W.action(g * h) == W.action(g) * W.action(h)
        True
        sage: t = W.complex_embedding()(W.action(1 + a*i).trace())
        sage: abs(t - (528 - 192*sqrt(RR(6)))) < 1e-9
        True

    TESTS::

        sage: F.<w> = NumberField(x^2 - x - 1)
        sage: B = QuaternionAlgebra(F, -1, -1)
        sage: TestSuite(WeightRepresentation(B, [2, 4])).run()
        sage: WeightRepresentation(B, 3)
        Traceback (most recent call last):
        ...
        NotImplementedError: only even weights are available so far
        sage: WeightRepresentation(B, [2, 4]) is WeightRepresentation(B, (2, 4))
        True

    Over a field of degree 1 the parallel weight is defined over `\QQ`::

        sage: C = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
        sage: WeightRepresentation(C, 4).base_ring()
        Rational Field

    The algebra may be indefinite. Over `\QQ` with the algebra of
    discriminant 6, which is split at the real place, an element of reduced
    norm `-1` acts in weight 4 with determinant `(-1)^3`, and the action is a
    homomorphism::

        sage: B.<i,j,k> = QuaternionAlgebra(NumberField(x - 1, 'b'), 3, -1)
        sage: W = WeightRepresentation(B, 4)
        sage: g, h = 1 + j + k, 2 + i
        sage: g.reduced_norm(), W.action(g).det()
        (-1, -1)
        sage: W.action(g * h) == W.action(g) * W.action(h)
        True
    """
    @staticmethod
    def __classcall__(cls, B, k):
        r"""
        Normalize the input, so that equal input gives the same object.

        TESTS::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: WeightRepresentation(B, 4) is WeightRepresentation(B, [4, 4])
            True
        """
        return super().__classcall__(cls, B, weight_tuple(B.base_ring(), k))

    def __init__(self, B, k):
        r"""
        Initialize ``self``.

        TESTS::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), [4, 2])
            sage: W._places
            [(0, 1), (1, 0)]
        """
        if any(t % 2 for t in k):
            raise NotImplementedError("only even weights are available so far")
        F = B.base_ring()
        self._algebra = B
        self._field = F
        self._weight = k
        self._top = max(k)
        self._degrees = [(t - 2) // 2 for t in k]
        self._dimensions = [t - 1 for t in k]
        self._dimension = math.prod(self._dimensions)
        self._set_embeddings()
        self._set_descent()

    def _set_embeddings(self):
        r"""
        Set the Galois closure `L` of `F`, a real embedding `\iota` of `L`,
        and the embeddings `\sigma_i \colon F \to L` with `\iota \circ
        \sigma_i = \tau_i`.

        When `F` is Galois, `L = F` and `\iota = \tau_1`, so `\sigma_1` is
        the identity. This sets ``self._places``, the pairs ``(i, m)`` of a
        place `i` and the degree `m` of its harmonic polynomials.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), [2, 4])
            sage: [s(w) for s in W._sigmas]
            [w, -w + 1]
        """
        F = self._field
        taus = F.real_embeddings()
        if F.is_galois():
            L = F
            iota = taus[0]
        else:
            L = F.galois_closure('c')
            iota = L.real_embeddings()[0]
        homs = F.embeddings(L)
        a = F.gen()
        sigmas = []
        for tau in taus:
            t = tau(a)
            sigmas.append(min(homs, key=lambda h: abs(iota(h(a)) - t)))
        self._closure = L
        self._iota = iota
        self._sigmas = sigmas
        self._places = list(enumerate(self._degrees))

    def _place_permutation(self, h):
        r"""
        Return the permutation `\pi` of the places with `h \circ \sigma_i =
        \sigma_{\pi(i)}`, for an automorphism `h` of `L`.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), 4)
            sage: [W._place_permutation(h) for h in F.automorphisms()]
            [[0, 1], [1, 0]]
        """
        a = self._field.gen()
        images = [s(a) for s in self._sigmas]
        return [images.index(h(s(a))) for s in self._sigmas]

    def _set_descent(self):
        r"""
        Set the field `K` of definition of `W_k` and the basis of `W_k`
        over `K`.

        Let `H` be the group of automorphisms `h` of `L` whose permutation
        `\pi` of the places keeps the weight. Such an `h` acts on `W_k
        \otimes L` by applying `h` to the coordinates and moving the
        tensor factor of the place `i` to the place `\pi(i)`; this commutes
        with the action of `B^\times`. The vectors fixed by `H` span `W_k`
        over `K = L^H`. A basis of them is made of traces `\sum_{h \in H}
        h(\theta e_t)` of multiples of the unit vectors.

        This sets ``self._base_ring`` (`K`), ``self._basis`` and
        ``self._basis_inverse`` (the basis over `K` as the rows of a matrix
        over `L`, or ``None`` if `K = L`), and ``self._to_base`` (the map
        from the elements of `L` that lie in `K` to `K`).

        EXAMPLES:

        In parallel weight 4 over `\QQ(\sqrt 5)`, the basis has rational
        coordinates up to multiples of `\sqrt 5`::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), 4)
            sage: W._base_ring, W._basis.nrows()
            (Rational Field, 9)
        """
        L = self._closure
        n = self._field.degree()
        k = self._weight
        automorphisms = L.automorphisms()
        H = []
        for h in automorphisms:
            p = self._place_permutation(h)
            if all(k[p[i]] == k[i] for i in range(n)):
                H.append((h, p))
        if len(H) == len(automorphisms):
            # also when L = QQ, as a field of degree 1
            K = QQ
            to_base = QQ
        elif len(H) == 1:
            self._base_ring = L
            self._basis = None
            self._basis_inverse = None
            self._to_base = None
            return
        else:
            K, to_base, self._theta = self._fixed_field([h for h, _ in H])
        indices = list(itertools.product(*[range(d) for d in self._dimensions]))
        position = {a: r for r, a in enumerate(indices)}
        N = self._dimension

        def apply(h, p, v):
            out = [None] * N
            for a, r in position.items():
                b = [None] * n
                for i in range(n):
                    b[p[i]] = a[i]
                out[position[tuple(b)]] = h(v[r])
            return out

        rows = matrix(L, 0, N)
        powers = [L.gen() ** s for s in range(L.degree())]
        for t in range(N):
            for theta in powers:
                v = [L.zero()] * N
                v[t] = theta
                u = [sum(c) for c in zip(*[apply(h, p, v) for h, p in H])]
                candidate = rows.stack(vector(L, u))
                if candidate.rank() > rows.nrows():
                    rows = candidate
                    break
        rows.set_immutable()
        self._base_ring = K
        self._basis = rows
        self._basis_inverse = rows.inverse()
        self._to_base = to_base

    def _fixed_field(self, H):
        r"""
        Return the field `K` fixed by a group `H` of automorphisms of `L`,
        the map from the elements of `L` that lie in `K` to `K`, and the
        image `\theta` in `L` of the generator of `K`.

        `K` is generated by a trace `\theta = \sum_{h \in H} h(\beta)`, and
        an element of `K` is written in the powers of `\theta` by linear
        algebra over `\QQ`. The traces `t_j` of the powers `a^j` of a
        generator `a` of `L` span `K`, so `\theta = \sum_{j \geq 1} c^{j-1}
        t_j` generates `K` for all but finitely many integers `c`; the
        values `c = 0, 1, 2, \ldots` are tried in turn, and `c = 0` is the
        trace of `a`.

        EXAMPLES:

        This is only needed in degree at least 4; here it is called by hand
        on a quadratic field, with `H` the trivial group, which fixes
        everything::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), 4)
            sage: K, to_K, theta = W._fixed_field([F.hom([w])])
            sage: K
            Number Field in c with defining polynomial x^2 - x - 1
            sage: to_K(2*w + 1)
            2*c + 1
        """
        L = self._closure
        degree = L.degree() // len(H)
        traces = [sum(h(L.gen() ** j) for h in H) for j in range(L.degree())]
        for c in itertools.count():
            theta = sum(c ** (j - 1) * t for j, t in enumerate(traces) if j)
            f = theta.minpoly()
            if f.degree() == degree:
                break
        K = NumberField(f, 'c')
        P = matrix(QQ, [(theta ** s).vector() for s in range(degree)])

        def to_base(x):
            return K(list(P.solve_left(x.vector())))

        return K, to_base, theta

    def _repr_(self):
        r"""
        Return a string describing ``self``.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: WeightRepresentation(QuaternionAlgebra(F, -1, -1), 2)
            Weight representation of weight 2 and dimension 1 over Rational Field
        """
        k = self._weight
        weight = k[0] if len(set(k)) == 1 else k
        return (f"Weight representation of weight {weight} and dimension "
                f"{self._dimension} over {self._base_ring}")

    def algebra(self):
        r"""
        Return the quaternion algebra `B`.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: WeightRepresentation(B, 4).algebra() is B
            True
        """
        return self._algebra

    def weight(self):
        r"""
        Return the weight, as a tuple with one entry for each real place.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: WeightRepresentation(B, 4).weight()
            (4,)
        """
        return self._weight

    def dimension(self):
        r"""
        Return the dimension `\prod_i (k_i - 1)`.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: WeightRepresentation(QuaternionAlgebra(F, -1, -1), [4, 6]).dimension()
            15
        """
        return self._dimension

    def is_trivial(self):
        r"""
        Return whether the weight is parallel weight 2, so that `W_k` is the
        trivial representation of dimension 1.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: B = QuaternionAlgebra(NumberField(x - 1, 'b'), -1, -11)
            sage: WeightRepresentation(B, 2).is_trivial(), WeightRepresentation(B, 4).is_trivial()
            (True, False)
        """
        return self._top == 2

    def base_ring(self):
        r"""
        Return the field `K` over which the representation is given.

        It is `\QQ` in parallel weight. Otherwise it is the field fixed by
        the Galois automorphisms that keep the weight; over a quadratic
        field this is `F` itself, and an element `c` stands for the complex
        number `\tau_1(c)`, where `\tau_1` is the first real embedding.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B = QuaternionAlgebra(F, -1, -1)
            sage: WeightRepresentation(B, [2, 4]).base_ring() is F
            True
            sage: WeightRepresentation(B, 6).base_ring()
            Rational Field
        """
        return self._base_ring

    def complex_embedding(self):
        r"""
        Return the real embedding of :meth:`base_ring` that gives the
        complex values of its elements, or ``None`` for `\QQ`.

        EXAMPLES:

        In weight `(2, 4)` over `\QQ(\sqrt 5)` it is the first real
        embedding of `F`::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), [2, 4])
            sage: W.complex_embedding() == F.real_embeddings()[0]
            True
        """
        K = self._base_ring
        if K is QQ:
            return None
        if K is self._closure:
            return self._iota
        return K.hom([self._iota(self._theta)], check=False)

    @cached_method
    def _harmonic(self, m):
        r"""
        Return the harmonic polynomials of degree ``m`` on `B^0`.

        The coordinates of `B^0` are those of the basis `i, j, k` of `B`,
        and the Laplacian is that of the reduced norm on `B^0`.

        OUTPUT: a tuple ``(monomials, basis, pivots)``: the monomials of
        degree ``m``, the matrix over `F` whose rows are the echelon basis
        of the harmonic polynomials in these monomials, and its pivots.
        There are `2m + 1` of them.

        EXAMPLES::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: W = WeightRepresentation(QuaternionAlgebra(F, -1, -1), [2, 4])
            sage: [W._harmonic(m)[1].nrows() for m in range(5)]
            [1, 3, 5, 7, 9]
            sage: W._harmonic(2)[0]
            [x0^2, x0*x1, x1^2, x0*x2, x1*x2, x2^2]
        """
        F = self._field
        R = PolynomialRing(F, 3, 'x')
        monomials = sorted((R.monomial(*a) for a in WeightedIntegerVectors(m, [1, 1, 1])),
                           reverse=True)
        if m < 2:
            basis = matrix.identity(F, len(monomials))
        else:
            e = self._algebra.gens()

            def nrd(x):
                return x.reduced_norm()

            G = matrix(F, 3, 3, lambda s, t: (nrd(e[s] + e[t]) - nrd(e[s]) - nrd(e[t])) / 2)
            Gi = G.inverse()
            xs = R.gens()
            lower = sorted((R.monomial(*a) for a in WeightedIntegerVectors(m - 2, [1, 1, 1])),
                           reverse=True)

            def laplacian(P):
                return sum(Gi[s, t] * P.derivative(xs[s]).derivative(xs[t])
                           for s in range(3) for t in range(3))

            D = matrix(F, [[laplacian(P).monomial_coefficient(q) for q in lower]
                           for P in monomials])
            basis = D.left_kernel().echelonized_basis_matrix()
        basis.set_immutable()
        return monomials, basis, basis.pivots()

    def _place_action(self, m, g):
        r"""
        Return the matrix over `F` of `g` on the harmonic polynomials of
        degree ``m``, for the action `P \mapsto (x \mapsto P(g x \bar g))`.

        EXAMPLES:

        On the linear forms, the matrix is that of `x \mapsto g x \bar g` on
        `B^0`, transposed::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: W = WeightRepresentation(B, [2, 4])
            sage: W._place_action(1, 1 + i)
            [ 2  0  0]
            [ 0  0 -2]
            [ 0  2  0]
            sage: W._place_action(0, 1 + i)
            [1]
        """
        F = self._field
        if m == 0:
            return matrix(F, [[1]])
        monomials, basis, pivots = self._harmonic(m)
        e = self._algebra.gens()
        R = monomials[0].parent()
        xs = R.gens()
        A = [(g * e[s] * g.conjugate()).coefficient_tuple()[1:] for s in range(3)]
        substitution = [sum(xs[s] * A[s][t] for s in range(3)) for t in range(3)]
        rows = []
        for b in basis.rows():
            P = sum(c * q for c, q in zip(b, monomials))
            Q = P(*substitution)
            rows.append([Q.monomial_coefficient(monomials[c]) for c in pivots])
        return matrix(F, rows)

    def action(self, g):
        r"""
        Return the matrix of a nonzero element `g` of `B` on `W_k`, acting on
        the right on row vectors, over :meth:`base_ring`.

        It is `\prod_i \sigma_i(\mathrm{nrd}\, g)^{(w - k_i)/2}` times the
        tensor product of the matrices of `g` on the harmonic polynomials
        of the places, moved to `L` by `\sigma_i`, and written in the basis
        over `K`.

        EXAMPLES:

        Over `\QQ(\sqrt 5)` in weight `(2, 4)`, the element `1 + i` of
        reduced norm 2 acts through the second place, and the factor
        `\sigma_1(2) = 2` of the first place::

            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: W = WeightRepresentation(B, [2, 4])
            sage: W.action(1 + i)
            [ 4  0  0]
            [ 0  0 -4]
            [ 0  4  0]

        Totally positive units of `\ZZ_F`, here `w^2`, act trivially::

            sage: W.action(B(w^2)) == 1
            True

        In parallel weight 2 every element acts trivially::

            sage: WeightRepresentation(B, 2).action(1 + i)
            [1]
        """
        L = self._closure
        nu = g.reduced_norm()
        M = matrix(L, [[1]])
        c = L.one()
        for i, m in self._places:
            s = self._sigmas[i]
            M = M.tensor_product(self._place_action(m, g).apply_map(s, L))
            c *= s(nu) ** ((self._top - self._weight[i]) // 2)
        M = c * M
        if self._basis is not None:
            M = (self._basis * M * self._basis_inverse).apply_map(self._to_base,
                                                                  self._base_ring)
        M.set_immutable()
        return M

    def invariants(self, elements):
        r"""
        Return the subspace of the vectors of `W_k` fixed by the given
        elements of `B`.

        INPUT:

        - ``elements`` -- a list of nonzero elements of `B`

        EXAMPLES:

        Over `\QQ(\sqrt 5)` in weight `(2, 4)`, the unit `(1 + i + j +
        k)/2`, of order 6, acts as a rotation of order 3 and fixes a line of
        the 3-dimensional space. The element `1 + i + j + k`, of reduced
        norm 4, also multiplies by 16, so it fixes nothing; neither does the
        unit group `A_5`::

            sage: from hilbert_modular_forms import maximal_order
            sage: from hilbert_modular_forms.weight import WeightRepresentation
            sage: x = polygen(QQ, 'x')
            sage: F.<w> = NumberField(x^2 - x - 1)
            sage: B.<i,j,k> = QuaternionAlgebra(F, -1, -1)
            sage: W = WeightRepresentation(B, [2, 4])
            sage: W.invariants([(1 + i + j + k)/2]).dimension()
            1
            sage: W.invariants([1 + i + j + k]).dimension()
            0
            sage: G = maximal_order(B).unit_group()
            sage: W.invariants(G.gens()).dimension()
            0
        """
        K = self._base_ring
        d = self._dimension
        if not elements:
            return VectorSpace(K, d)
        A = matrix(K, d, 0)
        one = matrix.identity(K, d)
        for g in elements:
            A = A.augment(self.action(g) - one)
        return A.left_kernel()
