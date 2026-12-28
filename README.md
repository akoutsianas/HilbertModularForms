# Hilbert modular forms in Sage

A Sage package for computing Hilbert modular forms over totally real number
fields: spaces of cusp forms S_k(N), Hecke operators T_p indexed by prime
ideals, Atkin–Lehner operators, new subspaces, newforms and their Hecke
eigenvalues. It follows the
definite (Brandt matrix) method of Dembélé, Dembélé–Donnelly and Dembélé–Voight,
and, over fields of odd degree, the method of Shimura curves of
Greenberg–Voight: the methods behind Magma's `HilbertCuspForms`.

**Status:** Phases 0 to 11 of the plan are done: the package skeleton, the
test data, the arithmetic of totally real fields (class groups and narrow
class groups, totally positive units and generators, ζ_F(−1) and Eichler's
mass formula), quaternion algebras over them (maximal and Eichler orders,
ideals, splittings, unit groups and classes of right ideals), the spaces
S_k(N) of Hilbert cusp forms over fields of even degree, with their Hecke
operators T_n, and their old and new subspaces, their decomposition and their
newforms. The weight can be any weight whose entries are all even, parallel
or not (Phase 5). At the primes that divide the level there are the operators
U_q and the Atkin–Lehner operators W_q, and the coefficients a(q) of newforms
(Phase 6); they agree with the LMFDB. Over fields of odd degree, the package
gives the forms that are new at some primes that divide the level exactly
once (Phase 7). Phase 8 made the code faster, mostly at primes of large norm,
and the classes of right ideals can be saved to a file and loaded in another
session. Phase 9 added the method of Shimura curves: the fundamental domain
and a presentation of the unit group of a quaternion algebra that is split
at one real place, the homology of its Shimura curves with Hecke and
Atkin–Lehner operators, and with it all the forms of parallel weight 2 over
fields of odd degree and narrow class number 1. Phase 10 removed the
condition on the narrow class number: when it is h⁺ > 1, the Shimura curve
has h⁺ pieces, one for each narrow ideal class. Phase 11 added higher
weight on Shimura curves, so the package now gives the forms of every even
weight, also over fields of odd degree. See `PLAN.md` for the plan and what
comes next.

## Example: Hilbert cusp forms

    sage: from hilbert_modular_forms import HilbertCuspForms
    sage: F.<w> = NumberField(x^2 - x - 1)        # Q(√5)
    sage: S = HilbertCuspForms(F, 5*w - 3)          # level of norm 31
    sage: S.dimension()
    1
    sage: S.hecke_matrix(2)
    [-3]
    sage: S = HilbertCuspForms(F, 3*w + 7)          # level of norm 61
    sage: S.hecke_polynomial(2)                     # eigenvalues −1 ± √5
    x^2 + 2*x - 4
    sage: HilbertCuspForms(F, 99).dimension()       # as in Magma
    215

## Example: newforms

The two forms of level 3w + 7 make one newform and its Galois conjugate,
with eigenvalues in Q(√5):

    sage: f, = S.newforms()
    sage: f.hecke_eigenvalue_field()
    Number Field in e with defining polynomial x^2 - x - 1
    sage: f.hecke_eigenvalue(2).minpoly()
    x^2 + 2*x - 4

The newform 2.2.5.1-31.1-a of the LMFDB:

    sage: f, = HilbertCuspForms(F, 5*w - 2).newforms()
    sage: [f.hecke_eigenvalue(p) for p in [2, 2*w - 1, 3, 3*w - 2, 3*w - 1]]
    [-3, -2, 2, 4, -4]

At the level 2(5w − 3), of norm 124, the form of level 5w − 3 gives two old
forms, and there is one new form:

    sage: S = HilbertCuspForms(F, 2*(5*w - 3))
    sage: S.dimension(), S.old_subspace().dimension(), S.new_subspace().dimension()
    (3, 2, 1)
    sage: [(V.dimension(), V.newform().level().norm()) for V in S.decomposition()]
    [(2, 31), (1, 124)]

When the class group of F is not trivial, the space also contains forms
whose central character is a nontrivial character of the class group, as in
Magma and the LMFDB. The option `trivial_central_character=True` leaves them
out:

    sage: L.<a> = NumberField(x^2 - 10)
    sage: HilbertCuspForms(L, 3).dimension()
    18
    sage: HilbertCuspForms(L, 3, trivial_central_character=True).dimension()
    14
    sage: [f.dimension() for f in HilbertCuspForms(L, 3).newforms()]    # as in the LMFDB
    [2, 2, 3, 3]

## Example: the primes that divide the level

At a prime q that divides the level, the Hecke operator T_q is the operator
U_q, and its eigenvalue on a newform is the coefficient a(q). The
Atkin–Lehner operator W_q gives the sign of a newform at q. The newform
2.2.5.1-45.1-a of the LMFDB has the level 3(2w − 1), of norm 45:

    sage: S = HilbertCuspForms(F, 3*(2*w - 1))
    sage: S.dimension(), S.hecke_matrix(3), S.atkin_lehner_operator(3).matrix()
    (1, [1], [-1])
    sage: f, = S.newforms()
    sage: [(f.hecke_eigenvalue(q), f.atkin_lehner_eigenvalue(q)) for q in [2*w - 1, 3]]
    [(1, -1), (1, -1)]

An elliptic curve E over F with conductor N has the Hecke eigenvalues of a
newform of level N: a(P) = N(P) + 1 − #E(Z_F/P) at the primes P of good
reduction. At a prime of bad reduction, a(P) is 1, −1 or 0 when the reduction
is split multiplicative, nonsplit multiplicative or additive, and the sign of
the newform is the local root number of E. The curve y² = x³ + x² − 36x − 140
(2.2.5.1-80.1-a1 in the LMFDB) has additive reduction at 2:

    sage: E = EllipticCurve(F, [0, 1, 0, -36, -140])
    sage: N = E.conductor(); N.norm()
    80
    sage: f, = HilbertCuspForms(F, N).newforms()
    sage: P = F.ideal(3)
    sage: f.hecke_eigenvalue(P) == P.norm() + 1 - E.reduction(P).cardinality()
    True
    sage: [(q, E.local_data(q).bad_reduction_type(), f.hecke_eigenvalue(q)) for q, _ in N.factor()]
    [(Fractional ideal (2), 0, 0), (Fractional ideal (-2*w + 1), -1, -1)]
    sage: [f.atkin_lehner_eigenvalue(q) for q, _ in N.factor()]      # the local root numbers
    [1, 1]
    sage: f.atkin_lehner_eigenvalue() == E.pari_curve().ellrootno()    # the global root number
    True

The package was compared in this way with all the elliptic curves of the
LMFDB of small conductor over seven real quadratic fields: 532 isogeny classes
at 295 levels, with all 991 values a(P) and all 991 signs at the bad primes in
agreement (see `PLAN.md`). Over the nine cubic fields of discriminant less
than 400, with all the forms of each level from Shimura curves, there were
1352 isogeny classes at 591 levels, with all 2435 values and signs at the bad
primes in agreement.

## Example: fields of odd degree

Over a field of odd degree there is no quaternion algebra that is ramified
only at the real places, so the definite method does not give all the forms
of a level. There is an algebra that is split at one real place and
ramified at the others, and the forms come from the homology of its Shimura
curves (Greenberg–Voight). Over the cubic field of discriminant 1101, the
level 1 has one form, with the eigenvalues of Greenberg–Voight's Table 7.2:

    sage: L.<v> = NumberField(x^3 - x^2 - 9*x + 12)
    sage: S = HilbertCuspForms(L, 1)
    sage: S.dimension()
    1
    sage: [S.hecke_matrix(p)[0, 0] for p in [v - 2, v - 3, v - 1, v^2 + v - 7]]
    [0, -3, -1, -3]

When the narrow class number h⁺ of the field is larger than 1, the Shimura
curve has h⁺ pieces, one for each narrow ideal class, and the Hecke
operators move from one piece to another (Voight, ANTS IX). The cubic field
of discriminant 2057 has class number 1 and narrow class number 2. At level
1 it has two forms, as in Voight's Table 1; the second is the twist of the
first by the character of the narrow class group, so their eigenvalues
differ in sign at the prime u + 2 of norm 3, which has no totally positive
generator:

    sage: M.<u> = NumberField(x^3 - 11*x - 11)
    sage: S = HilbertCuspForms(M, 1)
    sage: S.dimension()
    2
    sage: f, g = S.newforms()
    sage: [(h.hecke_eigenvalue(u + 2), h.hecke_eigenvalue(u + 3)) for h in [f, g]]
    [(2, 1), (-2, 1)]

The elliptic curves over a cubic field are modular. The curve
3.3.49.1-27.1-a2 of the LMFDB has conductor (3) and split multiplicative
reduction at (3). Here it is written with a root v of the LMFDB's polynomial
x³ − x² − 2x + 1 (the LMFDB calls it w):

    sage: K.<v> = NumberField(x^3 - x^2 - 2*x + 1)
    sage: E = EllipticCurve(K, [0, -v, v, -4 - v + 2*v^2, 4 + v - 2*v^2])
    sage: f, = HilbertCuspForms(K, E.conductor()).newforms()
    sage: all(f.hecke_eigenvalue(P) == E.reduction(P).trace_of_frobenius()
    ....:     for P in K.primes_of_bounded_norm(50) if P != K.ideal(3))
    True
    sage: f.hecke_eigenvalue(3), f.atkin_lehner_eigenvalue(3)
    (1, -1)

The definite method still gives the forms of level N that are new at a
prime p that divides N exactly once, from an algebra that is also ramified
at p; the option `new_at` asks for them. A newform of level N is new at
every prime that divides N, so here it gives the same newform:

    sage: g, = HilbertCuspForms(K, 3, new_at=3).newforms()
    sage: all(g.hecke_eigenvalue(P) == f.hecke_eigenvalue(P) for P in K.primes_of_bounded_norm(50))
    True

At a prime p where the algebra ramifies, each ideal class has a single
neighbour, which gives U_p, and W_p = −U_p/N(p)^{(w−2)/2}. Over Q, as a field
of degree 1, these spaces agree with Sage's modular symbols. The forms of
level 30 that are new at 2, 3 and 5 are the newform of the curve 30a. With
two primes in `new_at` the forms come from a Shimura curve:

    sage: Q = NumberField(x - 1, 'b')
    sage: f, = HilbertCuspForms(Q, 30, new_at=30).newforms()
    sage: E = EllipticCurve('30a')
    sage: all(f.hecke_eigenvalue(p) == E.ap(p) for p in prime_range(50))
    True
    sage: g, = HilbertCuspForms(Q, 30, new_at=6).newforms()
    sage: all(g.hecke_eigenvalue(p) == E.ap(p) for p in prime_range(50))
    True

## Example: higher weight

In parallel weight the Hecke matrices are rational. The first cusp form of
level 1 over Q(√5) has parallel weight 6:

    sage: [HilbertCuspForms(F, 1, k).dimension() for k in [2, 4, 6]]
    [0, 0, 1]
    sage: HilbertCuspForms(F, 1, 6).hecke_matrix(2)
    [20]

In a non-parallel weight, such as (4, 2) (weight 4 at the first real place,
w ↦ (1 − √5)/2), the eigenvalues lie in F. The form of level w + 3 is the
one of Dembélé's Table 1, where the weight is written (2, 4):

    sage: f, = HilbertCuspForms(F, w + 3, [4, 2]).newforms()
    sage: [f.hecke_eigenvalue(p) for p in [2, 2*w - 1, 3]]
    [4*w - 12, -10*w, 12*w - 6]

Over Q (a field of degree 1), the same code gives the classical newforms of
weight k that are new at the prime where the quaternion algebra ramifies:

    sage: from hilbert_modular_forms import QuaternionicModularForms
    sage: Q = NumberField(x - 1, 'b')
    sage: M = QuaternionicModularForms(QuaternionAlgebra(Q, -1, -11), 1, 6)
    sage: M.hecke_matrix(2).charpoly() == CuspForms(11, 6).new_subspace().hecke_polynomial(2)
    True

The Shimura curves also give the forms of higher weight: the homology then
has coefficients in the representation that carries the weight. With two
primes in `new_at`, they give the newform of level 6 and weight 4, also at
the primes 2 and 3 of the level:

    sage: f, = HilbertCuspForms(Q, 6, 4, new_at=6).newforms()
    sage: g, = CuspForms(6, 4).newforms()
    sage: all(f.hecke_eigenvalue(p) == g.coefficient(p) for p in prime_range(30))
    True

Over the cubic field of discriminant 1101, the Shimura curve of level 1 has
genus g = 1 and elliptic points of orders 2, 2, 3, 3, 3, 3 and 3. By the
Riemann–Roch theorem it has (k − 1)(g − 1) + Σ ⌊k(e − 1)/(2e)⌋ forms of
weight k, the sum running over the orders e of the elliptic points. These
are the Hilbert cusp forms of weight (k, 2, 2): 7 for k = 4 and 12 for k = 6:

    sage: [HilbertCuspForms(L, 1, [k, 2, 2]).dimension() for k in [4, 6]]
    [7, 12]

## Example: the field and the quaternions

    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: F.<w> = NumberField(x^2 - x - 1)        # Q(√5)
    sage: K = TotallyRealFieldData(F)
    sage: K.zeta_minus_one()
    1/30
    sage: K.eichler_mass()                         # the icosian ring
    1/60
    sage: K.eichler_mass(N=F.ideal(5*w - 3))       # level of norm 31
    8/15

Quaternion orders over Q(√5) and Q(√10):

    sage: from hilbert_modular_forms import definite_quaternion_algebra, maximal_order
    sage: B = definite_quaternion_algebra(F); B
    Quaternion Algebra (-1, -1) with base ring Number Field in w with defining polynomial x^2 - x - 1
    sage: O = maximal_order(B)                     # the icosian ring
    sage: O.unit_group().as_permutation_group().structure_description()
    'A5'
    sage: C = O.eichler_order(5*w - 3).right_ideal_classes()
    sage: C.cardinality(), C.mass()                # mass 1/5 + 1/3 = 8/15
    (2, 8/15)
    sage: L.<a> = NumberField(x^2 - 10)
    sage: maximal_order(definite_quaternion_algebra(L)).right_ideal_classes().cardinality()
    4

## Example: saving the classes

The classes of right ideals and their neighbours at each prime are the slow
part of the computation, and they are the same for every level and weight.
They can be saved to a file, here over Q(√10) after the Hecke matrix at (7):

    sage: from hilbert_modular_forms import HilbertCuspForms, save_ideal_classes, load_ideal_classes
    sage: S = HilbertCuspForms(L, 3)
    sage: T = S.hecke_matrix(7)
    sage: O = S.quaternionic_modular_forms().quaternion_order()
    sage: filename = tmp_filename(ext='.json.gz')     # or a name such as 'sqrt10.json.gz'
    sage: save_ideal_classes(O, filename)

In another session, `load_ideal_classes(filename)` gives the order back with
its classes and their neighbours at (7), and the spaces over Q(√10) use them
without computing them again. The file is in the JSON format, so loading it
cannot run any code.

## Install

From this folder:

    sage -pip install --no-build-isolation -e .

The `-e` (editable) install makes Sage use the files in this folder, so changes
to the code need no new install.

## Run the tests

    sage -t --long hilbert_modular_forms

To compare the package with the elliptic curves of the LMFDB over a real
quadratic field, download the files `curves.<field>` and `local_data.<field>`
from the folder `RQF` of the repository JohnCremona/ecnf-data on GitHub (the
data from which the LMFDB makes its tables), and run, for example for the
curves over Q(√2) with conductor of norm up to 100:

    sage -python -m hilbert_modular_forms.tests.lmfdb_curves curves.2.2.8.1 local_data.2.2.8.1 100

The files for totally real cubic fields are in the folder `cubics` of the
same repository; the fields of discriminant less than 400 can be compared in
the same way.

## Files

- `PLAN.md`: the plan, with the classes, their functions and the phases of the
  work.
- `RESEARCH.md`: the research report behind the plan, with its sources.
- `hilbert_modular_forms/`: the package.
- `hilbert_modular_forms/field.py`: `TotallyRealFieldData`, the arithmetic of
  a totally real field.
- `hilbert_modular_forms/enumeration.py`: `short_vectors`, the short vectors
  of a positive definite quadratic form, and `vectors_with_values`, those of
  an exact norm (with PARI's `qfminim` and `forqfvec`).
- `hilbert_modular_forms/quaternion.py`: `definite_quaternion_algebra`,
  `maximal_order`, and the orders and ideals `QuaternionOrderNF` and
  `QuaternionIdealNF` (lattices of rank 4n).
- `hilbert_modular_forms/splitting.py`: `LocalSplitting`, the isomorphism
  O/NO ≅ M_2(Z_F/N).
- `hilbert_modular_forms/unit_group.py`: `QuaternionUnitGroup`, the finite
  group O^×/Z_F^×.
- `hilbert_modular_forms/ideal_classes.py`: `RightIdealClasses`, the classes
  of right ideals of a maximal or Eichler order, with their neighbours and
  Brandt matrices.
- `hilbert_modular_forms/storage.py`: `save_ideal_classes` and
  `load_ideal_classes`, which save these classes and their neighbours to a
  file and load them again.
- `hilbert_modular_forms/projective_line.py`: `ProjectiveLineNF`, the
  projective line over Z_F/N.
- `hilbert_modular_forms/quaternionic_forms.py`: `QuaternionicModularForms`,
  the functions on a totally definite quaternion algebra from which the cusp
  forms are computed, with their Hecke operators.
- `hilbert_modular_forms/weight.py`: `WeightRepresentation`, the
  representation of the quaternion units that carries the weight.
- `hilbert_modular_forms/fuchsian_group.py`: `ArithmeticFuchsianGroup`, the
  group of units of reduced norm 1 of a maximal order in a quaternion
  algebra that is split at one real place (`indefinite_quaternion_algebra`
  in `quaternion.py`), with its fundamental domain, presentation and word
  problem.
- `hilbert_modular_forms/shimura_curve.py`: `ShimuraCurveHomology`, the
  homology of a Shimura curve with its Hecke and Atkin–Lehner operators,
  and `ShimuraCurveComponent`, one of its pieces when the narrow class
  number is larger than 1.
- `hilbert_modular_forms/hilbert_cusp_forms.py`: `HilbertCuspForms`, the
  spaces of Hilbert cusp forms, their subspaces `HilbertCuspFormsSubspace`
  (for example the new and old subspaces), the newforms `HilbertNewform`, and
  the Hecke operators `HilbertHeckeOperator`.
- `hilbert_modular_forms/tests/known_values.py`: published values that the
  tests check, each with its source.
- `hilbert_modular_forms/tests/lmfdb_curves.py`: the comparison with the
  elliptic curves of the LMFDB.

## Main references

- L. Dembélé and J. Voight, *Explicit methods for Hilbert modular forms*,
  arXiv:1010.5727.
- L. Dembélé, *Quaternionic Manin symbols, Brandt matrices and Hilbert modular
  forms*, Math. Comp. 76 (2007).
- L. Dembélé and S. Donnelly, *Computing Hilbert modular forms over fields with
  nontrivial class group*, ANTS VIII (2008), arXiv:0711.3863.
- M. Kirschmer and J. Voight, *Algorithmic enumeration of ideal classes for
  quaternion orders*, arXiv:0808.3833.
- M. Greenberg and J. Voight, *Computing systems of Hecke eigenvalues
  associated to Hilbert modular forms*, Math. Comp. 80 (2011), arXiv:0904.3908.
- J. Voight, *Computing fundamental domains for Fuchsian groups*, J. Théor.
  Nombres Bordeaux 21 (2009), arXiv:0802.0196.
- J. Voight, *Computing automorphic forms on Shimura curves over fields with
  arbitrary class number*, ANTS IX (2010), arXiv:1004.5340.
- S. Donnelly and J. Voight, *A database of Hilbert modular forms*,
  arXiv:1605.02637.
