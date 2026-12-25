# Hilbert modular forms in Sage

A Sage package for computing Hilbert modular forms over totally real number
fields: spaces of cusp forms S_k(N), Hecke operators T_p indexed by prime
ideals, new subspaces, newforms and their Hecke eigenvalues. It follows the
definite (Brandt matrix) method of Dembélé, Dembélé–Donnelly and Dembélé–Voight,
the method behind Magma's `HilbertCuspForms`.

**Status:** Phases 0 to 4 of the plan are done: the package skeleton, the
test data, the arithmetic of totally real fields (class groups and narrow
class groups, totally positive units and generators, ζ_F(−1) and Eichler's
mass formula), quaternion algebras over them (maximal and Eichler orders,
ideals, splittings, unit groups and classes of right ideals), the spaces
S_k(N) of Hilbert cusp forms over fields of even degree, with their Hecke
operators T_n, and their old and new subspaces, their decomposition and their
newforms. The weight can be any weight whose entries are all even, parallel
or not (Phase 5). The Hecke operators at the primes dividing the level come
next (Phase 6); see `PLAN.md`.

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

## Install

From this folder:

    sage -pip install --no-build-isolation -e .

The `-e` (editable) install makes Sage use the files in this folder, so changes
to the code need no new install.

## Run the tests

    sage -t --long hilbert_modular_forms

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
- `hilbert_modular_forms/projective_line.py`: `ProjectiveLineNF`, the
  projective line over Z_F/N.
- `hilbert_modular_forms/quaternionic_forms.py`: `QuaternionicModularForms`,
  the functions on a totally definite quaternion algebra from which the cusp
  forms are computed, with their Hecke operators.
- `hilbert_modular_forms/weight.py`: `WeightRepresentation`, the
  representation of the quaternion units that carries the weight.
- `hilbert_modular_forms/hilbert_cusp_forms.py`: `HilbertCuspForms`, the
  spaces of Hilbert cusp forms, their subspaces `HilbertCuspFormsSubspace`
  (for example the new and old subspaces), the newforms `HilbertNewform`, and
  the Hecke operators `HilbertHeckeOperator`.
- `hilbert_modular_forms/tests/known_values.py`: published values that the
  tests check, each with its source.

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
- S. Donnelly and J. Voight, *A database of Hilbert modular forms*,
  arXiv:1605.02637.
