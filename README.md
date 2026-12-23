# Hilbert modular forms in Sage

A Sage package for computing Hilbert modular forms over totally real number
fields: spaces of cusp forms S_k(N), Hecke operators T_p indexed by prime
ideals, new subspaces, newforms and their Hecke eigenvalues. It follows the
definite (Brandt matrix) method of Dembélé, Dembélé–Donnelly and Dembélé–Voight,
the method behind Magma's `HilbertCuspForms`.

**Status:** Phases 0 and 1 of the plan are done: the package skeleton, the
test data, and the arithmetic of totally real fields (class groups and narrow
class groups, totally positive units and generators, ζ_F(−1) and Eichler's
mass formula). Spaces of Hilbert modular forms come in later phases; see
`PLAN.md`.

## Example

    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: F.<w> = NumberField(x^2 - x - 1)        # Q(√5)
    sage: K = TotallyRealFieldData(F)
    sage: K.zeta_minus_one()
    1/30
    sage: K.eichler_mass()                         # the icosian ring
    1/60
    sage: K.eichler_mass(N=F.ideal(5*w - 3))       # level of norm 31
    8/15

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
  of a positive definite quadratic form (with PARI's `qfminim`).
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
