# Hilbert modular forms in Sage

A Sage package for computing Hilbert modular forms over totally real number
fields: spaces of cusp forms S_k(N), Hecke operators T_p indexed by prime
ideals, new subspaces, newforms and their Hecke eigenvalues. It follows the
definite (Brandt matrix) method of Dembélé, Dembélé–Donnelly and Dembélé–Voight,
the method behind Magma's `HilbertCuspForms`.

**Status:** Phase 0 of the plan: the package skeleton, the doctest setup and a
file of known values. No mathematics is implemented yet.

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
