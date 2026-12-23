r"""
Hilbert modular forms over totally real number fields

This package computes spaces of Hilbert cusp forms `S_k(\mathfrak N)` over a
totally real number field `F`, with the Hecke operators `T_\mathfrak p`
indexed by prime ideals, new subspaces and newforms.

The computation takes place on a totally definite quaternion algebra `B` over
`F`. By the Jacquet--Langlands correspondence, Hilbert cusp forms have the
same Hecke eigenvalues as certain functions on a finite set attached to `B`.
This is the definite method of Dembélé, Dembélé--Donnelly and Dembélé--Voight,
which Magma also uses. The file ``PLAN.md`` describes the classes and the
phases of the work.

At the moment the package contains only its skeleton and the test data
(phase 0 of the plan).

EXAMPLES::

    sage: import hilbert_modular_forms
    sage: hilbert_modular_forms.__version__
    '0.0.1'
"""

__version__ = "0.0.1"
