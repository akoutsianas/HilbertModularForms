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

At the moment the package contains the test data (phase 0 of the plan) and
the arithmetic of totally real fields (phase 1):

- :class:`~hilbert_modular_forms.field.TotallyRealFieldData`: signs and total
  positivity, class groups and narrow class groups, totally positive units and
  generators, `\zeta_F(-1)` and Eichler's mass formula;
- :func:`~hilbert_modular_forms.enumeration.short_vectors`: the short vectors
  of a positive definite quadratic form.

EXAMPLES::

    sage: import hilbert_modular_forms
    sage: hilbert_modular_forms.__version__
    '0.0.1'
    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: TotallyRealFieldData(F).eichler_mass()
    1/60

TESTS:

Importing the package does not import Sage, so the test data can be used
from plain Python. The classes are imported the first time they are used::

    sage: import subprocess, sys
    sage: code = ("import sys, hilbert_modular_forms; "
    ....:         "from hilbert_modular_forms.tests.known_values import check_consistency; "
    ....:         "print(check_consistency(), any(m.split('.')[0] == 'sage' for m in sys.modules))")
    sage: print(subprocess.run([sys.executable, '-c', code], capture_output=True,
    ....:                      text=True).stdout.strip())
    [] False

    sage: 'TotallyRealFieldData' in dir(hilbert_modular_forms)
    True
    sage: hilbert_modular_forms.no_such_name
    Traceback (most recent call last):
    ...
    AttributeError: module 'hilbert_modular_forms' has no attribute 'no_such_name'
"""

from importlib import import_module

__version__ = "0.0.1"

# The public names, and the modules that define them. These modules import
# Sage, so they are imported only when one of their names is first used.
_LAZY_IMPORTS = {
    "TotallyRealFieldData": "hilbert_modular_forms.field",
}

__all__ = sorted(_LAZY_IMPORTS)


def __getattr__(name):
    r"""
    Import the public name ``name`` from its module, the first time it is
    used.

    TESTS::

        sage: from hilbert_modular_forms import TotallyRealFieldData
        sage: TotallyRealFieldData.__module__
        'hilbert_modular_forms.field'
    """
    try:
        module = _LAZY_IMPORTS[name]
    except KeyError:
        raise AttributeError(f"module {__name__!r} has no attribute "
                             f"{name!r}") from None
    value = getattr(import_module(module), name)
    globals()[name] = value
    return value


def __dir__():
    r"""
    Return the names in the package, including those not yet imported.

    TESTS::

        sage: import hilbert_modular_forms
        sage: 'TotallyRealFieldData' in dir(hilbert_modular_forms)
        True
    """
    return sorted(set(globals()) | set(__all__))
