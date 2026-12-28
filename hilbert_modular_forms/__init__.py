r"""
Hilbert modular forms over totally real number fields

This package computes spaces of Hilbert cusp forms `S_k(\mathfrak N)` over a
totally real number field `F`, with the Hecke operators `T_\mathfrak p`
indexed by prime ideals, the Atkin--Lehner operators, new subspaces and
newforms.

The computation takes place on a totally definite quaternion algebra `B` over
`F`. By the Jacquet--Langlands correspondence, Hilbert cusp forms have the
same Hecke eigenvalues as certain functions on a finite set attached to `B`.
This is the definite method of Dembélé, Dembélé--Donnelly and Dembélé--Voight,
which Magma also uses. Over a field of odd degree, all the forms of a level
come instead from the homology of a Shimura curve, attached to a quaternion
algebra that is split at one real place: the method of Greenberg and Voight.
The file ``PLAN.md`` describes the classes and the phases of the work.

At the moment the package contains the test data (phase 0 of the plan), the
arithmetic of totally real fields (phase 1), quaternion orders and ideals
over them (phase 2), Hilbert cusp forms of parallel weight 2 over fields of
even degree, with their Hecke operators (phase 3), their old and new
subspaces, decomposition and newforms (phase 4), the same in every weight
whose entries are all even, parallel or not (phase 5), the operators
`U_\mathfrak q` and `W_\mathfrak q` at the primes `\mathfrak q` that divide
the level (phase 6), and the forms that are new at some primes that divide
the level exactly once, which is what the definite method gives over fields
of odd degree (phase 7), and the method of Shimura curves, which gives all
the forms of parallel weight 2 over fields of odd degree (phase 9 for narrow
class number 1, phase 10 for the other fields), and of every even weight
(phase 11):

- :func:`~hilbert_modular_forms.hilbert_cusp_forms.HilbertCuspForms`: the
  space `S_k(\mathfrak N)`, or its forms that are new at given primes, with
  :class:`~hilbert_modular_forms.hilbert_cusp_forms.HilbertHeckeOperator`;
- :class:`~hilbert_modular_forms.hilbert_cusp_forms.HilbertCuspFormsSubspace`:
  the subspaces that the Hecke operators preserve, such as the new and old
  subspaces and the pieces of the decomposition;
- :class:`~hilbert_modular_forms.hilbert_cusp_forms.HilbertNewform`: a
  newform, given by its Hecke eigenvalues;
- :class:`~hilbert_modular_forms.quaternionic_forms.QuaternionicModularForms`:
  the quaternionic modular forms that the cusp forms are computed from;
- :class:`~hilbert_modular_forms.weight.WeightRepresentation`: the
  representation of `B^\times` that carries the weight;
- :class:`~hilbert_modular_forms.projective_line.ProjectiveLineNF`: the
  projective line over `\ZZ_F/\mathfrak N`;
- :class:`~hilbert_modular_forms.field.TotallyRealFieldData`: signs and total
  positivity, class groups and narrow class groups, totally positive units and
  generators, `\zeta_F(-1)` and Eichler's mass formula;
- :func:`~hilbert_modular_forms.enumeration.short_vectors`: the short vectors
  of a positive definite quadratic form;
- :class:`~hilbert_modular_forms.shimura_curve.ShimuraCurveHomology`: the
  homology of a Shimura curve, with its Hecke and Atkin--Lehner operators,
  and :class:`~hilbert_modular_forms.shimura_curve.ShimuraCurveComponent`,
  one of its pieces when the narrow class number is larger than 1;
- :class:`~hilbert_modular_forms.fuchsian_group.ArithmeticFuchsianGroup`: the
  group of units of reduced norm 1 of a quaternion order that is split at
  one real place, with its fundamental domain, presentation and word problem;
- :func:`~hilbert_modular_forms.quaternion.definite_quaternion_algebra`,
  :func:`~hilbert_modular_forms.quaternion.indefinite_quaternion_algebra` and
  :func:`~hilbert_modular_forms.quaternion.maximal_order`: quaternion
  algebras with given ramification, totally definite or split at one real
  place, and their maximal orders;
- :class:`~hilbert_modular_forms.quaternion.QuaternionOrderNF` and
  :class:`~hilbert_modular_forms.quaternion.QuaternionIdealNF`: orders and
  ideals, stored as lattices;
- :class:`~hilbert_modular_forms.splitting.LocalSplitting`: the isomorphism
  `\mathcal O/\mathfrak N\mathcal O \cong M_2(\ZZ_F/\mathfrak N)`;
- :class:`~hilbert_modular_forms.unit_group.QuaternionUnitGroup`: the finite
  group `\mathcal O^\times/\ZZ_F^\times`;
- :class:`~hilbert_modular_forms.ideal_classes.RightIdealClasses`: the classes
  of right ideals of a maximal or Eichler order;
- :func:`~hilbert_modular_forms.storage.save_ideal_classes` and
  :func:`~hilbert_modular_forms.storage.load_ideal_classes`: saving these
  classes and their neighbours to a file, and loading them in another
  session.

EXAMPLES::

    sage: import hilbert_modular_forms
    sage: hilbert_modular_forms.__version__
    '0.0.1'
    sage: from hilbert_modular_forms import TotallyRealFieldData
    sage: x = polygen(QQ, 'x')
    sage: F.<w> = NumberField(x^2 - x - 1)
    sage: TotallyRealFieldData(F).eichler_mass()
    1/60

The mass `1/60` belongs to the icosian ring, a maximal order with 60 units
modulo `\ZZ_F^\times` and a single class of right ideals::

    sage: from hilbert_modular_forms import definite_quaternion_algebra, maximal_order
    sage: O = maximal_order(definite_quaternion_algebra(F))
    sage: O.unit_group().order(), O.right_ideal_classes().cardinality()
    (60, 1)

The first Hilbert cusp form over `\QQ(\sqrt 5)` has level `(5w - 3)`, of
norm 31, and its Hecke eigenvalue at `(2)` is `-3`::

    sage: from hilbert_modular_forms import HilbertCuspForms
    sage: S = HilbertCuspForms(F, 5*w - 3)
    sage: S.dimension(), S.hecke_matrix(2)
    (1, [-3])

It is a newform, with rational Hecke eigenvalues::

    sage: f, = S.newforms()
    sage: f.hecke_eigenvalue_field(), f.hecke_eigenvalue(3)
    (Rational Field, 2)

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
    "definite_quaternion_algebra": "hilbert_modular_forms.quaternion",
    "indefinite_quaternion_algebra": "hilbert_modular_forms.quaternion",
    "ArithmeticFuchsianGroup": "hilbert_modular_forms.fuchsian_group",
    "ShimuraCurveHomology": "hilbert_modular_forms.shimura_curve",
    "ShimuraCurveComponent": "hilbert_modular_forms.shimura_curve",
    "maximal_order": "hilbert_modular_forms.quaternion",
    "QuaternionOrderNF": "hilbert_modular_forms.quaternion",
    "QuaternionIdealNF": "hilbert_modular_forms.quaternion",
    "LocalSplitting": "hilbert_modular_forms.splitting",
    "QuaternionUnitGroup": "hilbert_modular_forms.unit_group",
    "RightIdealClasses": "hilbert_modular_forms.ideal_classes",
    "save_ideal_classes": "hilbert_modular_forms.storage",
    "load_ideal_classes": "hilbert_modular_forms.storage",
    "ProjectiveLineNF": "hilbert_modular_forms.projective_line",
    "QuaternionicModularForms": "hilbert_modular_forms.quaternionic_forms",
    "WeightRepresentation": "hilbert_modular_forms.weight",
    "HilbertCuspForms": "hilbert_modular_forms.hilbert_cusp_forms",
    "HilbertCuspFormsAmbient": "hilbert_modular_forms.hilbert_cusp_forms",
    "HilbertCuspFormsSubspace": "hilbert_modular_forms.hilbert_cusp_forms",
    "HilbertNewform": "hilbert_modular_forms.hilbert_cusp_forms",
    "HilbertHeckeOperator": "hilbert_modular_forms.hilbert_cusp_forms",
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
