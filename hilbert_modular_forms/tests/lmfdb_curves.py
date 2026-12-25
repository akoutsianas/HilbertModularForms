r"""
Comparison with the elliptic curves of the LMFDB

Elliptic curves over real quadratic fields are modular ([FLS2015]_). So an
elliptic curve `E` over a real quadratic field `F`, with conductor
`\mathfrak N`, has the Hecke eigenvalues of a newform `f` of parallel weight
2 and level `\mathfrak N`, with rational eigenvalues and trivial central
character; isogenous curves give the same newform. At a prime `P` of good
reduction, `a(P) = N(P) + 1 - \#\tilde E(\ZZ_F/P)`, where `\tilde E` is the
reduction of a model of `E` that is minimal at `P`. At a prime `P` of bad
reduction, `a(P)` (the eigenvalue of `U_P`) is 1, `-1` or 0 when the
reduction is split multiplicative, nonsplit multiplicative or additive, and
the Atkin--Lehner sign of `f` at `P` is the local root number of `E` at `P`.

The LMFDB makes its tables of elliptic curves over number fields from the data
files of the repository ``JohnCremona/ecnf-data`` on GitHub; the files for
real quadratic fields are in its folder ``RQF``. For the field with LMFDB
label ``2.2.5.1``, which is `\QQ(\sqrt 5)`, the file ``curves.2.2.5.1`` gives
the conductor and a Weierstrass model of each curve, and the file
``local_data.2.2.5.1`` gives its reduction type and its local root number at
each bad prime. The function :func:`compare_with_curves` reads the two files
of a field and compares each isogeny class of curves with the newforms of the
package.

To compare all the curves over `\QQ(\sqrt 2)` whose conductor has norm at most
100, download the files ``curves.2.2.8.1`` and ``local_data.2.2.8.1`` and run,
in the folder of the package::

    sage -python -m hilbert_modular_forms.tests.lmfdb_curves curves.2.2.8.1 local_data.2.2.8.1 100

This prints a line for each level, the counts of :func:`compare_with_curves`
and the problems found.

On 25 December 2026 this was done with all the curves up to these norms of the
conductor: 300 over `\QQ(\sqrt 5)`, 100 over `\QQ(\sqrt 2)`, `\QQ(\sqrt 3)`,
`\QQ(\sqrt{13})` and `\QQ(\sqrt{17})`, 50 over `\QQ(\sqrt{10})` and 30 over
`\QQ(\sqrt{65})`. There were 532 isogeny classes at 295 levels, and no
problem: at each level there were as many rational newforms with trivial
central character as isogeny classes, each class agreed with exactly one of
them at the primes of norm at most 50, and the 991 values of `a(P)` and the
991 signs at the bad primes all agreed.

EXAMPLES:

Some lines of the files over `\QQ(\sqrt 5)`, at the levels of norm 31, 36 and
80. The curve ``80.1-a1`` has additive reduction at `(2)`::

    sage: from hilbert_modular_forms.tests.lmfdb_curves import compare_with_curves, _sample_files
    sage: curves, local_data = _sample_files('2.2.5.1')
    sage: counts, problems = compare_with_curves(curves, local_data)
    sage: counts
    {'bad_primes': 6,
     'classes': 4,
     'classes_ok': 4,
     'levels': 4,
     'levels_ok': 4,
     'signs_ok': 6,
     'values_ok': 6}
    sage: problems
    []

REFERENCES:

- [FLS2015] N. Freitas, B. V. Le Hung and S. Siksek, *Elliptic curves over
  real quadratic fields are modular*, Invent. Math. 201 (2015), 159--206.
"""

import time

from sage.misc.parser import Parser
from sage.misc.temporary_file import tmp_dir
from sage.rings.integer_ring import ZZ
from sage.rings.number_field.number_field import NumberField
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.rational_field import QQ
from sage.schemes.elliptic_curves.constructor import EllipticCurve

from hilbert_modular_forms.hilbert_cusp_forms import HilbertCuspForms


def lmfdb_quadratic_field(label):
    r"""
    Return the real quadratic field with the given LMFDB label.

    The field is defined by the polynomial of the LMFDB, which is `x^2 - x -
    (D - 1)/4` when the discriminant `D` is 1 modulo 4 and `x^2 - D/4`
    otherwise. Its generator is called ``w``, as in the data files of the
    LMFDB.

    INPUT:

    - ``label`` -- a string ``'2.2.D.1'``, where `D` is the discriminant of
      the field

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import lmfdb_quadratic_field
        sage: lmfdb_quadratic_field('2.2.5.1')
        Number Field in w with defining polynomial x^2 - x - 1
        sage: lmfdb_quadratic_field('2.2.40.1')
        Number Field in w with defining polynomial x^2 - 10

    TESTS::

        sage: lmfdb_quadratic_field('3.3.49.1')
        Traceback (most recent call last):
        ...
        ValueError: 3.3.49.1 is not the label of a real quadratic field
        sage: lmfdb_quadratic_field('2.2.20.1')
        Traceback (most recent call last):
        ...
        ValueError: 2.2.20.1 is not the label of a real quadratic field
    """
    parts = label.split('.')
    if (len(parts) != 4 or parts[:2] != ['2', '2'] or parts[3] != '1'
            or not parts[2].isdigit() or int(parts[2]) < 5):
        raise ValueError(f"{label} is not the label of a real quadratic field")
    D = ZZ(parts[2])
    x = PolynomialRing(QQ, 'x').gen()
    if D % 4 == 1:
        F = NumberField(x**2 - x - (D - 1) // 4, 'w')
    else:
        F = NumberField(x**2 - D // 4, 'w')
    if F.discriminant() != D:
        raise ValueError(f"{label} is not the label of a real quadratic field")
    return F


def _no_float(text):
    r"""
    Refuse a decimal number in the data files.

    TESTS::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import _no_float
        sage: _no_float('1.5')
        Traceback (most recent call last):
        ...
        ValueError: cannot read the number 1.5
    """
    raise ValueError(f"cannot read the number {text}")


def _ideal(F, text):
    r"""
    Return the ideal of ``F`` written as ``text`` in the data files.

    The ideal is written as a list of generators in parentheses, such as
    ``(5*w-2)`` or ``(2,w)``, where ``w`` is the generator of ``F``. The
    generators are read by Sage's parser of expressions, which does not
    evaluate Python code.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import _ideal, lmfdb_quadratic_field
        sage: F = lmfdb_quadratic_field('2.2.65.1')
        sage: _ideal(F, '(2,w+1)')
        Fractional ideal (2, w + 1)

    TESTS::

        sage: _ideal(F, '(2,v)')
        Traceback (most recent call last):
        ...
        ValueError: cannot read the ideal (2,v)
        sage: _ideal(F, '[2,2,w+1]')
        Traceback (most recent call last):
        ...
        ValueError: cannot read the ideal [2,2,w+1]
    """
    if not (text.startswith('(') and text.endswith(')')):
        raise ValueError(f"cannot read the ideal {text}")
    parser = Parser(make_int=ZZ, make_float=_no_float,
                    make_var={'w': F.gen()}, make_function={})
    try:
        return F.ideal([F(parser.parse(g)) for g in text[1:-1].split(',')])
    except (NameError, SyntaxError, TypeError, ValueError):
        raise ValueError(f"cannot read the ideal {text}")


def _element(F, text):
    r"""
    Return the element of ``F`` written as ``text`` in the data files: its
    coefficients in the basis `1, w`, separated by a comma.

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import _element, lmfdb_quadratic_field
        sage: F = lmfdb_quadratic_field('2.2.5.1')
        sage: _element(F, '-45,-30')
        -30*w - 45

    TESTS::

        sage: _element(F, '1,2,3')
        Traceback (most recent call last):
        ...
        ValueError: cannot read the element 1,2,3
    """
    coefficients = text.split(',')
    if len(coefficients) != F.degree():
        raise ValueError(f"cannot read the element {text}")
    try:
        return F([QQ(c) for c in coefficients])
    except (TypeError, ValueError):
        raise ValueError(f"cannot read the element {text}")


def read_curves(curves_file, local_data_file, max_norm=None):
    r"""
    Return the field and the isogeny classes of elliptic curves of two data
    files of the LMFDB.

    Only the first curve of each isogeny class is read, since isogenous curves
    have the same newform.

    INPUT:

    - ``curves_file``, ``local_data_file`` -- the paths of the files
      ``curves.<field label>`` and ``local_data.<field label>`` of the
      repository ``JohnCremona/ecnf-data`` for a real quadratic field

    - ``max_norm`` -- (default: ``None``) if given, only the curves whose
      conductor has norm at most ``max_norm`` are read

    OUTPUT: a pair ``(F, classes)``. ``F`` is the field, as given by
    :func:`lmfdb_quadratic_field`. ``classes`` has an entry for each isogeny
    class, in the order of the file. The entry is a dictionary with the label
    of the first curve of the class, the label of the conductor, the
    conductor, the Weierstrass coefficients `a_1, a_2, a_3, a_4, a_6` and the
    bad primes, as triples ``(P, a, sign)``: ``a`` is 1, `-1` or 0 when the
    reduction at `P` is split multiplicative, nonsplit multiplicative or
    additive, and ``sign`` is the local root number at `P`.

    EXAMPLES:

    The curve ``31.1-a1`` over `\QQ(\sqrt 5)` has nonsplit multiplicative
    reduction at `(5w - 2)`; the second curve of the class ``36.1-a`` is not
    read::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import read_curves, _sample_files
        sage: F, classes = read_curves(*_sample_files('2.2.5.1'), max_norm=36)
        sage: F
        Number Field in w with defining polynomial x^2 - x - 1
        sage: [c['label'] for c in classes]
        ['2.2.5.1-31.1-a1', '2.2.5.1-31.2-a1', '2.2.5.1-36.1-a1']
        sage: classes[0]
        {'ainvs': [1, w + 1, w, w, 0],
         'bad_primes': [(Fractional ideal (5*w - 2), -1, 1)],
         'conductor': Fractional ideal (5*w - 2),
         'label': '2.2.5.1-31.1-a1',
         'level_label': '31.1'}

    The curves of conductor 1 over `\QQ(\sqrt{65})` have no bad primes. The
    data of the first curve have a prime of good reduction, at which its
    model is not minimal::

        sage: F, classes = read_curves(*_sample_files('2.2.65.1'))
        sage: [(c['label'], c['bad_primes']) for c in classes]
        [('2.2.65.1-1.1-a1', []), ('2.2.65.1-1.1-b1', [])]

    TESTS::

        sage: folder = tmp_dir()
        sage: with open(folder + 'curves', 'w') as f:
        ....:     _ = f.write('2.2.5.1 31.1 a 1 (5*w-3) 31 1,0;1,1;0,1;0,1;0,0\n')
        sage: with open(folder + 'local_data', 'w') as f:
        ....:     _ = f.write('2.2.5.1 31.1 a 1 (5*w-2):31:1:1:1:-1:1:5:1 [] (5*w-2)\n')
        sage: read_curves(folder + 'curves', folder + 'local_data')
        Traceback (most recent call last):
        ...
        ValueError: 2.2.5.1-31.1-a1: the bad primes do not give the conductor
        sage: with open(folder + 'local_data', 'w') as f:
        ....:     _ = f.write('')
        sage: read_curves(folder + 'curves', folder + 'local_data')
        Traceback (most recent call last):
        ...
        ValueError: 2.2.5.1-31.1-a1: no local data
    """
    F = None
    field_label = None
    classes = {}
    with open(curves_file) as handle:
        for line in handle:
            parts = line.split()
            if not parts:
                continue
            if len(parts) < 7:
                raise ValueError(f"cannot read the line {line.strip()}")
            if F is None:
                field_label = parts[0]
                F = lmfdb_quadratic_field(field_label)
            elif parts[0] != field_label:
                raise ValueError(f"{curves_file} has curves over several fields")
            level_label, iso, number, conductor, norm, ainvs = parts[1:7]
            if number != '1' or (max_norm is not None and int(norm) > max_norm):
                continue
            label = f"{field_label}-{level_label}-{iso}1"
            N = _ideal(F, conductor)
            if N.norm() != int(norm) or int(level_label.split('.')[0]) != int(norm):
                raise ValueError(f"{label}: the conductor does not have the "
                                 f"norm of the label")
            ainvs = [_element(F, a) for a in ainvs.split(';')]
            if len(ainvs) != 5:
                raise ValueError(f"{label}: five Weierstrass coefficients "
                                 f"are needed")
            classes[level_label, iso] = dict(label=label, level_label=level_label,
                                             conductor=N, ainvs=ainvs,
                                             bad_primes=None)
    if F is None:
        raise ValueError(f"{curves_file} has no curves")
    with open(local_data_file) as handle:
        for line in handle:
            parts = line.split()
            if len(parts) < 6 or parts[0] != field_label or parts[3] != '1':
                continue
            entry = classes.get((parts[1], parts[2]))
            if entry is None:
                continue
            bad_primes = []
            conductor = F.ideal(1)
            # without bad primes the local data are empty and the line has
            # one column less
            for item in (parts[4].split(';') if len(parts) == 7 else []):
                values = item.split(':')
                if len(values) != 9:
                    raise ValueError(f"{entry['label']}: cannot read the local "
                                     f"data {item}")
                P = _ideal(F, values[0])
                exponent = int(values[2])
                if exponent:
                    conductor *= P**exponent
                    bad_primes.append((P, int(values[5]), int(values[6])))
            if conductor != entry['conductor']:
                raise ValueError(f"{entry['label']}: the bad primes do not give "
                                 f"the conductor")
            entry['bad_primes'] = bad_primes
    for entry in classes.values():
        if entry['bad_primes'] is None:
            raise ValueError(f"{entry['label']}: no local data")
    return F, list(classes.values())


def compare_with_curves(curves_file, local_data_file, max_norm=None,
                        prime_bound=50, verbose=False):
    r"""
    Compare the elliptic curves of two data files of the LMFDB with the
    newforms of the package.

    For each level `\mathfrak N`, this computes the newforms of
    ``HilbertCuspForms(F, N, trivial_central_character=True)`` with rational
    eigenvalues. Then it checks that

    - there are as many of these newforms as isogeny classes of curves with
      conductor `\mathfrak N`;
    - each class agrees with exactly one of these newforms at the primes of
      norm at most ``prime_bound`` that do not divide `\mathfrak N`;
    - at each bad prime `P`, the eigenvalue of `U_P` on this newform and its
      Atkin--Lehner sign are `a(P)` and the local root number of the curve.

    The first check can fail without an error in the package or the data: a
    rational newform may also come from an abelian surface with quaternionic
    multiplication instead of an elliptic curve.

    INPUT:

    - ``curves_file``, ``local_data_file`` -- the paths of the files
      ``curves.<field label>`` and ``local_data.<field label>`` of the
      repository ``JohnCremona/ecnf-data`` for a real quadratic field

    - ``max_norm`` -- (default: ``None``) if given, only the curves whose
      conductor has norm at most ``max_norm`` are compared

    - ``prime_bound`` -- (default: 50) the bound on the norms of the good
      primes used to find the newform of a curve

    - ``verbose`` -- (default: ``False``) if ``True``, print a line after each
      level

    OUTPUT: a pair ``(counts, problems)``. ``problems`` is a list of strings,
    one for each failed check. ``counts`` is a dictionary with the numbers of

    - ``levels``: the levels;
    - ``classes``: the isogeny classes;
    - ``levels_ok``: the levels with as many rational newforms as classes;
    - ``classes_ok``: the classes that agree with exactly one newform;
    - ``bad_primes``: the bad primes of these classes, counted once for each
      class;
    - ``values_ok``: those where the eigenvalue of `U_P` is `a(P)`;
    - ``signs_ok``: those where the Atkin--Lehner sign is the local root
      number.

    EXAMPLES:

    The two curves of conductor 1 over `\QQ(\sqrt{65})`, which are not
    isogenous::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import compare_with_curves, _sample_files
        sage: counts, problems = compare_with_curves(*_sample_files('2.2.65.1'), verbose=True)
        1.1: 2 isogeny classes, ... s
        sage: counts
        {'bad_primes': 0,
         'classes': 2,
         'classes_ok': 2,
         'levels': 1,
         'levels_ok': 1,
         'signs_ok': 0,
         'values_ok': 0}

    A problem is found when the curve does not agree with the newform. Here
    the reduction type and the root number at `(5w - 2)` are changed::

        sage: folder = tmp_dir()
        sage: with open(folder + 'curves', 'w') as f:
        ....:     _ = f.write('2.2.5.1 31.1 a 1 (5*w-2) 31 1,0;1,1;0,1;0,1;0,0\n')
        sage: with open(folder + 'local_data', 'w') as f:
        ....:     _ = f.write('2.2.5.1 31.1 a 1 (5*w-2):31:1:1:1:1:-1:5:1 [] (5*w-2)\n')
        sage: counts, problems = compare_with_curves(folder + 'curves', folder + 'local_data')
        sage: problems
        ['2.2.5.1-31.1-a1: a(P) = -1 at (5*w - 2), but the curve gives 1',
         '2.2.5.1-31.1-a1: the sign at (5*w - 2) is 1, but the root number is -1']
    """
    F, classes = read_curves(curves_file, local_data_file, max_norm)
    levels = {}
    for entry in classes:
        levels.setdefault(entry['level_label'], []).append(entry)
    counts = dict(levels=0, classes=0, levels_ok=0, classes_ok=0,
                  bad_primes=0, values_ok=0, signs_ok=0)
    problems = []
    start = time.time()
    for level_label, entries in levels.items():
        N = entries[0]['conductor']
        S = HilbertCuspForms(F, N, trivial_central_character=True)
        newforms = [f for f in S.newforms() if f.dimension() == 1]
        counts['levels'] += 1
        counts['classes'] += len(entries)
        if len(newforms) == len(entries):
            counts['levels_ok'] += 1
        else:
            problems.append(f"level {level_label}: {len(newforms)} rational "
                            f"newforms, but {len(entries)} isogeny classes")
        good = [P for P in F.primes_of_bounded_norm(prime_bound)
                if N.valuation(P) == 0]
        for entry in entries:
            E = EllipticCurve(F, entry['ainvs'])
            traces = [(P, E.reduction(P).trace_of_frobenius()) for P in good]
            found = [f for f in newforms
                     if all(f.hecke_eigenvalue(P) == a for P, a in traces)]
            if len(found) != 1:
                problems.append(f"{entry['label']}: {len(found)} newforms "
                                f"agree with the curve")
                continue
            f = found[0]
            counts['classes_ok'] += 1
            for P, a, sign in entry['bad_primes']:
                counts['bad_primes'] += 1
                value = f.hecke_eigenvalue(P)
                if value == a:
                    counts['values_ok'] += 1
                else:
                    problems.append(f"{entry['label']}: a(P) = {value} at "
                                    f"{P._repr_short()}, but the curve gives {a}")
                value = f.atkin_lehner_eigenvalue(P)
                if value == sign:
                    counts['signs_ok'] += 1
                else:
                    problems.append(f"{entry['label']}: the sign at "
                                    f"{P._repr_short()} is {value}, but the "
                                    f"root number is {sign}")
        if verbose:
            classes = "class" if len(entries) == 1 else "classes"
            print(f"{level_label}: {len(entries)} isogeny {classes}, "
                  f"{time.time() - start:.1f} s", flush=True)
    return counts, problems


#: Lines of the data files of the LMFDB, for the doctests: for each field, the
#: lines of ``curves.<field label>`` without the columns after the
#: Weierstrass coefficients, which are not used, and the lines of
#: ``local_data.<field label>``.
_SAMPLES = {
    '2.2.5.1': (
        ["2.2.5.1 31.1 a 1 (5*w-2) 31 1,0;1,1;0,1;0,1;0,0",
         "2.2.5.1 31.2 a 1 (5*w-3) 31 1,0;-1,-1;0,1;-45,-30;-117,-111",
         "2.2.5.1 36.1 a 1 (6) 36 1,1;0,1;0,1;0,0;0,0",
         "2.2.5.1 36.1 a 2 (6) 36 1,1;0,1;0,1;-5,-5;-37,-51",
         "2.2.5.1 80.1 a 1 (-8*w+4) 80 0,0;1,0;0,0;-36,0;-140,0"],
        ["2.2.5.1 31.1 a 1 (5*w-2):31:1:1:1:-1:1:5:1 [] (5*w-2)",
         "2.2.5.1 31.2 a 1 (5*w-3):31:1:8:8:-1:1:12:2 [] (204376*w+849181)",
         "2.2.5.1 36.1 a 1 (2):4:1:2:2:-1:1:6:2;(3):9:1:1:1:-1:1:5:1 [] (12)",
         "2.2.5.1 36.1 a 2 (2):4:1:10:10:-1:1:14:2;(3):9:1:5:5:-1:1:9:1 [] (248832)",
         "2.2.5.1 80.1 a 1 (-2*w+1):5:1:12:12:-1:1:16:2;(2):4:2:8:0:0:1:-4:3 [] (4000000)"]),
    '2.2.65.1': (
        ["2.2.65.1 1.1 a 1 (1) 1 0,1;0,1;0,0;-41459,-11741;-6159394,-1744313",
         "2.2.65.1 1.1 b 1 (1) 1 1,0;-1,1;1,1;-565,-162;-10428,-2952"],
        ["2.2.65.1 1.1 a 1 (2,w):2:0:0:0:None:1:1:1 [(2,w)] (1)",
         "2.2.65.1 1.1 b 1  [] (1)"]),
}


def _sample_files(field_label):
    r"""
    Write some lines of the data files of the LMFDB over a field to a
    temporary folder, and return the paths of the two files.

    The lines are copied from the files ``curves.<field label>`` and
    ``local_data.<field label>`` of the repository ``JohnCremona/ecnf-data``
    (downloaded on 25 December 2026). The columns of ``curves.<field label>``
    after the Weierstrass coefficients are not used, so they are left out.

    INPUT:

    - ``field_label`` -- ``'2.2.5.1'`` or ``'2.2.65.1'``

    EXAMPLES::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import _sample_files
        sage: curves, local_data = _sample_files('2.2.65.1')
        sage: print(open(curves).read())
        2.2.65.1 1.1 a 1 (1) 1 0,1;0,1;0,0;-41459,-11741;-6159394,-1744313
        2.2.65.1 1.1 b 1 (1) 1 1,0;-1,1;1,1;-565,-162;-10428,-2952
    """
    folder = tmp_dir()
    paths = []
    for name, lines in zip(['curves', 'local_data'], _SAMPLES[field_label]):
        path = f"{folder}{name}.{field_label}"
        with open(path, 'w') as handle:
            handle.write(''.join(line + '\n' for line in lines))
        paths.append(path)
    return tuple(paths)


def _main(arguments):
    r"""
    Run :func:`compare_with_curves` with the arguments of the command line,
    print the counts and the problems, and return 0 if there are none.

    TESTS::

        sage: from hilbert_modular_forms.tests.lmfdb_curves import _main, _sample_files
        sage: _main(list(_sample_files('2.2.5.1')) + ['31'])
        31.1: 1 isogeny class, ... s
        31.2: 1 isogeny class, ... s
        {'levels': 2, 'classes': 2, 'levels_ok': 2, 'classes_ok': 2,
         'bad_primes': 2, 'values_ok': 2, 'signs_ok': 2}
        0
        sage: _main([])
        usage: sage -python -m hilbert_modular_forms.tests.lmfdb_curves CURVES_FILE LOCAL_DATA_FILE [MAX_NORM]
        2
    """
    if len(arguments) not in (2, 3):
        print("usage: sage -python -m hilbert_modular_forms.tests.lmfdb_curves "
              "CURVES_FILE LOCAL_DATA_FILE [MAX_NORM]")
        return 2
    max_norm = int(arguments[2]) if len(arguments) == 3 else None
    counts, problems = compare_with_curves(arguments[0], arguments[1],
                                           max_norm, verbose=True)
    print(counts)
    for problem in problems:
        print(problem)
    return 1 if problems else 0


if __name__ == '__main__':
    import sys
    import sage.all  # noqa: F401 (outside a Sage session, Sage must be initialized)
    sys.exit(_main(sys.argv[1:]))
