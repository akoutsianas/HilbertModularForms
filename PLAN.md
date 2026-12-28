# Plan: Hilbert modular forms in Sage

This plan was approved on 23 December 2026. The research behind it is in
[RESEARCH.md](RESEARCH.md).

**Status:** Phases 0 to 11 are done. On 26 December 2026 the user chose two
items of the backlog as the next phases: Shimura curves over fields of narrow
class number greater than 1 (Phase 10, done on 26 December 2026) and higher
weight on Shimura curves (Phase 11, done on 27 December 2026). Odd weights,
left out of Phase 5, are still open (see "Backlog").

## Decisions

Answers of 23 December 2026 to the questions that came with the plan:

1. **Name and place:** a stand-alone package `hilbert_modular_forms` in this
   folder, installed into Sage with `sage -pip install -e .` and written in
   Sage's style, so it could go into Sage later. The folder is a git
   repository; the user makes every commit.
2. **Order:** even degree and parallel weight 2 first (Phases 1–4). Odd degree
   gets only p-new parts at first.
3. **Shimura curves:** Phase 9 stays in the plan.
4. **PARI:** allowed. The first answer was "Use only python", but on the same
   day, at the start of Phase 1, it changed to: use PARI where it makes the
   implementation easier and faster. So the code uses PARI both directly (for
   example `qfminim` for short vectors and `bnrisprincipal` for narrow
   classes) and through Sage's number-field functions. Where an exact method
   is just as easy, it is preferred to a numerical one; for example,
   ζ_F(−1) comes from Siegel's exact formula, and PARI's numerical `lfun`
   only checks it in the tests. **Cython:** on 25 December 2026 the user
   decided not to use Cython for the moment; it stays in the backlog and may
   be used later. So Phase 8 uses only Python and PARI.

## Findings during the work

- **Central characters (Phase 3).** When the class group of F is not
  trivial, a form for Γ_0(N) with trivial nebentypus can have a nontrivial
  central character: a character of the class group. Magma's
  `HilbertCuspForms` and the LMFDB count these forms too. For example, over
  Q(√10) at the level (3) the dimension is 18, the value in Magma and the
  LMFDB, but only 14 forms have trivial central character; over Q(√65) the
  new part at the prime level (5, w + 2) has dimension 10, as in Voight's
  ANTS IX paper, but only 4 with trivial central character. So
  `HilbertCuspForms` counts all central characters, like Magma, and the
  option `trivial_central_character=True` keeps only the forms with trivial
  central character. The plan first said the opposite (Layer 4 below).
- **Newforms with a nontrivial central character (Phase 4).** If the central
  character χ has order 2, the eigenvalue a_P of such a newform at a prime P
  with χ(P) = −1 is purely imaginary, so its Hecke eigenvalue field is a CM
  field. With this convention the package finds the newform dimensions of the
  LMFDB over Q(√10): 2, 2, 3, 3 at the level (3), and 2, 2, 2 at the squares
  of the primes above 3. Over Q(√65) at (5, w + 2) the package finds 2, 2, 6:
  the last 6 forms have the character χ and make one Galois orbit over Q.
  Voight's ANTS IX paper gives 2, 2, 3, 3, but prints the same characteristic
  polynomial of T_P (P above 2) as the package, with a factor of degree 6 that
  is irreducible over Q and is a product of two cubics over Q(√−1). So his
  count matches the one over Q(√−1). The package counts orbits over Q, as the
  LMFDB does (decided on 24 December 2026), and since 25 December 2026 the
  test data does too.
- **Old forms (Phase 4).** The method of Donnelly–Voight intersects the
  kernels of χ_q(T_q), where χ_q has the eigenvalues of *all* forms of lower
  level at once. At the level (99) over Q(√5) it needed 30 primes and took
  150 s, because a new form often shares its eigenvalue at q with some old
  form. The package instead splits the space with the T_q into pieces and
  compares each piece with each newform of lower level; at (99) this needs a
  few primes and takes 4 s. The new dimension from the dimensions alone is
  used as a check.
- **Levels with fixed generators (Phase 4).** Equal ideals can be written
  with different generators, and Sage prints an ideal with the generators it
  was made from. Since there is one space for each level, the output depended
  on the generators given first. The level is now stored with PARI's
  generator, with a fixed sign (`TotallyRealFieldData.normalized_ideal`). For
  example, the level (3w + 7) of Dembélé–Voight prints as (7w − 4).
- **Integral Hecke matrices (Phase 4).** The Hecke matrices are written in an
  LLL-reduced basis of the lattice of cusp forms with integer values, so
  their entries are integers. In Phase 3 they were written in the echelon
  basis, with rational entries.
- **Test data (Phase 4).** Dembélé's Table 3 could not be downloaded (Project
  Euclid refuses automated access, and the copy on williamstein.org did not
  answer), so the user put the paper in the folder `papers/`. The test data
  has the whole table, and the LMFDB data: the newform dimensions at every
  level of norm up to 100 over Q(√5), and the eigenvalues of 31.1-a, 41.2-a
  and 45.1-a at the first 24 primes. (During the download the LMFDB began to
  ask for a reCAPTCHA, so the eigenvalues of the other forms were not
  fetched.) The two sources agree, also at the primes that divide the level.
  The table gives each level only by its norm; each of its 19 columns
  matches exactly one newform of the package, at one of the conjugate levels
  of its norm, and all 427 values at the primes that do not divide the level
  agree. The LMFDB label of the level (3w + 7) is 61.2, not 61.1 as the test
  data said.
- **Speed of the Hecke operators at large primes (Phase 4).** Most of the
  time of T_P goes into the elements of reduced norm ν in the maximal order,
  where P = (ν). The vectors with Tr(nrd(x)/ν) ≤ n number about N(P)^2,
  while only about N(P) have norm ν. Keeping all of them overflowed PARI's
  1 GB stack at N(P) = 401 over Q(√5), so since the review after Phase 5
  PARI's `forqfvec` visits them one at a time: N(P) = 199 takes 3 s (9 s
  before) and N(P) = 401 takes 26 s. The time still grows at least like
  N(P)^2; finding one generator of each of the N(P) + 1 ideals of norm P
  would avoid the large search. Also, Sage's `is_coprime` and `is_integral`
  for ideals cost about 1 ms each. The doctests therefore compared
  eigenvalues at primes of small norm. Phase 8 solved both problems (see
  "Speed (Phase 8)").
- **The weight without a splitting field (Phase 5).** When k_i is even,
  Sym^{k_i−2} ⊗ det^{−(k_i−2)/2} is the space of harmonic polynomials of
  degree (k_i − 2)/2 on the trace zero quaternions, with B^× acting by
  conjugation. So W_k needs no field that splits B: it is defined over the
  Galois closure of F, and Galois descent gives it over the field of
  definition of the weight: Q in parallel weight (rational Hecke matrices),
  and F in non-parallel weight over a quadratic field. Odd weights do need a
  splitting field, and they are left for later.
- **Normalization of T_P in higher weight (Phase 5).** The sum over the
  neighbours uses ρ(ᾱ) = N(nrd α)^{w−2} ρ(α)^{−1}. This gives the usual
  normalization, with |a_P| ≤ 2N(P)^{(w−1)/2}. The central operators use the
  same rule, so a principal ideal a acts as N(a)^{w−2}, and "trivial central
  character" means S_a = N(a)^{w−2}.
- **Checks of the weight (Phase 5).** Over Q (degree 1), with B ramified at
  p, the spaces of weight k agree with Sage's `CuspForms(pN, k)`, new at p:
  the dimension and the characteristic polynomials of T_q, in weights 4 to
  8. Over Q(√5), Dembélé's weight (2, 4) is (4, 2) in the order of
  `F.real_embeddings()` (equivalently, (2, 4) if his ω is read as the real
  number (1 + √5)/2). With this, all 21 eigenvalues of his Tables 1 and 2
  agree, and the dimensions 1, 3 and 74 of his Examples 3.5–3.7 too. The
  old forms in weights 4 and 6 agree with the dimension formula at every
  level tried.
- **U_q at a prime q that divides the level (Phase 6).** T_q is computed
  from the N(q) + 1 neighbours of each class, as at the good primes. When q
  divides N, the matrix of ᾱ is not invertible modulo q, and for each point x
  of P^1 exactly one neighbour sends x to no point. Leaving it out gives U_q,
  a sum of N(q) terms, and T_{q^e} = U_q^e. On a newform the eigenvalue of U_q
  is a(q). Over Q (degree 1) the characteristic polynomial of U_q agrees with
  that of Sage's classical U_p, in five cases of weight 2 to 6.
- **Atkin–Lehner operators (Phase 6).** A point (i, x) is a pair of lattices
  L ⊃ L', with L = I_i and L/L' cyclic of order N. For a divisor Q of N with
  Q and N/Q coprime, W_Q sends it to (L' + QL, L' ∩ QL). Applied twice this
  gives Q·(L, L'), and W_{Q1} W_{Q2} = W_{Q1 Q2}. The operator is divided by
  N(Q)^{(w−2)/2}, so W_Q² = S_Q/N(Q)^{w−2}, which is χ(Q) on the forms with
  central character χ. This is the normalization of the LMFDB and of
  Atkin–Li; Sage's classical `atkin_lehner_operator` is N(Q)^{k/2−1} times
  this one. On a newform with trivial central character, a(q) = −N(q)^{(w−2)/2}
  times the sign at q when q ‖ N, and a(q) = 0 when q² | N; the tests check
  both. On old forms, U_q and W_q need not commute: at the level 2(5w − 3)
  over Q(√5), U_2 has the characteristic polynomial x² + 3x + 4 on the two
  old forms, while W_2² = 1.
- **Comparison with the LMFDB (Phase 6).** The LMFDB web pages ask for a
  reCAPTCHA, so the comparison used the data files from which the LMFDB makes
  its tables of elliptic curves over number fields (the repository
  JohnCremona/ecnf-data on GitHub). By modularity, each curve gives a rational
  newform with trivial central character. At a bad prime, a(P) is 1, −1 or 0
  for split multiplicative, nonsplit multiplicative or additive reduction, and
  the sign is the local root number of the curve. All the curves with
  conductor of norm up to 300 over Q(√5), 100 over Q(√2), Q(√3), Q(√13) and
  Q(√17), 50 over Q(√10) and 30 over Q(√65) were compared: 532 isogeny
  classes at 295 levels. At each level there were as many rational newforms
  as classes, each class agreed with exactly one newform at the primes of
  norm up to 50, and all 991 values of a(P) and all 991 signs at the bad
  primes agreed. The module `tests/lmfdb_curves.py` repeats this comparison.
  The test data has 22 of these curves, and a doctest checks them, also
  against the global root number computed by PARI (the sign of W_N).
- **The primes of disc(B), and the option `new_at` (Phase 7).** At a prime p
  where B ramifies, O_p is the maximal order of a division algebra, so a right
  ideal I has a single p-neighbour, I𝔓, where 𝔓² = pO. So T_p is a sum of one
  term (a permutation matrix in weight 2), T_p² = N(p)^{w−2} S_p and T_{p^e} =
  T_p^e. On the cusp forms its eigenvalue is a(p) of the newform of level DN.
  Since a(p) = −N(p)^{(w−2)/2} w_p when p ‖ N, the Atkin–Lehner operator at p
  is W_p = −T_p/N(p)^{(w−2)/2}; this holds on all the D-new forms, also with a
  nontrivial central character. `HilbertCuspForms(F, N, k, new_at=D)` gives
  S_k(N)^{D-new}, for D a product of distinct primes p ‖ N whose number has
  the parity of [F:Q], from B ramified at D and the level N/D. Its old forms
  come only from the levels M with D | M | N, and the new dimension formula
  runs over these levels. Checks: over Q (degree 1), all 268 spaces with N ≤
  100 in weights 2 and 4, for every odd set D of primes p ‖ N, agree with
  Sage's modular symbols (dimensions, T_q, U_q, W_q, the dimensions of the
  newforms and of the p-new parts). In even degree, the spaces new at two or
  more primes agree with the new parts of the whole spaces, computed without
  ramified primes: 141 spaces over Q(√5) in weights 2, 4 and (2, 4) with
  levels of norm up to 250, 38 over Q(√10) (weight 2 up to norm 60, weight 4
  up to norm 20), 27 over Q(√65) (weight 2 up to norm 40) and 29 over Q(√2)
  (weight 2 up to norm 100, weight 4 up to norm 50). They have the same
  characteristic polynomials of T_q, U_q and W_q, also over Q(√10) and
  Q(√65), where some forms have a nontrivial central character.
- **Comparison with the LMFDB over cubic fields (Phase 7).** Elliptic curves
  over totally real cubic fields are modular (Derickx–Najman–Siksek, 2020). A
  newform of level N is new at every prime of N, so the newform of a curve
  lies in the space new at an odd number of the primes p ‖ N; the comparison
  uses as many of them as possible, since each makes the space smaller. The
  curves whose conductor has no such prime are skipped. The LMFDB polynomials
  of the nine totally real cubic fields of discriminant less than 400 were
  found with PARI's `polredabs`, one field for each discriminant. With
  conductors of norm up to 300 over 3.3.49.1, 3.3.81.1, 3.3.148.1, 3.3.169.1
  and 3.3.229.1, and up to 100 over 3.3.257.1, 3.3.316.1, 3.3.321.1 and
  3.3.361.1, 1212 isogeny classes at 534 levels were compared (140 more, at
  57 levels, were skipped). At each level there were as many rational
  newforms as classes, each class agreed with exactly one newform, and
  different classes with different newforms, except at 3.3.81.1-216.1
  below; all 2263 values a(P) and 2263 signs at the bad primes agreed. (The
  first five fields ran with an earlier version of the comparison; a
  separate check showed that the classes at each of their levels have
  different a(P) at the primes of norm at most 50.)
  At the level 216.1 = (6) over 3.3.81.1, the data files list the same
  isogeny class twice (as a and b: the curves a2 = b2 and a3 = b3 have the
  same coefficients, and a1 and b1 have the same a(P)), while the package
  finds two rational newforms. The second is the quadratic twist of a1 by
  −w² + w, which has conductor (6), split multiplicative reduction at (2), and
  the a(P) of this newform at all good primes of norm up to 400; so the files
  miss this curve. Since then the comparison also checks that different
  classes agree with different newforms, and it uses more primes when two
  newforms agree at the first ones. Run again in this way, 3.3.81.1 gives
  only one problem: the newform of 216.1-a1 also agrees with 216.1-b1.

- **Speed (Phase 8).** Phase 8 uses only Python and PARI (Decision 4). The
  results of the benchmarks (Hecke matrices, class numbers, ζ_F(−1)) are the
  same as before Phase 8. The main changes:
  - *Neighbours at large primes.* A neighbour of I_i at P is cut out by a
    line ℓ in (Z_F/P)^2: the elements y of I_i I_j^{-1} whose matrix mod P
    has its image in ℓ form a lattice M_ℓ of index N(P)^2, and the wanted α
    are its vectors with Tr(nrd(y)/(νη)) = n, the smallest value that a
    nonzero vector can have. PARI's `qfminim` finds them in a lattice of
    rank 4n with no search through N(P)^2 vectors. This is the algorithm
    `'lines'` of `hecke_data(P)`, and the old search is `'vectors'`.
    `'lines'` needs P ∤ disc(B) and the norms of the representatives prime
    to P. Over Q(√5), T_P at N(P) = 199 and 401 took 26 s together and now
    takes under 1 s; the neighbours at N(P) = 10009 take 6 s, and at N(P) =
    100019 they take 62 s.
  - *The choice of the algorithm.* At small primes `'vectors'` is faster.
    `hecke_data(P)` estimates the work of both: the number of vectors that
    `'vectors'` goes through, from the volume of the ellipsoid, and 100 times
    the expected number of searches of `'lines'`. On 111 primes over 7 orders
    of degree 2 and 3, the choice was wrong 12 times, losing at most 36 ms
    each; all 111 took 6.5 s, against 6.3 s with the best choice at each
    prime, 18.9 s with `'vectors'` only and 10.7 s with `'lines'` only.
  - *The class search.* A new neighbour is compared with the classes found so
    far by the theta series of the left orders, before the slow equivalence
    test. Three terms of the theta series were too few for orders of large
    level. Now the number of terms m is the least one for which the ball of
    radius m holds about 64 lattice vectors. Over Q(√5) at level norm 1891,
    this splits the 36 classes into 15 groups instead of 3, and the class
    search is about 3 times faster.
  - *ζ_F(−1).* The totally positive ν with Tr(ν) = m satisfy Tr(ν^2) < m^2,
    so in the plane Tr(ν) = m they lie in a ball of radius m·√(1 − 1/n)
    around m/n. PARI's `qfcvp` lists the lattice points of each such ball.
    For the sextic field of discriminant 300125, this takes about 4 s instead
    of 80 s.
  - *Smaller costs.* The narrow class and the totally positive generator of
    an ideal are kept after the first use (each took a few ms). The matrix
    mod N of a quaternion is a linear function of its coordinates, so it is
    computed with one matrix product per class. When Z_F/p^e is cyclic, the
    points of P^1 are pairs of integers mod p^e, and the matrices act on them
    by integer arithmetic. The PARI functions are compiled once.
  - *Saving to a file.* `save_ideal_classes(O, filename)` writes the classes
    of right ideals and their neighbours at each prime known so far, and
    `load_ideal_classes(filename)` reads them in another session. The file
    is in the JSON format (gzip if the name ends in `.gz`) and holds only
    numbers and strings, so loading it cannot run code, unlike a pickle.
    Loading checks that the order is the same and that the masses of the
    classes add up to Eichler's formula. Pickling the Sage objects with their
    caches was not chosen, because of the PARI objects inside them.
  - *Timings.* CPU time of seven benchmarks, each in a new process, with the
    code of Phase 7 (commit 0a4fd10) and of Phase 8 run in turn, twice; the
    mean of the two runs. The outputs are identical. The machine had other
    work running, so the times vary by about 20%.

    | benchmark | Phase 7 | Phase 8 |
    |---|---|---|
    | Q(√5): 4 levels (norms 124, 400, 199, 961), T_P and W_P up to norm 60, newforms | 6.6 s | 4.2 s |
    | Q(√5): T_P at N(P) = 199 and 401, level (5w − 3) | 26.5 s | 0.8 s |
    | Q(√5): orbits on P^1 at (81) and at 3(5w − 3)P_41 | 0.9 s | 1.0 s |
    | Q(√5): classes of the Eichler order of level norm 1891 | 10.6 s | 3.2 s |
    | 3.3.148.1: the LMFDB curves of conductor norm up to 40 | 13.0 s | 6.1 s |
    | Q(√10): weight (4, 4), level (3), Hecke polynomials | 5.5 s | 5.5 s |
    | ζ_F(−1) of the sextic field of discriminant 300125 | 80 s | 4.4 s |

- **The algebra and its group (Phase 9).** For the method of Shimura curves,
  B is split at the first real place of `F.real_embeddings()` and ramified
  at the others and at the primes of D, with ω(D) ≡ n − 1 (mod 2);
  `indefinite_quaternion_algebra(F, primes)` finds such a B with PARI, as for
  the definite algebras. The group is Γ = O^1/{±1} for a maximal order O. Its
  coarea comes exactly from ζ_F(−1): in units of 2π it is 13/3, 7/2 and 14/3
  over the cubic fields of discriminant 1101, 1369 and 961 of Greenberg–Voight,
  1/42 over 3.3.49.1 (the (2, 3, 7) triangle group) and 1/3 over Q with
  D = 6. When F has narrow class number 1, Γ is the group O^×_+/Z_F^× of
  Greenberg–Voight; otherwise it can be smaller (see the field of
  discriminant 2057 below, and Phase 10).
- **The fundamental domain (Phase 9).** Voight's algorithm (J. Théor. Nombres
  Bordeaux 21 (2009)): the exterior domain of more and more elements, until
  its area is the coarea. The elements come from short-vector searches in
  O ≅ Z^{4n} for Voight's absolute reduced norm centered at a point z. The
  search for the γ with d(z, γi) ≤ ρ puts the weight λ = cosh ρ on the
  ramified places. This λ gives the ellipsoid of smallest volume, and the
  number of lattice points in it grows like cosh²ρ instead of cosh^{2n}ρ for
  λ = 1. The weight matters most for the vertices far from the center, and
  more as the degree grows. The geometry is in floating point, but the
  results are checked exactly: the area must equal the coarea, and each
  relation must hold in O. The signatures agree with Greenberg–Voight:
  (1; 2², 3⁵) over 1101, (1; 2³, 3³) over 1369 and (2; 2⁴, 3) over 961.
- **Homology and the Hecke operators (Phase 9).** The forms are computed in
  H_1(Γ_0(N), Q) = H_1(Γ, Q[X]), X = P^1(Z_F/N) (Shapiro's lemma), so the
  fundamental domain is computed once per field and the level enters only
  through the action of O on X. The symbols (x, g_i) span the chains, the
  relations of Γ give the relations (x, r) = 0, sparse elimination gives a
  basis, and the homology is the kernel of the boundary. Greenberg–Voight's
  formula (3.4) for T_p is written for the group Γ_0(N), with
  representatives α_a in the Eichler order. Here they lie in the maximal
  order, so they also act on the coefficients:
  T_p(x, γ) = Σ_a (α_a^ι x, δ_a(γ)), where γα_a = α_{γa}δ_a(γ) and α^ι is
  the adjugate. With this formula the matrices agree with Sage's modular
  symbols over Q. The operators at the primes of DN are found in the same
  way:
  - at q | N, U_q is the same sum without the one term in which α_a^ι x is
    not a point of X; over Q its matrices are [[1, j], [0, q]];
  - at Q = q^e ‖ N, W_Q keeps, for each x, the term of the element α of
    reduced norm π^e whose image mod Q is the image of x; over Q this is
    z ↦ −1/(Qz). (Greenberg–Voight's (3.7) conjugates by an element that
    normalizes Γ_0(N); with the level in the coefficients, it does not
    normalize Γ.);
  - at p | D, U_p is conjugation by an element ϖ of reduced norm π, which
    normalizes O, and W_p = −U_p;
  - complex conjugation W_∞ is conjugation by a unit of O whose reduced norm
    is negative at the split place. The forms are its +1 part.
  T_n for composite n comes from the usual recursion (U_q^e at q | N).
- **Elements of a given norm (Phase 9).** T_p needs N(p) + 1 elements of
  reduced norm π, one for each right ideal of norm p, and W_Q needs elements
  of norm π^e. Two choices make them easy to find:
  - The generator π of p is multiplied by the square of a unit, so that the
    search region is smallest. For example, over 1101 the generator
    8w² + 15w − 31 has the values 0.04, 6.87 and 67.09 at the three real
    places; the code uses one with the values 108.94, 0.86 and 0.20. The
    size of the region, about π_1(π_2 + ⋯ + π_n)^{n−1}, does not change
    when π_1 is divided by t^{n−1} and the other values are multiplied by
    t. In a first version the search drifted along this direction: over
    3.3.321.1, a generator of a prime of norm 3 got coefficients of about
    10^51, and the search for elements overflowed. Now a small penalty keeps
    the logarithms of the values close to their mean (log N(p))/n, where the
    size of the region is also smallest. The choice of π does not change
    the Hecke matrices.
  - The search runs in a right ideal of reduced norm p^e, of index N(p)^{2e}
    in O, given by a matrix unit of O/p^e O ≅ M_2(Z_F/p^e). So the number of
    lattice points to look at does not grow with N(p). At the level (3) over
    3.3.49.1, a prime of norm 97 took 13 s before and 0.4 s after; all the
    primes of norm at most 100 took 5.7 s instead of 115 s.
- **The field of discriminant 2057 (Phase 9).** The plan named this example
  of Voight (ANTS IX). This field has narrow class number 2: the unit
  −w² + 2w + 12 is totally positive but not a square. So Γ = O^1/{±1} is a
  subgroup of index 2 of Voight's group O^×_+/Z_F^×. Its signature is
  (2; 2⁶, 3⁴) and its coarea 23/3, twice Voight's 23/6 for (1; 2⁵, 3²): each
  point of order 3 gives two points, and so do three of the five points of
  order 2. The forms over such a field come from one Shimura curve for each
  narrow class (Voight, ANTS IX), which Phase 9 did not do. So in Phase 9
  `HilbertCuspForms` raised an error when such a field needed a Shimura
  curve, and the test of the plan checked only the group. Phase 10 computes
  these forms (see "The pieces of the Shimura curve (Phase 10)").
- **Comparison with the LMFDB over cubic fields, again (Phase 9).** Seven
  of the nine cubic fields of Phase 7 have narrow class number 1: 3.3.49.1,
  3.3.81.1, 3.3.148.1 and 3.3.169.1 (conductors of norm up to 300), and
  3.3.316.1, 3.3.321.1 and 3.3.361.1 (up to 100). Over them the comparison
  was done again on 26 December 2026, with all the forms of each level, from
  Shimura curves. No level was skipped: 966 isogeny classes at 473 levels,
  among them the 84 classes at 40 levels that Phase 7 had to skip (curves
  with additive reduction at every bad prime). Each class agreed with
  exactly one rational newform, and all 1719 values a(P) and 1719 signs at
  the bad primes agreed; the only problem was again the class listed twice
  at 3.3.81.1-216.1. The seven runs took about 40 minutes, against about
  1 hour 50 minutes for the same fields in Phase 7. These runs found the
  drift of the generator described above, over 3.3.321.1; the runs over
  3.3.321.1 and 3.3.361.1 were repeated after the fix.
- **Checks of the Shimura curves (Phase 9).**
  - Over Q (degree 1), against Sage's modular symbols, the forms that are new
    at the primes of D: D = 6 with N = 1, 5, 7, 11, 13, 25, 35, 49; D = 10
    with N = 1, 7, 9, 21, 27, 49; D = 14 with N = 1, 5, 9, 15, 25, 27. The
    dimensions, T_p at the good primes, U_p at every prime of DN, and W_Q
    (also for Q = 9, 25, 27 and 49) all agree; the operators commute with
    W_∞, and W_Q² = 1.
  - The tables of Greenberg–Voight: all 12 eigenvalues of Table 7.2 (1101),
    the 9 of Table 7.3 (1369) and the 6 characteristic polynomials of
    Table 7.4 (961). Each prime of Table 7.2 takes under 0.5 s.
  - Over 1101, against the definite method: at a prime level P, S_2(P) is
    its P-new part (from the definite algebra ramified at P) plus two copies
    of S_2(1). The characteristic polynomials agree at 6 primes P of norms 2,
    3, 3, 4, 19 and 23; at norm 23 the Shimura curve took 0.3 s and the
    definite method 3 s.
  - Over Q(√5), a field of even degree, with one prime in `new_at` (so B is
    ramified at that prime and at one real place): at the levels 2(5w − 3),
    3(5w − 3) and 2(3w + 7), of norms 124, 279 and 244, the forms new at 2
    or 3 agree with the new subspace of the whole space from the definite
    method (dimensions 1, 3 and 2, T_P up to norm 30, and W_q).
- **The pieces of the Shimura curve (Phase 10).** When F has narrow class
  number h^+ > 1, the Shimura curve X_0^D(N) has one piece Γ(1)_b\H for each
  narrow ideal class [b] (Voight, ANTS IX). The code takes b = (1) for the
  trivial class, and otherwise a prime b of smallest norm whose rational
  prime divides neither N(N) nor N(D). Then the right ideal J_b of reduced
  norm b and its left order O_b agree with O at the primes of N and D, so
  the local splitting of O at N serves every piece. Each piece uses the
  group O_b^1/{±1}, with its own fundamental domain, and keeps the part of
  its homology that is fixed by conjugation by the elements of O_b whose
  reduced norm is a totally positive unit. With rational coefficients this
  is the homology of Γ(1)_b = O_{b,+}^×/Z_F^×, which contains O_b^1/{±1}
  with index h^+/h. Example: over the cubic field of discriminant 2057
  (h = 1, h^+ = 2), each of the two groups O_b^1/{±1} has genus 2 (homology
  of dimension 4), and the fixed part has dimension 2, as for Voight's group
  of signature (1; 2⁵, 3²).
- **Operators between the pieces (Phase 10).** T_p sends the piece of [b]
  to the piece of [b'] = [bp]. Its representatives are elements λ_a of
  J_b J_{b'}^{-1} whose reduced norm is one totally positive generator t of
  b p b'^{-1}, one for each point a of P^1(Z_F/p). A search in this lattice
  finds one of them, and the others come from it by the generators of the
  group of the first piece. A symbol (x, γ) goes to Σ_a (λ_a^ι x, δ_a(γ)),
  with δ_a(γ) = λ̄_{γa} γ λ_a / t in the group of the second piece: the
  transfer of Phase 9, now from one piece to another. U_p, W_Q, W_∞ and
  the operator S_a of an ideal a, which sends [b] to [a²b], need a single
  element. Over 2057 the prime (w + 2) of norm 3 has no totally positive
  generator, so T_(w+2) swaps the two pieces.
- **Central characters (Phase 10).** As in the definite method, the whole
  homology gives the forms with all central characters, and the forms with
  trivial central character are the ones that every S_a fixes; this matters
  only when the class number h is not 1. The Hecke recursion is
  T_{p^{e+1}} = T_p T_{p^e} − N(p) S_p T_{p^{e−1}}. Example: over Q(√10)
  (h = h^+ = 2) at the level P_2 P_3, the forms that are new at P_3 have
  dimension 4, and 2 of them have trivial central character.
- **W_∞ and the split place (Phase 10).** Our algebra is split at the first
  real place. Over 2057 no unit has the signs (−, +, +), so W_∞ swaps the
  two pieces; in Voight's algebra, which is split at the third place, it
  keeps each piece. The +1 part has dimension 2 in both cases.
- **The published tables (Phase 10).** Voight's Table 1 (2057, level 1)
  gives the prime of norm 9 as 2w + 7, which has norm 123; the only prime of
  norm 9 is (w² − 2w − 7), and with it all 14 rows agree with the package.
  In Example 9.4 of Dembélé–Voight (257, level (w)² of norm 9) all the
  primes of norm 7 to 61 agree. At the prime (w) of norm 3, which divides
  the level, the table gives −1 for both forms: this is the Atkin–Lehner
  sign, and the eigenvalue of U_(w) is 0, since the elliptic curves E_f and
  E_g of the paper have additive reduction (type I_4^*) at (w).
- **Checks of the pieces (Phase 10).**
  - In even degree, against the definite method, with one prime p in
    `new_at` (so the algebra is ramified at p and at one real place): the
    dimensions with all central characters and with trivial central
    character, and T_n at the primes and prime powers of norm up to 49
    (P² and P³ included, where S_P enters the recursion). Q(√3) (h = 1,
    h^+ = 2) at 5 levels; Q(√10) (h = h^+ = 2) at 7 levels, for example
    18 forms, 4 of them with trivial central character, at the level
    P_3 P_5 new at P_5; Q(√65) (h = h^+ = 2) at 4 levels, with 10 forms at
    (5, w + 2) (newforms of dimension 2, 2 and 6; 4 forms with trivial
    central character), as Voight found; Q(√34) (h = 2, h^+ = 4, so four
    pieces) at 3 levels, for example 8 forms, 4 with trivial central
    character, at the prime level P_3 above 3. Everything agrees.
  - The LMFDB curves over the two cubic fields of narrow class number 2,
    3.3.229.1 (conductors of norm up to 300; the file has none above 256)
    and 3.3.257.1 (up to 100): 386 isogeny classes at 118 levels, with no
    level skipped (among them the 56 classes at 17 levels that Phase 7
    skipped). Each class agreed with exactly one rational newform, and all
    716 values a(P) and 716 signs at the bad primes agreed. The run over
    3.3.229.1 took about 44 minutes. So the nine cubic fields of Phase 7
    have now been compared with all the forms of each level: 1352 isogeny
    classes at 591 levels.
  - Over Q with D = 6 at level 25, the general operators between pieces
    give the same T_7, U_5 and W_25 as the code of Phase 9, and all the
    doctests of Phase 9 give the same results.
- **Weight on Shimura curves (Phase 11).** The representation W_k of Phase
  5 serves an indefinite algebra unchanged: Sym^{k_i−2} is the space of
  harmonic polynomials of degree (k_i − 2)/2 on the trace zero quaternions,
  with γ acting by P ↦ P(γ x γ̄), and the Laplacian of the reduced norm
  needs no definite form. A symbol becomes (x ⊗ v, γ) with v in W_k, the
  rule for a product is (x ⊗ v, γδ) = (x ⊗ v, δ) + (δx ⊗ δ·v, γ), with
  δ·v = vρ(δ̄), and the boundary is ∂(x ⊗ v, g) = [gx ⊗ vρ(ḡ)] − [x ⊗ v].
  T_p sends (x ⊗ v, γ) to Σ_a (λ̄_a x ⊗ vρ(λ_a), δ_a(γ)), and the
  operators made from one element λ (U_p at p | D, W_∞, S_a and the
  conjugations of Phase 10) send it to (λ̄x ⊗ vρ(λ), λ^{-1}γλ). Example:
  over Q with D = 6 at level 1, the group has signature (0; 2, 2, 3, 3),
  the homology in weight 4 has dimension 2, and its +1 part is the newform
  of level 6 and weight 4, q − 2q² − 3q³ + 4q⁴ + 6q⁵ + ⋯.
- **Scalings (Phase 11).** As in the definite method of Phase 6, W_Q is
  divided by N(Q)^{(w−2)/2}, so W_Q² = 1 on the forms with trivial central
  character; at p | D, W_p = −U_p/N(p)^{(w−2)/2}; S_a acts as N(a)^{w−2}
  when a is principal. For an ideal a that is not principal, the code uses
  an ideal b of the same class whose element it knows, and S_a =
  (N(a)/N(b))^{w−2} S_b. With these choices Sage's Atkin–Lehner operators
  over Q are q^{e(k−2)/2} times ours, and all the eigenvalues satisfy
  |a(P)| ≤ 2N(P)^{(w−1)/2}.
- **Speed in higher weight (Phase 11).** In weight 2 the bases are
  saturated and reduced with LLL, so the Hecke matrices are integral. In
  higher weight the rational matrices are larger and have large entries,
  and the saturation took 53 of the 68 seconds of the homology and three
  T_p over Q with D = 14, N = 25 in weight 6 (dimension 148). So in higher
  weight the bases are reduced echelon forms, the coordinates of an image
  are read off at the pivots (the code checks that the image lies in the
  space), and the maps are dense FLINT matrices when they have at most
  4·10⁶ entries (Sage's sparse rational matrices were the next cost). The
  same computation now takes 4.4 seconds. The conjugations by the elements
  λ_ε of Phase 10 and W_∞ are involutions on the homology, and the
  conjugations commute there; so in higher weight their fixed parts are
  the row spaces of V(X + 1), for their matrices X (with a check that
  X² = 1), instead of kernels of X − 1. Over Q(√34) in weight (4, 4), on
  a piece whose homology has dimension 276, the matrix of the conjugation
  by the unit ε = 35 + 6√34 has entries of up to 382 bits; there the row
  space takes 0.7 seconds of CPU time and the kernel 9 (reducing the basis
  with LLL first did not make the kernel faster). With all these changes,
  each of the four pieces of that space (level of norm 3 on the Shimura
  curve, that is, level of norm 6 with the prime of norm 2 in `new_at`)
  takes about 4 seconds for its homology and 3 to 4 for its fixed part,
  and the whole +1 part, of dimension 272, about 12 seconds.
- **A domain with a tiny missing piece (found in Phase 11).** The search
  for the Dirichlet domain stopped as soon as the area of the exterior
  domain matched the coarea up to 10⁻⁷. Over Q(√10), for the algebra
  ramified at the prime (3, √10 + 2), the curve of the ideal (5, √10) (the
  second curve at the level (2, √10)) got a domain whose area was right up
  to 4·10⁻⁹, but one small piece near two vertices was not cut off: four
  sides were off by 1.6·10⁻⁵ from their partners, and the side pairing
  failed. Now the search also requires every side to be paired (the ends of
  a side go to the ends of its partner up to 10⁻⁶); otherwise it goes on
  cutting, and here it finds the signature (0; 2⁶, 3²) of the curve of the
  ideal (2, √10), which is in the same class. A wrong domain could not give
  wrong results before either: the side pairing, the angle sums and the
  relations (exactly, in the order) are all checked, so it raised an error.
- **Checks of Phase 11.** All of them agree.
  - Over Q, against Sage's modular symbols, D = 6, 10 and 14 in weights 4
    and 6 at the levels N = 1, 5, 7, 9, 11, 25 and 35 (D = 6) or 21, when
    prime to D (32 spaces, up to dimension 74): the dimensions (the
    homology has twice the dimension of the +1 part), T_p and U_p for
    p < 30, W_q, W_q² = 1, the commutation of the T_p with each other and
    with W_∞, and the Ramanujan bound, checked exactly with real algebraic
    numbers.
  - Over Q(√5), with one prime in `new_at`, against the new subspace of the
    whole space from the definite method, at 8 levels of norm up to 44, in
    weights (4, 4), (2, 4), (4, 2) and (6, 6) (30 spaces, up to dimension
    7): the dimensions, T_P up to norm 32 and W_q.
  - Over the cubic field 3.3.49.1, weight (4, 4, 4) at the primes of norm
    7, 8 and 13: the new subspace of the whole space from the Shimura curve
    against the definite method with `new_at=P` (dimensions 1, 2 and 3;
    T_P up to norm 30 and W_P).
  - Riemann–Roch at level 1 in weight (k, 2, 2), with k at the split
    place: over 3.3.49.1, signature (0; 2, 3, 7), the dimensions are 0, 0
    and 1 for k = 4, 6 and 12 (the first form has weight (12, 2, 2)); over
    3.3.1101.1, signature (1; 2², 3⁵), they are 1, 7 and 12 for k = 2, 4
    and 6; over 3.3.2057.1 (h^+ = 2), each group O_b^1/{±1} has signature
    (2; 2⁶, 3⁴) and homology of dimensions 4, 26 and 38 = 2 · Riemann–Roch
    in weights 2, 4 and 6, and the parts fixed by the conjugations have
    dimensions 2, 14 and 18 on each piece: the values of Voight's
    signature (1; 2⁵, 3²), which rule out the other signature of the same
    coarea and genus, (1; 2, 3⁵) (12 and 22).
  - Over real quadratic fields with h^+ > 1, with one prime in `new_at`,
    against the definite method, with all central characters and with
    trivial central character, in weights (4, 4), (2, 4) and (4, 2): the
    dimensions, T_P up to norm 30 and W_q. Over Q(√3) (h = 1, h^+ = 2),
    at the levels of norm 6 and 22 (30 spaces, up to dimension 20); over
    Q(√10) (h = h^+ = 2), at the levels of norm 6, 9, 10 and 15, with each
    prime of norm 2 or 3 in `new_at` (54 spaces, up to dimension 120);
    over Q(√34) (h = 2, h^+ = 4), at the primes of norm 2 and 3 as levels,
    so that the Shimura curves have level (1), in weights (4, 4), (2, 4)
    and (4, 2) at the prime of norm 2 and (2, 4) and (4, 2) at the prime
    of norm 3 (10 spaces, up to dimension 64). The levels with two primes
    were left out over Q(√34): in weight (4, 4) the space at the level of
    norm 6 already has dimension 272.

## What the research found

- **Compute on a quaternion algebra, not with q-expansions.** By
  Jacquet–Langlands, the Hilbert cusp forms S_k(N) have the same Hecke
  eigenvalues as certain functions on a quaternion algebra B over F. If B is
  totally definite, everything is finite: a finite set of points, small finite
  groups, and integer matrices. Dembélé, Dembélé–Donnelly and Dembélé–Voight use
  this method. Magma's `HilbertCuspForms`, which produced the LMFDB tables, uses
  it in even degree.
- **Even degree** n = [F:Q], for example Q(√5): there is a totally definite B
  with no ramified primes, and it gives *all* of S_k(N).
- **Odd degree**, for example cubic fields: no such B exists. A definite B
  ramified at a prime p ‖ N gives only the p-new part. The full space needs the
  Shimura-curve method (group cohomology, fundamental domains), which is much
  harder.
- **Only cusp forms.** Jacquet–Langlands matches only cusp forms, so the main
  object is `HilbertCuspForms`, as in Magma.
- **What Sage lacks.** Over a number field, Sage 10.10 has quaternion algebras
  but no maximal orders, no ideals, no ideal classes and no local splittings.
  This is the largest part of the work.

## How the computation works: one example

Take F = Q(√5), w = (1+√5)/2, and the level N = (5w − 3), a prime of norm 31.

1. **B** is the quaternion algebra over F ramified only at the two real places.
2. **O** is a maximal order of B (the icosian ring). Its unit group modulo
   Z_F^× is A_5, of order 60. O has only one class of right ideals.
3. **The level** enters through P^1(Z_F/N) = P^1(F_31), which has 32 points.
   O acts on it through O/NO ≅ M_2(F_31), and the 32 points fall into 2
   orbits, of sizes 12 and 20.
4. **The space** is the functions on these 2 orbits, so it has dimension 2. One
   function comes from the reduced norm (the "Eisenstein" part) and the rest
   are cusp forms, so dim S_2(N) = 2 − 1 = 1.
5. **T_(2)** is a 2×2 matrix that counts where the 5 = N(2)+1 neighbours of
   each point land. Dembélé (2005) gets [[2,3],[5,0]]. Its eigenvalues are
   5 = N(2)+1 (the Eisenstein part) and −3. The −3 is exactly a_(2) of the
   LMFDB newform 2.2.5.1-31.2-a.

In weight k ≠ (2,…,2), the functions take values in a finite-dimensional
representation W_k instead of numbers. Steps 1–2 and the neighbour data for
each prime are slow, but they are done **once per field** and reused for every
level and weight, and they can be saved to a file (`save_ideal_classes`). A
new level needs only steps 3–5, which are mostly linear algebra.

## Compared with Sage and Magma

| Sage (classical) | Magma | This package |
|---|---|---|
| `CuspForms(11, 2)` | `HilbertCuspForms(F, N, k)` | `HilbertCuspForms(F, N, k)` |
| `BrandtModule(p)` | internal | `QuaternionicModularForms(B, N, k)` |
| `S.hecke_matrix(p)` | `HeckeOperator(S, P)` | `S.hecke_matrix(P)` |
| `S.new_subspace()` | `NewSubspace(S)` | `S.new_subspace()` |
| `S.newforms()` | `NewformDecomposition(S)` | `S.newforms()` |
| `f[p]` | `HeckeEigenvalue(f, P)` | `f.hecke_eigenvalue(P)` |

## The classes

There are five layers, and each layer uses only the layers before it.

### Layer 1: the field

**`TotallyRealFieldData(F)`** represents the field F together with the
arithmetic of Z_F that everything else needs. *Done in Phase 1*, in
`hilbert_modular_forms/field.py`.
- `real_places()`, `signs(x)`, `is_totally_positive(x)`: exact signs at the
  real places, in the order of `F.real_embeddings()`.
- `class_group()`, `class_number()`, `narrow_class_group()`,
  `narrow_class_number()`
- `narrow_class_log(I)`: the class of I in Cl^+(F), as exponents (PARI's
  `bnrisprincipal`).
- `units()`, `totally_positive_units_mod_squares()`: representatives of
  U^+/U^2. For Q(√5) this is just 1.
- `totally_positive_generator(I)`: a totally positive generator of I, or
  `None`.
- `narrow_class_primes(avoid)`: a few primes, prime to `avoid`, whose classes
  generate Cl^+(F).
- `zeta_minus_one()`: ζ_F(−1) by Siegel's exact formula (the Hilbert
  Eisenstein series of weight 2 restricted to the diagonal). Q(√5) gives
  1/30 and Q(√2) gives 1/12.
- `eichler_mass(D, N)`: Eichler's mass formula (Kirschmer–Voight, (5.1) and
  (5.2)). For Q(√5) with D = N = 1 it gives 1/60.

### Layer 2: quaternion arithmetic over Z_F (the part Sage lacks)

*Done in Phase 2*, in `quaternion.py`, `splitting.py`, `unit_group.py` and
`ideal_classes.py`. Where the code differs from the first plan, this section
says so.

The function **`definite_quaternion_algebra(F, primes=[])`** returns the algebra
ramified at all real places and at the given primes. It uses Sage's own
`QuaternionAlgebra`. It first tries small a and b (for example (−1, −1) over
Q(√5), but (−1, −3) over Q(√17)). If none fits, PARI builds the algebra from
its Hasse invariants. This happens when a ramified prime is inert over Q, as
(2) and (3) over Q(√5): rational a and b can never ramify there.

The function **`maximal_order(B)`** (new) returns a maximal order of B. PARI's
`alginit` computes it, and the code converts it to Sage's coordinates, with
PARI's random seed fixed so that the same order comes back every time.

**`QuaternionOrderNF`** represents an order O of B: a subring containing Z_F
that is a lattice of full rank. It is stored by a Z-basis of rank 4n, in
Hermite normal form, so two lattices are equal exactly when their matrices
are.
- `discriminant()`, `is_maximal()`
- `maximal_order()`: a maximal order that contains O. *Changed:* instead of
  the radical–idealizer method, it takes the right order of M·O, where M is
  PARI's maximal order; this right order is maximal and contains O.
- `unit_group()`, `local_splitting(N)`, `right_ideal(gens)`,
  `left_ideal(gens)`, `unit_ideal()`, `right_ideal_classes(avoid)`
- `eichler_order(N)`: the Eichler suborder of level N, used only for checks.
- `eichler_level()` (new): the level of a maximal order or of an order made
  by `eichler_order`. The class search needs it for the mass formula.
- `theta_series(m)`: the theta series Σ q^{Tr nrd(α)} up to q^m. It is a
  quick way to show that two orders are not conjugate.

*Example:* the icosian ring has discriminant (1) and 60 units modulo Z_F^×.

**`QuaternionIdealNF`** represents a fractional ideal I of B (right, left or
two-sided). It is also stored as a Z-lattice of rank 4n.
- `norm()`: the reduced norm nrd(I), an ideal of Z_F.
- `left_order()`, `right_order()`, `conjugate()`, `inverse()`, and products
  `I*J`.
- `short_vectors(bound, ν)`: short vectors of the form
  x ↦ Tr_{F/Q}(nrd(x)/ν), found with PARI's `qfminim`.
- `is_equivalent(J)`: an α with J = αI, or `None` (Kirschmer–Voight,
  Algorithm 6.3).
- `neighbours(p)`: the N(p)+1 ideals J ⊂ I with nrd(J) = p·nrd(I). If α ∈ I
  generates I at p and e_st are the matrix units mod p of O = O_R(I), the
  neighbour for the point (v_1 : v_2) is α(v_1 e_11 + v_2 e_21)O + Ip.
  (The first idea, I·J with J a neighbour of O, is wrong: the left order of J
  is not O_R(I).)

*Example:* over Q(√5), O has 5 neighbours at p = (2), and all of them are
principal.

**`LocalSplitting`** represents an explicit isomorphism
O ⊗ Z_F/N ≅ M_2(Z_F/N).
- `__call__(x)`: the 2×2 matrix of x ∈ O (or of x/d with d an integer prime
  to N). Its entries are the residues that `N.reduce()` gives, as in Sage's
  `P1NFList`; so 1 can show as 12w, since 12w ≡ 1 mod (5w − 3). (Since
  Phase 3 they are computed with a Hermite form of N that is made only once,
  which is much faster than `N.reduce()`.)
- `matrix_units()`, `lift(M)`, `level()`, `order()`
- It is built one prime at a time: take an element whose characteristic
  polynomial has two different roots mod p, which gives an idempotent of
  rank 1; lift it to p^e with Newton's iteration ε ↦ 3ε² − 2ε³; complete it
  to matrix units; then combine the primes with the Chinese remainder
  theorem.

**`QuaternionUnitGroup`** represents the finite group O^×/Z_F^× of a totally
definite order. Its elements are found by a short-vector search in O: one
search for each totally positive unit η modulo squares, for the elements of
reduced norm η.
- `order()`, `list()`, `gens()`, `index(u)`, `permutation(u)`
- `as_permutation_group()`: lets GAP name the group, for example "A5".

**`RightIdealClasses`** represents the class set Cl(O): the finitely many
classes of right O-ideals. It keeps representatives I_1, …, I_h, their left
orders O_i, and the groups Γ_i = O_i^×/Z_F^×. The norms of the representatives
use only primes from `narrow_class_primes`, so one set works for every level
prime to them. It is computed once per field and shared by all spaces.
- `representatives()`, `cardinality()`, `left_orders()`, `unit_groups()`
- `mass()`: the sum of 1/#Γ_i. The search for classes stops when this equals
  `eichler_mass`.
- `find(J)`: the i and α with J = α·I_i. It compares the narrow class of the
  norm and the theta series of the left order first, and calls
  `is_equivalent` only when needed.
- `primes()`: the primes used for the neighbours: the smallest prime prime to
  `avoid` and to the discriminant, and `narrow_class_primes(avoid)`.
- `hecke_data(p)`: for each pair (i, j), the quaternions u ∈ I_i I_j^{-1} whose
  reduced norm generates p·nrd(I_i)/nrd(I_j), up to units. This is all T_p
  needs, for every level and weight, and it is saved after the first use.
  *Done in Phase 3*, with `brandt_matrix(p)`: the numbers of p-neighbours
  of each class in each class. Over Q these are Sage's Brandt matrices.
  *Phase 8* added a second algorithm for large primes, chosen automatically
  (see "Speed (Phase 8)").
- `central_operator(a)`: the permutation I ↦ aI of the classes, for an ideal a
  of Z_F.

*Example:* Q(√5) has 1 class; Q(√10) has 4 (Voight's book). Over Q(√85) the
prime (3, w) swaps two pairs of the 8 classes; over Q(√10) the prime above 2
fixes all 4 classes, because (2, √10)·O is principal.

**`save_ideal_classes(O, filename)` and `load_ideal_classes(filename)`**
(*Phase 8*) save the classes of right ideals of O and their neighbours at the
primes computed so far to a file, and load them in another session (see
"Speed (Phase 8)").

### Layer 3: level and weight

**`ProjectiveLineNF(N)`** represents the finite set P^1(Z_F/N). *Done in
Phase 3.* It does not wrap Sage's `P1NFList`, which is too slow: at the level
(99) over Q(√5), with 12960 points, it takes 34 s to build and 4 ms for each
`index`. Instead it works one prime power at a time and joins them with the
Chinese remainder theorem; at each prime power the points are (x : 1) and
(1 : y) with y in P, and the residues are integer vectors reduced by a
Hermite form.
- `cardinality()`, `normalize(x, y)`, `index(x, y)`, `list()`, `p[i]`
- `apply(M, i)` and `permutation(M)`: the images of points under a 2×2
  matrix M over Z_F.
- `orbits(matrices)`: the orbits of the group that the matrices generate.

*Example:* at norm 31 there are 32 points, in 2 orbits of sizes 12 and 20.
At (99) the orbits take about 0.1 s.

**`WeightRepresentation(B, k)`** represents
W_k = ⊗_i Sym^{k_i−2} ⊗ det^{m_i}, with m_i = (max k − k_i)/2. This is the
representation of B^× that carries the weight. *Done in Phase 5* for even
weights, in `hilbert_modular_forms/weight.py`.
- `dimension()`, which equals ∏(k_i − 1); `action(α)`; `invariants(G)`
- `base_ring()`: Q in parallel weight; F in non-parallel weight over a
  quadratic field; in general the field of definition of the weight (see
  "Findings during the work"). Odd weights would need a field that splits
  B.

*Example:* k = (2, 4) gives dimension 3.

### Layer 4: the engine

**`QuaternionicModularForms(B, N, k)`** represents M_k^B(N), the algebraic
modular forms on B of level N and weight k. As a vector space it is the sum of
W_k^{Γ_x} over the classes i and the Γ_i-orbits x on P^1(Z_F/N). For F = Q and
weight 2 it is the same as Sage's `BrandtModule`.
- `dimension()`, `basis()`, `points()`, `stabilizer_orders()`,
  `inner_product_matrix()`
- `hecke_matrix(n)`: T_n for n prime to disc(B), with rational entries,
  acting on the right on the row vectors of values; in weight 2 each column
  of T_p adds up to N(p)+1 when p does not divide N. T_p comes from
  `hecke_data(p)`, and T_n from the usual Hecke recursion T_{p^{e+1}} =
  T_p T_{p^e} − N(p) S_p T_{p^{e−1}}. At a prime q | N it is U_q, and
  T_{q^e} = U_q^e (*Phase 6*).
- `central_operator(a)`: the operator S_a, f ↦ f(a·), for an ideal a.
- `trivial_character_subspace()`: the vectors fixed by every
  `central_operator(a)`: the forms with trivial central character. This
  matters only when Cl(F) ≠ 1. (The plan first said that the other forms
  must be removed; they must not, see "Findings during the work".)
- `eisenstein_subspace()`: the functions that factor through nrd, of
  dimension h^+. They exist only in parallel weight 2.
- `cuspidal_subspace()`: the orthogonal complement of the Eisenstein part, for
  the inner product weighted by 1/#Γ_x.
- `atkin_lehner_operator(q)`: W_Q, where Q is the largest divisor of N
  whose primes are those of q (*done in Phase 6*).

*Done in Phase 3* for parallel weight 2, and in Phase 5 for even weights
(`base_ring()`, `weight_representation()`; there is no Eisenstein part, and
`inner_product_matrix()` is only for weight 2).

**`ArithmeticFuchsianGroup(O)`** (*Phase 9*) represents Γ = O^1/{±1}, for a
maximal order O of an algebra B that is split at the first real place and
ramified at the others (`indefinite_quaternion_algebra(F, primes)`). Through
the split place Γ acts on the upper half-plane, and Γ\H is the Shimura curve
X^D(1), D = disc(B).
- `coarea()`: the exact area of Γ\H, from ζ_F(−1) (Shimizu's formula)
- `fundamental_domain()`, `generators()`, `relations()`, `presentation()`,
  `signature()`, `genus()`: Voight's Dirichlet domain and the presentation
  from its side pairing
- `word(g)`: the word problem, by Voight's reduction algorithm
- `plot()`: the domain in the unit disc

*Example:* over the cubic field of discriminant 1101, the coarea is 13/3
(in units of 2π) and the signature (1; 2², 3⁵), as in Greenberg–Voight.

**`ShimuraCurveHomology(B, N)`** (*Phases 9 and 10*) represents the first
homology of the Shimura curve X_0^D(N), for N coprime to D: the sum over the
narrow ideal classes [b] of F of H_1(Γ(1)_b, Q[P^1(Z_F/N)]), one piece for
each class (only one piece when F has narrow class number 1). By
Jacquet–Langlands and Eichler–Shimura, its +1 part for complex conjugation
W_∞ is S_2(DN)^{D-new}, with all central characters.
- `dimension()`, `plus_dimension()`, `components()` (*Phase 10*)
- `hecke_matrix(p)`: T_p for p ∤ DN, U_p for p | DN
- `atkin_lehner_matrix(p)`, `star_involution_matrix()` (W_∞)
- `central_operator(a)`: the operator S_a of an ideal a (*Phase 10*)
- `hecke_matrix_plus(p)`, `atkin_lehner_matrix_plus(p)`,
  `central_operator_plus(a)`: on the +1 part

**`ShimuraCurveComponent`** (*Phase 10*) represents one piece Γ(1)_b\H of
the Shimura curve, for a narrow ideal class [b]: `narrow_class_ideal()` (b),
`ideal()` (a right ideal J_b of O of reduced norm b), `order()` (the left
order O_b of J_b), `group()` (the `ArithmeticFuchsianGroup` of O_b) and
`dimension()` (of H_1(Γ(1)_b, Q[P^1(Z_F/N)])).

*Example:* over the cubic field of discriminant 2057 (narrow class number
2) at level 1, there are two pieces of genus 1, each with homology of
dimension 2; the +1 part has dimension 2, and T_P swaps the two pieces at
the prime P = (w + 2) of norm 3.

*Example:* over Q with D = 6 and N = 5, the +1 part has dimension 1 and
T_7 = −4, as for the curve 30a.

*Example:* over Q(√5) at the level of norm 31, the dimension is 2 (1 Eisenstein
+ 1 cusp form), and T_(2) has characteristic polynomial (x − 5)(x + 3).

### Layer 5: what the user sees

**`HilbertCuspForms(F, N, k=2, trivial_central_character=False,
new_at=None)`** is a function, like Magma's `HilbertCuspForms` and Sage's
`CuspForms`. The weight k is either an integer (parallel weight) or a list
(k_1, …, k_n) in the order of `F.real_embeddings()`. Every k_i must be ≥ 2,
and all must have the same parity. With `new_at=D`, a product of distinct
primes p ‖ N whose number has the parity of [F:Q], it gives the forms that
are new at the primes of D, from the definite algebra ramified at D
(*Phase 7*). When the number of these primes and [F:Q] have different
parities, or over a field of odd degree without `new_at`, the forms come from
a Shimura curve (*Phases 9 and 10*), in every even weight (*Phase 11*).

**`HilbertCuspFormsAmbient`** represents S_k(N): the Hilbert cusp forms of
weight k for Γ_0(N) with trivial nebentypus, and all central characters
unless `trivial_central_character=True`.
- `base_field()`, `level()`, `weight()`, `dimension()` (*done in Phase 3*)
- `hecke_operator(n)`, `hecke_matrix(n)`, `hecke_polynomial(n)` (*done in
  Phase 3*), and `quaternionic_modular_forms()`
- `new_subspace(p=None)`, `old_subspace(p=None)` (*done in Phase 4*)
- `decomposition()`: the isotypic pieces for the T_n with n prime to N. A
  new piece is one newform and its Galois conjugates; an old piece holds
  the σ_0(N/M) copies of a newform of a lower level M. (*Done in Phase 4.*)
- `newforms()` (*done in Phase 4*), and `atkin_lehner_operator(q)` (*done in
  Phase 6*)
- `new_at()`: the ideal D of the option `new_at` (*Phase 7*)

It talks to the engine only through a small "back end" interface: the back
end gives `dimension()` and `hecke_matrix(n)` in a fixed basis. The definite
back end takes the cuspidal subspace of `QuaternionicModularForms`. The
Shimura-curve back end of Phase 9 takes the +1 part of the homology of
`ShimuraCurveHomology` (and, with `trivial_central_character=True`, the part
of it that the operators S_a fix, since Phase 10); nothing the user sees
changed, except that more spaces are available. The ambient space has
`quaternionic_modular_forms()` or `shimura_curve_homology()`, whichever its
back end uses.

**`HilbertCuspFormsSubspace`** represents a Hecke-stable subspace: the new part,
the old part, or one irreducible piece.
- `ambient()`, `dimension()`, `hecke_matrix(n)`, `is_irreducible()`,
  `decomposition()`, `newform()`, and also `is_new()`, `intersection()` and
  `is_subspace()` (*done in Phase 4*)

**`HilbertHeckeOperator`** represents T_n, for a nonzero ideal n of Z_F
(with U_q at the primes q | N, since Phase 6), an Atkin–Lehner operator W_q
(Phase 6), or a sum or product of these, acting on a given space.
- `matrix()`, `charpoly()`, `eigenvalues()`, `index()`, and sums and products
  of operators. *Done in Phase 3.*

**`HilbertNewform`** represents a newform up to Galois conjugacy, given by its
Hecke eigenvalues.
- `hecke_eigenvalue_field()`, `hecke_eigenvalue(p)`
- `coefficient(n)`: a(n), computed from the eigenvalues, for every n; at
  the primes q | N, a(q) is the eigenvalue of U_q (*Phase 6*).
- `level()`, `weight()`, `base_field()`, `dimension()`, `hecke_polynomial(n)`
  and `subspace()`, and `atkin_lehner_eigenvalue(q)` (*Phase 6*)

(*Done in Phase 4, and in Phase 6 where it is named.*) The Hecke eigenvalue
field is given by a defining polynomial reduced with PARI's `polredabs`.

As in Sage's `BrandtModule`, a form here is a vector, not a q-expansion.
Fourier coefficients are available only for newforms, because for them a(n) is
the eigenvalue of T_n. For example, the form at norm 31 has
a((4)) = a((2))² − N((2)) = 9 − 4 = 5.

**Helper module.** `enumeration.py` has `short_vectors(G, bound)`, the short
vectors of a positive definite form with rational Gram matrix, found with
PARI's `qfminim` (*done in Phase 1*). The FLINT and fpylll helpers planned
earlier are not needed now that PARI is allowed.

### How it will look

```python
sage: from hilbert_modular_forms import HilbertCuspForms
sage: F.<w> = NumberField(x^2 - x - 1)            # Q(√5)
sage: S = HilbertCuspForms(F, F.ideal(5*w - 3))    # level of norm 31
sage: S.dimension()
1
sage: S.hecke_matrix(F.ideal(2))
[-3]
sage: S = HilbertCuspForms(F, F.ideal(3*w + 7))    # level of norm 61
sage: S.dimension()
2
sage: S.hecke_polynomial(F.ideal(2))               # eigenvalues −1 ± √5
x^2 + 2*x - 4
```

These are published values (Dembélé 2005, Dembélé–Voight Example 4.4, LMFDB).
They will be the first doctests.

## Phases

After each phase the work stops for review: the changes are shown with a
commit message, and the user makes the commit.

- **Phase 0, skeleton:** the package, the doctest setup, and a file of test
  data. *Done.*
- **Phase 1, field tools:** `TotallyRealFieldData`, ζ_F(−1), the mass, and
  `short_vectors`. *Done.*
  - *Tests:* ζ(−1) = 1/30 for Q(√5) and 1/12 for Q(√2); mass 1/60.
  - *Also tested:* ζ_F(−1) against PARI's numerical `lfun` for fields of
    degree 2, 3 and 4; the mass against Sage's `BrandtModule` over Q (also
    for Eichler orders) and against the orbit sizes at the levels of norm 31
    and 61 over Q(√5); h^+ = h · #(U^+/U^2); short vectors against a search
    through a box and against the root lattice E_8.
- **Phase 2, quaternions over Z_F:** orders, ideals, maximal orders,
  splittings, unit groups, the equivalence test, neighbours and ideal classes.
  *Done.* *Tests:*
  - the icosian ring: 60 units, the group A5, 1 class
  - Q(√10): 4 classes, with unit groups of orders 2, 3, 4, 12 and mass 7/6
  - the Kirschmer–Voight class-number tables: all 26 norms up to 99
  - a field of degree 1, checked against Sage's own code over Q: unit group
    orders against `BrandtModule(p, M).monodromy_weights()` for (11, 1),
    (23, 1), (2, 7) and (5, 13), and theta series against Sage's maximal
    orders
  - *Also tested:* Q(√85) has 8 classes with mass 3; Q(√2) gives S4 and
    Q(ζ_7)^+ with the prime above 7 gives D7; Q(√3) has units of reduced norm
    2 + √3 and 2 classes, with the groups S4 and the dihedral group of order
    24; the orbit sizes of A5 on P^1 at the norms 31 and 61; the splittings
    are ring homomorphisms mod 4, mod 6 and mod (5w − 3); pickling of orders
    and ideals.
- **Phase 3, weight 2 in even degree:** `ProjectiveLineNF`,
  `QuaternionicModularForms`, `HilbertCuspForms` and T_n. *Done.* *Tests:*
  - Q(√5): dimension 0 below norm 31, 1 at norm 31, 2 at norm 61
  - Q(√5): Magma's dimensions at N = 3, 7, 9, 11, 27, 31, 49, 61, 81, 99 (for
    example, 99 gives 215). The doctests leave out 49 and 81, which take a
    few seconds; they were checked once by hand (41 and 121).
  - Q(√10): dimensions 2, 4 and 18
  - Q(√2) at level 11: dimension 6
  - *Also tested:* the eigenvalues of the LMFDB form 2.2.5.1-31.2-a at the
    primes of norm 4, 5, 9, 11, 11; T_(2) at norm 61 has characteristic
    polynomial x^2 + 2x − 4 (Dembélé–Voight, Example 4.4); over Q(√2) at
    level 11, the eigenvalues a_p(X_0(11)) at the primes above 7, 17, 23 and
    31; over Q(√65) the new dimension 10 at (5, w + 2) (Voight, ANTS IX);
    the forms with nontrivial central character over Q(√10), Q(√65) and
    Q(√85); over Q, the spaces and Brandt matrices against Sage's
    `BrandtModule` for (11, 1), (23, 1), (2, 7) and (5, 13); over Q(√5),
    T_p against the Brandt matrices of the Eichler orders (also over Q(√10)
    at the levels (3, a + 1) and (3), by hand); T_4 =
    T_2^2 − 4 and T_6 = T_2 T_3; the projective line against Sage's
    `P1NFList`.
- **Phase 4, newforms:** new and old subspaces, decomposition, and
  `HilbertNewform`. *Done.* *Tests:*
  - Dembélé 2005, Table 3 (every a_p with N(p) ≤ 89, at every level of norm
    up to 100): all 19 columns match, 427 values at the primes that do not
    divide the level; the doctest compares the primes of norm up to 19.
  - LMFDB, Q(√5): the newform dimensions at all 44 levels of norm up to 100
    (30 newforms at 27 levels), and the eigenvalues of 31.1-a, 41.2-a and
    45.1-a at the first 24 primes (45.1-a is the base change of the
    elliptic curve 15a); the doctest compares the primes of norm up to 31
  - LMFDB, Q(√10): no newforms at the levels of norm 2 and 3; 2, 2, 3, 3 at
    (3); 2, 2, 2 at the squares of the primes above 3
  - Q(√2) at level 11: new part 1 + 5, and the rational form has the
    eigenvalues −2, −2, −1, 7 of 11a at the primes above 7, 17, 23, 31
  - *Also tested:* over Q(√5), 1 + 2 at (11) (LMFDB 121.1); 1 + 4 at (17),
    with Hecke field t^4 − 6t^2 − 2t + 5 (Voight's slides); at 2(5w − 3), 2
    old forms and 1 new form; over Q(√65), the new dimension 10 = 2 + 2 + 6
    (Voight's 2 + 2 + 3 + 3 in another convention); a(P^2) = a(P)^2 − N(P)
    and a(mn) = a(m)a(n). At (99) over Q(√5), the 215 forms split into 35
    newforms of level (99) and 22 pieces of old forms in about 4 s.
- **Phase 5, higher and non-parallel weight:** `WeightRepresentation`.
  *Done* for even weights (odd weights are still open).
  - *Tests:* Q(√5) in weight (2,4): dimensions 1, 3 and 74 at levels of norm
    11, 59 and 900; the 21 eigenvalues of Dembélé's Tables 1 and 2; over Q,
    Sage's classical newforms of weights 4 to 8; parallel weight 4 and 6
    over Q(√5) and Q(√10), with the old forms checked against the dimension
    formula.
- **Phase 6, bad primes:** the Atkin–Lehner operators W_q, the operators U_p,
  and a_p for p | N. *Done.*
  - *Tests:* the LMFDB signs and a_p of 31.1-a (sign +1 and a_p = −1),
    41.2-a and 45.1-a; the 29 values of Dembélé's Table 3 at the primes that
    divide the level; 22 elliptic curves of the LMFDB over seven real
    quadratic fields (reduction types, local root numbers, and PARI's global
    root number); over Q, the characteristic polynomials of U_p and W_q
    against Sage's modular symbols; the relations W_q² = χ(q), W_{q1} W_{q2} =
    W_{q1 q2}, T_{q^e} = U_q^e, a(q) = −N(q)^{(w−2)/2} w_q (q ‖ N) and a(q) = 0
    (q² | N), in weights 2 and 4. Outside the doctests, all 991 bad-prime
    values and signs of 532 isogeny classes of curves agree (see "Findings
    during the work").
- **Phase 7, odd degree (p-new parts):** B ramified at a prime p ‖ N. *Done*,
  as the option `new_at` of `HilbertCuspForms` (see "Findings during the
  work").
  - *Tests:* Q(ζ_7)^+ at level 3: new dimension 1, with eigenvalues −5, −4,
    1, 1, 1 at the primes of norm 7, 8, 13, 13, 13 (Magma's handbook); over a
    field of degree 1, the Brandt matrices of B ramified at 37 and the curves
    11a, 30a, 37a and 37b, and spaces of weights 2 and 4 against Sage's
    modular symbols; even degree: Q(√5) and Q(√10) against the new parts of
    the whole spaces, also with nontrivial central characters; LMFDB curves
    over cubic fields (3.3.49.1-27.1-a2, sample lines of the data files, and
    the level 216.1 over 3.3.81.1).
- **Phase 8, speed:** faster code for the P^1 orbits and the Hecke loops
  (in Python and PARI, without Cython; see Decision 4), the elements of a
  given norm at large primes (see "Findings during the work"), and saving the
  per-field data to disk. *Done* (see "Speed (Phase 8)").
  - *Tests:* the two algorithms of `hecke_data` give the same neighbours, and
    the same Hecke matrices, at primes of Q(√5) and Q(√10); T_P over Q(√5)
    at N(P) = 401; the new search for ζ_F(−1) gives the same coefficients
    as the old one over a cubic field; the fast paths for P^1 and for the
    matrices mod N give the same results as the general code; saving and
    loading the classes of Q(√10) gives the same Hecke matrix; the outputs
    of seven benchmarks are the same as before Phase 8.
- **Phase 9, Shimura curves:** full spaces in odd degree. *Done* for
  parallel weight 2 and narrow class number 1 (see "Findings during the
  work"); Phase 10 removed the condition on the narrow class number, and
  Phase 11 the condition on the weight.
  - *Tests:* the examples of Greenberg–Voight (cubic fields of discriminant
    1101, 1369 and 961: signatures and Hecke eigenvalues of Tables 7.2–7.4)
    and the group of Voight's field of discriminant 2057 (narrow class
    number 2, so only the group, see "Findings during the work"); over Q,
    the forms new at 6, 10 and 14 against Sage's modular symbols; over the
    cubic field of discriminant 1101 and over Q(√5), against the definite
    method; the LMFDB curves over the cubic fields of narrow class number 1,
    now without skipped levels.
- **Phase 10, Shimura curves over fields of narrow class number h^+ > 1**
  (Voight, ANTS IX, 2010; Dembélé–Voight, Section 9). The Shimura curve is
  then a disjoint union of h^+ curves Γ_b\H, one for each narrow class [b].
  For each class, a right ideal J_b of O with nrd(J_b) = b gives the left
  order O_b and the group Γ(1)_b = O_b^×_+/Z_F^× of its units of totally
  positive reduced norm, and S_2(DN)^{D-new} is the +1 part of the sum of
  the H_1(Γ(1)_b, Q[P^1(Z_F/N)]). A Hecke operator T_p sends the curve of
  [b] to the curve of [pb], so its matrix is made of blocks. Example: over
  the cubic field of discriminant 2057 (h = 1, h^+ = 2) there are two curves
  of genus 1, so dim S_2(1) = 2; the prime (w + 2) of norm 3 has no totally
  positive generator, and T_p swaps the two curves. *Done* on 26 December
  2026 (see "Findings during the work").
  - *The group of each curve:* Γ(1)_b contains O_b^1/{±1} with index h^+/h.
    Instead of a second fundamental domain, the code takes the part of the
    homology of O_b^1/{±1} that is fixed by conjugation by elements whose
    reduced norm is a totally positive unit (with rational coefficients this
    is the same space, by the Hochschild–Serre spectral sequence).
  - *Classes:* new `ShimuraCurveComponent`, one connected piece of the curve
    (`narrow_class_ideal()`, `ideal()`, `order()`, `group()`,
    `dimension()`); `ShimuraCurveHomology` becomes the sum over the pieces
    (new `components()` and `central_operator(a)`, the operator S_a, which
    sends [b] to [a²b] and gives the forms with trivial central character
    when the class number is not 1); `ArithmeticFuchsianGroup` works for the
    left orders O_b, and a search finds elements of a given reduced norm in a
    quaternion ideal, for the operators between the pieces;
    `HilbertCuspForms` loses the restriction to narrow class number 1, and
    `trivial_central_character=True` works through S_a.
  - *Tests:* the field of discriminant 2057 at level 1 (dimension 2, the
    swap by T_p at norm 3, and the eigenvalues of both forms in Voight's
    Table 1); Dembélé–Voight Example 9.4 (the cubic field of discriminant
    257, level (w)² of norm 9: dimension 2 and the eigenvalues of their
    table); the LMFDB curves over 3.3.229.1 (norm up to 300) and 3.3.257.1
    (up to 100), with the 56 classes at 17 levels that were skipped on 25
    December; in even degree, against the definite method: Q(√3) (h^+ = 2)
    with one prime in `new_at`, and Q(√65) (h = h^+ = 2), where
    S_2(p_5)^{p_5-new} has dimension 10 (2 + 2 + 6) and dimension 4 with
    trivial central character; all the tests of Phase 9 give the same
    results.
- **Phase 11, higher weight on Shimura curves** (Greenberg–Voight,
  Section 3). *Done* on 27 December 2026 (see "Findings during the work").
  For a weight k with all k_i even, the coefficients become
  Q[P^1(Z_F/N)] ⊗ W_k, where W_k = ⊗ Sym^{k_i−2} has a factor at every real
  place, the split place included, and S_k(DN)^{D-new} is the +1 part of the
  sum of the H_1(Γ(1)_b, K[P^1(Z_F/N)] ⊗ W_k), where K is the field of W_k
  (K = Q in parallel weight, as in Phase 5). Example: over Q with D = 6 and
  N = 5 in weight 4, this gives the forms of weight 4 and level 30 that are
  new at 2 and 3.
  - *Classes:* `WeightRepresentation(B, k)` also accepts an algebra that is
    split at one real place (its harmonic polynomials on the trace zero
    quaternions do not need a definite algebra); `ShimuraCurveHomology(B, N,
    k=2)` and `ShimuraCurveComponent` carry a vector of W_k in each symbol,
    for example T_p(x ⊗ v, γ) = Σ_a (α_a^ι x ⊗ α_a·v, δ_a(γ)), scaled as in
    Phase 5 so that |a(P)| ≤ 2N(P)^{(w−1)/2}; `HilbertCuspForms` accepts
    every even weight, also with Shimura curves.
  - *Tests:* over Q, D = 6, 10 and 14 in weights 4 and 6 against Sage's
    modular symbols (dimensions, T_p, U_p and W_Q); over Q(√5) with one
    prime in `new_at`, weights (4, 4), (2, 4) and (4, 2) against the
    definite method; over cubic fields, weight (4, 4, 4) at small prime
    levels P against the definite method with `new_at=P`, and weight
    (k, 2, 2) at level 1 against the Riemann–Roch formula
    dim = (k − 1)(g − 1) + Σ_e ⌊k(e − 1)/(2e)⌋ over the elliptic points
    (7 for k = 4 and 12 for k = 6 over the field of discriminant 1101,
    signature (1; 2², 3⁵)). The doctests use small cases; the large
    comparisons run outside the doctests, as before.

The test values are collected, with their sources, in
`hilbert_modular_forms/tests/known_values.py`. Each one is checked again
against its source before a doctest uses it.

The code will also check itself in a debug mode:
- In weight 2, each column of T_p adds up to N(p)+1.
- The mass of the classes matches Eichler's formula.
- The orbit sizes add up to #P^1.

## Backlog

Work that is not planned in a phase yet, but may be done later:

- **Cython** for the inner loops (orbits on P^1, Hecke operators), if Python
  and PARI are not fast enough. Not for the moment (decision of 25 December
  2026).
- **Odd weights** (all k_i odd), left out of Phase 5: they need a field that
  splits B (see "Findings during the work").
- **More levels in odd degree** with the definite method: the 2025 paper of
  Hein, Tornaria and Voight (see "Limits and open points").

## Limits and open points

- **Scope:** only Γ_0(N), trivial nebentypus (but all central characters,
  see "Findings during the work"), and weights with all k_i ≥ 2 of the same
  parity; so far all k_i must be even. There are no Eisenstein series (so no full M_k) and no weight 1.
- **Testing:** raw Hecke matrices depend on choices, such as the splitting and
  the order of the orbits. The sources also use different conventions: some
  have rows and some columns adding up to N(p)+1, and for right ideals the
  correct set is I_i I_j^{-1}. So the tests compare characteristic polynomials
  and eigenvalues, never raw matrices.
- **Bad primes:** the research did not find how Magma computes Atkin–Lehner and
  U_p in this method. Phase 6 worked it out: W_q sends a pair of lattices
  (L, L') to (L' + QL, L' ∩ QL), and U_q leaves out one neighbour of each
  point (see "Findings during the work"). The results agree with the LMFDB.
  At the primes that divide disc(B), Phase 7 uses the single neighbour of
  each class.
- **Odd degree:** since Phase 9, all the forms of parallel weight 2 come
  from Shimura curves, for example N = (1) over the cubic field of
  discriminant 1101, and since Phase 10 also over the fields of narrow class
  number greater than 1, such as the field of discriminant 2057. Since
  Phase 11 the same holds in every even weight, for example for the 7 forms
  of weight (4, 2, 2) and level (1) over the field of discriminant 1101. A
  2025 paper by Hein, Tornaria and Voight (arXiv:2506.21981) seems to extend
  the definite method to more levels; it has not been read yet.
- **Shimura curves:** the fundamental domain is computed in floating point
  (with exact checks, see "Findings during the work"), and its search gets
  slower as the degree grows; it was tried in degrees 1, 2 and 3 only.
- **Speed:** the short-vector searches run on lattices of rank 4n, so they get
  slower as the degree grows. The class search for an Eichler order over
  Q(√5) takes under 1 s up to level norm 1009 (18 classes), but 5 s at norm
  1891 (36 classes), because each new neighbour is compared with many
  classes. Phase 3 does not need these searches: it uses the classes of the
  maximal order and the orbits on P^1. In Phase 3 the largest cost is the
  orbits on P^1 at a level that is a large power of one prime: at (81) over
  Q(√5), with 7290 points, they take about 1–2 s. Phase 8 made the class
  search about 3 times faster at norm 1891, and ζ_F(−1) of the sextic field
  of discriminant 300125 now takes about 4 s instead of 80 s (see "Speed
  (Phase 8)"). The searches still get slower as the degree grows.
