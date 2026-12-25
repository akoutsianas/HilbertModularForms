# Research report: computing Hilbert modular forms

An automated research run made this report on 21 December 2026 to prepare [PLAN.md](PLAN.md). It searched the web, read 22 sources and took 95 claims from them. 25 of the claims were each checked by 3 independent checkers: 22 passed and 3 were rejected. The findings below merge the claims that passed.

**Update, 25 December 2026.** Two things have changed since this report was made. First, it was written under a no-PARI rule, which was lifted on 23 December 2026 (PLAN.md, point 4), so the remarks in claim 5 and in caveats 8 and 10 that rule out PARI no longer apply. Second, claim 10 quotes Voight's splitting 2 + 2 + 3 + 3 over Q(√65): it matches the splitting over Q(√−1). Over Q the dimensions are 2, 2 and 6 (PLAN.md, "Findings during the work").

The checkers read the sources; they did not test any code. Before you rely on a detail, read the source it cites. A vote such as 2-1 means that two checkers confirmed a claim and one rejected it. The vote lines name the checked claims by their number in the run's list of 25 claims.

## The question

Similar to the implementation of the classical modular forms, I want to make a Sage/python implementation of Hilbert Modular Forms over real number fields. A good starting point would be to look in https://arxiv.org/pdf/1010.5727. I would also suggest you to look in other work of Lassina Dembele (https://sites.google.com/site/ngbaymath/home/publications?authuser=0) and John Voight (https://jvoight.github.io/). You should also check in Magma documentation bibliography where Magma's implementation is based on (https://magma.maths.usyd.edu.au/magma/handbook/text/1781).

Before you start the implementation show me a plan of what you are planning to do, the classes you will create and the functions. Explain which mathematical object each class will present.

Refined research scope (the report will be used to design that plan):
Goal: identify the algorithms, data structures, number-theoretic subroutines and references needed to build a Sage/Python package that computes spaces of Hilbert modular (cusp) forms S_k(N) over a totally real field F, with Hecke operators T_p indexed by prime ideals, newform decomposition and Hecke eigenvalue systems, analogous to Sage's ModularForms / ModularSymbols / BrandtModule for Q. Totally real fields of any degree are the target; real quadratic fields (e.g. Q(sqrt5)) are the first test case.

Angles to cover:
1. Dembele-Voight, "Explicit methods for Hilbert modular forms" (arXiv:1010.5727): the definite method (Jacquet-Langlands transfer to a totally definite quaternion algebra B, Eichler orders of level N, right ideal classes, Brandt matrices / algebraic modular forms, the weight representation for parallel and non-parallel weight k, Hecke operators via ideals of norm p and P^1(Z_F/p)), the parity condition on [F:Q] and the ramification of B, the indefinite method (Shimura curves, H^1 of arithmetic Fuchsian groups via Eichler-Shapiro, fundamental domains), the role of the narrow class group and units, and worked examples usable as test data.
2. Lassina Dembele's algorithmic papers: "Explicit computations of Hilbert modular forms on Q(sqrt5)" (Exp. Math. 2005), "Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms" (Math. Comp. 2007), Dembele-Donnelly "Computing Hilbert modular forms over fields with nontrivial class group" (ANTS VIII, 2008), "An algorithm for modular elliptic curves over real quadratic fields", and later work.
3. John Voight's algorithmic papers and book: Kirschmer-Voight "Algorithmic enumeration of ideal classes for quaternion orders", Greenberg-Voight "Computing systems of Hecke eigenvalues associated to Hilbert modular forms" and "Lattice methods for algebraic modular forms on classical groups", "Computing fundamental domains for Fuchsian groups", "Identifying the matrix ring", the GTM book "Quaternion Algebras" (Brandt matrices, Eichler orders, mass formula, class numbers), and the LMFDB Hilbert modular forms database work.
4. Magma: the Hilbert modular forms chapter of the Magma handbook and its bibliography (https://magma.maths.usyd.edu.au/magma/handbook/text/1781 and neighbouring pages): which papers Magma's HilbertCuspForms implementation is based on, how it chooses the definite or indefinite method, which weights/levels/characters it supports, and its user interface (HilbertCuspForms, NewSubspace, HeckeOperator, NewformDecomposition, Eigenform, ...).
5. Existing open-source code and validation data: Sage's quaternion algebra and Brandt module code (sage.algebras.quatalg, sage.modular.quatalg.brandt) and its limitations over number fields (e.g. maximal orders), William Stein's psage Hilbert modular forms over Q(sqrt5), PARI/GP central simple algebra functions (alginit, maximal orders over number fields), Stromberg's hilbert_modgroup package, LMFDB HMF data (labels, dimensions, Hecke eigenvalues), and dimension formulas (Shimizu) or mass formulas used to check correctness.

For every source, extract concrete algorithmic steps, required subroutines (Eichler orders over Z_F, local splitting maps at primes, ideal-class enumeration and isomorphism testing via positive definite lattices, unit groups O^x/Z_F^x, totally positive units), main bottlenecks, and known test examples (e.g. dimensions of S_2(N) over Q(sqrt5), the level of norm 31).

## Summary

Hilbert cusp forms S_k(N) over a totally real field F are not computed from q-expansions. The standard method uses the Jacquet-Langlands correspondence to move them to a quaternion algebra B over F. There the space becomes a finite, explicit vector space with Hecke matrices. If [F:Q] is even (our first test case, Q(√5), has degree 2), B can be chosen totally definite and unramified at every finite prime. Then S_k(N) is built from one maximal order (its few right ideal classes and their finite unit groups), the orbits of those unit groups on P^1(Z_F/N), and a weight representation. T_p is a Brandt-type matrix, found by searching for short vectors of the positive definite form Tr∘nrd (Dembélé 2005 and 2007, Dembélé-Donnelly 2008, Dembélé-Voight 2013). If [F:Q] is odd, the full space needs the much harder Shimura-curve method (group cohomology, fundamental domains, a word-problem solver; Greenberg-Voight 2011, Voight 2010), but the definite method still gives the p-new part whenever a prime p exactly divides N. Magma's HilbertCuspForms, which produced the LMFDB tables, uses exactly this split: it does all lattice work once per field and reuses it for every level and weight. So the Sage package should start with the definite method over Q(√5), where exact test data exist (for example dim S_2(N) = 1 at the primes of norm 31, with Hecke eigenvalues −3, −2, 2 at the primes of norm 4, 5, 9). The main missing foundation is quaternion orders and ideals over Z_F (maximal orders, ideal classes, isomorphism tests), which Sage 10.10 does not have and which must be written without PARI.

## Findings

### 1. The parity of the degree decides the method

*Confidence: high. Votes: 3-0 on claims 0, 8, 12; 2-0 on claim 18; 2-1 on claim 3.*

The parity of n = [F:Q] decides the method. By the Jacquet-Langlands correspondence, a quaternion algebra B over F with discriminant D gives, for every level N prime to D, an injective Hecke-equivariant map S_k^B(N) → S_k(DN). Its image is exactly the forms that are new at every prime dividing D. To get all of S_k(N) we need D = (1). A quaternion algebra is ramified at an even number of places, so there are two cases. If n is even, take B ramified at exactly the n real places: B is totally definite, and we use the 'definite' (Brandt-matrix) method. If n is odd, take B ramified at all real places but one: B is indefinite, and we use the 'indefinite' (Shimura-curve) method. Any other D gives only the D-new part, which is still useful as a cross-check when a prime p exactly divides N. Examples: Q(√5) has n = 2, so the definite method alone gives every S_k(N). For a cubic field the full space needs the indefinite method, but when p ‖ N a definite B ramified at p and at the 3 real places gives S_2(N)^{p-new}. Over Q (n = 1) the same rule explains why Sage's BrandtModule(11) uses B ramified at 11 and ∞. Its T_2 = [[1,2],[3,0]] has eigenvalues 3 (Eisenstein, = 2+1) and −2 (= a_2 of the elliptic curve 11a), and in general BrandtModule(p, M) sees only the p-new forms of level pM. For the plan: the space class should pick B, and with it the method, from F and N by this rule.

**Evidence.** Dembélé-Voight (arXiv:1010.5727): Theorem 3.9 (parallel weight 2, strict class number 1) and Theorem 7.28 (any weight, any class number) give the map and its image. The text after Theorem 3.9 gives the parity rule, and Remark 3.10 says that other D give only the D-new part. Greenberg-Voight §2: for B split at exactly one real place, D = (1) is possible iff n is odd. Their introduction says this is why Dembélé's methods assume n even. Voight's 2010 CRM slides state the same rule and the overlap when p ‖ N. Donnelly-Voight (the LMFDB paper), Remarks 1.2 and 3.1, say this overlap was used to verify the database. The LMFDB reliability page says the two methods agreed. Dembélé 2007, Theorem 1, states the correspondence for weights with every k_τ ≥ 2 of the same parity. His Remark 7 suggests adding one finite prime to the ramification for odd degree. The Magma handbook (V2.29) says the algebra must be unramified at all finite primes for full cuspidal spaces. Worked check: Dembélé-Voight Example 6.3 (Q(√5): dim S_2(N) = 0 for N(N) ≤ 30 and 1 at norm 31) agrees with a genus-1 Shimura curve for B ramified at that prime and one real place. A verifier computed the BrandtModule(11) matrix in Sage 10.10.

**Sources.**

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Greenberg and Voight, Computing systems of Hecke eigenvalues associated to Hilbert modular forms (Math. Comp. 2011): <https://arxiv.org/abs/0904.3908>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>
- Voight, Computing automorphic forms on Shimura curves over fields with arbitrary class number (ANTS IX): <https://arxiv.org/abs/1004.5340>

### 2. The definite method: one maximal order, P^1(Z_F/N) and W_k

*Confidence: high. Votes: 3-0 on claims 1, 2, 4, 13, 14, 15, 19, 21; 2-1 on claim 3.*

In the definite method the space is a finite, explicit vector space built from one maximal order. The level enters only through P^1(Z_F/N), and the weight only through a finite-dimensional representation, so no Eichler order of level N is ever built. Ingredients: a maximal order O of B; representatives I_1, …, I_h of its right ideal classes (h = 1 for Q(√5)); their left orders O_i; and the finite groups Γ_i = O_i^×/Z_F^×, which act on P^1(Z_F/N) through a splitting O ⊗ Z_F/N ≅ M_2(Z_F/N). Then M_k^B(N) ≅ ⊕_i ⊕_x W_k^{Γ_x}. Here x runs over representatives of the Γ_i-orbits on P^1(Z_F/N), Γ_x is the stabilizer of x, and W_k = ⊗_i Sym^{k_i−2}(C^2) ⊗ det^{m_i} with m_i = (max k − k_i)/2. In parallel weight 2, W_k = C, so the space is just the functions on the orbits. The 'Eisenstein' part (functions that factor through the reduced norm) appears only in parallel weight 2 and has dimension h^+ = #Cl^+(Z_F). The cusp space is its orthogonal complement. So in parallel weight 2 with D = (1): dim S_2(N) = (total number of orbits) − h^+. Example (Q(√5), h^+ = 1, Γ = A_5 of order 60): at a prime of norm 31, the 32 points of P^1(F_31) form 2 orbits, so dim S_2 = 1. At N = (3w+7), of norm 61, the 62 points form 3 orbits with stabilizers of order 2, 3 and 5, so dim S_2 = 2. For the plan: classes for P^1(Z_F/N) with the unit-group action, for the weight representation W_k, and for the space as a direct sum of invariant subspaces.

**Evidence.** Dembélé-Voight §8 gives the formula for M_k^B(N) and W_k(C) = ⊗ P_{k_i−2}(m_i), and says E_k^B(N) ≠ 0 only for k = (2,…,2). Examples 4.4 and 4.6 give the norm-61 data; the orbit sizes 30, 20, 12 were rechecked in Sage. Dembélé 2007, Theorem 2: S_k^B(N) ≅ ⊕_α S_k(R_α, N), where S_k(R_α, N) is the set of functions P^1(O_F/N) → L_k invariant under R_α^×. In his words, 'the knowledge of the Eichler order becomes rather virtual', unlike Pizer's method, which restarts for each level. Dembélé 2005: over Q(√5), B^×\B̂^×/R̂_c^× = R^×\P^1(O_F/c). Donnelly-Voight §2: the basis comes from orbits, and in higher weight one puts a copy of V on each point. Voight's slides: with an induced module, only a maximal order is ever needed. arXiv:1202.6612: V = C[S*\P^1(R/n)], with 2 orbits of sizes 12 and 20 at norm 31. The textbook version (Dembélé-Voight §§3-4, Voight's slides) uses functions on the classes of an Eichler order O_0(N): S_2^B(N) = Map(Cl O, C)/C. It gives the same space but must be redone for every level. The complement is orthogonal for the inner product weighted by 1/#Γ_x. For example, in Example 4.4 the cusp vector (2, 5w, −3w−3) with weights (2, 5, 3) has weighted sum 0 but plain sum √5. The dimension formula is this synthesis's own consequence, not a quoted statement: the orbits are the classes of O_0(N), and nrd: Cl O → Cl^+ is onto. It matches the Q(√5) values checked against LMFDB. It also matches Q(√10), where 4 classes and h^+ = 2 give dim S_2(1) = 2, as in the Magma handbook. The class count 4 comes from Voight's book and is stored in the project's earlier test notes. For weights other than parallel 2, W_k needs an explicit splitting B ⊗ K ≅ M_2(K) over a number field K. Voight states this step for the indefinite method; that it is also needed here is an inference.

**Sources.**

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>
- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>
- Bober et al., A database of elliptic curves over Q(√5) (ANTS X): <https://arxiv.org/abs/1202.6612>

### 3. Hecke operators are Brandt-type matrices

*Confidence: high. Votes: 3-0 on claims 1, 7, 13, 16, 20.*

Hecke operators T_p (p prime to N and to D) are Brandt-type matrices: they count neighbouring ideals. For each class I_j there are exactly N(p)+1 sub-ideals J ⊂ I_j with nrd(J I_j^{-1}) = p. They correspond to the points of P^1(F_p), and they are found by a local computation: pull back the index-p subspaces through a splitting O_p ≅ M_2(Z_{F,p}). An isomorphism test then tells which class each J belongs to. Entry (i, j) counts the J that land in class i, so each column sums to N(p)+1. An equivalent description: list the elements of the lattice I_i I_j^{-1} whose reduced norm is a totally positive generator of p (times a fixed scale factor). These are short vectors of the positive definite form Tr_{F/Q}(c·nrd(x)) on a Z-lattice of rank 4n, so the real work is short-vector enumeration. In the maximal-order model T_p is a block matrix. For each pair of classes (a, b) there is a precomputed finite set Θ(p, a, b) of quaternions u. The block L^{Γ_j} → L^{Γ_i} is v ↦ v·Σ γ_u^{-1}u, summed over the u with u·x_i = γ_u·x_j. Example: over Q(√5) at N = (3w+7) (norm 61), T(2) = [[1,5,3],[2,0,0],[2,0,2]]. Each column sums to 5 = N(2)+1. The characteristic polynomial is (x − 5)(x^2 + 2x − 4): 5 is the Eisenstein eigenvalue, and x^2 + 2x − 4 belongs to the 2-dimensional cusp space. For the plan: one Hecke routine that reads a cached Θ table and follows one fixed, documented convention.

**Evidence.** Dembélé-Voight (4.1)-(4.2) and Example 4.4: entries count sub-ideals, columns sum to N(p)+1, and entries come from short vectors of Tr((q_j/q_i)·nrd). Dembélé-Donnelly (arXiv:0711.3863), Lemma 2, gives a two-step algorithm. Step 1 finds the N(p)+1 ideals c ⊃ b by pulling back local ideals under R_p ≅ M_2(F_p). Step 2 finds the class of each by an isomorphism test. Their Remark 3: Σ_a #Θ(p, a, b) = N(p)+1. Dembélé 2005 gives three facts. First, Θ(p) = {u ∈ R : nrd(u) = π_p}, taken modulo left multiplication by units. Second, the block formula b_ji, in which only the u that act nondegenerately on P^1(O_F/c) count. Third, Θ(p) comes from solving a quaternary norm equation over Z[w], as in Pizer. Dembélé 2007: the set N(α, β, p) lies in I_α I_β^{-1}, and the main cost is representing elements of F by the scaled norm form. Voight's slides give the 1/e_j weighting and the graph picture. Convention trap, checked in Sage over Q against BrandtModule: for right ideals the correct set is I_i I_j^{-1}. The slides' I_j^{-1} I_i gives wrong matrices; for D = 11, p = 2 it gives [[1, 10/3], [5, 2/3]] instead of [[1,2],[3,0]]. Sources also differ on rows versus columns: in Dembélé 2005 and Sage's BrandtModule the rows sum to N(p)+1, in Dembélé-Voight the columns do. Few operators are needed: in their tests (levels up to norm 5000), Dembélé-Donnelly never needed more than 10 primes to split a space. The characteristic polynomial was recomputed by hand for this synthesis.

**Sources.**

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>
- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>

### 4. The lattice work is done once per field

*Confidence: high. Votes: 3-0 on claims 2, 4, 15, 19, 20; 2-1 on claims 3, 6.*

All the expensive lattice work depends only on the field and the algebra, so it is done once and reused for every level and every weight. This is how Magma and the LMFDB computations work, and it is also how a nontrivial narrow class group is handled. Done once: (1) a maximal order O; (2) right ideal class representatives whose reduced norms use only primes from a fixed finite set S that generates Cl^+(Z_F). Strong approximation makes this possible, and S is empty when there is only one class, as for Q(√5). (3) their left orders and finite unit groups; (4) a few theta-series coefficients #{α ∈ O_L(I) : Tr_{F/Q} nrd(α) = m} of each left order, which avoid most isomorphism tests; (5) the sets Θ(p, a, b) for all primes p with N(p) below a bound. Done per level N, with N prime to S: local splittings O ⊗ Z_F/p^e ≅ M_2(Z_F/p^e) for each p^e ‖ N; the orbits and stabilizers on P^1(Z_F/N) (Magma has a faster routine for prime N); then only linear algebra. If the primes in S are chosen larger than the level bound, one data set serves every level up to that bound. The slowest part is finding the class set, but it is a one-time cost. For the plan: a per-field cache object that owns the maximal order, the class representatives, the unit groups and the Θ tables, shared by all spaces over that field.

**Evidence.** Dembélé-Donnelly (ANTS VIII, 2008), §§1-2: a set S of primes that generates Cl^+, none of them dividing N, and representatives whose norms have all prime factors in S. They list four precomputation steps. The data 'can be re-used for all levels that are coprime to the primes in S, and all weights'. The main algorithm involves 'only local computations and linear algebra'; lattice enumeration happens only in the precomputation. Dembélé-Voight §8: representatives of Cl O_0(1) whose norms generate Cl^+ and avoid DN. Computing them is 'the most time consuming part but can be seen as a precomputation'. Dembélé 2007: one auxiliary prime q prime to N, with N(I_α) a power of q (q = (1) when h = 1); the per-level work is finding local embeddings. Donnelly-Voight §2: the precomputation depends only on F; it stores theta series of the left orders; prime and composite N are handled differently; the dimension is checked. Dembélé 2005: for Q(√5), the icosian group and the sets Θ(p) are computed once and stored. Two notes. 'Once per field' really means once per (F, B, S, bound). For odd degree, each algebra ramified at a different p needs its own precomputation (Donnelly-Voight Remark 3.1). Dembélé-Donnelly tested Q(√10), Q(√85) and their Hilbert class fields.

**Sources.**

- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>
- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>
- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>

### 5. The quaternion toolbox over Z_F

*Confidence: high. Votes: 3-0 on claims 1, 14, 20; 2-1 on claim 6 (the pseudo-basis remark).*

The definite method rests on a small toolbox of quaternion arithmetic over Z_F. Sage 10.10 does not have it, and under this project's no-PARI rule it must be written in Sage/Python. The toolbox has seven parts. (1) Orders and ideals of B over Z_F, with products, inverses, left and right orders and reduced norms. (2) A maximal-order algorithm (Voight, 'Identifying the matrix ring', arXiv:1004.0994). (3) Local splittings O_p → M_2(Z_{F,p}), found mod p and then lifted mod p^e. (4) Enumeration of right ideal classes by walking the tree of p-neighbours, stopping when Σ 1/#(O_L(I)^×/Z_F^×) reaches Eichler's mass. (5) An isomorphism test for right ideals: I and J are in the same class exactly when a related lattice contains an element of a given reduced norm (Kirschmer-Voight; Dembélé 2007, Prop. 6). That element is found as a short vector of the positive definite form Tr_{F/Q}∘nrd on a Z-lattice of rank 4n, with theta series as a cheap first filter. (6) The finite unit groups O^×/Z_F^× (also found as short vectors) and their action on P^1(Z_F/N). (7) The narrow class group, totally positive generators and totally positive units. When Z_F has nontrivial class group, ideals of B are not free Z_F-modules. The papers use pseudo-bases, but Z-bases of rank 4n work too. Example of the mass test: over Q(√5) the mass is ζ_F(−1)/2 = 1/60. The icosian order alone contributes 1/#(O^×/Z_F^×) = 1/60, so it is the only class. For the plan: a quaternion order/ideal layer over Z_F as the foundation, kept separate from the modular-forms classes.

**Evidence.** Dembélé-Voight §4 overview: the order/ideal suite of Kirschmer-Voight §1; a maximal order via reference [70] (arXiv:1004.0994); tree enumeration with Eichler's mass formula as the stopping rule; short vectors of Tr nrd for isomorphism testing. Voight's slides: 'Problems 1 and 2 can be solved using direct enumeration and the mass formula ... Tr nrd : O → Z gives O the structure of a lattice'. An idea of Donnelly sped up these lattice methods; Kirschmer-Voight credit the idea to Dembélé and Donnelly. Kirschmer-Voight (arXiv:0808.3833): Algorithm 6.3 tests principality with a shortest vector, §7 enumerates neighbours until the mass is reached, and Lemma 7.2 gives the bijection with P^1(Z_F/a). Dembélé 2007: Proposition 6 and Remark 4 (theta series). Dembélé-Donnelly introduction: 'ideals in B are no longer free O_F-modules'. Magma 2.14's package handles this; it implements the theses of Voight (2005) and Kirschmer (2005). A verifier checked the mass value in Sage (ζ_F(−1) = 1/30; 120 units of norm 1). Sage 10.10 status, from a verifier's reading of quaternion_algebra.py: (a) QuaternionOrder accepts only a 4-element basis, so only free modules; (b) most methods assume the base ring is QQ; (c) maximal_order() and ideal() raise NotImplementedError over number fields; (d) a comment suggests PARI's nfhnf, which this project does not allow. 'Pseudo-bases are needed' is not in the papers; it is a design choice.

**Sources.**

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>
- Kirschmer and Voight, Algorithmic enumeration of ideal classes for quaternion orders: <https://arxiv.org/abs/0808.3833>
- Voight, Identifying the matrix ring: algorithms for quaternion algebras and quadratic forms: <https://arxiv.org/abs/1004.0994>
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>
- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>

### 6. Q(√5) is a complete first test case

*Confidence: high. Votes: 3-0 on claims 15, 16, 17, 21 (and the worked examples inside claims 1 and 2).*

Q(√5) is a complete first test case with exact published values. Notation: w = (1+√5)/2 and w' = (1−√5)/2. B is the Hamilton quaternion algebra over F, ramified only at the two real places, with class number 1. The maximal order is the icosian ring. Its 120 units of norm 1 form the binary icosahedral group, so O^×/Z_F^× ≅ A_5 has order 60. An explicit basis (arXiv:1202.6612): O = Z_F[(1 − w'i + wj)/2, (−w'i + j + wk)/2, (wi − w'j + k)/2, (i + wj − w'k)/2]. Values: dim S_2(N) = 0 for N(N) ≤ 30, and 1 at both primes of norm 31. At N = (5+2w) = (5w−3), the 32 points of P^1(F_31) form 2 orbits (sizes 20 and 12). Dembélé (2005) prints B_2 = [[2,3],[5,0]], B_√5 = [[3,3],[5,1]] and B_3 = [[7,3],[5,5]]. Their Eisenstein eigenvalues are 5, 6, 10 and their cusp eigenvalues are −3, −2, 2. These match the elliptic curve [1, −1−w, w, 0, 0] of conductor (5+2w) and the LMFDB form 2.2.5.1-31.2-a. At N = (3w+7) (norm 61): 3 orbits with stabilizers of order 2, 3, 5, and T(2) = [[1,5,3],[2,0,0],[2,0,2]]. Here S_2 is 2-dimensional and irreducible, with T_2 polynomial x^2 + 2x − 4 and Hecke field Q(√5); it is the first form whose coefficients are not all rational. More values: dim S_2 = 2 at norm 76; 3 at N = (11), of norm 121 (1 + 2); 3 at norm 124 (1 new + 2 old from norm 31). Dembélé 2005, Table 3, lists a_p for N(p) ≤ 89 at all levels of norm 31 to 100. For the plan: make these the first doctests.

**Evidence.** Dembélé 2005 (Experimental Math. 14): Example 3.4, Tables 3-4, Remark 4.4. A verifier recomputed the icosian group, both orbit structures and all three Brandt matrices. The same verifier also recomputed all 44 levels of norm ≤ 100 and all 19 newform columns of Table 3: 427 values, no mismatch. Dembélé-Voight Examples 4.4, 4.6 and 6.3 give H = 3 at norm 61, the unit group of order 60 and the stabilizers; these were checked in Sage. arXiv:1202.6612 is an ANTS X paper on a database of elliptic curves over Q(√5) that uses Dembélé's algorithm. A verifier checked its basis with exact arithmetic: it contains 1, it is closed under multiplication, each basis element has reduced norm 1, and det(trd(e_i e_j)) = w − 2 is a unit, so the order is maximal. LMFDB: 2.2.5.1-31.2-a has dimension 1 and a_p = −3, −2, 2 at the primes of norm 4, 5, 9. Newform dimensions equal (orbits − 1) at every squarefree level of norm ≤ 124 checked. Testing traps: (a) text copied from the PDF loses the bars over w, and with w in place of w' the span is not an order. (b) Raw matrices depend on the chosen splitting and on the order of the orbits; swapping the two orbits turns B_2 into [[0,5],[3,2]]. So compare characteristic polynomials or eigenvalues. (c) (5+2w) is LMFDB level 31.2, not 31.1. The two conjugate levels swap values at split primes; for 31.2, a_(3+w) = −4 and a_(4−w) = 4. (d) The 1202.6612 code allows at most 16 prime factors in a level, each with p^e ≤ 2^31.

**Sources.**

- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>
- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Bober et al., A database of elliptic curves over Q(√5) (ANTS X): <https://arxiv.org/abs/1202.6612>
- LMFDB, Hilbert modular forms: <https://www.lmfdb.org/ModularForm/GL2/TotallyReal/>

### 7. Cheap identities for checking the code

*Confidence: high. Votes: 3-0 on claims 1, 2, 4, 7, 12, 17; 2-1 on claim 5 (old-space formula).*

Cheap identities can be built into the code and the tests to catch mistakes early. (1) For p prime to N, every Brandt column (or row, depending on the convention) sums to N(p)+1, and in parallel weight 2 the Eisenstein vector has eigenvalue N(p)+1. (2) The sum over class representatives of 1/#(O_L(I)^×/Z_F^×) equals Eichler's mass (1/60 for Q(√5)). (3) Orbit counting: the orbit sizes add up to #P^1(Z_F/N). Equivalently, Σ 1/#Γ_x = #P^1(Z_F/N)/#Γ; at norm 61, 1/2 + 1/3 + 1/5 = 62/60. (4) A dimension formula in terms of class numbers and embedding numbers; Donnelly-Voight check every space this way. (5) The old-space dimension formula, from the finding on old and new forms. (6) Where p ‖ N, compare the definite and the indefinite method, or two different algebras. (7) Compare with LMFDB values. For the plan: assertions in a debug mode, plus doctests.

**Evidence.** Column sums: Dembélé-Voight §4 and Example 4.4; Dembélé-Donnelly Remark 3; Dembélé 2005 Example 3.4 (rows). Mass: Dembélé-Voight §4 and Kirschmer-Voight §7 use it as the stopping rule, and a verifier checked the Q(√5) value in Sage. For a maximal order with D = (1), the standard formula is mass = 2^{1−n}|ζ_F(−1)| h_F (Eichler; see Voight's book). That general form is background knowledge, not quoted in this run, so check it before coding. Orbit counts: Dembélé-Voight Example 4.6, checked in Sage (orbit sizes 30, 20, 12). Dimension check: Donnelly-Voight §2 mention 'a dimension formula (involving class numbers and embedding numbers)', but the formula itself was not extracted. Cross-method checks: Donnelly-Voight Remarks 1.2 and 3.1, Voight's slides, the LMFDB reliability page.

**Sources.**

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>
- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>
- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>

### 8. Old forms, new forms and eigenforms by linear algebra

*Confidence: medium. Votes: 2-1 on claim 5; 3-0 on claim 7 (few primes needed).*

Old forms, new forms and eigenforms can be found with plain linear algebra on Hecke matrices. For a prime p | N, dim S^{p-old} = 2·dim S_2(N/p) − dim S_2(N/p^2); drop the last term if p^2 ∤ N. To find the old space, let S' be the lower-level space and χ the characteristic polynomial of T_q on S'. Evaluate χ at T_q on S, for a few primes q ∤ N, and take the intersection of the kernels. Stop when the intersection has the known dimension. The Hecke action on the new part is read off the quotient S/S^old, so no Hecke-stable complement is needed. For eigenforms, find a primitive element of the Hecke algebra by trying simple combinations of the first few T_p. Its eigenvectors are the simultaneous eigenvectors. Splitting the space into Q-irreducible pieces is often the slowest step. Another route is degeneracy maps plus an orthogonal complement. Magma's NewSubspace uses degeneracy maps or a separate computation with a quaternion order. Example (Magma handbook, Q(√10)): dim S_2(1) = 2 and dim S_2(p_3) = 4, so the p_3-new part is 4 − 2·2 = 0. Also dim S_2(3Z_F) = 18, and 18 − 4·2 = 10 is new: the level-1 forms appear 4 times, once for each divisor of 3Z_F = p_3 p_3'. For the plan: a first new_subspace by the kernel method, with degeneracy maps later as a cross-check.

**Evidence.** Donnelly-Voight §2, Step 4 (arXiv:1605.02637 v1, 2016; same text in the 2020 revision; published in the Simons Symposia volume, Springer 2021). It contains the p-old formula and the kernel method ('stopping when the intersection has the right dimension'). It also contains S/S^old ≅ S^new and a primitive element found 'by trial and error'. It says the decomposition into Q-irreducible pieces is 'often the bottleneck'. The paper also mentions computing degeneracy operators and an orthogonal complement. A verifier checked the mathematics: oldforms of level M appear σ_0(N/M) times, and Cayley-Hamilton justifies the kernel step. Dembélé-Donnelly Remark 2: their tests never needed more than 10 primes. Magma handbook V2.29 (NewSubspace): degeneracy maps in many cases, otherwise a computation with a quaternion order; I must be squarefree and coprime to N/I. The formula gives only the p-old part; for several primes the old space is the sum of these parts.

**Sources.**

- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>
- Magma handbook, page text/1781: <https://magma.maths.usyd.edu.au/magma/handbook/text/1781>

### 9. Magma's package is the reference design

*Confidence: medium. Votes: 2-1 on claim 3; 3-0 on claims 4, 14.*

Magma's Hilbert modular forms package is the reference design and the source of the LMFDB data. HilbertCuspForms chooses the algorithm from the quaternion algebra. For even degree it uses the definite 'Algorithm I' (Dembélé 2007, Dembélé-Donnelly 2008), which allows all weights with k_i ≥ 2 of the same parity, including non-parallel ones. For odd degree it uses the indefinite 'Algorithm II' (Greenberg-Voight, Voight), parallel weight 2 only. For full cuspidal spaces the algebra must be unramified at all finite primes; a different algebra may be used for a NewSubspace. In the definite case the order must be maximal. In the indefinite case Magma takes an Eichler order of level N, apparently only to list cosets. The expensive steps sit in a precomputation that depends only on the algebra and is reused for many levels and weights. Atkin-Lehner operators are available. The handbook bibliography lists Dem07, DD08, GV11, DV12 and Voi09. Underneath, Magma uses its package for quaternion algebras over number fields (Donnelly, Kirschmer, Sutherland, Voight; described in Kirschmer-Voight). Donnelly and Voight built the LMFDB tables with this code, so LMFDB is the natural source of test values. For the plan: offer the same operations as Magma (cusp space, new subspace, Hecke and Atkin-Lehner operators, newform decomposition, eigenforms), with Sage-style names as in Sage's classical ModularForms and BrandtModule.

**Evidence.** Donnelly-Voight §§1-3: the algorithm 'combines methods of Dembélé [8] and Dembélé-Donnelly [9], along with methods of Greenberg-Voight [12] and Voight [20]'. It is implemented in Magma and relies on the quaternion code of Donnelly, Kirschmer, Sutherland and Voight. LMFDB source page: Donnelly and Voight computed the data with Magma code by Dembélé, Donnelly, Kirschmer and Voight. Several verifiers quoted the Magma handbook V2.29 (Aug 2026) on these points: the definite/indefinite choice; 'unramified at all finite primes (for full cuspidal spaces, although often a different algebra may be used to compute a NewSubspace)'; 'in the definite case the order must be maximal'; AtkinLehnerOperator; higher and non-parallel weights; Algorithm II only in parallel weight 2, with an Eichler order of level N; and precomputation reused across levels and weights. The bibliography is on page text/1781. Some handbook pages returned HTTP 401 to some verifiers. The command names NewformDecomposition, Eigenform and HeckeOperator were not separately checked in this run.

**Sources.**

- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Magma handbook, page text/1781: <https://magma.maths.usyd.edu.au/magma/handbook/text/1781>
- LMFDB, source of the Hilbert modular form data: <https://www.lmfdb.org/ModularForm/GL2/TotallyReal/Source>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>

### 10. Odd degree: the indefinite method of Greenberg and Voight

*Confidence: high. Votes: 3-0 on claims 8, 12; 2-1 on claims 3, 10.*

For odd degree, the full space needs the indefinite method of Greenberg and Voight (Math. Comp. 2011). Voight (ANTS IX, 2010) extended it to any strict class number. B is ramified at the primes of D and at every real place but one. With D = (1), which is possible only for odd n, it gives all of S_k(N). The space is the +1 part of H^1(Γ(1), Coind V_k(C)), obtained by Eichler-Shimura and then Shapiro's lemma. Here Γ(1) comes from a maximal order, and the level enters through the coinduced module, which is a permutation action on P^1(Z_F/N). So again only a maximal order is needed. In theory the method handles even weights k ∈ (2Z_{>0})^n, parallel or not. It gives T_p for p ∤ DN and the Atkin-Lehner involutions. For even n it reaches only D-new parts, with an odd number of primes in D. Magma implements it only for parallel weight 2. Example: over Q(√65) (degree 2, class number 2), S_2(p_5)^{p_5-new} has dimension 10 and splits as 2 + 2 + 3 + 3, and the definite method gives the same result. For the plan: a later stage. Keep the user interface independent of the method, so that an indefinite back end can be added.

**Evidence.** Greenberg-Voight Theorem 3.10 and condition (3.9): D squarefree, coprime to M, ω(D) ≡ n − 1 (mod 2); strict class number 1; weights in (2Z_{>0})^n. Their §2: D = (1) is possible iff n is odd. Their introduction says the method fills the gap left by the even-degree definite method. Voight ANTS IX, Theorem 1 and Corollary 2: any strict class number, odd degree, any level, weights in (2Z_{>0})^n. Example 2 is the Q(√65) check against the definite method. The paper says 'our methods overlap with the methods of Dembélé and his coauthors whenever there is a prime p which exactly divides the level'. Donnelly-Voight: the odd-degree LMFDB data used this method, with a presentation of Γ(1) from a fundamental domain. Voight's slides: with an induced module 'one only ever needs to compute with a maximal order'. Magma handbook: Algorithm II handles only parallel weight 2. Voight's errata for ANTS IX fix only typos.

**Sources.**

- Greenberg and Voight, Computing systems of Hecke eigenvalues associated to Hilbert modular forms (Math. Comp. 2011): <https://arxiv.org/abs/0904.3908>
- Voight, Computing automorphic forms on Shimura curves over fields with arbitrary class number (ANTS IX): <https://arxiv.org/abs/1004.5340>
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>
- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>

### 11. What the indefinite method needs

*Confidence: medium. Votes: 3-0 on claim 11; 2-1 on claims 9, 10.*

The indefinite method needs much heavier tools than the definite one. Once per field, it needs a fundamental domain for the Fuchsian group (Voight's algorithm). This gives generators, relations and a solver for the word problem. Computing T_p (strict class number 1), with Γ the arithmetic group in use, takes six steps. (1) Fix a splitting ι_p at p. (2) List the N(p)+1 left ideals I_a = O·ι_p^{-1}([[x,y],[0,0]]) + O·p, for a = (x:y) ∈ P^1(F_p). (3) Find generators α_a of these ideals with totally positive reduced norm (Kirschmer-Voight principalization; replace α_a by μα_a if needed). (4) For each generator γ of Γ, compute the permutation γ* of P^1(F_p) and δ_a = α_a γ α_{γ*a}^{-1} ∈ Γ. (5) Write δ_a as a word in the generators. (6) Set (f|T_p)(γ) = Σ_a (f(δ_a) acted on by α_a). Solving the word problem plays the role of the Manin trick (the Euclidean algorithm) in classical modular symbols. For any strict class number, the Shimura curve splits into components indexed by Cl^+(Z_F). The space is then a direct sum of H^1(Γ(1)_b, V_b) over representatives b prime to pDN. T_p sends the [b'] block to the [pb'] block. Complex conjugation W_∞ uses a class [m] that generates the kernel of Cl^+ → Cl^{(+)}, the ray class group for the real places ramified in B. The +1 part must be taken on the whole sum, not block by block. Principalization is the slowest step for each Hecke operator.

**Evidence.** Greenberg-Voight §5: equation (5.6); Proposition 5.2 (word problem, via Voight's fundamental-domain algorithm); Proposition 5.7 (principalization, from Kirschmer-Voight); Algorithm 5.8; equation (3.4). §6 makes the Manin-trick remark. Their Algorithm 5.9 has 7 steps, because it also handles W_∞ and the + part. Voight ANTS IX §§2-3: components indexed by Cl^+; ideals J_b of norm b with left orders O(1)_b; block matrices; W_∞ and [m]. Dembélé-Voight §9 restates this. Test cases for this stage: Voight's cubic field w^3 − 11w − 11 = 0 (discriminant 2057), and Dembélé-Voight Example 9.4, a cubic field of discriminant 257 with class number 1 but strict class number 2. The 6-step Hecke recipe above passed only 2-1. A different summary of the indefinite case, taken from Voight's slides, was rejected 1-2. So take exact definitions, for example which unit group Γ is, from Greenberg-Voight itself.

**Sources.**

- Greenberg and Voight, Computing systems of Hecke eigenvalues associated to Hilbert modular forms (Math. Comp. 2011): <https://arxiv.org/abs/0904.3908>
- Voight, Computing automorphic forms on Shimura curves over fields with arbitrary class number (ANTS IX): <https://arxiv.org/abs/1004.5340>
- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>

## Caveats

1. Scope of the sources. All algorithms are for Γ_0(N) level, trivial character, and weights with every k_i ≥ 2 and all k_i of the same parity. For nontrivial characters, Dembélé-Voight (Remark 4.7) only say adding them is 'quite transparent' and give no algorithm. Weight 1 is not covered. T_p is defined only for p prime to N (and to D). How U_p and Atkin-Lehner operators are computed in the definite method was not extracted.
2. Cusp forms only. Jacquet-Langlands matches only cusp forms. The quaternion side has an 'Eisenstein' part (functions through nrd) only in parallel weight 2, and that part is not the Hilbert Eisenstein space. So Eisenstein series need separate treatment; Magma's main object is HilbertCuspForms. The cusp space is the orthogonal complement for the inner product weighted by 1/#Γ_x, not the vectors whose coordinates sum to 0. Dembélé 2007's Theorem 1 is loose at level (1) in parallel weight 2: as stated, the constants would count as new.
3. Conventions differ from source to source:
   - Right vs left ideals: use I_i I_j^{-1} for right ideals. The 2010 slides' I_j^{-1} I_i gives wrong matrices.
   - Rows vs columns: Dembélé 2005 and Sage's BrandtModule have rows summing to N(p)+1; Dembélé-Voight has columns.
   - Left vs right actions also differ.
   Raw matrices also depend on the splitting and on the order of the orbits, and LMFDB labels tell conjugate primes apart (31.1 vs 31.2). So tests should compare characteristic polynomials or eigenvalues.
4. Small errors in the sources:
   - Dembélé-Voight Example 4.6 prints the stabilizer orders in the wrong order.
   - Voight's ANTS IX paper has a sign typo and an erratum (J_b → J_b^{-1}).
   - The LMFDB paper (arXiv:1605.02637) is a short preprint with draft leftovers.
   - Text extracted from PDFs drops the bars over w, so w' turns into w.
5. Split votes. Claims 3, 5, 6, 9 and 10 passed only 2-1. Their main content is backed by other claims, but their details are less certain. For example, the kernel method is only one way to get old forms (Magma's NewSubspace uses degeneracy maps). 'Pseudo-bases are needed' is a design inference; Z-bases of rank 4n also work.
6. Rejected claims. Do not reuse their details without rereading the papers:
   - A summary of Dembélé-Donnelly's Proposition 1. It conflicts with the confirmed claims at least where it states Jacquet-Langlands for the full spaces M_k instead of cusp forms.
   - The 2010 slides' summary of the indefinite case.
   - A six-step description of Dembélé 2005's implementation, for example its statement that N(p) ≤ 100 separates all forms up to level norm 1000.
7. Access problems:
   - Some Magma handbook pages returned HTTP 401 to some verifiers.
   - The AMS page for Dembélé 2007 returned 403, so the author's final preprint (wstein.org/msri06/lassina/HilbertModularFormsII_rev2.pdf) was used.
   - williamstein.org returned 522, so a mirror or the Wayback copy was used.
8. Gaps against the research scope. No confirmed claim covers:
   - Voight's book 'Quaternion Algebras'
   - Greenberg-Voight's lattice methods for classical groups
   - the inside of 'Identifying the matrix ring' (it is only cited)
   - Dembélé's algorithm for modular elliptic curves over real quadratic fields
   - Strömberg's hilbert_modgroup
   - Shimizu's dimension formula
   - PARI's alginit (excluded anyway by the project's no-PARI rule)
9. Time-sensitivity. The mathematics (2005-2016) is stable, and the Magma handbook V2.29 (Aug 2026) still matches it. Newer work (Hein-Tornaria-Voight, arXiv:2506.21981, June 2025) extends definite methods to levels where v_p(N) is odd. It could change the odd-degree plan and was not checked here.
10. Project constraints. These come from earlier checks recorded in the project notes, not from this run:
   - Sage 10.10 has no maximal orders, ideals, splittings or ideal equivalence for quaternion algebras over number fields.
   - sage.modular.hecke requires an integer level.
   - Hidden PARI: QuadraticForm.short_vector_list_up_to_length calls PARI's qfminim, so use fpylll enumeration instead.
   - Integer echelon/HNF forms and kernels use PARI by default for small matrices, so pass algorithm='flint'.

## Open questions

- What exact dimension formula should the code use as an independent check? Donnelly-Voight check every space with a formula 'involving class numbers and embedding numbers', and Shimizu's formula gives dim S_k(N) directly, but this run extracted neither.
- How are U_p (for p | N) and the Atkin-Lehner operators computed in the definite method? The sources build T_p only for p prime to N. Magma offers AtkinLehnerOperator, but its algorithm was not extracted. *(Answered in Phase 6: see "Findings during the work" in PLAN.md.)*
- For odd-degree fields, is the definite method with p ‖ N, plus the 2025 Hein-Tornaria-Voight extension to levels with v_p(N) odd, enough for a first release? Or is the Shimura-curve method (fundamental domains, word problem) needed early? Example: over a cubic field the level N = (1), or any N that is a perfect square, has no prime p ‖ N.

## Rejected claims

### A summary of Dembélé–Donnelly's Proposition 1

*Votes: 1-2. Source: Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII).* It states the Jacquet–Langlands correspondence for the full spaces M_k; it holds only for cusp forms.

> Core of the definite method (Proposition 1). Setup: F is a totally real field of EVEN degree. B is the unique quaternion algebra over F that is ramified at exactly the infinite places (no finite primes). R is a maximal order of B. By Jacquet-Langlands, Hilbert modular forms M_k(N) ≅ M_k^B(N) as Hecke modules. Proposition 1 then splits M_k^B(N) into a direct sum over the right ideal class representatives a of R. Each summand is M_k(R_a, N), where R_a is the left order of a: the functions P^1(O_F/N) -> L_k that are invariant under R_a^x. In practice each summand is computed as a space of coinvariants, K[P^1(O_F/N)] ⊗ L_k / <x - γx : γ in Γ_a>, where Γ_a is the unit group of R_a. T(p) is a block matrix with blocks T_{a,b}(p): f -> sum over u in Θ(p,a,b) of f|_k u. Allowed weights are k in Z^I with every k_τ >= 2, all of the same parity. The weight module is L_k = ⊗_τ Sym^{k_τ-2}(C^2) ⊗ det^{v_τ}, with v chosen so that k - 2 + 2v is parallel. Example: in parallel weight 2, L_k = C, so each summand is just functions on the Γ_a-orbits of P^1(O_F/N). Odd-degree fields are outside the scope of this paper.

### A summary of the indefinite case from Voight's 2010 slides

*Votes: 1-2. Source: Voight, slides of a talk at the CRM (2010).* It leaves out conditions that the slides state, such as narrow class number 1.

> Indefinite case (n odd). Γ = ι_∞(O_0(N)_1^×) is a discrete, cocompact subgroup of SL_2(R), and X_0^B(N) = Γ\H is a compact Shimura curve with no cusps. One has S_2(N) ≅ H^1(X_0^B(N), C)^+, so one computes H^1(Γ, C) = Hom(Γ, C), which has dimension 2g. The Hecke operator is (f | T_p)(γ) = Σ_{a ∈ P^1(k_p)} f(δ_a), with δ_a = α_a γ α_{γ*a}^(−1). Here the α_a generate the left O-ideals of norm p and have totally positive reduced norm. Three algorithms are needed: (1) a finite presentation of Γ; (2) a generator with totally positive reduced norm for a left ideal, found by lattice methods; (3) a solution of the word problem in Γ. Problems 1 and 3 are solved with a Dirichlet domain with side pairing plus a reduction algorithm. This replaces the Manin trick of classical modular symbols.

### A six-step description of Dembélé's 2005 implementation

*Votes: 0-3. Source: Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint.* Among other things, the source does not support its statement that N(p) ≤ 100 tells apart all forms of level norm up to 1000.

> The implementation has six steps. (1) Once, enumerate the icosian group and the sets Θ(p) for all p with N(p) up to a bound. (2) For each level c, build P^1(O_F/c) as the product of the P^1(O_F/p^e) for the prime powers dividing c, with representatives (1,a) for a in p/p^e and (a,1) for a in O_F/p^e. (3) Build the local isomorphisms R ⊗ O_F/p^e ≅ M_2(O_F/p^e) for p | c. By Hensel's lemma only the isomorphism mod p is needed. (4) Find the orbits of the icosian group on P^1(O_F/c), a fundamental domain, and lookup tables. For non-parallel weight, also store for each point an icosian that sends it to its orbit representative. (5) For non-parallel weight, compute the stabilizers and their invariant subspaces. (6) Compute the Brandt matrices B_p. A bound of N(p) ≤ 100 was enough to tell apart all forms of level norm up to 1000.

## All sources read

- Dembélé and Voight, Explicit methods for Hilbert modular forms: <https://arxiv.org/abs/1010.5727>.
- Donnelly and Voight, A database of Hilbert modular forms: <https://arxiv.org/abs/1605.02637>.
- Dembélé and Donnelly, Computing Hilbert modular forms over fields with nontrivial class group (ANTS VIII): <https://arxiv.org/abs/0711.3863>.
- Greenberg and Voight, Computing systems of Hecke eigenvalues associated to Hilbert modular forms (Math. Comp. 2011): <https://arxiv.org/abs/0904.3908>.
- Voight, Computing automorphic forms on Shimura curves over fields with arbitrary class number (ANTS IX): <https://arxiv.org/abs/1004.5340>.
- Voight, slides of a talk at the CRM (2010): <https://www.math.mcgill.ca/goren/Montreal-Toronto/Voight.CRM.pdf>.
- Dembélé, Explicit computations of Hilbert modular forms on Q(√5) (Experiment. Math. 2005), preprint: <https://www.williamstein.org/msri06/lassina/dembele-experimental.pdf>.
- Dembélé, Quaternionic Manin symbols, Brandt matrices and Hilbert modular forms (Math. Comp. 2007): <https://www.ams.org/mcom/2007-76-258/S0025-5718-06-01914-4/>.
- Bober et al., A database of elliptic curves over Q(√5) (ANTS X): <https://arxiv.org/abs/1202.6612>.
- Dembélé, An algorithm for modular elliptic curves over real quadratic fields (Experiment. Math. 2008): <https://projecteuclid.org/euclid.em/1243429955>. The page could not be read, and no finding uses it.
- Kirschmer and Voight, Algorithmic enumeration of ideal classes for quaternion orders: <https://arxiv.org/abs/0808.3833>.
- Voight, Quaternion Algebras (web page of the book): <https://jvoight.github.io/quat.html>.
- Voight, Identifying the matrix ring: algorithms for quaternion algebras and quadratic forms: <https://arxiv.org/abs/1004.0994>.
- Voight, Computing fundamental domains for Fuchsian groups (J. Théor. Nombres Bordeaux 2009): <https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.683/>.
- Magma handbook, page text/1783: <https://magma.maths.usyd.edu.au/magma/handbook/text/1783>. No claims were taken from this page.
- Magma handbook, page text/1781: <https://magma.maths.usyd.edu.au/magma/handbook/text/1781>. No claims were taken from this page.
- Magma handbook, chapter on Hilbert modular forms: <https://magma.maths.usyd.edu.au/magma/handbook/hilbert_modular_forms>. No claims were taken from this page.
- Magma handbook, page text/1789: <https://magma.maths.usyd.edu.au/magma/handbook/text/1789>.
- Magma handbook, page text/1790: <https://magma.maths.usyd.edu.au/magma/handbook/text/1790>.
- psage (William Stein), Hilbert modular forms over Q(√5): <https://github.com/williamstein/psage/tree/master/psage/modform/hilbert/sqrt5>.
- Sage documentation, Brandt modules: <https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/quatalg/brandt.html>.
- LMFDB, the Hilbert newform 2.2.5.1-31.1-a: <https://www.lmfdb.org/ModularForm/GL2/TotallyReal/2.2.5.1/holomorphic/2.2.5.1-31.1-a>.
