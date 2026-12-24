# Loops of Calabi-Yau vacua that no charge detects

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Raman and Vafa ([2405.11611](https://arxiv.org/abs/2405.11611)) conjecture that the marked moduli space of a theory of quantum gravity is contractible: it has no holes. A point of this space is a vacuum together with a choice of names for its observables. For type IIB string theory on a Calabi-Yau threefold X they take the names to be a basis of the charge lattice H³(X,ℤ) modulo torsion. We compute this space for the 14 families with one parameter and hypergeometric periods.

**Scope first.**
- This does not decide the conjecture itself. The conjecture speaks of observables in general, and its authors expect observables on which the duality group acts faithfully. The result says that in seven examples the charges are not enough.
- We prove nothing about which observables quantum gravity provides.
- Only the vector multiplet moduli space of these one-parameter families is treated.
- That non-trivial relations exist in the seven monodromy groups was known (Singh and Venkataramana, Singh, Brav and Thomas). Explicit relations were known for five of them, and for three families our word is theirs. The consequence for marked moduli spaces is new, as far as we know.

## Results
**Theorem 3.** For the seven families whose monodromy group has finite index in Sp(4,ℤ), the space marked by bases of H³(X,ℤ) modulo torsion is a surface whose fundamental group is free of infinite rank. So it is not contractible. This holds for bases and for bases up to sign, and with the point of finite monodromy filled in or not.

The reason: go round the conifold point along two different paths a and gag⁻¹ such that the two massless charges v and gv are mutually local, ⟨v,gv⟩ = 0. The two monodromies commute on all charges, but the loops do not commute in the fundamental group, which is a free product. So w = [a, gag⁻¹] is a loop that acts trivially on H³(X,ℤ) modulo torsion and cannot be contracted.

| exponents | mirror Y | g |
|---|---|---|
| 1/6, 1/3, 2/3, 5/6 | X₆ in P(1,1,1,1,2) | b³ |
| 1/6, 1/6, 5/6, 5/6 | X₆,₆ in P(1,1,2,2,3,3) | b⁵ |
| 1/6, 1/4, 3/4, 5/6 | X₄,₆ in P(1,1,1,2,2,3) | b⁶ |
| 1/4, 1/3, 2/3, 3/4 | X₃,₄ in P(1,1,1,1,1,2) | b⁶ |
| 1/10, 3/10, 7/10, 9/10 | X₁₀ in P(1,1,1,2,5) | b⁻¹ a b² a b⁻¹ |
| 1/4, 1/4, 3/4, 3/4 | X₄,₄ in P(1,1,1,1,2,2) | b³ a⁻¹ b⁵ |
| 1/3, 1/3, 2/3, 2/3 | X₃,₃ in P⁵ | b⁻¹ a b⁴ |

Here a is the loop round the conifold point and b the loop round the third special point. The paper checks all seven by hand.

**Proposition 14.** Marking also the even cohomology and all torsion classes does not change this.

**Theorem 10.** For the other seven families results of Brav and Thomas imply that the space is a disc, if bases are taken up to sign and points of finite monodromy are filled in. So under these conventions the space is contractible if and only if no two conifold charges u ≠ ±u′ are mutually local.

**Theorem 15.** On the derived category of the mirror threefold Y the seven loops w act trivially on all charges, but not as the identity and not as a shift.

**Proposition 19.** Equation (2.5) of Delgado, van de Heisteeg, Raman, Torres, Vafa and Xu ([2412.03640](https://arxiv.org/abs/2412.03640)) does not hold for these seven families if the duality group is taken to be the group of their Table 2.

So for these seven families the conjecture can hold only if the marking includes further observables on which the whole orbifold fundamental group acts faithfully.

## Not proved
- Whether the whole fundamental group acts faithfully on the derived category for the seven families. This is open, as far as we know.
- That monodromy acts on D-branes in this way. This is a prediction of mirror symmetry, and Theorem 15 does not use it.
- Whether the point that is filled in belongs to the physical moduli space.
- We could not reconcile Theorem 3 with Theorem 3.10 of Liu and Shen ([1305.0231](https://arxiv.org/abs/1305.0231)). The paper states this as a question.

If you know an earlier result of this kind, please open an issue and it will be credited.

## Programs
Details are in `programs/README.txt`. Exact arithmetic, no packages, less than one second each. The proofs do not depend on them.

| Program | What it does |
|---|---|
| `loops_matrices.py` | the seven identities with integer matrices; controls |
| `loops_branes.py` | the seven identities from topological data only, written separately; controls |
| `hom_dimensions.py` | the dimensions in the proof of Theorem 15; controls |

## Use of AI
Artificial intelligence was used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
