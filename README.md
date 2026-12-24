# Area bounds for horizons in static and rotating spacetimes with a positive cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 2.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A positive cosmological constant Λ limits the size of horizons. Empty de Sitter space has one horizon, with area 12π/Λ. The paper bounds the area of each horizon and the total area of all horizons of a four-dimensional equilibrium state, if the space between the horizons is compact and smooth.

## Results
The state is static, or stationary, axisymmetric and symmetric under (t,φ) → (−t,−φ), with Λ > 0 and smooth matter that obeys the null energy condition. The slice between the horizons is compact, orientable and smooth. The horizons are nondegenerate, and the energy density T(n,n) is not negative on them.

**Theorem 1 (each horizon).** Every horizon is a sphere. At most one has area larger than 4π/Λ, and that one has area at most 12π/Λ. The value 12π/Λ occurs only for the static patch of de Sitter space. If a horizon is larger than 4π/Λ, the slice is a 3-sphere with finitely many open balls removed.

Now let one horizon have area A_c > 4π/Λ, and let A_b be the total area of all the others.

**Theorem 2 (new in 2.0).** A_c > A_b, with an explicit difference that contains the integral of the lapse. So the total area is less than 24π/Λ, for every number of horizons. For A_c > A_b alone the null energy condition is enough, and Σ_c can be any unstable horizon.

**Theorem 3 (new in 2.0).** If also the energy density plus the sum of the three pressures of the matter is not negative, then Λ(A_c + 2A_b√(A_b/A_c)) ≤ 12π. The total area is less than 12.42π/Λ for every number of horizons. It is less than 12π/Λ if A_b ≥ A_c/4, or if the other horizons have on average (weighted with the area) at least half the surface gravity of the large one.

**Theorem 4 (static vacuum, two horizons, no symmetry).** (a) Λ(A_c + 2A_b) < 12π, so the total area is less than 12π/Λ (new in 2.0). (b) If the set where the lapse is maximal separates the two horizons, then A_b + A_c + √(A_b A_c) ≤ 12π/Λ. Part (b) is a consequence of results of Borghini, Mazzieri and Chruściel, see below.

**Theorem 5 (spherical symmetry, new in 2.0).** A_b + A_c + √(A_b A_c) ≤ 12π/Λ in equilibrium under the null energy condition, if the density is not negative on the larger horizon. It may be negative in between.

**The pass between the black holes and the large horizon (Section 10, new in 2.1).** Under the assumptions of Theorem 3, let h be the height of the lowest pass of the lapse between the other horizons and the large one: every path from one of them to the large horizon reaches a point where the lapse is at least h. Let κ_c be the surface gravity of the large horizon. Proposition 7 bounds the Komar mass of the black holes and the matter from below by A_b, A_c, κ_c and h, for any number of black holes. For Schwarzschild-de Sitter it is an equality. Corollary 8: the total area is less than 12π/Λ if h ≥ 0.1513 κ_c √(3/Λ); and A_b + A_c + √(A_b A_c) ≤ 12π/Λ if h/κ_c is at least as large as for the Schwarzschild-de Sitter solution with the same A_c. In static vacuum the second condition holds if the set where the lapse is maximal separates the large horizon from all others; we know no example of this with more than one black hole.

## Credits
**The sum of the areas.**
- For static vacuum, S. Borghini and L. Mazzieri ([arXiv:1711.07024](https://arxiv.org/abs/1711.07024)) have sharper bounds for single horizons, and with P. T. Chruściel ([arXiv:1909.05941](https://arxiv.org/abs/1909.05941)) their results give Theorem 4(b). Versions 1.0 and 1.1 overlooked this.
- That an unstable horizon is larger than all the others together is Theorem C(iii) of R. R. de Farias ([arXiv:2611.32478](https://arxiv.org/abs/2611.32478)) for static electrovacuum.
- In spherical symmetry with density that is nowhere negative, the inequality of Theorem 5 is due to R. A. Mittermeier ([Zenodo 24971805](https://doi.org/10.5281/zenodo.24971805), 8 December 2026), with an exact formula and also without equilibrium.
- The isoperimetric problem with the lapse as weight, and the fact that its solutions do not touch the horizon, are due to S. Borghini and M. Fogagnolo ([arXiv:2307.14618](https://arxiv.org/abs/2307.14618)), for noncompact slices.
- Section 10: for Λ = 0 such bounds of the mass are known. H. L. Bray ([arXiv:math/9911173](https://arxiv.org/abs/math/9911173)) has the total area of all horizons, for nonnegative scalar curvature. B. Harvie ([arXiv:2410.12203](https://arxiv.org/abs/2410.12203)) has each single outer-minimizing horizon of a static asymptotically flat space, under the timelike convergence condition, also in higher dimensions, by the inverse mean curvature flow. The part of Corollary 8 on static vacuum uses Theorem 1.4 of Borghini and Mazzieri for the large horizon. Our proof is a classical argument for capacities (coarea formula and an isoperimetric inequality), used with the weight of Theorem 2.
- Theorem 4(a) uses Theorem C of L. Ambrozio ([arXiv:1503.03803](https://arxiv.org/abs/1503.03803)).

**Theorem 1.** Most of the proof is known.
- The integral identity in the proof is Theorem 1.1 of Li and Xia ([arXiv:1603.02201](https://arxiv.org/abs/1603.02201)), for the case that the lapse vanishes on the boundary.
- The area bound for minimal surfaces of index one, with charge and genus, is inequality (5) of Cruz, Lima and de Sousa ([arXiv:1912.08600](https://arxiv.org/abs/1912.08600)).
- For static electrovacuum the bound 12π/Λ for every horizon is Remark 7.4 of de Farias ([arXiv:2611.32478](https://arxiv.org/abs/2611.32478), 24 November 2026), who proves much more in that case. For vacuum see Boucher, Gibbons and Horowitz, Shen, Chruściel and Ambrozio.
- For static vacuum with axial symmetry and exactly two horizons (slice S² × interval), B. Tian ([arXiv:2612.29932](https://arxiv.org/abs/2612.29932), 18 December 2026) proves much more: only Schwarzschild-de Sitter and Nariai space occur. In that case Theorems 1 and 4 follow from this classification.
- Maeda, Koike, Narita and Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029)) bounded already the total area of a black hole horizon and the cosmological horizon, under strong assumptions such as cosmic censorship and a suitable foliation.
- The bound 4π/Λ for black holes, without equilibrium, is due to Hayward, Shiromizu and Nakao ([arXiv:gr-qc/9309004](https://arxiv.org/abs/gr-qc/9309004)). They also report the bound 12π/Λ for cosmological event horizons as a conjecture.

What the paper adds to Theorem 1, as far as our search shows, is general matter with the null energy condition, rotation, and a proof of the topology for such matter by finite coverings. A step of the same kind is in the proof of Theorem G of de Farias, for static electrovacuum with one horizon. Apart from this we have not found these points in the literature. For the sum it adds the inequality of Theorem 2, whose proof rests on the concavity of the weighted isoperimetric profile, and its consequences. The search is described in Section 1.4 of the paper; it was limited.

## The ideas
**Each horizon.** The identity says that all horizons together have at most one unstable direction: if one horizon can be made smaller by a small deformation, none of the others can, and it can in one way only. For a surface with at most one such direction, a trick of Hersch and the Gauss-Bonnet theorem bound the area. Rotation adds only terms with the right sign.

**All horizons.** Consider all surfaces that enclose the smaller horizons together with a given integral v of the lapse, and let A(v) be the least area among them. The lapse vanishes on the horizons, so these surfaces do not touch the large horizon before the end. The null energy condition makes A(v) to the power 3/2 a concave function of v. It starts at A_b, ends at A_c, and its slope at the end is known from the geometry of the large horizon. This gives the lower bound for the difference.

**The pass.** Let v be the integral of the lapse over the region around the black holes in which the lapse is below a level. The flux of the gradient of the lapse through the boundary of this region is at most 4π times the Komar mass, and the area of the boundary is at least A(v). So the lapse can rise from zero to the pass only if the mass is large enough.

## What it does not say
- It does not prove A_b + A_c + √(A_b A_c) ≤ 12π/Λ without symmetry, except for the cases in Theorem 4(b) and Corollary 8. It does not prove that the total area is at most 12π/Λ for all matter in Theorem 3; the number 12.42 is not improved in version 2.1.
- For several small black holes near the centre of the static patch, the condition for the stronger inequality in Corollary 8 fails. We know no state for which Corollary 8 decides something that Theorems 2 to 5 leave open.
- If no horizon is larger than 4π/Λ and there are four or more, it says nothing about the total area.
- It says nothing about the entropy of matter. Bousso's N-bound ([arXiv:hep-th/0010252](https://arxiv.org/abs/hep-th/0010252)) concerns the total entropy that an observer can see. It was the motivation. The same paper derives from the generalized second law (D-bound, eq. (4.5)) that a system in asymptotically de Sitter space, black holes included, and the cosmological horizon together have at most the entropy of empty de Sitter space. The proofs here do not use the second law. The theorems agree with consequences of it and do not prove it.
- Equilibrium only, and four dimensions only. Rotating states need the (t,φ) reflection symmetry. Degenerate horizons and NUT charge are excluded, and the slice has to be compact and smooth. Compactness is necessary: Schwarzschild-de Sitter space with negative mass has a larger horizon, and a naked singularity.
- Matter with jumps, such as the surface of a star with a jump of the density, is not covered as the proof is written.

## Programs
Details are in `programs/README.txt`. Python 3.9 or newer with numpy; the second program also needs mpmath. About one second each. The proofs do not depend on them.

| Program | What it tests |
|---|---|
| `identity.py` | the pointwise identity and the lemma on rotation, exactly, on random metrics; the integrated identity on a slice without spherical symmetry and with two horizons |
| `kerr_de_sitter.py` | the lemma on rotation for Kerr-de Sitter black holes, and the index of both horizons |
| `families.py` | the bounds on 1793 random black holes with mass, rotation and charge; the index in a second way |
| `matter_spheres.py` | the integrated identity on spherical slices with matter |
| `sum_of_areas.py` | the inequalities behind Theorems 2 and 3 on random Kerr-de Sitter and Reissner-Nordström-de Sitter black holes |
| `second_variation.py` | the step that makes the profile concave, on random metrics, from areas and volumes |
| `spherical_states.py` | the identity behind Theorem 5, and the theorem on random states with negative density between the horizons |
| `lapse_pass.py` | Proposition 7 and Corollary 8 on black holes with mass, charge and rotation, and on black holes that a cosmic string holds away from the centre |

## Versions
- 2.1 (24 December 2026): Section 10 (the pass of the lapse, Proposition 7 and Corollary 8), one program, three references. The theorems, proofs and numbers of 2.0 are unchanged.
- 2.0 (24 December 2026): the sum of the areas (Theorems 2 to 5, three new programs), and credits that were missing. Theorem 1, its proof and its number are unchanged.
- 1.1 (24 December 2026): the work of Tian is credited. The theorem, its proof and the programs are unchanged.
- 1.0 (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
