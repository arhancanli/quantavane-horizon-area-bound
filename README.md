# An area bound for horizons in static and rotating spacetimes with a positive cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A positive cosmological constant Λ limits the size of horizons. Empty de Sitter space has one horizon, with area 12π/Λ. The paper shows: if the space between the horizons of a four-dimensional equilibrium state is compact and smooth, then none of the horizons is larger, and at most one is larger than 4π/Λ, whatever the shape of the state.

## Result
**Theorem.** Consider a four-dimensional solution with Λ > 0 that is static, or stationary, axisymmetric and symmetric under (t,φ) → (−t,−φ), with smooth matter that obeys the null energy condition. Let the slice between its horizons be compact, orientable and smooth, with nondegenerate horizons on which the energy density T(n,n) is not negative. Then
- every horizon is a sphere;
- at most one horizon has area larger than 4π/Λ, and that one has area at most 12π/Λ;
- the area 12π/Λ occurs only for the static patch of de Sitter space;
- if a horizon has area larger than 4π/Λ, the slice is a 3-sphere with finitely many open balls removed.

## Credits
Most of the proof is known.
- The integral identity in the proof is Theorem 1.1 of Li and Xia ([arXiv:1603.02201](https://arxiv.org/abs/1603.02201)), for the case that the lapse vanishes on the boundary.
- The area bound for minimal surfaces of index one, with charge and genus, is inequality (5) of Cruz, Lima and de Sousa ([arXiv:1912.08600](https://arxiv.org/abs/1912.08600)).
- For static electrovacuum the bound 12π/Λ for every horizon is Remark 7.4 of de Farias ([arXiv:2611.32478](https://arxiv.org/abs/2611.32478), 24 November 2026), who proves much more in that case. For vacuum see Boucher, Gibbons and Horowitz, Shen, Chruściel and Ambrozio.
- For static vacuum with axial symmetry and exactly two horizons (slice S² × interval), B. Tian ([arXiv:2612.29932](https://arxiv.org/abs/2612.29932), 18 December 2026) proves much more: only Schwarzschild-de Sitter and Nariai space occur. In that case the theorem above follows from this classification.
- Maeda, Koike, Narita and Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029)) bounded already the total area of a black hole horizon and the cosmological horizon, under strong assumptions such as cosmic censorship and a suitable foliation.
- The bound 4π/Λ for black holes, without equilibrium, is due to Hayward, Shiromizu and Nakao ([arXiv:gr-qc/9309004](https://arxiv.org/abs/gr-qc/9309004)). They also report the bound 12π/Λ for cosmological event horizons as a conjecture.

What the paper adds, as far as our search shows, is general matter with the null energy condition, rotation, and a proof of the topology for such matter by finite coverings. A step of the same kind is in the proof of Theorem G of de Farias, for static electrovacuum with one horizon. Apart from this we have not found these points in the literature. The search is described in Section 1.2 of the paper; it was limited.

## The idea
The identity says that all horizons together have at most one unstable direction: if one horizon can be made smaller by a small deformation, none of the others can, and it can in one way only. For a surface with at most one such direction, a trick of Hersch and the Gauss-Bonnet theorem bound the area. Rotation adds only terms with the right sign.

## What it does not say
- It bounds each horizon alone, not the sum over several horizons.
- It says nothing about the entropy of matter. Bousso's N-bound ([arXiv:hep-th/0010252](https://arxiv.org/abs/hep-th/0010252)) concerns the total entropy that an observer can see. It was the motivation. The theorem agrees with one consequence of it and does not prove it.
- Equilibrium only, and four dimensions only. Rotating states need the (t,φ) reflection symmetry. Degenerate horizons and NUT charge are excluded, and the slice has to be compact and smooth. This is necessary: Schwarzschild-de Sitter space with negative mass has a larger horizon, and a naked singularity.
- Matter with jumps, such as the surface of a star with a jump of the density, is not covered as the proof is written.

## Programs
Details are in `programs/README.txt`. Python 3.9 or newer with numpy; the second program also needs mpmath. About one second each. The proofs do not depend on them.

| Program | What it tests |
|---|---|
| `identity.py` | the pointwise identity and the lemma on rotation, exactly, on random metrics; the integrated identity on a slice without spherical symmetry and with two horizons |
| `kerr_de_sitter.py` | the lemma on rotation for Kerr-de Sitter black holes, and the index of both horizons |
| `families.py` | the bounds on 1793 random black holes with mass, rotation and charge; the index in a second way |
| `matter_spheres.py` | the integrated identity on spherical slices with matter |

## Versions
- 1.1 (24 December 2026): the work of Tian is credited. The theorem, its proof and the programs are unchanged.
- 1.0 (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
