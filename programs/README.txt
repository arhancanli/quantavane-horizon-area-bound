Programs for "Area bounds for horizons in static and rotating spacetimes with a positive cosmological constant"
(Arhan Canli, Quantavane), version 3.1
https://github.com/arhancanli/quantavane-horizon-area-bound

Python 3.9 or newer with numpy; kerr_de_sitter.py also needs mpmath (python3 -m pip install numpy mpmath). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or the number of failed checks and an exit code different from zero.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong formulas, wrong bounds or wrong parameters that it has to reject.

Theorem 1 (unchanged since version 1.0)

1. python3 identity.py
   Exact rational arithmetic with truncated power series: the pointwise identity (4) with the source term for u with tr P not zero,
   on random 3-metrics, and Lemma 1 on random 4-metrics with the (t,phi) symmetry. Floating point: identity (3), with the source term,
   on a slice [0,pi] x S^2 without spherical symmetry. Controls: no term with S; opposite sign of e(w)^2.

2. python3 kerr_de_sitter.py
   Lemma 1 on four slices by finite differences with 40 digits, and the lowest eigenvalues of -Lap - Ric(nu,nu) on both horizons.
   Controls: opposite sign of e(w)^2; two sets of parameters without a black hole; the round sphere with eigenvalues -2, 0, 4.

3. python3 families.py
   The bounds of Theorem 1, the bound with charge and the bound (7) on random black holes; the index of the horizons from closed
   formulas. Control: a wrong bound; parameters without a black hole.

4. python3 matter_spheres.py
   Identity (3) on four spherical slices with a black hole horizon, a cosmological horizon and matter, by a Chebyshev method.
   Control: no term with S.

The sum of the areas (added in version 2.0)

5. python3 sum_of_areas.py
   The inequalities (S1), (S2) and (S5) on random Kerr-de Sitter and Reissner-Nordstrom-de Sitter black holes; equality for
   Schwarzschild-de Sitter; the number 12.42 of Theorem 3. Controls: each inequality in a slightly stronger, wrong form.

6. python3 second_variation.py
   Formula (S4), the step that makes the profile concave, on random metrics without the symmetry of the known solutions. The second
   variation is computed directly from areas and volumes. Control: the formula without the term |h|^2 V.

7. python3 spherical_states.py
   Identity (S6) for arbitrary functions, and Theorem 5 on random spherical states with walls and with negative density between the
   horizons. Controls: the identity without its last term; walls that violate the null energy condition.

The pass of the lapse (added in version 2.1)

8. python3 lapse_pass.py
   Inequality (S7) and Corollary 8 of Section 10 for Schwarzschild-, Reissner-Nordstrom- and Kerr-de Sitter black holes, and for the
   de Sitter C-metric: a black hole, neutral or charged, that a cosmic string holds away from the centre, with a low pass between it and
   the large horizon. (The string is singular: these are limits of the states in the paper and not such states themselves.)
   Equality for Schwarzschild-de Sitter. The largest value of tau, and the pass for two equal black holes in the last
   remark. Controls: a left side larger by 1 percent; a strut of negative energy in place of the string; 0.1510 in place of 0.1513.

Programs 1, 2 and 4 share no code, and programs 5 to 8 share no code with each other or with programs 1 to 4. Programs 2 to 8 and
part C of program 1 use floating point arithmetic, and so do programs 9 (except part E) and 10. They are tests and not proofs.

The total area (added in version 3.0, Section 11)

9. python3 total_area.py
   Theorem A(a), Lemma 9, (T2) and Proposition 10 on Schwarzschild-, Reissner-Nordstrom- and Kerr-de Sitter black holes, on spherical
   states with walls and with density of any sign between the horizons, and on de Sitter C-metrics (see program 8), where the large
   horizon is not round and is cut into two parts. The disc estimate behind (T4) on random surfaces of revolution. Exact arithmetic:
   the signs behind the mean over half spheres, the comparison on five intervals in the proof of Theorem A(c), the algebra of (T7).
   Controls: walls without the null energy condition; black holes with an area that is too large; a wrong interval; the weaker constant
   12.026 that a linear profile gives in (T6), with (S1) as it is.

10. python3 small_horizons.py
   The states of Theorem B: the piece with one black hole, the smoothing layer as a differential equation with its two parameters, the
   signs of S and of Lap V + 3 V, and the room for the pieces in the round sphere. Controls: a wrong formula in the layer; a radius that
   is too large.

Any number of horizons, and the identity in vacuum (added in version 3.1, Section 12)

11. python3 any_number.py      (standard library only)
   The identity (U1) on Schwarzschild-de Sitter metrics with rational radii, for random polynomials w, in exact arithmetic; with the
   boundary values of (U2) both sides are exactly 0. The algebra from (U1) to (U2). Floating point: the smoothing layer of the states in
   Section 12.3, with the signs of R - 6, S and Lap V + 3 V divided by the step function, the room for the pieces, and the total area.
   The numbers of horizons from which on 24 pi/Lambda and 32 pi/Lambda are better than the older bounds.
   Controls: the wrong sign of w at the black hole; Hess w in place of P; charged black holes, for which the identity fails and holds
   again with the term that contains the derivative of the scalar curvature; a layer in which only the lapse is changed.
   Theorem C itself is not tested: the program does not look for minimal surfaces.
