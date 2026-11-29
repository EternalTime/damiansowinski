# Black hole bound states, Denef's molecules of black holes

The sources are Frederik Denef (JHEP 08 (2000) 050, hep-th/0005049) and Brandon Bates and Frederik Denef (JHEP 11 (2011) 127, hep-th/0304094, "BD" below, whose equation numbers are the preprint's).
The theory is N = 2 supergravity with one vector multiplet, type IIA string theory on a torus of six dimensions made of three equal tori of two dimensions (BD 2.2).
Its gauge charges are $(u, q, p, v)$, of the D0, D2, D4 and D6 branes, with the period vector $(1, 3\tau, -3\tau^2, -\tau^3)$, $\tau = b + ia$ and $G = \ell_P^2$ with $\hbar = c = 1$.

## Step 1. The charts and their sources

BD (3.4) is $ds^2 = -e^{2U}(dt + \omega)^2 + e^{-2U}d\mathbf{x}^2$ with $e^{-2U} = \Sigma(H)$, where $4\pi\Sigma(Q)$ is the horizon area of charge $Q$, and (4.10) is $\Sigma^2 = 3p^2q^2 + 4p^3u + 4q^3v + 6uqpv - u^2v^2$.
The harmonic functions are (4.12) and (4.13), $u = \sum_s u_s/r_s - c_u$ and so on, and the constants (4.14) are $(2/\sqrt{8a^3})\,\mathrm{Im}\,e^{-i\alpha}(\tau^3, -\tau^2, -\tau, 1)$ at infinity.
The cylindrical chart is (3.4) for two centres on the axis with $\Sigma$ and $\omega_\phi$ free in every tensor, so no component assumes a field equation, as the cylindrical chart of `israel_wilson_perjes` has $W$ and $\omega$ free.
The spherical chart is the same about the midpoint, BD (4.19) to (4.21), also with the two functions free.
The single hole is BD's D0-D4 hole of charges $u$ and $p$, $\Sigma = 2\sqrt{p^3u}$, $u = \hat u/r + \sqrt{a^3/2}$, $p = \hat p/r + 1/\sqrt{2a}$, printed with $H_u = u\sqrt{2/a^3}$ and $H_p = p\sqrt{2a}$, which are 1 far away.
It is `string_bh_three_four_charges`'s four charge hole at $r_2 = r_3 = r_4$.
A Cartesian chart, with $\Sigma$ and three components of $\omega$ free in three coordinates, is not published, as for `israel_wilson_perjes`.
A hole on its own in the limit toward its horizon is Bertotti and Robinson's, which its page has.

## Step 2. Slips of the preprint

The second charge of BD's example is printed $(0, 4, 0, 1)$.
The values it states, $D(\Gamma_2) = 16$, $D(\Gamma_1 + \Gamma_2) = -125$, $\langle\Gamma_1, \Gamma_2\rangle = 19$, the attractor point $i/2$, (4.15), and the separation 4.29899, all follow from $(0, 1, 0, 4)$, and $(0, 4, 0, 1)$ gives 256, 400, 16, $2i$ and a negative distance.
The page prints $(0, 1, 0, 4)$.
BD (4.25) has the sign of the Dirac potential opposite to (3.8), and the Einstein equations hold with (3.8)'s.
BD's far form of $\omega$ after (4.21) has the sign opposite to that of the function (4.21), which is $-\kappa\sin^2\theta/r$ far away, so the angular momentum points from the second hole to the first, as Denef's (7.26) and (7.27) have it.

## Step 3. The field equations and the checks

`Numeric.ricci` in `black_hole_bound_states.py` holds $\frac12 M_{AB}F^A_{\mu\rho}F^{B}{}_\nu{}^\rho + (3/2a^2)\,\mathrm{Re}\,\partial_\mu\tau\,\partial_\nu\bar\tau$, the scalar's stress with $g_{\tau\bar\tau} = 3/4a^2$, $A = 2e^U\mathrm{Re}(e^{-i\alpha}\Omega)(dt + \omega) + A_d$ with $dA_d = *dH$, and $M_{AB} = 2\,\mathrm{Re}(Z_A\bar Z_B + g^{\tau\bar\tau}D_\tau Z_A\bar D_{\bar\tau}\bar Z_B)$.
`_on_the_pair` evaluates the chart's Einstein tensor, with $\Sigma$ and $\omega$ those of the example, at three points in 34 digits, against that stress, and finds every component within $10^{-16}$.
The single hole is held to `string_bh_three_four_charges`'s four charge chart at equal charges and to $\Sigma = 2\sqrt{p^3u}$.
`_tools/test_black_hole_bound_states.py` holds what the page states: the quartic at the charges, the constants, the separation, the mass, the areas, the axis with no string, the far form of $\omega$, no closed timelike curve at 40000 points, and the drawings' numbers.

## Step 4. What is drawn

Two pairs are drawn, of BD's charges $(4, 0, 1, 0)$ at $z = -l$ and $(0, 1, 0, 4)$ at $z = l$.
The first is BD's example, $\tau = 1 + i/4$, with $l = 38\sqrt{1853}/761 = 2.1495\,\ell_P$, so the distance is 4.29899.
The second has $\tau = (24 + 7i)/25$, of modulus 1: for a modulus of 1 the exchange $(u, q, p, v) \to (v, p, q, u)$ with $z \to -z$ is a symmetry, $c_u = c_v$ and $c_q = c_p$, so $\Sigma$ and $\omega$ are even in $z$ and the midplane is reflected onto itself.
It is drawn only where that symmetry is needed, on the midplane, where the rays of no angular momentum then stay.

The axis, the midplane and the equator of the single hole are the planes of the spacetime diagrams.
The axis is at 24 $\ell_P$ on a side, since the light's speed $c/\Sigma$ there falls to $c/20.8$ midway between the holes and to zero at them, and the plot would otherwise be a vertical bundle.
The midplane has $\phi$ divided out; the angular momentum there shows in the turning of the rays.
The single hole is drawn at the charges of the first hole with $\tau = i/2$ far away, where $r_u = 16$ and $r_p = 1$.

The conformal diagrams are the axis between the holes, whose four edges are horizons, and the axis beyond a hole, whose left edges are its horizon.
With $r_* = \int\Sigma\,dz$ running over the whole line between the horizons, and diverging at both, the first is the full diamond; beyond the hole it runs from the horizon to infinity.
The region behind a horizon is not drawn, since neither article continues the solution past one.

The embedding diagrams are the plane $z = 0$ midway between the holes of the first pair, the midplane of the second, and the equator of the single hole.
On $z = 0$ both distances are $s = \sqrt{\rho^2 + l^2}$, so $\omega = -\kappa\rho^2/(s^2(s + l))$, and the circle has the circumference radius $\sqrt{\Sigma\rho^2 - \omega^2/\Sigma}$.

The curvature figure is `curvature.py`'s from the stored scalars: the Kretschmann and the Ricci scalars of the first pair over the half plane of $\rho$ and $z$, and both along $r$ for the single hole.
The Ricci scalar is $(3/2a^2)|\partial\tau|^2/\Sigma$ of the scalar field, so it is positive and zero at a horizon, where the metric is that of $\mathrm{AdS}_2\times S^2$ of radius $2\,\ell_P$ and $K = 1/2\,\ell_P^4$.

No view is left out: the spacetime diagram of every chart, the conformal diagram and the embedding and curvature figures are drawn.
