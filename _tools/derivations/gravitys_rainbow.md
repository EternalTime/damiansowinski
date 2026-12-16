# Gravity's rainbow: derivation notes

Magueijo and Smolin's rainbow metrics (gr-qc/0305055), in which the metric depends on the energy $E$ of the particle that probes it through two functions $f$ and $g$ of $E/E_P$.
At a fixed $E$ both functions are constants, so each chart holds $f$ and $g$ as two positive, dimensionless constant parameters, and no check of the site has to take a free function of a parameter.
$E$, $f$, $g$ and $E_P$ each have one meaning on every chart: $E$ the energy of the probe, a parameter of each chart that its convention names; $f$ and $g$ the rainbow functions of time and of space at that energy, one description on all three charts; and $E_P$ the Planck energy, defined once in the shared convention.
Factors of $c$ are explicit, and every chart takes its components in $x^0 = ct$.
The tags 'flat' and 'vacuum' came off and 'stationary' went on by the charts' facts (`metric_tags.py`, enforced by `build_mfs_data.py`): the Friedmann member is neither flat nor a vacuum, and the flat and Schwarzschild members are static.

## The charts

- `cartesian`, the flat member, Magueijo and Smolin's (12) and Kimberly, Magueijo and Medeiros's flat rainbow metric: $ds^2 = -c^2dt^2/f^2 + (dx^2 + dy^2 + dz^2)/g^2$.
  Its components are constants, so its Riemann tensor vanishes for every $f$ and $g$, and its scalars are $R = 0$ and $K = 0$.
  At each $E$ it solves Magueijo and Smolin's field equations in vacuum with no cosmological constant.
- `schwarzschild`, the Schwarzschild member, their (44): $ds^2 = -(1 - r_s/r)c^2dt^2/f^2 + dr^2/(g^2(1 - r_s/r)) + r^2d\Omega^2/g^2$, with $r_s = 2GM/c^2$ taken with Newton's constant at $E = 0$.
  In $T = t/f$ and $R = r/g$ it is Schwarzschild's metric of radius $r_s/g$, so at each $E$ it solves Einstein's vacuum equations, which are Magueijo and Smolin's in vacuum with no cosmological constant.
  The horizon is at $r = r_s$ for every $E$, its area is $4\pi r_s^2/g^2$, and the surface gravity of $\partial_t$ is $c\,g/(2fr_s)$, so the temperature is $g/f$ times its value at $f = g = 1$.
  Its scalars are $R = 0$ and $K = 12r_s^2g^4/r^6$.
- `friedmann`, the Friedmann member, their cosmological metric (17): $ds^2 = -c^2dt^2/f^2 + a^2(t)\left(dr^2/(1 - kr^2) + r^2d\Omega^2\right)/g^2$, with $a$ dimensionless and a dot on $a$ for $d/d(ct)$.
  Its Einstein tensor is diagonal, with $G^t{}_t = -3(f^2\dot a^2 + kg^2)/a^2$ and $G^i{}_i = -(f^2(2a\ddot a + \dot a^2) + kg^2)/a^2$, so with a perfect fluid at rest it solves Magueijo and Smolin's field equations, Newton's constant and the cosmological constant taken at $E$, when $a$ obeys their Friedmann equations at $E$.
  My computation gives $(\dot a/a)^2 = 8\pi G(E)\rho/(3c^2f^2) - kg^2/(f^2a^2) + \Lambda(E)/(3f^2)$ with $\dot a = da/d(ct)$ and $\rho$ the density of mass; the printed (27) and (28) carry no $1/f^2$ on the cosmological term, so the convention names their equations at $E$ and writes none of them.
  Its scalars are $R = 6(af^2\ddot a + f^2\dot a^2 + g^2k)/a^2$ and $K = 12(a^2f^4\ddot a^2 + f^4\dot a^4 + 2f^2g^2k\dot a^2 + g^4k^2)/a^4$.

At $f = g = 1$ the three charts are the live `minkowski` Cartesian chart, the live `schwarzschild` spherical chart and the live `frw` comoving chart, which `_tools/test_gravitys_rainbow.py` holds.

## The checks (gravitys_rainbow.check)

- `cartesian`: the Ricci tensor vanishes; a control with the lapse $1 + x^2$ in $g_{tt}$ is not flat, so the check has teeth.
- `schwarzschild`: the Ricci tensor vanishes; the chart is Schwarzschild's metric of radius $r_s/g$ pulled back by $T = t/f$ and $R = r/g$; the horizon's area is $4\pi r_s^2/g^2$ and its surface gravity $c\,g/(2fr_s)$; a control with $(1 - r_s/r)^2$ in $g_{rr}$ is not Ricci flat.
- `friedmann`: $G^t{}_t$ and $G^i{}_i$ are the two Friedmann equations at $E$ above and the off-diagonal components vanish; a control without the $f^2$ disagrees.

## The drawings (gravitys_rainbow_drawings.py)

Every drawing is made at a probe energy with $f = 1$ and $g = 1/2$, where light moves at $c\,g/f = c/2$: Ali's choice $f = 1$, $g = \sqrt{1 - \eta(E/E_P)^n}$ takes these values at $\eta(E/E_P)^n = 3/4$.
At $f = g$ the speed of light is $c$, and every drawing would be the live page's own, so the drawings take $f \neq g$.

- Spacetime diagrams, one for each chart.
  The flat member's plane of $t$ and $x$ ($y = z = 0$), where every ray has $dx/dt = \pm c\,g/f$.
  The Schwarzschild member's equatorial plane of $t$ and $r$ at $r_s = 1$, from the horizon to $r = 7r_s$; $\theta = \pi/2$ is fixed by $\theta \to \pi - \theta$ and $\phi = 0$ by $\phi \to -\phi$, so the plane is totally geodesic, and on it $dr/dt = \pm c\,(g/f)(1 - r_s/r)$.
  The Friedmann member's plane of $t$ and $r$ for a flat universe of dust: the pressure $G^r{}_r = 0$ is $f^2(2a\ddot a + \dot a^2) = 0$ at $k = 0$, so $a$ is the dust solution for every $f$, started from $a = 1$ and $c\,\dot a = H_0$, and the rays have $dr/dt = \pm c\,g/(fa)$.
- Embedding diagram, one view: the equatorial slice $t = 0$ of the Schwarzschild member, each circle of radius $r/g$ and the radial distance $dr/(g\sqrt{1 - r_s/r})$, Flamm's paraboloid scaled by $1/g$ with a throat of radius $r_s/g = 2r_s$, drawn through the throat into a second exterior out to $r = 6r_s$ on each sheet.
  It is marked on the Schwarzschild member's plane alone; `slices.FLAT` gives the flat and Friedmann members' planes no moment, since each is another spacetime, and `exceptions/gravitys_rainbow.json` holds that reason for the `Slices` tests.
- Curvature figure, by `curvature.py` from the stored scalar: the Schwarzschild member's $K$ from the horizon to $r = 6r_s$ at $g = 1/2$, beside its value at $g = 1$, Schwarzschild's, with the check that the first is $g^4 = 1/16$ of the second at every $r$.
  The flat member's scalars vanish, and the Friedmann member's depend on a scale factor the chart leaves free, so neither has a curve.

`NOT_DRAWN` holds the conformal diagram: at each probe energy the three charts are Minkowski's, Schwarzschild's and Friedmann's with $t$ scaled by the constant $1/f$ and every length by the constant $1/g$, so each conformal diagram is the one drawn for Minkowski space, the Schwarzschild exterior and the Friedmann universe.
