# The Gimon-Hashimoto black hole in the Gödel universe of five dimensions

The neutral black hole that Gimon and Hashimoto set in the maximally supersymmetric Gödel universe of minimal supergravity in five dimensions, Phys. Rev. Lett. 91, 021601 (2003), hep-th/0304181.
The charts are written and checked by `godel_black_hole_5d.py`, and the drawings by `godel_black_hole_5d_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+,+)$, with $\sigma = d\phi + \cos\theta\,d\psi$, Gimon and Hashimoto's $\sigma_L^3$ of their eq. (4), and the Euler angles $\theta \in [0, \pi]$, $\psi \in [0, 4\pi)$, $\phi \in [0, 2\pi)$ of Barnich and Compère's eq. (17), hep-th/0501102.
Gimon and Hashimoto's eq. (2), $x_1 + ix_2 = r\cos(\theta/2)e^{i(\psi + \phi)/2}$ and $x_3 + ix_4 = r\sin(\theta/2)e^{i(\psi - \phi)/2}$, identifies $(\psi, \phi)$ with $(\psi + 2\pi, \phi \pm 2\pi)$, so those ranges are one fundamental domain.
The rotation parameter $j$ of the universe, an inverse length, the mass parameter $m$, an area, and the rotation parameter $l$ of the hole, a length, mean the same in every chart.

- `static`, coordinates $(t, r, \theta, \psi, \phi)$, is Gimon and Hashimoto's eqs. (5)-(6): $f = 1 - 2m/r^2$, $g = 2jr$, $h = j^2(r^2 + 2m)$ and $k^{-1} = 1 - 2m/r^2 + 16j^2m^2/r^2 = 1 - 2m(1 - 8j^2m)/r^2$, with $A = \frac{\sqrt3}{2}jr^2\sigma$.
- `rotating` is their eq. (28) in the same coordinates: $g = 2jr + 2ml/r^3$, $h = j^2(r^2 + 2m) - ml^2/(2r^4)$ and $k^{-1} = V = 1 - 2m/r^2 + 8jm(l + 2jm)/r^2 + 2ml^2/r^4$, with the same $A$; it is Barnich and Compère's eq. (18).
- `charged` is Wu's eqs. (3)-(7), Phys. Rev. Lett. 100, 121301 (2008), arXiv:0709.1749, with Wu's $a$ written $l$ and the charge parameter $q$, an area: at $q = 0$ Wu's $f$, $g$, $h$ and $V$ are those of the rotating chart term by term, so Wu's $a$ is Gimon and Hashimoto's $l$ and the letters have one meaning; $A = \frac{\sqrt3q}{2r^2}c\,dt + \frac{\sqrt3}{2}(jr^2 + 2jq - ql/(2r^2))\sigma$.
- `universe`, coordinates $(t, x_1, x_2, x_3, x_4)$, is Gauntlett, Gutowski, Hull, Pakis and Reall's eqs. (3.25)-(3.28), hep-th/0209114, with their $\gamma$ written $j$: $ds^2 = -(c\,dt + 2j(x_1dx_2 - x_2dx_1 - x_3dx_4 + x_4dx_3))^2 + \sum dx_i^2$ and $A = \frac{\sqrt3}{2}\omega$, the static chart at $m = 0$ under eq. (2).

Units: $t$ is a time, $r$ and $x_i$ lengths, the angles pure numbers, $m$ and $q$ areas, $j$ an inverse length and $l$ a length; $A$ is a length, the potential of Gimon and Hashimoto's eq. (1) in the chart $x^0 = ct$.

## The checks

`check_chart` checks each chart at eighteen events: two sets of parameters per chart, each outside its outer horizon at every event, three radii (or three points of flat space for the universe) and three triples of angles off the axes.

- Every chart solves Gimon and Hashimoto's eq. (1), $R_{\mu\nu} = 2F_{\mu\alpha}F_\nu{}^\alpha - \frac13g_{\mu\nu}F^2$ and $\nabla_\mu F^{\mu\nu} = \frac{1}{2\sqrt3}\epsilon^{\nu\alpha\beta\gamma\delta}F_{\alpha\beta}F_{\gamma\delta}$, with $\epsilon^{01234} > 0$ in the chart's own order: the sign of the Chern-Simons source is $+$ in all four charts.
  The check refuses if the Chern-Simons source vanished at every event.
- Wu's chart at $q = 0$ is the rotating chart, the rotating chart at $l = 0$ the static one, and the static chart at $m = 0$, pulled back along eq. (2), is the Cartesian chart of the universe, each at every event.
- A control in `_tools/test_godel_black_hole_5d.py`: the static chart with the term $16j^2m^2/r^2$ of $k^{-1}$ dropped fails Einstein's equation.
  Controls run by hand with sympy on 2026-12-15, symbolically, before the page was built: with the Chern-Simons term removed Maxwell's equation fails for the universe, the static hole and the rotating hole; with it reversed, at the orientation $\epsilon^{tr\theta\psi\phi} > 0$, it fails for the universe and Wu's hole; and with $16j^2m^2/r^2$ dropped Einstein's equation fails for the static hole.

The printed scalars: $R = 16j^2(r^2 - m)/r^2$ for the static and the rotating hole and $16j^2$ for the universe.
The Kretschmann scalars are written by powers of $1/r^2$ and checked against the computed ones when printed.
The static hole's is $2176j^4 - 4352j^4m/r^2 + 7936j^4m^2/r^4 - 1152j^2m^2(1 - 8j^2m)/r^6 + 288m^2(1 - 8j^2m)^2/r^8$, which is Tangherlini's $72r_h^4/r^8$ at $j = 0$ with $r_h^2 = 2m$; the rotating hole's has $1 - 8j^2m - 4jl$ in place of $1 - 8j^2m$, its $1/r^8$ term $96m^2(3(1 - 8j^2m - 4jl)^2 + 32j^2l^2)$, and two more terms in $l^2$; Wu's runs to $1/r^{16}$, 1,594 characters grouped by powers of $1/r^2$, against 1,986 printed whole.
The universe's is $K = 2176j^4$, which Eickhoff and Reimers print, arXiv:1801.02250; it was computed by hand-coded Riemann tensor in the Cartesian chart before the page was built, and the printer computes it again independently.

The horizon quantities of the static hole, tested on the published metric: the horizon $r_H^2 = 2m(1 - 8j^2m)$, the velocity of light surface $r_v^2 = (1 - 8j^2m)/(4j^2)$, outside it by $(1 - 8j^2m)^2/(4j^2)$, the angular velocity $\Omega_H = 4j/(1 - 8j^2m)^2$ per unit of $ct$, Klemm and Vanzo's eq. (8), hep-th/0411234 (Gimon and Hashimoto's eq. (21) prints its inverse), the area $2\pi^2\sqrt{8m^3(1 - 8j^2m)^5}$ and the surface gravity $1/\sqrt{2m(1 - 8j^2m)^3}$; and the rotating hole's horizon $r^2 = 2m$ with $g_{t\phi} = 0$ there at $l = -4jm$.

## The drawings

Every drawing takes $m = 1$, the unit of every area, and $j = 1/(8\sqrt m)$, so $8j^2m = 1/8$: the static hole's horizon is $r_H = 1.3229\sqrt m$ and its velocity of light surface $r_v = \sqrt{14m} = 3.7417\sqrt m$.
The rotating hole is drawn at $l = -4jm$, where its horizon does not rotate, with horizons $r = \sqrt{2m}$ and $\sqrt m/2$ and its velocity of light surface at $3.7471\sqrt m$; the charged hole at the same $m$, $j$ and $l$ with $q = m/4$, horizons $0.5059$ and $1.3785\sqrt m$, and $g_{\phi\phi} = 0$ at $0.2059$ and $3.5065\sqrt m$ on the equator.

- The planes of $t$ and $r$ are drawn at $\theta = \pi/2$, $\psi = 0$ with the circles of $\phi$ divided out, as the planes of BMPV's and of Gutowski and Reall's holes are.
  The quotient metric is $-(g_{tt} - g_{t\phi}^2/g_{\phi\phi})c^2dt^2 + g_{rr}dr^2$, whose null curves are the projections of the null geodesics with no angular momentum about $\phi$; it is Lorentzian only where $g_{\phi\phi} > 0$, so each box ends inside the velocity of light surface, at $3.6$, $3.6$ and $3.4\sqrt m$, and the charged box starts at $0.3\sqrt m$, above its inner zero of $g_{\phi\phi}$ and below its inner horizon.
- The Cartesian chart of the universe draws no plane: its plane of $t$ and $x_1$ through the origin has the flat metric $-c^2dt^2 + dx_1^2$, and a null geodesic launched in it at $x_1 = a \neq 0$ along $(1, \pm1, 0, 0, 0)$ has the acceleration $\mp4j$ along $x_2$, so every ray off the origin turns out of the plane.
- The conformal diagram is not drawn (`NOT_DRAWN` in `conformal.py`): the empty universe has a closed timelike curve through every event, so the future of every event is the whole universe, as for Gödel's, and the hole's spacetime has no region far from it where a boundary could be added, since outside the velocity of light surface the circles of $\phi$ are closed timelike curves.
- The embedding diagram is the moment $t = 0$ of the static chart on the equator $\theta = \pi/2$ at $\phi = 0$, the plane of $r$ and $\psi$: there $\sigma = d\phi$, so the metric is $dr^2/(1 - r_H^2/r^2) + (r^2/4)d\psi^2$, and $\psi$ runs over $4\pi$ at fixed $\phi$, so the slice sweeps $\psi$ at twice the angle drawn and each circle has the radius $r$.
  The surface is the catenoid $z = r_H\,\mathrm{arcosh}(r/r_H)$ of Tangherlini's hole of five dimensions with the horizon $r_H$, run through the bifurcation surface into the other exterior and drawn to $r = 3.5\sqrt m$.
- The moment $t = 0$ is drawn on the static chart's plane along $t = 0$; the rotating and charged holes are other members of the family than the static hole embedded, so their planes do not show it (`HIDDEN` in `slices.py` and `exceptions/godel_black_hole_5d.json`).
- The curvature figure is the published $K$ and $R$ of the static chart against $r$ from $0.5$ to $4\sqrt m$, through the horizon and past the velocity of light surface: $R = 16j^2(r^2 - m)/r^2$ changes sign at $r = \sqrt m$, inside the horizon, $K$ is positive over the range, and far away both tend to the universe's, $0.53125/m^2$ and $0.25/m$ at the $j$ drawn.
