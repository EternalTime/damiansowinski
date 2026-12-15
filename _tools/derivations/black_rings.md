# The black rings of five dimensions: two spins, dipoles, and supersymmetry

Black holes of five dimensions whose horizon is a circle times a 2-sphere, beyond the ring of one spin that the page of black Saturn charts as "Ring Coordinates, the Ring Alone".
The charts are written and checked by `black_rings.py`, and the drawings by `black_rings_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+,+)$, in ring coordinates $(t, x, y, \psi, \phi)$: $x \in [-1, 1]$ goes from the outside of each ring, $x = -1$, to the inside, $x = 1$, $y \le -1$ labels the rings about the ring's own circle, $\psi$ turns along the ring and $\phi$ about the axis of its 2-sphere, and infinity is $x = y = -1$.

- `rotating_sphere` is Figueras's eqs. (2.1)-(2.2), JHEP 07 (2005) 039, hep-th/0505244, with his $\lambda$ written $\nu$: $F(\xi) = 1 + \nu\xi + a^2\xi^2/R^2$ and $H(\xi_1, \xi_2) = 1 + \nu\xi_1 + a^2\xi_1^2\xi_2^2/R^2$, written out in the line element, and $2a/R < \nu < 1 + a^2/R^2$, his eq. (2.4).
  His $\lambda$ is written $\nu$ because at $a = 0$ the chart is the static ring, Emparan's eq. (3.1), hep-th/0402149, at $\lambda = \nu$, whose horizon is $y = -1/\nu$; `check_chart` confirms it term by term.
  The periods are his eq. (2.5), $\Delta\psi = \Delta\phi = 2\pi/\sqrt{1 - \nu + a^2/R^2}$, which make the axes $x = -1$ and $y = -1$ smooth; the axis $x = 1$ would need his eq. (2.6) instead, so a disc with a conical singularity fills the inside of the ring.
  The horizon is the larger root $y_h$ of $F(y)$, his eq. (2.11), and the ergosurface the largest root in $y$ of $H(y, x)$, his text after eq. (2.10).
  Mishima and Iguchi found the same ring, hep-th/0504018, and Iguchi and Mishima showed the two metrics equal, hep-th/0605090, section V.

- `supersymmetric` is the ring of Elvang, Emparan, Mateos and Reall, Phys. Rev. Lett. 93, 211302 (2004), hep-th/0407065 eqs. (1), (3)-(5), a solution of minimal supergravity, the action (A.1) of hep-th/0408120.
  Their $f^{-1}$ is written $H$, and $H$, $\omega_\psi$ and $\omega_\phi$ are held as names, each with the first derivatives its definition has, declared in `RATES` and checked against the definition by the reader, so that every component is a rational function of $x$, $y$ and the three names.
  The potential is their eq. (6), $\psi$ and $\phi$ have the period $2\pi$ beside their eq. (1), the horizon is $y \to -\infty$, and $g_{tt} = -1/H^2$ is negative everywhere, so the ring has no ergosurface.
  Their eq. (11), $R < (Q - q^2)/(2q)$, makes $\partial_\psi$ spacelike and frees the ring of closed timelike curves.
  The sign of the Chern-Simons term depends on the orientation; `check_susy` measures it, $+1$ with $\epsilon^{txy\psi\phi} > 0$, which the convention states.
- `dipole` is Emparan's dipole ring, JHEP 03 (2004) 064, hep-th/0402149 eqs. (3.14)-(3.16), at $N = 3$, where $\alpha^2 = 4/N - 4/3 = 0$, the dilaton is constant and the theory is Einstein-Maxwell.
  $C$ is the constant of black Saturn's ring chart, $\sqrt{\lambda(\lambda - \nu)(1 + \lambda)/(1 - \lambda)}$, printed by the same rule, and the potential is his eq. (3.16) with $k_1 = 0$, $A_\phi = \sqrt{3}DR(1 + x)/(1 - \mu x)$ with $D = \sqrt{\mu(\mu + \nu)(1 - \mu)/(1 + \mu)}$, zero on the axis $x = -1$.
  The periods are his eq. (3.20), $2\pi(1 + \mu)^{3/2}\sqrt{1 - \lambda}/(1 - \nu)$, which make the axes $x = -1$ and $y = -1$ smooth, and his eq. (3.22) with $N = 3$ balances the ring, with no conical singularity at $x = 1$; the horizon is $y = -1/\nu$, the inner horizon $y \to -\infty$, and the ergosurface $y = -1/\lambda$.
  Its Kretschmann scalar is printed as one expanded numerator over a factored denominator, `dipole_scalar`.

Units: $t$ is a time, $x$, $y$ and the angles pure numbers, $R$, $a$ and $q$ lengths, $Q$ an area, $H$ a pure number and $\omega_\psi$ and $\omega_\phi$ lengths, and $\lambda$, $\nu$, $\mu$, $C$ and $y_h$ pure numbers.

## What each ring cost to print

A chart goes on the page if its one-time print takes under an hour of processor time and its field equations check at events, with a control that fails; the page's whole check does not print it again.
The times are wall and processor seconds of `print_charts.py --metric black_rings --system <id>`, under load averages between 26 and 90 on a machine shared with other work.

- `rotating_sphere`: 117 s wall, its slowest step Riemann ulll at 20 to 25 s; its Kretschmann scalar has 3,467 characters and the chart 0.57 MB.
- `supersymmetric`: 832 s wall and 830 s processor, the check 26 s, the tensors 750 s (Riemann ulll 215 s, Weyl ulll 240 s) and the scalars 56 s; its Kretschmann scalar has 29,451 characters and the chart 6.1 MB.
  With $f^{-1}$ alone held, the Ricci tensor alone took 741 s and the Kretschmann scalar had a numerator of 1,764 terms; with $f$, $\omega_\psi$ and $\omega_\phi$ free, as black Saturn's Weyl chart leaves its functions, the Kretschmann scalar ran to 407,502 characters.
- `dipole`: 911 s wall and 907 s processor, the check 24 s, the tensors 577 s and the scalars 308 s; its Kretschmann scalar has 88,266 characters and the chart 2.5 MB.
  For general $N$, with the powers $(1 - \mu x)^{N/3}$ and $(1 - \mu y)^{N/3}$ held as names, one Ricci component alone ran to 361,989 characters, and the run was stopped at 21 minutes.
- The doubly spinning ring of Pomeransky and Sen'kov, hep-th/0612005 eqs. (1)-(3), is described in the History and not charted.
  Written as Emparan and Reall write it, 0801.3471 eqs. (57)-(59), with $H(x, y)$, $H(y, x)$, $F(x, y)$, $F(y, x)$ and $J(x, y)$ held as names with declared rates, its chart read and checked: the declared rates agree with the definitions, its Ricci tensor vanishes to $4 \times 10^{-45}$ at eight events of two balanced rings, and with the bracket of $F$ read as $(1 - \nu)^2 - \lambda^2(1 + \nu)$ it reaches 853.
  Its tensors had not finished after 3,600 s wall and 3,573 s processor, when the print stopped them and wrote nothing.
  With its seven functions left free, the Riemann tensor alone took 864 s of processor time and the Ricci tensor had not finished at 900 s.
  Chruściel, Cortier and García-Parrado computed its Kretschmann scalar "by simplifying an expression of 120Mb size for about 12 hours on a desktop computer", 0911.0802, section 5.5.

The metric file with the three printed charts is 9.5 MB.
The page has no tag "vacuum": the build decides that tag from every chart, and the dipole and supersymmetric charts are not vacuum.

## The checks

`check_chart` checks each chart before it is written, in forty digits:

- `supersymmetric`, by `check_susy`: $R_{\mu\nu} = 2F_{\mu\alpha}F_\nu{}^\alpha - \frac{1}{3}g_{\mu\nu}F^2$ and $\sqrt{-g}\,\nabla_\mu F^{\mu\nu} = \frac{1}{2\sqrt{3}}\tilde\epsilon^{\nu\alpha\beta\gamma\delta}F_{\alpha\beta}F_{\gamma\delta}$, with $\tilde\epsilon^{txy\psi\phi} = 1$, at nine events, three each of three rings with $R < (Q - q^2)/(2q)$, with the held names written out; the sign of the Chern-Simons term is the same, $+1$, at every event.
- `dipole`, by `check_dipole`: $R_{\mu\nu} = \frac{1}{2}\left(F_{\mu\alpha}F_\nu{}^\alpha - \frac{1}{6}g_{\mu\nu}F^2\right)$ and $\nabla_\mu F^{\mu\nu} = 0$ at six events, three each of two rings; and at $\mu = 0$ and $\lambda = \nu$ it is Emparan's static ring, term by term.
- `rotating_sphere`: it is a vacuum, every component of its Ricci tensor exactly zero; at $a = 0$ it is Emparan's static ring at $\lambda = \nu$, term by term; and $g^{yy}$ vanishes at $y_h$ for two rings, $R = 2$, $a = 1/2$, $\nu = 3/5$ and $R = 1$, $a = 1/5$, $\nu = 9/10$, at three values of $x$.

Checked by hand with sympy and mpmath on 2026-12-15, before the page was built:

- Each of the four rings, the two-spin ring, Figueras's, Emparan's dipole ring at $N = 1, 2, 3$ with its dilaton, and the supersymmetric ring with its Chern-Simons term, solves its field equations at points to 38 digits or better, and each fails with one term changed.
- The two-spin ring's angular velocities, temperature, mass and spins agree with Elvang and Rodriguez's eqs. (4.6)-(4.10), 0712.2425, to 12 to 15 digits for three sets of parameters, and its ergosurface crosses the inner axis $y = -1$ only for $\lambda + \nu > 1$.
- The supersymmetric ring has no closed timelike curves for $R < (Q - q^2)/(2q)$: past it $g_{\psi\psi}$ tends to $L^2 < 0$ deep in the throat.

`_tools/test_black_rings.py` tests the dipole ring against Einstein-Maxwell theory with the potential of its convention, and the supersymmetric ring against minimal supergravity with its Chern-Simons term and the sign its convention states, each on the published metric at an event off the axes to 30 digits, each with a control that fails: the dipole's potential 11/10 times larger, and $q^2/(4R^2)$ in $H$ written $q^2/(3R^2)$.
It tests Figueras's chart against his section 2 on the published metric, with $c = G = 1$, for the drawings' ring and for $R = 2$, $a = 1/2$, $\nu = 3/5$:

- the published Ricci tensor vanishes at an event off the axes to 30 digits, and with $a^2x^2y^2/R^2$ in $H$ written $axy/R$, unsquared, it does not;
- the axes $x = -1$ and $y = -1$ are smooth with the period of his eq. (2.5), and $x = 1$ needs his eq. (2.6), another period;
- the horizon area of his eq. (2.15), $A_H = 8\pi^2R^3\nu/((1 - \nu + a^2/R^2)\sqrt{y_h^2 - 1})$, by quadrature at $y = y_h$; the angular velocity $-g_{t\phi}/g_{\phi\phi}$ at the horizon, the same at every $x$, in the angle of period $2\pi$, against the size of his eq. (2.17); the temperature $\kappa/2\pi$ with $\kappa$ the limit of $\sqrt{g^{yy}}\,\partial_yN$, $N^2 = -(g_{tt} - g_{t\phi}^2/g_{\phi\phi})$, against his eq. (2.18); the mass from $g_{tt} = -1 + \mu/r^2$ with $r^2 = 2R^2/(x - y)$, his eq. (2.7)-(2.8), and $M = 3\pi\mu/8$, against his eq. (2.10); the spin from $g_{t\phi}$ far away against the size of his eq. (2.10); and his Smarr relation, eq. (2.19).

Figueras's eqs. (2.10) and (2.17) each print a minus sign, which cancels in his eq. (2.19); in the metric as he writes it, and as the page prints it, the horizon and the frames far away both turn toward $+\phi$ for $a > 0$, $g_{t\phi} < 0$ outside the ring, so the tests compare sizes and require the angular velocity and the dragging to share a sign.

## The drawings

Every drawing of Figueras's ring takes $R = 1$, the unit of every length, $a = R/5$ and $\nu = 1/2$, so $2a/R = 2/5 < \nu < 1 + a^2/R^2$ and $1 + \nu y + a^2y^2/R^2 = (y + 5/2)(y + 10)/25$: the horizon is $y_h = -5/2$ and the inner root $y = -10$.
On the axes $x = \pm 1$ the ergosurface meets the horizon, and on the equator $x = 0$ it is $y = -1/\nu = -2$.
The period of $\psi$ and $\phi$ is $2\pi/\sqrt{27/50}$.

- The spacetime diagram is the plane of the ring outside it, $x = -1$ at $\psi = \phi = 0$, in $t$ and $y$ from the horizon to infinity, $y = -1$.
  $x = -1$ is the axis of $\phi$ and $\psi = 0$ a plane of the reflection $\psi \to -\psi$, under which the metric does not change, so the plane is totally geodesic, its null geodesics stay in it, and $g_{t\phi} = 0$ there.
  The plane $x = 1$ is the disc with the conical singularity and is not drawn; the equator $x = 0$ is no plane of symmetry, so null geodesics launched in it leave it.
- The dipole ring and the supersymmetric ring are drawn on the same plane, $x = -1$ at $\phi = 0$, where each turns along $\psi$ alone, $g_{t\phi} = 0$, in $t$ and $y$ with the circles of $\psi$ divided out, so that the rays are the projections of the null geodesics with no angular momentum along $\psi$.
  The dipole ring is balanced, at $\nu = 1/2$, $\mu = 1/7$ and $\lambda = 61/67$, which satisfy his eq. (3.22) at $N = 3$: $(3/64)(64/27) = 1/9$; its horizon is $y = -2$ and its ergosurface $y = -67/61$.
  The supersymmetric ring has $R = 1$, $Q = 5R^2$ and $q = R$, inside the bound $R < (Q - q^2)/(2q) = 2R$, and on this plane $H = y^2/4 - 2y - 5/4$, positive; its horizon lies down the throat at $y \to -\infty$, outside the window $-6 \le y \le -1$.
  The supersymmetric ring's published $g^{tt}$, written in the held names, is $0/0$ on the axis, where the factor $1 - x^2$ of $\omega_\phi$ stands inside the name, so its cones are oriented by $\partial_t$, timelike everywhere since $g_{tt} = -1/H^2$; on that axis the frames are dragged around $\phi$, $\Gamma^\phi{}_{ty}$ finite where $\partial_\phi$ is the zero vector, so `null_rays.py` drops the acceleration along a held coordinate whose circle has shrunk for this view alone, which `black_rings_drawings.py` declares in its `SHRUNK_AXES`.
  Neither plane contains the moment of the embedding diagram, which is a moment of Figueras's ring, as `exceptions/black_rings.json` records.
- The conformal diagram is not drawn: Figueras extends the chart through the outer horizon only, his section 2.2, no source gives the ring's maximal extension, and its curvature singularity, $H(x, y) = 0$, depends on $x$, so the causal structure of the whole spacetime lies in no one plane.
- The embedding diagram is the equator of the 2-sphere at $t = 0$, $x = 0$, $\phi = 0$: the surface of $y$ and $\psi$, swept with $\psi = \sqrt{50/27}$ times the drawn angle, whose circles have the radius $R\sqrt{50/27}\sqrt{1 - 1/y^2}$ from the throat at the horizon, $\sqrt{14/9}\,R$, to the axis $y = -1$ of $\psi$, where it ends smoothly, $d\rho/ds \to 1$, with the period of eq. (2.5).
  There $g_{yy} - (d\rho/dy)^2 = R^2(1/F(y) - (50/27)/y^2)/(y^2(y^2 - 1))$ with $F(y) = 1 + \nu y + a^2y^2/R^2$, positive between the horizon and the axis, so the surface embeds everywhere; the slice passes through the bifurcation surface into a second copy.
  On the axis $x = -1$ the embedding program would read $g_{xx}$, infinite there, before the tangent removes it, so the plane of the ring is drawn as the spacetime diagram and the equator is embedded.
  The moment $t = 0$ is marked on the spacetime diagram along the same $y$.
- The curvature figure is the published Kretschmann scalar over the box of $y$ from the horizon to $-1$ and $x$ from $-1$ to $1$, on a signed logarithmic scale from $-10^3$ to $10^3$ in units of $1/R^4$, linear within $10^{-2}$; the ring is a vacuum and publishes $R = 0$.
  On the horizon $K$ is $-553/R^4$ at the pole $x = 1$, $-104/R^4$ at $x = -1$ and $570/R^4$ at the middle $x = 0$, and it tends to zero at infinity; `curvature.py` checks the signs, and the map at forty cells in forty digits.
- Its second view is the supersymmetric ring's published Kretschmann scalar at the ring of its spacetime diagram, $R = 1$, $Q = 5R^2$ and $q = R$, over $y$ from $-5$ to infinity and $x$ from $-1$ to $1$, on a logarithmic scale from $10^{-5}$ to $10$ in units of $1/R^4$; it is drawn in 31 s.
  $K$ is positive at every cell, from $5 \times 10^{-5}$ near infinity to $7.8$, and down the throat it tends to $76/q^4$: $75.99998/q^4$ at $y = -10^8$ for this ring, and $76/q^4$ to seven digits there for $(R, Q, q) = (1, 5, 4/5)$ and $(2, 9, 3/2)$; `curvature.py` checks the sign, the limit, zero at infinity, and the map at forty cells.
