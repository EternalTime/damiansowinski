# The football shaped extra dimensions

Flat space of four dimensions times a sphere with a wedge cut out between its poles, a brane of three space dimensions at each pole, of Carroll and Guica, hep-th/0302067.
The charts are written and checked by `football_extra_dimensions.py`, and the drawings by `football_extra_dimensions_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+,+,+)$.
The radius $a$ of the sphere, the fraction $\alpha$ of a full turn left around a brane, the cosmological constant $\Lambda$ of six dimensions, the tension $\sigma$ of a brane, the gravitational constant $G_6$ of six dimensions and the deficit angle $\delta = 8\pi G_6\sigma/c^4$ mean the same in every chart.
The Einstein-Maxwell charts take the stress $F_{\mu\alpha}F_\nu{}^\alpha - \frac14g_{\mu\nu}F^2$ with $8\pi G_6/c^4$ in front, so a magnetic field $B$ enters as $8\pi G_6B^2/c^4$, an inverse area; this is Carroll and Guica's $\kappa b^2$ with $\kappa = 8\pi G_6/c^4$.

- `football`, coordinates $(t, x, y, z, \theta, \phi)$, is Carroll and Guica's eqs. (2), (8) and (24), Navarro's eq. (4) with flat branes: $ds^2 = -c^2dt^2 + dx^2 + dy^2 + dz^2 + a^2(d\theta^2 + \alpha^2\sin^2\theta\,d\phi^2)$, $\phi \in [0, 2\pi)$, with $F = Ba^2\alpha\sin\theta\,d\theta\wedge d\phi$, $\Lambda = 1/(2a^2)$ and $8\pi G_6B^2/c^4 = 1/a^2$.
  The deficit $\delta = 2\pi(1 - \alpha) = 8\pi G_6\sigma/c^4$ is their eqs. (21)-(23), and the tension enters nothing else: $\Lambda$ and $B$ are fixed by $a$ alone.
  The area of the football is $4\pi\alpha a^2$, so the gravitational constant on the branes is $G_6/(4\pi\alpha a^2)$, which Nilles, Papazoglou and Tasinato use.
  At $\alpha = 1$ the chart is the published chart of `cremmer_scherk`, which gets no chart here.
- `conformal_plane`, coordinates $(t, x, y, z, \rho, \phi)$, is Carroll and Guica's eqs. (14) and (20), $\psi(\rho)(d\rho^2 + \rho^2d\phi^2)$ with $\psi = 4\alpha^2a^2/(\rho^2(u + u^{-1})^2)$ and $u = (\rho/a)^\alpha$, their $r$ written $\rho$ and their $r_0$ set to $a$.
  Under $u = \tan(\theta/2)$ it is the football chart, and the uniform field is $F = 4B\alpha^2a^2u^2\,d\rho\wedge d\phi/(\rho(1 + u^2)^2)$.
  The chart holds $u$ as a name with its slope $du/d\rho = \alpha u/\rho$ declared, so every value is rational in $u$ and $\rho$.
- `de_sitter_branes`, the football's coordinates, is Navarro's eqs. (4)-(5), hep-th/0302129, his $e^{Ct}$ written $e^{2Ht}$ and his $R_0$ written $a$: the Einstein tensor is $-(3H^2/c^2 + 1/a^2)$ on the four large dimensions and $-6H^2/c^2$ on the sphere, so with the Einstein-Maxwell stress $H^2/c^2 = (\Lambda - 8\pi G_6B^2/(2c^4))/6$ and $1/a^2 = \Lambda/2 + 3(8\pi G_6B^2/c^4)/4$, which is $\Lambda = 1/(2a^2) + 9H^2/(2c^2)$ and $8\pi G_6B^2/c^4 = 1/a^2 - 3H^2/c^2$.
  Vinet and Cline's eq. (3), hep-th/0501098, gives the same.
  At $H = 0$ the chart is the football; $H^2 \le c^2/(3a^2)$ keeps $B$ real.
  Kinoshita, Sendouda and Mukohyama, hep-th/0703271, eq. (22), find the lowest scalar mode tachyonic at $\alpha = 1$ for $h^2 \ge \Lambda_6/9$ in their units, which is $H^2 \ge c^2/(9a^2)$ in these letters; no caption states it.
- `supergravity`, coordinates $(t, x, y, z, r, \phi)$, is Gibbons, Güven and Pope's eqs. (2.19)-(2.20), hep-th/0307238, with their $\psi$ written $\phi$ and the deficit $2\pi(1 - \alpha)$ at $r = 0$ of their section 3: $ds^2 = \sqrt{f_1/f_0}(\eta + dr^2/f_0^2 + \alpha^2r^2d\phi^2/f_1^2)$, $f_0 = 1 + r^2/r_0^2$, $f_1 = 1 + r^2/r_1^2$, $r_0^2 = 1/(2g^2)$ and $r_1^2 = 8/q^2$, the dilaton $\ln(f_1/f_0)$ and $F = q\alpha r/(W^4f_0f_1)\,dr\wedge d\phi = 2\sqrt2\,\alpha r/(r_1f_1^2)\,dr\wedge d\phi$, since $W^4f_0f_1 = f_1^2$.
  The deficits are $\delta_0 = 2\pi(1 - \alpha)$ and $\delta_\infty = 2\pi(1 - \alpha r_1^2/r_0^2)$, their eq. (3.8) with $(r_1/r_0)^2 = N^2/\alpha^2$ under Dirac's condition $4g\alpha/q = N$, so $(1 - \delta_0/2\pi)(1 - \delta_\infty/2\pi) = N^2$, their eq. (3.11).
  At $r_1 = r_0$ the dilaton vanishes and $r = r_0\tan(\theta/2)$ gives the football of radius $r_0/2$, the rugby ball of Aghababaie, Burgess, Parameswaran and Quevedo.
  The chart holds no name: $f_0$ and $f_1$ obey $r_0^2f_0 - r_1^2f_1 = r_0^2 - r_1^2$, so a value written in them is written more than one way; each value is worked in $r$ and printed with every whole factor $r^2 + r_0^2$ written $r_0^2f_0$ and $r^2 + r_1^2$ written $r_1^2f_1$, `named_factors` in the module.
  The scalars are written from the curvatures of the orthonormal frame, $k_1$ for each of the six planes of the large dimensions, $k_2$ for each of the four with $r$, $k_3$ for each of the four with $\phi$ and $k_4$ for the plane of $r$ and $\phi$, $R = 2(6k_1 + 4k_2 + 4k_3 + k_4)$ and $K = 4(6k_1^2 + 4k_2^2 + 4k_3^2 + k_4^2)$, with $k_1 = -\sqrt{f_0}\,r^2(r_0^2 - r_1^2)^2/(4r_0^4r_1^4f_1^{5/2})$, $k_2 = f_0^{3/2}(r^2 - r_1^2)(r_0^2 - r_1^2)/(2r_0^2r_1^4f_1^{5/2})$, $k_3 = \sqrt{f_0}(r_0^2 - r_1^2)(2r^4 + (r_0^2 - r_1^2)r^2 - 2r_0^2r_1^2)/(4r_0^4r_1^4f_1^{5/2})$ and $k_4 = -f_0^{3/2}(r_0^2r^2 - 5r_1^2r^2 - 5r_0^2r_1^2 + r_1^4)/(r_0^2r_1^4f_1^{5/2})$; the printer checks both against the computed scalars.
- `warped`, coordinates $(\tau, \xi_1, \xi_2, \xi_3, r, \chi)$, is Mukohyama, Sendouda, Yoshiguchi and Kinoshita's eqs. (2.4) and (2.10), hep-th/0506050, with $ds_4^2$ de Sitter space of unit radius in its flat slicing and their $\phi$, a length, written $\chi$: $ds^2 = r^2ds_4^2 + dr^2/f + f\,d\chi^2$, $f = 1 - \Lambda r^2/10 - \mu/r^3 - b^2/(12r^6)$ and $A = b\,d\chi/(3r^3)$ in units with $8\pi G_6 = c = 1$, their action (2.1).
  It is Gibbons and Wiltshire's eqs. (3.5)-(3.6) at $d = 6$, Nucl. Phys. B 287 (1987) 717, hep-th/0109093, as Yoshiguchi and coauthors, hep-th/0512212, note; the History credits Gibbons and Wiltshire for the solution and Mukohyama and coauthors for the branes at the roots $r_\pm$ of $f$, where $\chi$ has the period $(2\pi - \delta_\pm)/\kappa_\pm$ with $\kappa_\pm = \mp f'(r_\pm)/2$, their eqs. (2.12)-(2.15).
  The flux normalisation was found by solving $G_{\mu\nu} + \Lambda g_{\mu\nu} = k(F_{\mu\alpha}F_\nu{}^\alpha - \frac14g_{\mu\nu}F^2)$ for $k$ in sympy, with the answer $k = 1$; the convention writes it $\sqrt{8\pi G_6}\,A/c^2 = b\,d\chi/(3r^3)$.
  Each value is printed with every whole factor $60r^6 - 6\Lambda r^8 - 60\mu r^3 - 5b^2$ written $60r^6f$.

## The checks

`check_chart` checks each chart at six events, two sets of parameters and three points off the poles, with $c = 2$ so that a misplaced factor of $c$ shows.

- The football, the conformal plane, Navarro's branes and the warped football solve the Einstein-Maxwell equations with their convention's $\Lambda$ and field, and Maxwell's equations; the control, half the magnetic energy, fails at every event.
- The supergravity chart solves Gibbons, Güven and Pope's eq. (2.2) with the 3-form zero: $R_{MN} = \frac14\partial_M\phi\,\partial_N\phi + \frac12e^{\phi/2}(F_{MP}F_N{}^P - \frac18F^2g_{MN}) + 2g^2e^{-\phi/2}g_{MN}$, $\Box\phi = \frac14e^{\phi/2}F^2 - 8g^2e^{-\phi/2}$ and $\nabla_M(e^{\phi/2}F^{MN}) = 0$, with $2g^2 = 1/r_0^2$; the control, the potential's term with $g^2e^{-\phi/2}/2$, fails.
- The football at $\alpha = 1$ is the round sphere, Navarro's chart at $H = 0$ is the football, the plane pulled back along $u = \tan(\theta/2)$ is the football, and the supergravity chart at $r_1 = r_0$ pulled back along $r = r_0\tan(\theta/2)$ is the football of radius $r_0/2$.
- `_tools/test_football_extra_dimensions.py` holds the published files to the same equations with their controls, the deficits and the area, the sphere of `cremmer_scherk` at $\alpha = 1$, the scalars at $r_1 = r_0$, and the roots of $f$ the drawings take.

## The drawings

Every drawing of the football takes $a = 1$ and $\alpha = 1/2$: half the sphere is cut away, $\delta = \pi$ at each brane, and each pole is the tip of a cone of half angle $\arcsin\alpha = 30°$.
Navarro's branes expand at $H = c/(2a)$, inside $H^2 < c^2/(3a^2)$.
The supergravity chart takes $r_0 = 1$, $\alpha = 1/2$ and $r_1 = 2r_0$, so that $\alpha^2r_1^2/r_0^2 = 1$, eq. (3.11) for a field of the least charge, $N = 1$: $\delta_0 = \pi$ and $\delta_\infty = -2\pi$, a positive tension at $r = 0$ and a negative one at infinity.
The warped chart takes $\Lambda = 1$, $\mu = 1/10$ and $b = 1/2$, for which $f$ has the roots $r_- = 0.5921$ and $r_+ = 3.1572$ in units of $1/\sqrt\Lambda$.

- The spacetime diagrams draw, for each chart, the time against the coordinate that runs from brane to brane: $\theta$ on the football, $\rho$ on the plane, $x$ for Navarro's branes, whose sphere is the football's at every point, $r$ on the supergravity chart and $r$ between the roots on the warped one.
- The conformal diagram is the plane of $t$ and $x$ of the football chart, the full diamond of Minkowski space, $p, q = \arctan((ct \mp x)/a)$, as Cremmer and Scherk's is.
- The embedding diagram is the football itself, the surface of $\theta$ and $\phi$ at one event of the large dimensions: the surface of revolution of radius $a\alpha\sin\theta$ at the height $a\int_0^\theta\sqrt{1 - \alpha^2\cos^2u}\,du = a(E(\pi/2|\alpha^2) - E(\pi/2 - \theta|\alpha^2))$, $2.9349a$ from tip to tip at $\alpha = 1/2$.
- Its moment $t = 0$ is drawn along $t = 0$ on the football's meridian and on the plane's, over the whole of each, and on the conformal diagram at the one event $t = x = 0$; Navarro's branes, the supergravity solutions and the warped footballs are other solutions than the one embedded, so their planes do not show it (`HIDDEN` in `slices.py` and `exceptions/football_extra_dimensions.json`).
- The curvature figure is the published $K$ and $R$ of the supergravity chart against $r$ from $0$ to $6r_0$ at $r_1 = 2r_0$, both positive, on logarithmic panels; on the football both scalars are constants, $4/a^4$ and $2/a^2$, and at $r_1 = r_0$ the supergravity chart's are $64/r_0^4$ and $8/r_0^2$, which the figure's checks hold.
