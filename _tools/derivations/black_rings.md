# The black rings of five dimensions: two spins, dipoles, and supersymmetry

Black holes of five dimensions whose horizon is a circle times a 2-sphere, beyond the ring of one spin that the page of black Saturn charts as "Ring Coordinates, the Ring Alone".
The charts are written and checked by `black_rings.py`, and the drawings by `black_rings_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+,+)$, in ring coordinates $(t, x, y, \psi, \phi)$: $x \in [-1, 1]$ runs from the outside of each ring, $x = -1$, to the inside, $x = 1$, $y \le -1$ labels the rings about the ring's own circle, $\psi$ turns along the ring and $\phi$ about the axis of its 2-sphere, and infinity is $x = y = -1$.
$R$ is a length that sets the radius of the ring in both charts, and $\nu$ the horizon: at $a = 0$ the first chart and at $\mu = 0$, $\lambda = \nu$ the second are the same static ring, which `check_chart` confirms term by term.

- `dipole` is Emparan's eqs. (3.14)-(3.16), JHEP 03 (2004) 064, hep-th/0402149, at $N = 3$, where $\alpha^2 = 4/N - 4/3 = 0$ and the dilaton of his eq. (3.17) is constant: a solution of Einstein-Maxwell theory, his action (2.1) without the dilaton, $R_{\mu\nu} = \frac12(F_{\mu\alpha}F_\nu{}^\alpha - \frac16g_{\mu\nu}F^2)$ and $\nabla_\mu F^{\mu\nu} = 0$.
  The potential is his eq. (3.16) with $k_1 = 0$, $A_\phi = \sqrt3\,C(\nu, -\mu)R(1 + x)/(1 - \mu x)$, $C(\nu, -\mu) = \sqrt{\mu(\mu + \nu)(1 - \mu)/(1 + \mu)}$, which the convention writes $D$; it vanishes on the axis $x = -1$.
  The sign of $C(\nu, \lambda)$ in $c\,dt + CR(1 + y)/(1 + \lambda y)\,d\psi$ is his.
  The periods are his eq. (3.20) at $N = 3$, $\Delta\psi = \Delta\phi = 2\pi(1 + \mu)^{3/2}\sqrt{1 - \lambda}/(1 - \nu)$, and the ring is balanced, with no conical singularity at $x = 1$, where his eq. (3.22) holds, $\frac{1 - \lambda}{1 + \lambda}\left(\frac{1 + \mu}{1 - \mu}\right)^3 = \left(\frac{1 - \nu}{1 + \nu}\right)^2$.
  The horizon is $y = -1/\nu$, the inner horizon $y \to -\infty$ and the ergosurface $y = -1/\lambda$, his text after eq. (3.22).
- `rotating_sphere` is Figueras's eqs. (2.1)-(2.2), JHEP 07 (2005) 039, hep-th/0505244, with his $\lambda$ written $\nu$: $F(\xi) = 1 + \nu\xi + a^2\xi^2/R^2$ and $H(\xi_1, \xi_2) = 1 + \nu\xi_1 + a^2\xi_1^2\xi_2^2/R^2$, written out in the line element, and $2a/R < \nu < 1 + a^2/R^2$, his eq. (2.4).
  The periods are his eq. (2.5), $\Delta\psi = \Delta\phi = 2\pi/\sqrt{1 - \nu + a^2/R^2}$, which make the axes $x = -1$ and $y = -1$ smooth; the axis $x = 1$ would need his eq. (2.6) instead, so a disc with a conical singularity fills the inside of the ring.
  The horizon is the larger root $y_h$ of $F(y)$, his eq. (2.11), and the ergosurface the largest root in $y$ of $H(y, x)$, his text after eq. (2.10).
  Mishima and Iguchi found the same ring, hep-th/0504018, and Iguchi and Mishima showed the two metrics equal, hep-th/0605090, section V.

Units: $t$ is a time, $x$, $y$ and the angles pure numbers, $R$ and $a$ lengths, and $\lambda$, $\nu$, $\mu$ and $C$ pure numbers; $A$ is a length, the potential in the chart $x^0 = ct$.

## The rings described and not charted

A chart goes on the page only if every tensor prints and checks within 300 seconds a step.

- The doubly spinning ring of Pomeransky and Sen'kov, hep-th/0612005, has a metric of six functions of $x$ and $y$, the four polynomials $H(x, y)$, $H(y, x)$, $F(x, y)$, $F(y, x)$, $J(x, y)$ and the one-form $\Omega$, each of degree up to six in $x$ and $y$ with three parameters; Chruściel, Cortier and García-Parrado computed its Kretschmann scalar "by simplifying an expression of 120Mb size for about 12 hours on a desktop computer", 0911.0802, section 5.5. It is not printed; the History describes it.
- The supersymmetric ring of Elvang, Emparan, Mateos and Reall, hep-th/0407065 eqs. (1), (3)-(6): with $f^{-1}$ held as a name whose derivatives are declared, its Ricci tensor alone took 741 seconds and its Kretschmann scalar has a numerator of 1,764 terms; written with $f$, $\omega_\psi$ and $\omega_\phi$ free, as black Saturn's Weyl chart is, every tensor computes within a minute but the Kretschmann scalar runs to 407,502 characters. It is not printed; the History describes it.

## The checks

`check_chart` checks each chart before it is written, at six events: two sets of parameters per chart, a thin and a fat ring, and three points $(x, y)$ off the axes between the horizon and $y = -1$.

- The dipole chart solves Einstein-Maxwell theory with Emparan's potential at every event, in forty digits, each component of the Einstein equation and of Maxwell's.
- The chart whose 2-sphere spins is a vacuum, every component of its Ricci tensor exactly zero; at $a = 0$ it is the dipole chart at $\mu = 0$ and $\lambda = \nu$, term by term; and $g^{yy}$ vanishes at $y_h$.

Checked by my own scripts before the page was built (the task record's maths-verification.md):

- Each of the four rings, the two-spin ring, Figueras's, Emparan's dipole ring at $N = 1, 2, 3$ with its dilaton, and the supersymmetric ring with its Chern-Simons term, solves its field equations at points to 38 digits or better, and each fails with one term changed.
- The two-spin ring's angular velocities, temperature, mass and spins agree with Elvang and Rodriguez's eqs. (4.6)-(4.10), 0712.2425, to 12 to 15 digits for three sets of parameters, and its ergosurface crosses the inner axis $y = -1$ only for $\lambda + \nu > 1$.
- The supersymmetric ring has no closed timelike curves for $R < (Q - q^2)/(2q)$: past it $g_{\psi\psi}$ tends to $L^2 < 0$ deep in the throat.

## The drawings

To follow.
