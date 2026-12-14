# Alvi's binary black hole metric

Kashif Alvi, "Approximate binary-black-hole metric", Physical Review D 61, 124013 (2000), arXiv:gr-qc/9912113.
The equation numbers below are his.
`alvi_binary.py` beside this file prints the two charts, and `_tools/test_alvi_binary.py` holds them and the drawings.

## Step 1. The zones and the letters

Alvi divides the spacetime of two holes that do not spin, on a circular orbit, into four regions: an inner zone about each hole, from its apparent horizon out to $r_A = \sqrt{m_A b}$; the near zone between them, out to $r = c/(2\omega)$; and the radiation zone beyond.
Neighbouring descriptions overlap in buffer zones, and the metric jumps where one piece is joined to the next (his Table I).

The page keeps $c$ explicit and writes each mass as a length, $m_A = GM_A/c^2$, with $m = m_1 + m_2$, $\mu = m_1m_2/m$, the separation $b$, and the angular velocity of the orbit $\omega = c\sqrt{m/b^3}$, his (2.4), Kepler's law with no post-Newtonian correction.
His $\epsilon = \sqrt{m/b}$ is the relative speed of the holes over $c$, $\omega b/c$, and the page writes it $\sqrt{m/b}$.
The tide turns about hole 1 at $\Omega = \omega(1 - \mu/b)$, his (3.12), measured in a local inertial frame at rest with the hole.

## Step 2. The inner zone, (3.22)

Schwarzschild's metric of mass $m_1$ in isotropic coordinates $(T, R, \theta, \phi)$, with the electric tidal perturbation (3.18) and (3.19) and the magnetic one (3.20) and (3.21) of hole 2, $g = g_s + h_1 + h_2$.
Restoring $c$: the magnetic term holds $\sqrt{m/b}$, a pure number, and $c\,dT$, so in the chart $x^0 = cT$ no component holds $c$; the phase of the tide is $\chi = \phi - \Omega T$, which the chart names, since the metric holds the time only through it.
In the chart's own line element, where the symbol $T$ stands for $x^0 = cT$, the phase is written $\phi - \Omega T/c$, and the spec names $T$ as the chart's time so that every printed value reads $\Omega T$.
Every tensor is kept through first order in $m_2$, `ORDERS[("alvi_binary", "inner")] = ({"m_2": 1}, 1)`, with $m$ and $\Omega$ constants of the chart.

Alvi solves the linearised equations for a tide held still: "Time derivatives of the components of $h_1$ produce factors of $m_1\Omega \sim \epsilon^3$ in the LEEs and can thus be neglected" (Sec. III, above (3.19)), and the same for $h_2$.
`check_chart` holds the printed Ricci tensor, through first order in $m_2$, to vanishing at $\Omega = 0$ and to not vanishing for $\Omega \neq 0$.
The printed Einstein tensor holds the terms of the time derivatives: each component has a factor $\Omega$ or $\Omega^2$, and those of $G_{TR}$ and of the Ricci scalar have the factor $2R - m_1$ in the denominator, so the terms Alvi drops are not small at the horizon in these coordinates.
`verify/inner_linear2.py` in the task folder found the same with an independent linearised Ricci tensor at four rational points: zero to 170 digits at $\Omega = 0$, and $R_{T\theta}$, $R_{T\phi}$ and $R_{R\phi}$ linear in $\Omega$ otherwise.

The horizon of hole 1 is $R = m_1/2$, where both perturbations stay finite, Alvi's boundary condition (ii).
Hole 2's inner zone is the same chart with $m_1$ and $m_2$ exchanged and $\phi$ turned by $\pi$ (his region II, $x \to -x$, $y \to -y$).

## Step 3. The near zone, (2.9)

The first post-Newtonian field (2.6) of two point masses on circular Newtonian orbits in harmonic coordinates, taken by (2.7), $x' = x\cos\omega t - y\sin\omega t$, $y' = x\sin\omega t + y\cos\omega t$, into coordinates that turn with the orbit, hole 1 at $x = m_2b/m$ and hole 2 at $x = -m_1b/m$, (2.10).
The layout text of (2.9) is broken across lines, so the page's form was rebuilt from (2.6) and (2.7): `verify/nearzone_check.py` pulls (2.6) back along (2.7) and finds it equal to the printed (2.9) at three rational points, to $10^{-172}$, every component and every term, the $\omega^2(1 + 2U)(x^2 + y^2)$ and $2\omega(1 + 2U)(x\,dy - y\,dx)\,dt$ of the turning included.
The $-7\mu\epsilon^2(1/r_1 - 1/r_2)x/b$ of $g_{tt}$ is $-8$ of it from the vector potential through the turn and $+1$ from the acceleration term $(m_1m_2/b^3)\,\mathbf{b}\cdot(\mathbf{n}_1 - \mathbf{n}_2)$ of (2.6).

The chart is kept to post-Newtonian orders, `ORDERS[("alvi_binary", "corotating")] = ({"m": 2}, 2, "t")`: $v/c$ first order, each mass over a distance second, so $\omega = c\sqrt{m/b^3}$ and $\sqrt{m/b}$ come out first order of themselves; $g_{tt}$ is known through the fourth order, $g_{ti}$ the third and $g_{ij}$ the second, Alvi's own statement that the neglected terms are of 2.5 post-Newtonian order.

Its parameters are the total mass $m$, the separation $b$ and the fraction $X_1 = m_1/m$ of the mass in hole 1, and $m_1 = X_1m$, $m_2 = (1 - X_1)m$, $\mu = m_1m_2/m$, $\omega$, $r_1$ and $r_2$ are names it defines, so Kepler's law is built in.
The order cut takes a Taylor polynomial by setting the scaled masses to zero, so a mass may not stand in a denominator: with $m_1$ and $m_2$ free, $\mu$ and $m_2b/m$ put $m_1 + m_2$ under a fraction and the cut returned NaN, and with $m$ free and $m_2 = m - m_1$ the combined fractions did the same.
With $m$ and $X_1$ every mass is $m$ times a number, and $\sqrt{m/b^3}$ is a root of one parameter, which the cut takes out as the first power of $v/c$.
`corotating_pretty` prints each value in the chart's own parameters $m$ and $X_1$, with $r_1$, $r_2$ and $\omega$, gathered by its powers of the names and the coordinates, so that $g_{xx}$ reads $1 + 2X_1m/r_1 + 2(1 - X_1)m/r_2$.
Written back in $m_1$ and $m_2$, the values held $m_1 + m_2$ in their denominators, and the checker's order cut, which reads $m_1$ and $m_2$ as $X_1m$ and $(1 - X_1)m$, found a term past the order in 58 of them, every one a division by zero at the origin of the cut.

$r_1$ and $r_2$ are held while the tensors are built, `HELD` and `RATES` in `verify_metrics.py`, with $\partial_x r_1 = (x - m_2b/m)/r_1$, $\partial_y r_1 = y/r_1$, $\partial_z r_1 = z/r_1$ and the same for $r_2$ about $x = -m_1b/m$: written out, the Ricci tensor alone took eight minutes, and held, it takes about seventy seconds.
A value is then rational in $r_1$ and $r_2$ as independent names, and the Ricci tensor of the kept orders came out as sums of up to 2,410 operations that vanish only once $r_1^2$ and $r_2^2$ are written in $x$, $y$ and $z$.
`SQUARED` in `verify_metrics.py` and `Reader.vanishes_by_squares` test each value for zero in that normal form, every power of $r_1$ or $r_2$ above the first written by its square, and `check_chart` reduces every tensor of the printer the same way after the post-Newtonian cut, so the published Ricci and Einstein tensors are empty and the Ricci scalar zero.
`check_chart` also evaluates every component of the Ricci tensor at three points between the holes, outside both inner zones, and requires it to vanish to $10^{-30}$.
`_tools/test_alvi_binary.py` holds the orbital frequency through Step 4: about hole 1 the near zone's $g_{tt}$ has no term linear in the displacement exactly at Kepler's $\omega$, and has one at $\omega$ ten percent faster.

## Step 4. The zones in the buffer zone of hole 1

`verify/buffer_match.py` in the task folder, at the Newtonian order of $g_{tt}$:
the term of the near zone's $g_{tt}$ linear in the displacement $\xi$ from hole 1 is $2m_2\xi(b^3\omega^2 - m)/(b^2m)$, which vanishes only at Kepler's $\omega^2 = m/b^3$, so the frame of hole 1 falls freely;
the quadratic term, less the turning's own $\omega^2(\xi^2 + \eta^2)$, is $(m_2/b^3)(3\xi^2 - \rho^2)$, the tidal term of (3.24);
and the inner $g_{TT}$ of (3.22) for $m_1 \ll R \ll b$ is $-1 + 2m_1/R - 2m_1^2/R^2 + (m_2/b^3)(3X^2 - R^2)$ with a remainder $m_1m_2(3m_1 - 4R)(3\sin^2\theta\cos^2\phi - 1)/(2b^3)$, of the order of $m_1m_2R/b^3$.
The jumps of Table I, of order $\epsilon^3$ in $g_{00}$ and $g_{0i}$ and $\epsilon^2$ in $g_{ij}$ at $r_A = \sqrt{m_Ab}$, come from the first post-Newtonian terms of the transformation of Alvi's Sec. IV, which this pass did not rebuild; the History states them as his.

## Step 5. The rate of the tide

`verify/omega_check.py` in the task folder takes Taylor and Poisson's (7.18), (7.30) and (7.31), the orbital frequency, the clock of the hole and the precession of its frame, and finds $\bar\omega = \omega(1 - \mu/b)$ through first post-Newtonian order, Alvi's (3.12), and their own (7.37).

## Step 6. Charts not printed

The harmonic form (2.6) of the near zone is the two-body case of the harmonic chart of `eih_many_bodies`, and its holes move as $\cos\omega t$, which an order cut that counts $\omega$ as first order would expand in powers of $\omega t$.
The radiation zone (2.17) to (2.19), the inner zones in corotating coordinates (4.27), and the horizon-crossing forms of Alvi (2003) and of Yunes and Tichy (2006) were not printed in this pass.

## Step 7. The drawings

Every drawing declares one binary: $m_1 = m_2$, the unit of length, $b = 40\,m_1$, so $m = 2m_1$, $\omega = c/(40\sqrt{20}\,m_1) = 0.00559\,c/m_1$ and $\Omega = (79/80)\omega = 0.00552\,c/m_1$; the inner zones end at $\sqrt{m_1b} = 6.32\,m_1$ and the near zone at $c/(2\omega) = 89.4\,m_1$.

Spacetime diagrams: the inner zone on the equator of hole 1, $\theta = \pi/2$, $\phi = 0$, from the horizon $R = m_1/2$ to $6.5\,m_1$, its curves null curves of the plane, which the magnetic part of the tide and the turning of the electric part bend out of it (the caption says so); and the near zone on the axis of the orbit, $x = y = 0$, out to $z = \pm 80\,m_1$, which a half turn about the axis maps onto itself for equal holes, since it exchanges them, so light launched along it stays on it.
At the edge of the inner zone on $\phi = 0$ the tide changes $g_{TT}$ by $1.23 \times 10^{-3}$ of itself, the $0.1$ percent of the caption.

Embedding diagram: the plane $x = 0$ midway between the holes at $t = 0$, whose metric is $(1 + 4m_1/\sqrt{s^2 + 400\,m_1^2})(dy^2 + dz^2)$, a surface of revolution about the line through the holes, out to $s = 80\,m_1$.

Conformal diagram: not drawn (`NOT_DRAWN` in `conformal.py`). Alvi's metric is joined from zones, each approximate and valid only in its own region, so no one chart reaches the infinities a compactification would bring to a finite distance.

Curvature figure: the Kretschmann scalar of the near zone over the orbital plane, $|x|, |y| \le 40\,m_1$ at $t = z = 0$, with the inner zones left clear; `curvature.py` checks that the published Ricci scalar vanishes there, that $K$ tends to one hole's $48m_1^2/r_1^6$ beside a hole and to $192m_1^2/r^6$, one hole of mass $2m_1$, far out.
