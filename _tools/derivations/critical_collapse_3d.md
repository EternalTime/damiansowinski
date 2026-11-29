# Critical collapse in three dimensions

Pretorius and Choptuik's collapse, Phys. Rev. D 62, 124012 (2000), gr-qc/0007008, and Husain and Olivier's, Class. Quantum Grav. 18, L1 (2001), gr-qc/0008060, have numerical solutions only, and no chart.
The charts are of Garfinkle's solutions in closed form, one for each whole number $n$, with $n = 4$ the member that agrees with the collapse inside the light cone, and of the null solutions of Clément and Fabbri.
They are written and checked by `critical_collapse_3d.py`, and the drawings by `critical_collapse_3d_drawings.py`, both beside this file.

## The solution

The field is scaled so that $R_{\mu\nu} = 4\pi\,\partial_\mu\varphi\,\partial_\nu\varphi$, with the cosmological constant zero, as Garfinkle scales it, and $\beta^2 = (2n - 1)/(8\pi n)$, so that $4\pi\beta^2 = (2n - 1)/(2n) = e/2$ with $e = 2 - 1/n$.
Write $q = \sqrt{1 + 2r/u} = x^n$, which is 1 at the centre and 0 on the light cone.
Garfinkle's metric is $-f\,du^2 - 2f\,du\,dr + r^2d\theta^2$ with $f = \left((1 + q)^2/4q\right)^e$ and $\varphi = -\beta\left(\ln(-u) + 2\ln((1 + q)/2)\right)$.
A step $u \to ku$, $r \to kr$ multiplies the metric by $k^2$: the homothetic vector is $u\partial_u + r\partial_r$, which is $-\partial_T$ in the coordinates $T$, $\rho$ and $T$, $x$.

In $T$ and $x$ the Ricci scalar is $R = 4\pi(\nabla\varphi)^2 = -\frac{2(2n - 1)}{n}\frac{x^{n - 1}e^{2T}}{\ell^2(1 + x^n)^2f}$ with $f = \left((1 + x^n)/2\right)^{4 - 2/n}$, so it goes as $x^{n - 1}(1 + x^n)^{2/n - 6}$, and $K = 3R^2$.
The radius is $r = \ell e^{-T}(1 - x^{2n})/2$ and $(\nabla r)^2 = x^{2n - 1}/f$: it is 1 at the centre $x = 1$, 0 on the light cone $x = 0$, which is an apparent horizon, and negative beyond it, where every circle is trapped.
The singularity is the event $T \to \infty$, at which every line of constant $x$ arrives.

At $x = -1$ the circles have no length.
For odd $n$ the curvature is infinite there.
For even $n$ it is finite, $R = \frac{2n - 1}{2n}e^{2T}/\ell^2$; the line is spacelike and $(\nabla r)^2 = -1$ there, so the circles close as those of Misner's and Milne's universes do.
Clément and Fabbri, gr-qc/0101073 (2.13), and Hirschmann, Wang, and Wu, gr-qc/0207121, state the same, and so do Tomašević and Wu, 2509.03584 (4.5), for odd $n$.
Jałmużna, Gundlach, and Chmaj, 1510.02592, section III B, write that the Ricci scalar is infinite at $x = -1$ for both; their own mass function, (37), is 1 there for even $n$.
The page follows Clément and Fabbri and the scalar above.

At $n = 1$ the field and $R = -1/(2s^4)$, $s = (\sigma + \tau)/2$, are functions of each other, and the surfaces of constant $s$ are flat: a Robertson-Walker universe.
At $n = 1/2$ the field is zero, $f = 1$, and the metric is flat.

The null solutions are $-dU\,dV + \ell^2(-U/\ell)^{2p}d\theta^2$ with $\varphi = \sqrt{p(1 - p)/4\pi}\,\ln(-U/\ell)$ and $0 < p < 1$.
Their only component of curvature is $R_{UU} = p(1 - p)/U^2$, so every curvature scalar vanishes, and $U$ is an affine parameter, so the tidal force on a falling observer is infinite at $U = 0$.
The four local Killing vectors are $\partial_V$, $\partial_\theta$, $\theta\,\partial_V + K\,\partial_\theta$ with $K' = 1/2h^2$ in units of $\ell$, and $U\partial_U - V\partial_V - p\,\theta\,\partial_\theta$; the homothetic vector is $(U/p)\partial_U + (2 - 1/p)V\partial_V$.
On the light cone of the member $n$ the affine distance goes as $(-u)^{2 - 1/2n}$ and the radius as $-u$, so the null solution joined there has $p = 2n/(4n - 1)$, $8/15$ at $n = 4$; Jałmużna, Gundlach, and Chmaj's (48) to (50) are this metric, and the value of $p$ is worked out here.

## The charts and their sources

- `garfinkle`, coordinates $(u, r, \theta)$, is Garfinkle's equation 3, Phys. Rev. D 63, 044007 (2001), gr-qc/0008023, with the functions of his equation 19.
- `scaling`, coordinates $(T, \rho, \theta)$, is his equations 13 and 14, with his $R$ written $\rho$ and $u = -\ell e^{-T}$.
- `double_null`, coordinates $(u, v, \theta)$, is his equation 20, $v = -u - 2r$; $\sigma = \sqrt{-u}$, $\tau = \sqrt v$.
- `regular_null`, coordinates $(u, w, \theta)$, is his equation 21 with $v = \ell w^{2n}$; it is regular at $w = 0$ and goes on to $w < 0$.
- `garfinkle_gundlach`, coordinates $(T, x, \theta)$, is Garfinkle and Gundlach's equation 9, Phys. Rev. D 66, 044015 (2002), gr-qc/0205107, the whole continuation.
- `time_radius`, coordinates $(t, r, \theta)$, is their section III, $u = ct - r$ and $v = -ct - r$.
- `null_solution`, coordinates $(U, V, \theta)$, is Clément and Fabbri's 3.4 and 3.7 of gr-qc/0101073 at $p = 1/2$ and 4.1 to 4.3 of gr-qc/0109002 at every $p$.

Units: $t$ is a time, $u$, $v$, $r$, $U$, $V$, and $\ell$ lengths, and $\sigma$ and $\tau$ of the charts in $u$, $v$ and in $t$, $r$ the roots of lengths; the rest are pure numbers.

## How the charts print

Each chart holds $f$, or $h$ for the null solution, whose slopes are itself times a ratio of the chart's names, `RATES`, and $q$, $\sigma$, and $\tau$ are defined names.
`Forms` in `critical_collapse_3d.py` writes each value as a rational function of the names alone, so that one that vanishes is exactly zero, and groups the sums the line elements have.
The charts with a time print with no time standing in any value.
On 2026-11-28 the seven printed in 9 seconds together, and `verify_metrics.py` checked them in 6.

## The checks

`chart_check` holds every chart at four points in exact rational numbers, with every name and $f$ a number of its own and $n$ any rational number.

- $R_{\mu\nu} = 4\pi\,\partial_\mu\varphi\,\partial_\nu\varphi$ and the wave equation $\Box\varphi = 0$, with a control, the square of the field doubled, that has to fail.
- $K = 3R^2$, both zero for the null solution.
- The homothetic vector, along which the metric is stretched at the rate 2.
- $(\nabla r)^2$ and $R$ of the chart in $T$ and $x$ as above.
- Each chart's own line element, in forty digits, as the chart in $T$ and $x$ pulled back, for $n = 1$ to $5$, on both sides of the light cone for the chart in $u$ and $w$.
- Wrong line elements run once by hand on 2026-11-28, each refused in Einstein's equations: $3f\,du\,dr$ for $2f\,du\,dr$, $1 - 3\rho$ for $1 - 2\rho$, $u + 2v$ for $u + v$, $u + 2\ell w^{2n}$ for $u + \ell w^{2n}$, $3n\,dx$ for $2n\,dx$, $2\,dr^2$ for $dr^2$, and $h^3$ for $h^2$.

## The drawings

Garfinkle's metric is drawn at $n = 4$ and the null solution at $p = 8/15$, in units of $\ell$.

- The planes of $u$ and $r$, of $u$ and $v$, and of $t$ and $r$ are drawn with $ct$ up and $r$ across, the last through the centre, and the region past the light cone, which those charts do not cover, is hatched.
  The plane of $T$ and $\rho$ is drawn with $2\rho$ across and $T + \rho$ up, and the planes of $u$ and $w$ and of $T$ and $x$ run from the centre through the light cone to the circles of no length; $T - x$ is a time on the last.
  The light cone is drawn as the edge of the four charts that end on it and as the line $w = 0$, and is the zero of $g^{xx}$ on the plane of $T$ and $x$.
  The plane of $U$ and $V$ is flat, with the singularity $U = 0$ drawn.
- The conformal diagram takes $X = -(u + y)/2$ and $T = (u - y)/2$ with $y = \mathrm{sgn}(w)\,\ell|w|^{2n}$, the null coordinate $v$ inside the light cone: the centre is $X = 0$, the light cone $T = -X$, and the circles of no length $T = 0$, so the whole continuation is one quadrant of a plane, brought to a triangle by $\arctan u$ and $\arctan(-y)$.
  One view for each chart shades what the chart covers; the null solution has a view of its own.
- The embedding diagram draws the moments $t$ of the last of Garfinkle's charts inside the light cone, $z'^2 = f - 1$ over the radius $r$, with $f \geq 1$ since $(\sigma + \tau)^2 \geq 4\sigma\tau$.
  Near the light cone $f$ grows as $(-ct - r)^{-7/8}$ at $n = 4$, so the cap is vertical there and has a finite height, $0.5625\,(-ct)$, of which $0.5584\,(-ct)$ is drawn, out to $r = 0.9999\,(-ct)$.
  The moments are a movie from $ct = -2\ell$ to $-\ell/2$ with a frame every $0.05\,\ell$; every cap is the first one scaled.
  A slice of the region past the light cone is not drawn: the line of a moment is timelike there for even $n$.
- The curvature figure draws the stored $K$ and $R$ of each of Garfinkle's charts at $n = 4$ against its second coordinate, and of the chart in $T$ and $x$ at $n = 3$, whose curvature is infinite at $x = -1$.
  $|R|$ is greatest inside the light cone where $x^n = (n - 1)/(5n - 1)$, $3/19$ at $n = 4$.
  The null solution has no curvature scalar to draw.
- The moments are drawn on every plane and every conformal view of Garfinkle's charts, and on neither of the null solution's, which is another spacetime.
