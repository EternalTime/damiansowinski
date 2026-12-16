# Lim's Spike Solution: derivation notes

## What the page prints

Woei Chet Lim, Class. Quantum Grav. 25 (2008) 045014, arXiv:0710.0628, wrote the vacuum solutions with two commuting spacelike Killing vectors $\partial_y$ and $\partial_z$, acting orthogonally transitively, in the timelike area gauge of his (1),
$ds^2 = -e^{(\lambda - 3\tau)/2}d\tau^2 + e^{(\lambda + \tau)/2}dx^2 + e^{P - \tau}\left(dy + Q\,dz\right)^2 + e^{-P - \tau}dz^2$,
which is the logarithmic chart of the live `gowdy` page with $x$ on the whole real line in place of the circle; the solutions here admit no torus (Heinzle, Uggla, and Lim, Phys. Rev. D 86 (2012) 104049, arXiv:1206.0932, lines 2793-2795 of the text file).
The singularity is reached as $\tau \to +\infty$, and the area of an orbit of the Killing vectors is $L^2e^{-\tau}$ per unit of $y$ and $z$.

The page prints two charts, both in Lim's coordinates, every coordinate a pure number and the length $L$ the scale:

- `spike`, Lim's (33)-(35) in the form Lim, Andersson, Garfinkle, and Pretorius print in Phys. Rev. D 79 (2009) 123526, arXiv:0904.1546, Appendix A:
  $P = 2\tau - \ln\cosh(w\tau) - \ln(1 + f^2) - \ln(2Q_0)$, $Q = -Q_0w\left(e^{-2\tau} + 2(w\tanh(w\tau) - 1)x^2\right) + Q_2$, $\lambda = 4\ln\cosh(w\tau) + 2\ln(1 + f^2) - (w^2 + 4)\tau + \lambda_2$, with $f = we^{\tau}x/\cosh(w\tau)$.
  The same forms are printed by Heinzle, Uggla, and Lim 2012 (footnote 8), Nungesser and Lim 2013 (footnote 1), and Bini, Cherubini, Geralico, and Jantzen 2009 (Appendix C), and the chart's convention cites the 2009 appendix beside the founding article.
- `bianchi_ii`, the vacuum Bianchi type II solution from which the spike is generated, Lim's (24)-(26): $P = \tau - \ln\cosh(w\tau) - \ln(2Q_0)$, $Q = 2Q_0wx + Q_1$, $\lambda = 2\ln\cosh(w\tau) - (w^2 + 1)\tau + \lambda_1$.
  It has the third Killing vector $\partial_x - wz\,\partial_y$ and $[\partial_x - wz\,\partial_y, \partial_z] = w\,\partial_y$, the algebra of Bianchi type II, so it is homogeneous and its Kretschmann scalar is the same at every $x$.
  With $y$ and $z$ exchanged it is the false spike, Lim's (28)-(30) as the 2009 appendix prints them.
  `metric_tags.py` leaves it out of `REGIONS`, since it is a spacetime of its own, as `moving_mirror` and `bubbling_ads` leave out their special members.

$Q_0$, $Q_1$, $Q_2$, $\lambda_1$, and $\lambda_2$ change only the coordinates (Heinzle, Uggla, and Lim's (42)) and are fixed at $2Q_0 = 1$ and $Q_1 = Q_2 = \lambda_1 = \lambda_2 = 0$; $w > 0$ loses nothing, since $w \to -w$ is $y \to -y$ (their footnote 9).
So the line elements are
$ds^2 = L^2\left((1 + f^2)\cosh^2(w\tau)\,e^{-(w^2 + 3)\tau/2}\left(-e^{-2\tau}d\tau^2 + dx^2\right) + \dfrac{e^{\tau}(dy + Q\,dz)^2}{(1 + f^2)\cosh(w\tau)} + (1 + f^2)e^{-3\tau}\cosh(w\tau)\,dz^2\right)$, $Q = -\frac{w}{2}\left(e^{-2\tau} + 2(w\tanh(w\tau) - 1)x^2\right)$,
and
$ds^2 = L^2\left(\cosh(w\tau)\,e^{-w^2\tau/2}\left(-e^{-2\tau}d\tau^2 + dx^2\right) + \dfrac{(dy + wx\,dz)^2}{\cosh(w\tau)} + e^{-2\tau}\cosh(w\tau)\,dz^2\right)$.

## The checks

`lim_spike.py` holds each chart, at points in forty digits and never symbolically, beside a control that has to fail:

- the vacuum equations, every Ricci component (control: the plane of $\tau$ and $x$ multiplied by $e^{\tau/7}$, which is $\lambda + 2\tau/7$);
- $\partial_y$ and $\partial_z$ Killing, orbits orthogonal to the plane of $(\tau, x)$, of area $L^2e^{-\tau}$ (control $L^2e^{-\tau/2}$), and $g_{\tau\tau} = -e^{-2\tau}g_{xx}$;
- $Q$ not constant, so the solution is not polarised (the control $\partial_xQ = 0$ fails);
- for `bianchi_ii`, the third Killing vector (control $\partial_x$), the Bianchi type II algebra, an $x$-independent Kretschmann scalar, and Lim's (24) and (25);
- for `spike`, the generating sequence: Lim's inversion (6), $\hat P = P + \ln(Q^2 + e^{-2P})$, $\hat Q = -Q/(Q^2 + e^{-2P})$, applied to (24)-(25) gives the false spike, held to $-\tau + \ln\cosh(w\tau) + \ln(1 + f^2)$ (control: $-\ln(1 + f^2)$), and the Gowdy-to-Ernst transformation (7), $P = \tau - \hat P$, $\partial_xQ = -e^{2\hat P}\partial_\tau\hat Q$, $\partial_\tau Q = -e^{2(\hat P - \tau)}\partial_x\hat Q$, gives the chart's $P$ and both derivatives of its $Q$ (controls $\tau + \hat P$ and $4Q$);
- $\lambda$ by the quadrature of Lim's (4) and (5) (control: $\partial_\tau\lambda$ less 1);
- the Kasner states Lim names, read from $\partial_\tau P$ where $e^{2P}(\partial_\tau Q)^2$ has fallen below $10^{-6}$: $w + 2$ early at every $x$ ($\tau = -40$); late ($\tau = 40$ to $400$) $2 - w$ on $x = 0$, and away from it $2 - w$ for $w = 3/2$ and $w$ for $w = 1/2$ and $1/3$ (control: $2 - w$ for $w = 1/3$ away from $x = 0$, the permanent spike); and far from the spike, $x = 10^{20}$ at $w = 3/2$, the states $-w$ at $\tau = -10$ and $w$ at $\tau = 20$ between them, Lim's sequence $w + 2 \to -w \to w \to 2 - w$;
- a Kretschmann scalar that depends on $x$ (control: the same at $x$ and $x + 1$) and that grows by more than $10^6$ from $\tau = 10$ to $20$ and again to $40$, on $x = 0$ and $x = 1$, for $w = 3/2$ and $w = 1/2$.

The checks refuse the line element with $4Q$ in place of $Q$: the vacuum equations fail.
At $\tau = 0.3$, $w = 3/2$, $L = 1$ the spike's Kretschmann scalar is $552.92$ at $x = 0$, $-125.08$ at $x = 0.4$, $3.639$ at $x = 1.1$, and $0.00226$ at $x = 5$; the type II solution's is $91.459$ at every $x$.

`print_charts.py` prints `bianchi_ii` in about 5 seconds and `spike` in about 80, the Riemann tensor taking 25 and the Weyl tensor 19.
The printed values are written by `lim_spike.hyperbolic`: $e^{w\tau} = \cosh(w\tau)(1 + \tanh(w\tau))$, every even power of $\cosh(w\tau)$ written out by $\cosh^2 = 1/(1 - \tanh^2)$, and on the spike $x = f\cosh(w\tau)e^{-\tau}/w$, so that between $\tanh(w\tau)$, $f$, $e^{\tau}$, and $e^{w^2\tau}$ no relation is left and each value factors freely; $1 + f^2$ keeps its name and the exponentials of $\tau$ are gathered into one, written as the line element writes it.
The metric and its inverse are written by hand in $f$ and $Q$, and the printer reads each back against the computed value.
The spike's Kretschmann scalar is 687 characters, so it is printed whole.

## The drawings

`lim_spike_drawings.py` draws every picture at $L = 1$ and $w = 3/2$, where the spike forms and smooths out again, and registers itself at the end of `null_rays.py`, `slices.py`, `conformal.py`, `embedding.py`, and `curvature.py`.
On both charts the plane of $\tau$ and $x$ at $y = z = 0$ is totally geodesic, since nothing depends on $y$ or $z$ and nothing joins them to $\tau$ or $x$, and its metric $L^2e^{(\lambda + \tau)/2}(-e^{-2\tau}d\tau^2 + dx^2)$ is conformal to $-dt^2 + dx^2$ with $t = e^{-\tau}$.

- Spacetime diagrams: each chart's plane over $|x| \le 3$ and $-2 \le \tau \le 4$, drawn against $-\tau$ so that the future is up, as the logarithmic chart of `gowdy` is; the rays keep $e^{-\tau} \pm x$, which `CLOSED_FORMS` holds.
- Conformal diagrams: $p, q = \arctan(e^{-\tau} \mp x)$ carry each plane onto the upper half of Minkowski's diamond, as Belinski and Zakharov's canonical chart is drawn; the map is checked against the published metric with the future toward smaller $\tau$, the singularity $\tau \to \infty$ on $T = 0$, the published Kretschmann scalar divergent there, and $g_{xx}$ growing as $t^{(w + 2)^2/2 - 1/2}$ on the spike and $t^{w + w^2/2}$ on the type II solution as $\tau \to -\infty$, so the affine parameter along a ray grows without bound and the far edges are null infinity.
- Embedding diagram: the plane of $y$ and $z$ on the spike $x = 0$ is flat at each moment, with a cross term since $Q = -(w/2)e^{-2\tau}$ there, so a ring of free particles at rest on $y^2 + z^2 = 1$ carries what the spike does, as on the `belinski_zakharov` and `chandrasekhar_xanthopoulos` pages.
  The published Christoffel symbols have no $\Gamma^y{}_{\tau\tau}$ or $\Gamma^z{}_{\tau\tau}$, and $\Gamma^x{}_{\tau\tau}$ vanishes on $x = 0$, so the particles stay at rest.
  Each moment is drawn through a frame parallel transported along the world line of the ring's centre, from the coframe $dy - \tfrac{3}{4}dz$, $dz$ of the line element at $\tau = 0$; the movie runs from $\tau = -0.5$ to $2$ in 51 frames, one every $0.05$ of $\tau$, toward the singularity.
  The ring's area is checked to be $\pi e^{-\tau}$ at every frame, its longest axis to shrink at every frame, and its long axis to turn through $71.5°$ from $\tau = -0.5$ to $\tau = 1$.
  `exceptions/lim_spike.json` says why the moments are flat planes and why no moment of the spike lies on the type II solution's drawings.
- Curvature figure: the spike's published Kretschmann scalar over $|x| \le 3$ and $-2 \le \tau \le 4$ in 120 by 120 cells, on a signed logarithmic scale from $-10^7$ to $10^7$, linear within $10^{-4}$, with $\tau$ growing up the map as on `gowdy`.
  Checked: the published Ricci scalar vanishes, $K$ is the same at $x$ and $-x$, its rate $d\ln|K|/d\tau$ is $3 + (w + 2)^2 = 15.25$ at $\tau = -20$ and $3 + (2 - w)^2 = 3.25$ at $\tau = 40$ on $x = 0$, $1$, and $10$, it is positive on $x = 0$ throughout the box and greatest there at $\tau = 4$, and it takes both signs beside the spike.
