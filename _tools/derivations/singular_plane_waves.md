# The singular homogeneous plane waves

Blau and O'Loughlin, Nucl. Phys. B 654 (2003) 135, hep-th/0212135, find every homogeneous plane wave in two families, their (2.50) and (2.51).
The second family, their (2.51), is
$$ds^2 = 2\,dx^+dx^- + \left(e^{f\log x^+}A_0\,e^{-f\log x^+}\right)_{ij}z^iz^j\,\frac{(dx^+)^2}{(x^+)^2} + d\vec z^{\,2},$$
with $A_0$ a constant symmetric matrix and $f$ an antisymmetric one, and with $f = 0$ it is their (2.15)-(2.16), $A_{ij} = A_0/(x^+)^2$.
Blau, Borunda, O'Loughlin and Papadopoulos, JHEP 0407 (2004) 068, hep-th/0403252, write the profile without rotation as $A_{ab} = -\omega_a^2\delta_{ab}u^{-2}$, their (1.3), and call $\omega_a^2$ the frequency squares; Papadopoulos, Russo and Tseytlin, CQG 20 (2003) 969, hep-th/0211289, write the isotropic member as their (1.2) with $k = \omega^2$.
In the signature $(-,+,+,+)$ with $-2c\,du\,dv$, $u$ a time and $v$ a length, $x^+ \to cu$ and $x^- \to -v$ turn these into the page's charts, the frequency squares pure numbers since $du^2/u^2$ has no unit.
The sources' geodesic deviation along $u$ is $\ddot z = Az$, so a positive frequency square pulls free particles together and a negative one pushes them apart.
Every chart is printed by `print_charts.py` from `singular_plane_waves.py` beside this file, which tests each chart as below at rational points in forty digits before anything is written, and `verify_metrics.py` checks every published value against sympy.

## Curvature

In the chart $x^0 = cu$ the Brinkmann chart has $R_{uxux} = \omega_1^2/(c^2u^2)$ and $R_{uyuy} = \omega_2^2/(c^2u^2)$ and their symmetries alone.
The one Ricci component is $R_{uu} = (\omega_1^2 + \omega_2^2)/(c^2u^2)$, Blau and O'Loughlin's (3.1) and (3.4) with $R_{++} = -\mathrm{Tr}\,A$, so a member is a vacuum when $\omega_1^2 + \omega_2^2 = 0$ and has null matter of positive energy density when $\omega_1^2 + \omega_2^2 > 0$.
The Ricci scalar and the Kretschmann scalar vanish, and so does every other scalar, since every component of the Riemann tensor has two lower indices $u$ and $\partial_v$ is null.
The tidal component $R(e_x, k, e_x, k) = \omega_1^2(k^u)^2/u^2$ along a geodesic with tangent $k$ grows without bound as $u \to 0$, which is the singularity.
The Weyl tensor is proportional to $\omega_1^2 - \omega_2^2$, so the isotropic members are conformally flat.
The turning chart has the same $R_{uu}$ whatever $\Omega$, Blau and O'Loughlin's (3.4), since rotating the profile leaves its trace.

## Symmetries

$\partial_v$ and $u\,\partial_u - v\,\partial_v$ are Killing vectors of the Brinkmann chart, the second the scaling $(u, v) \to (\lambda u, v/\lambda)$, and so are $b\,\partial_x + b'\,x\,\partial_v$ in the chart $x^0 = cu$ whenever $u^2b'' + \omega_1^2b = 0$, Papadopoulos, Russo and Tseytlin's (2.6)-(2.12), and the same along $y$.
`singular_plane_waves.check` tests the first two at points and the third at $\omega_1^2 = 3/16$, where $b = u^{3/4}$ and $u^{1/4}$.
In the turning chart $u\,\partial_u - v\,\partial_v$ is still a Killing vector, Blau and O'Loughlin's (3.70), and it is checked there too.

## Geodesics

No published $\Gamma^u$ is nonzero, so $\ddot u = 0$ and $u$ is an affine parameter on every geodesic.
Across the wave $u^2x'' + \omega_1^2x = 0$, solved by $x = a\,u^\nu + b\,u^{1-\nu}$ with $\nu = (1 + \sqrt{1 - 4\omega_1^2})/2$, Papadopoulos, Russo and Tseytlin's Appendix C.
For $0 < \omega_1^2 < 1/4$ both powers vanish at $u = 0$, so every geodesic reaches the line $x = 0$ there, at a finite value of its affine parameter; a timelike geodesic with $du/d\tau = U$ reaches it at the proper time $u_0/U$.
For $\omega_1^2 > 1/4$ the exponents are complex and $x$ oscillates infinitely often as $u \to 0$, and for $\omega_1^2 < 0$ the power $u^{1-\nu}$ diverges there.

## The Rosen chart

Blau and O'Loughlin's (2.18)-(2.22) and (3.34), and Papadopoulos, Russo and Tseytlin's (3.6)-(3.11) and (3.16), turn the Brinkmann chart into $ds^2 = -2c\,du\,dV + (u/T)^{2p_1}dX^2 + (u/T)^{2p_2}dY^2$ by
$$x = (u/T)^{p_1}X, \qquad y = (u/T)^{p_2}Y, \qquad v = V + \frac{p_1x^2 + p_2y^2}{2cu},$$
with $\omega_i^2 = p_i(1 - p_i)$, so a real exponent needs $\omega_i^2 \le 1/4$, and $p_i$ and $1 - p_i$ give the same member.
The check pulls the Brinkmann chart back along this map at three pairs of rational exponents and compares every slot.
`ratio_powers` prints each value around the one power of $u/T$ in it, with the part of the exponent in $p_1$ or $p_2$ on the ratio, and the Ricci component is written as $p_1(1 - p_1) + p_2(1 - p_2)$, the sum of the frequency squares.

## The turning chart

Blau and O'Loughlin's (3.69) is the second family in coordinates that turn with its profile, $z^i = (e^{f\log x^+})_{ik}w^k$ of their (3.58), in which the metric depends on $u$ only through $du/u$ and $1/u^2$.
In four dimensions $f = \Omega$ times the generator of rotations of the plane, so $A_0 - f^2 = A_0 + \Omega^2$, and with $A_0 = \mathrm{diag}(-\omega_1^2, -\omega_2^2)$ it is the published line element.
The check pulls back the plane wave with the profile $R\,A_0R^T/u^2$, $R$ the rotation through $\Omega\ln u$, along $z = R\,w$, and finds the chart; at $\Omega = 0$ it is the Brinkmann chart.
Their vacuum example (2.58)-(2.59) is $\omega_1^2 = -1$, $\omega_2^2 = 1$, $\Omega = 1$, whose profile in this chart is $2\xi^2/u^2$, their (3.69) with the cross term.

## The conformally flat chart

Papadopoulos, Russo and Tseytlin's (3.17)-(3.19) write the isotropic member in Rosen's form as $\Sigma(w)(2\,dw\,dv + dx^idx^i)$ with $dw = du/a^2$ and $\Sigma = a^2$, which for $a = u^{1 - \nu}$ is a power of $w$, $\Sigma = ((2\nu - 1)w)^{(2 - 2\nu)/(2\nu - 1)}$.
With $p = 1 - \nu$ the exponent is $2p/(1 - 2p)$, a fraction in the parameter, which the checker's canonical form does not merge, so the chart is written in $n = p/(1 - 2p)$: $\Sigma = (w/T)^{2n}$, $u = T(w/T)^{2n + 1}/(2n + 1)$ and $p = n/(2n + 1)$, so $\omega^2 = n(n + 1)/(2n + 1)^2$.
Every $n > -1/2$ gives an isotropic member with $\omega^2 < 1/4$, $n = 0$ flat space and $n = 2$ the frequency square $6/25$.
The check pulls the Brinkmann chart back along $x = (w/T)^nX$, $y = (w/T)^nY$ and $v = V + n(x^2 + y^2)/(2(2n + 1)cu)$ at three values of $n$, and finds no Weyl tensor.

## Penrose limits and the conformal relation

`_tools/test_singular_plane_waves.py` computes, from Schwarzschild's metric with $G = c = 1$, the profile $A_{\theta\theta} = -3mL^2/r^5$ of the Penrose limit along an equatorial null geodesic of angular momentum $L$, Blau, Borunda, O'Loughlin and Papadopoulos's (3.5) of hep-th/0403252, and finds $u^2A_{\theta\theta} \to -6/25$ as $r \to 0$ by integrating the affine parameter from the singularity, so $\omega^2 = 6/25$ across the plane of the orbit and $-6/25$ within it, their (3.13)-(3.16).
It computes the same for the radial null geodesic of a flat Friedmann universe with $a = t^h$, $u^2A = -h/(1 + h)^2$, their (3.27)-(3.36), which is $-6/25$ for dust.
It tests that the Brinkmann chart, with $u = Te^{t/T}$, $x = (u/T)^{1/2}X$ and $v = V + X^2/(4cT)$ along each axis, is $u/T$ times the Brinkmann chart of `cahen_wallach` with $\lambda_i = -(\omega_i^2 - 1/4)/(c^2T^2)$, Holland and Sparling's Theorem 5 of arXiv:2405.12748: every member without rotation is conformal to the Cahen-Wallach wave whose frequency squares are lower by $1/4$.

## Tags

`metric_tags.py` decides `four-dimensional` and no other of its eight: no chart is a vacuum for every value of its parameters, the Brinkmann chart is conformally flat only when $\omega_1^2 = \omega_2^2$, and no coordinate the metric is free of is timelike.
`string theory`, `supergravity` and `dilaton` stand for Papadopoulos, Russo and Tseytlin's model and Blau and O'Loughlin's matrix big bang, `null dust` for the members with $\omega_1^2 + \omega_2^2 > 0$, and `vanishing scalar invariants` and `null singularity` for the curvature above.

## Drawings

Every drawing is in units of a length $L$, any length, since the spacetime has no scale of its own, with $c = 1$, and the member drawn in the Brinkmann and Rosen charts is the Penrose limit of Schwarzschild's singularity, $\omega_1^2 = 6/25$ and $\omega_2^2 = -6/25$, with Rosen exponents $p_1 = 2/5$ and $p_2 = -1/5$ and $cT = L$.
The spacetime diagram of each chart is its plane of $u$ and $v$ through $x = L$, $y = 0$, as the other plane waves without a scale are drawn, with $(v - cu)/2$ across and $(cu + v)/2$ up; the time function is $v - L/cu$ in the Brinkmann chart, whose gradient is timelike up to $u = 0$ at $\omega_1^2 = 6/25$, and $u + v$ in the others.
The turning chart is drawn at Blau and O'Loughlin's vacuum member and the conformally flat chart at $n = 2$, the Penrose limit of a flat universe of dust, two other spacetimes than the one whose ring is drawn, which is why neither view marks a moment of it.
The embedding diagram is the flat wave front of the Brinkmann chart from $cu = 0.05L$ to $1.5L$ with 360 free particles at rest at $cu = L$ on $x^2 + y^2 = L^2$, integrated with the published Christoffel symbols both ways from there and checked against the closed forms $x = L(3t^{2/5} - 2t^{3/5})$ and $y = L(t^{6/5} + 6t^{-1/5})/7$, $t = cu/L$; toward $u = 0$ the ring is squeezed to nothing along $x$ and stretched without bound along $y$.
It is drawn first as the ring's world tube and then as a movie with a frame every $0.025L$ of $cu$, the shape of the other plane waves' rings, and each moment is the event $(t, 0)$ on the Brinkmann chart's plane, $(t, -t^{-1/5}/5)$ on the Rosen chart's, and $p = 0$, $q = \arctan t$ on the conformal diagram.
The conformal diagram is the axis $x = y = 0$ of the Brinkmann chart, where the metric is $-2c\,du\,dv$ for every member and no Christoffel symbol turns a geodesic off the plane, by $p = \arctan(v/L)$ and $q = \arctan(cu/L)$: the half $u > 0$ of the plane of flat space, with the null singularity on $q = 0$.

## Curvature figure

The figure maps the Kretschmann scalar or the Ricci scalar, and both vanish in every chart, as for every plane wave, while the curvature grows as $1/u^2$, so the spacetime has no curvature figure.
