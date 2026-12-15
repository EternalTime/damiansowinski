# Generalized Schwarzschild-Tangherlini black holes

## Sources and charts

Gary Gibbons and Sean A. Hartnoll's hep-th/0206202, equations (2) and (3), write the static vacuum black hole of $D$ dimensions with the round sphere replaced by any compact Einstein space of $D - 2$ dimensions,

$$ds^2 = -f\,c^2dt^2 + \frac{dr^2}{f} + r^2d\tilde s^2, \qquad f = 1 - \left(\frac{r_h}{r}\right)^{D-3},$$

with the Ricci tensor of the base $D - 3$ times its metric, as on the unit sphere.
Gibbons and David Wiltshire's charged form of 1987 and Danny Birmingham's anti-de Sitter form of 1999 have the same base.

Three bases that a fetched source writes in closed form are the three charts, each in the order $(t, r, \ldots)$ with $t$ having dimensions of time and the components in $x^0 = ct$.

- `six`, $D = 6$: the product of two 2-spheres of radius $1/\sqrt{3}$, Gibbons and Hartnoll's equation (92), Gibbons, Hartnoll and Christopher Pope's hep-th/0208031, equation (39) at $p = 1$, $q = 2$, and Gary T. Horowitz, Diandian Wang and Xiaohua Ye's 2206.08944, equations (2.4) and (D.2), whose product radii are $(m - 1)/(d - 2)$.
- `seven_product`, $D = 7$: a 3-sphere of radius $1/\sqrt{2}$ times a 2-sphere of radius $1/2$, Gibbons, Hartnoll and Pope's equation (39) at $p = q = 2$, at its product point $b = 1/2$.
- `seven_t11`, $D = 7$: $T^{1,1}$, $\tfrac{1}{6}(d\theta^2 + \sin^2\theta\,d\phi^2 + d\alpha^2 + \sin^2\alpha\,d\beta^2) + \tfrac{1}{9}(d\psi - \cos\theta\,d\phi - \cos\alpha\,d\beta)^2$ with $\psi \in [0, 4\pi)$, Steven S. Gubser and Indrajit Mitra's hep-th/0108239, equations (10) and (15) to (17), at their $\Lambda = 4$, and Gibbons, Hartnoll and Pope's equations (78) and (80) to (83).

The two 2-spheres take the angles $(\theta, \phi)$ and $(\alpha, \beta)$, the letters of the Klebanov-Witten page; in `seven_product` $(\chi, \theta, \phi)$ are the 3-sphere's, and in `seven_t11` $\psi$ is the angle around the circle over the two 2-spheres.
The reader of the line elements takes no subscripted Greek coordinate, so the sources' $\theta_1, \phi_1, \theta_2, \phi_2$ are written $\theta, \phi, \alpha, \beta$.
Each letter has one meaning on every chart: $r_h$ the horizon radius, $\theta$ and $\phi$ the angles of the first 2-sphere, or of the 2-sphere within the 3-sphere, and $\alpha$ and $\beta$ those of the second 2-sphere.
The Böhm metrics are known numerically and have no chart.

## Checks

`einstein_base_black_holes.py`'s `chart_check` holds each chart, at four rational points in forty digits, to the metric built from its base, the spheres with their radii or $T^{1,1}$ from its 1-form, to a vanishing Ricci tensor, to $g_{tt}g_{rr} = -1$, to the surface gravity $\kappa = (D-3)/(2r_h)$, and to the Kretschmann scalar
$$K = \frac{(D-1)(D-2)^2(D-3)\,r_h^{2(D-3)}}{r^{2(D-1)}} + \frac{\tilde C_{\alpha\beta\gamma\delta}\tilde C^{\alpha\beta\gamma\delta}}{r^4},$$
Tangherlini's of the same $D$ plus the square of the base's Weyl tensor, with $|\tilde C|^2 = 48$, $72$ and $96$ for the three bases.
Gustavo Dotti and Reinaldo J. Gleiser's hep-th/0508118, equation (10), writes the Riemann tensor of this warped product, whose components on the base are the base's Weyl tensor over $r^2$ plus a term of constant curvature; the sum is computed in `einstein_base_black_holes.py`, and they do not write the scalar.
The two products of spheres are also held to Kol's cone: with $f = 1$ the slice of constant $t$ is the pull back of the Euclidean sections `euclidean_five` and `euclidean_six` of the Kol cone page, the cone over the same product, as the History's first paragraph states.
Five metrics made wrong on purpose fail these checks: both radii $1/\sqrt{2}$, Tangherlini's $f$ of five dimensions, the 2-sphere of radius $1/\sqrt{3}$, the fibre at $1/8$, and the second connection with its sign reversed.
`verify_metrics.py --metric einstein_base_black_holes` then checks every component against sympy and for its dimensions.

The horizon $r = r_h$ has temperature $T = \hbar c(D-3)/(4\pi k_Br_h)$ and entropy $S = k_Bc^3A/(4G\hbar)$ with $A = r_h^{D-2}\tilde V$, where the base volumes $\tilde V$ are $16\pi^2/9$, $\pi^3/\sqrt{2}$ and $16\pi^3/27$, the last two as Gibbons, Hartnoll and Pope quote them; the round 4-sphere has $8\pi^2/3$ and the round 5-sphere $\pi^3$, so each of these holes has less entropy than the round hole of the same temperature.

The stability criterion is Gibbons and Hartnoll's equation (34): with $d = D - 2$ a hole is unstable when the least eigenvalue $\lambda$ of the Lichnerowicz operator on the transverse traceless tensors of the base lies below $4 - (5 - d)^2/4 = 4 - (D - 7)^2/4$, which is $0$ at $D = 11$ and $4$ at $D = 7$.
A product of two Einstein spaces has the mode $\lambda = 0$ that swells one factor and shrinks the other at fixed volume, so a hole on a product is unstable below eleven dimensions; $T^{1,1}$ has $\lambda = 4$, at the bound.
On the round sphere Gibbons and Hartnoll write the operator as $(\Delta_Lh)_{\alpha\beta} = (-\nabla^2h)_{\alpha\beta} + 2d\,h_{\alpha\beta}$, their equation (90), and state $\lambda_{min} \ge 2d$ from the positivity of the Laplacian, the bound the History gives as $2(D-2)$.
Their equation (91), the spectrum $k(k + d - 1) - 2$ of the transverse traceless harmonics, gives with (90) at $k = 2$ the least eigenvalue $4d = 4(D - 2)$.

## Drawings

On the plane of $t$ and $r$ at fixed angles each chart's metric is $-f\,c^2dt^2 + dr^2/f$, Tangherlini's of the same $D$, and every Christoffel symbol $\Gamma^a{}_{tt}$, $\Gamma^a{}_{tr}$ and $\Gamma^a{}_{rr}$ with $a$ an angle vanishes, since $g_{tt}$ and $g_{rr}$ hold no angle and no angle is mixed with $t$ or $r$, so the radial null curves are null geodesics, $ct \mp r_*$ constant with $dr_*/dr = 1/f$ and $r_*(0) = 0$:
$r_* = r + \tfrac{1}{3}\ln|r - 1| - \tfrac{1}{6}\ln(r^2 + r + 1) - (\arctan((2r + 1)/\sqrt{3}) - \pi/6)/\sqrt{3}$ in six dimensions and $r_* = r + \tfrac{1}{4}\ln|(r - 1)/(r + 1)| - \tfrac{1}{2}\arctan r$ in seven, at $r_h = 1$.
Each chart has its spacetime diagram of that plane, drawn at $r_h = 1$ with the angles at $\pi/2$ or $0$.

Each chart has its conformal diagram, Kruskal and Szekeres's square of its plane, by $p = \arctan U$, $q = \arctan V$ with $U = -e^{-\kappa u}$, $V = e^{\kappa v}$ and $u, v = ct \mp r_*$, with surface gravities $3/2$ and $2$ in units of $1/r_h$; since $r_*(0) = 0$ the singularity $r = 0$ lies on $T = \pm\pi/2$.
Far out the slices are cones over the base, so the plane's null infinity is the end of its radial light rays, and each point of the diagram is a copy of the base of radius scaled by $r$.

Each chart has its embedding diagram, the surface of $r$ and $\phi$ at $t = 0$ with $\theta = \pi/2$ (and $\chi = \pi/2$ in `seven_product`): $g_{rr} = 1/f$ and circles of radius $ar$ with $a^2 = 1/3$, $1/2$ and $1/6$, so $dz/dr = \sqrt{1/f - a^2}$, vertical at the throat $r = r_h$ and far out $\sqrt{1 - a^2}$: against the radius $\rho = ar$ of its circles the surface nears the cone over the base, of slope $dz/d\rho = \sqrt{1 - a^2}/a$, which is $\sqrt{2}$, $1$ and $\sqrt{5}$.
The slice runs through the bifurcation surface into the other exterior, the same surface turned over, to $r = 4r_h$, or $3r_h$ for $T^{1,1}$, whose steeper cone would otherwise leave the figure narrower than half its height.
Each moment $t = 0$ lies on its own chart's spacetime and conformal diagrams, and `exceptions/einstein_base_black_holes.json` says that the other charts' moments belong to the other members.

The curvature figure reads the stored Kretschmann scalars against $r$ from $0.5\,r_h$ to $5\,r_h$: the hole on two 2-spheres beside Tangherlini's of six dimensions with the same horizon, from the Tangherlini page, which differ by $48/r^4$, and the two holes of seven dimensions together, which differ by $24/r^4$.
