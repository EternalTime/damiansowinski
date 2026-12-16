# Colliding Bubbles: derivation notes

## What the page prints

Two bubbles of new vacuum colliding leave the symmetry SO(2,1), and each vacuum region is a piece of a vacuum with hyperbolic planes $dH_2^2 = d\rho^2 + \sinh^2\rho\,d\phi^2$ in place of spheres.
Freivogel, Horowitz, and Shenker, JHEP 05 (2007) 090, arXiv:hep-th/0703146, built the collision of a bubble of zero vacuum energy with a bubble of negative vacuum energy, and Chang, Kleban, and Levi, JCAP 04 (2008) 034, arXiv:0712.2261, extended it to any vacuum energies.

Two of the regions are already live pages in the sources' own coordinates.
The region of zero vacuum energy after the collision, their (2.6)-(2.7) and Chang, Kleban, and Levi's (2.8)-(2.9), $-dt^2/h + h\,dz^2 + t^2dH_2^2$ with $h = 1 - t_0/t$, is `ab_metrics/a2_cone` with $\sigma = t$ and $b = t_0$.
The region of negative vacuum energy, their (2.2)-(2.4) and Chang, Kleban, and Levi's (2.10)-(2.11), $f = r^2/\ell^2 - 1 - 2GM/r$, is `topological_black_hole/hyperbolic` with $\mu = 2GM$ and $L = \ell$.
Both are linked from this page as pieces and are not printed again.

The page prints the two charts no live page has, both of the region of positive vacuum energy, in units with $c = 1$:

- `positive_vacuum`, Chang, Kleban, and Levi's (2.1)-(2.3), $ds^2 = -dt^2/g + g\,dx^2 + t^2dH_2^2$, $g = 1 + t^2/\ell^2 - t_0/t$.
  At $t_0 = 0$ it is de Sitter space through their embedding (2.4), with $\ell$ restored, $X_0 = t\cosh\rho$, $X_1 = \sqrt{\ell^2 + t^2}\sin(x/\ell)$, $X_2 = \sqrt{\ell^2 + t^2}\cos(x/\ell)$, $X_3 = t\sinh\rho\sin\phi$, $X_4 = t\sinh\rho\cos\phi$, so $x$ of period $2\pi\ell$ covers it once.
  For $t_0 > 0$, $dg/dt = 2t/\ell^2 + t_0/t^2 > 0$, so $g$ has the one root $t_h$, their horizon, and $g < 0$ inside it, where $g^{tt} = -g > 0$: $t$ is a space coordinate and $t = 0$, where $K = 24/\ell^4 + 12t_0^2/t^6$ diverges, is timelike, as their text after (2.3) says.
- `radiation`, Kleban, Class. Quantum Grav. 28 (2011) 204008, arXiv:1107.2593, his (8), $ds^2 = (1 + t^2/\ell^2 - m(w)/t)\,dw^2 - 2\,dw\,dt + t^2dH_2^2$, written with $\ell = 1/H$ so that one letter names the vacuum energy on the page.
  Its stress is $G_{ab} + (3/\ell^2)g_{ab} = (m'(w)/t^2)\,\delta_a^w\delta_b^w$, null dust along the null surfaces of constant $w$, his "energy flux proportional to $m'(w)$".
  With $m$ constant it is the first chart pulled back by $dx = dw - dt/g$, his "equivalent to (6) by a coordinate transformation".

`colliding_bubbles.py` holds each chart to these, beside a control that fails: Einstein's equations with $\Lambda = 3/\ell^2$ (control $\Lambda = -3/\ell^2$), the three Killing vectors of the hyperbolic plane and the translation in $x$ (control $\partial_t$, and a combination of $\partial_\rho$ and $\partial_\phi$ that is no Killing vector), the embedding (control $x$ not divided by $\ell$, and $t_0 = 1$), the horizon (the one positive root at $\ell = 3$, $t_0 = 2$), the singularity (control $t_0 < 0$, where $t$ is a time near $t = 0$), the radiation's stress (control the opposite sign) and the pull back (control $dx = dw + dt/g$).
`print_charts.py` printed both in about a second each and `verify_metrics.py` checked every published value.
The tags `static` and `stationary`, which the translation in $x$ gives the chart between the horizon and the singularity, are overruled in `metric_tags.py`, since the shells and the wall move through every region of the collision.

## The junctions

`_tools/test_colliding_bubbles.py` reproduces from the line elements, each beside a control that fails:

- The extrinsic curvature of a wall in the region of negative vacuum energy, $k_{11} = (\dot R^2 + f)^{1/2}/R$, and in the region of zero vacuum energy, $k_{11} = (\dot R^2 - h)^{1/2}/R$, Freivogel, Horowitz, and Shenker's (2.17)-(2.18).
- The wall's equation of motion: $(\dot R^2 + f)^{1/2} \mp (\dot R^2 - h)^{1/2} = \kappa R$ squared twice is $\dot R^2 + V_{\mathrm{eff}} = 0$ with their (2.21), and with their $f$ and $h$ their (2.22); far out $V_{\mathrm{eff}} \approx -\lambda^2R^2$ with $\lambda = |\kappa^2 - \ell^{-2}|/(2\kappa)$, so the wall accelerates, but at the critical tension $\kappa = 1/\ell$, where $V_{\mathrm{eff}} \to -1$.
- The collision condition: the null generators $\partial_t \mp g^{-1}\partial_x$ of the two shells, Moss's (3.17), Phys. Rev. D 50 (1994) 676, arXiv:gr-qc/9405045, give $F = (l_1\cdot l_2)k_1k_2 = -2/(gt^2)$, so his pseudo-DTR relation is $g_Cg_A = g_Bg_D$, his (3.19).
- The mass the collision leaves: with de Sitter space outside both bubbles, $g_A = 1 + t^2/\ell^2$, flat space inside each, and $g_C = 1 - t_0/t$ after the collision, the condition at the radius $t_c$ where the bubbles meet gives $t_0 = t_c^3/(\ell^2 + t_c^2)$, his (3.25) with $t_0 = 2M$, positive and below $t_c$; it is never zero, as Aguirre and Johnson, Phys. Rev. D 77 (2008) 123536, arXiv:0712.3038, found.
- The energy of a null shell: his (3.20) across the shell from flat space into $g = 1 - t_0/t$ is $t_0 = 8\pi G\sigma t^2$, Freivogel, Horowitz, and Shenker's (2.11) at $a = 1$ and the status report's (22), $M = 4\pi\sigma z^2$, Aguirre and Johnson, Rept. Prog. Phys. 74 (2011) 074901, arXiv:0908.4105.

The boost angles of the walls at the collision, which sum to zero (Freivogel, Horowitz, and Shenker's (A.6), the status report's (24)), fix the walls' rapidities once the tensions are given; the page states none of them, and they are not reproduced.
What an observer inside a bubble sees of a collision is stated in the History only as the sources state it.

## The drawings

Every drawing is at $\ell = 1$ and $t_0 = 2\ell$, where $g = (t - 1)(t^2 + t + 2)/t$ has the one root $t_h = \ell$ and the surface gravity $\kappa = g'(t_h)/2 = 2/\ell$.

- Spacetime diagrams (`colliding_bubbles_drawings.register_null`): the plane of $x$ and $t$ at $\rho = \phi = 0$, which the reflections of the hyperbolic plane about $\rho = 0$ make totally geodesic, oriented by the family toward larger $t$, the future outside the horizon; and the plane of $w$ and $t$ with the declared shell $m = \ell(1 + \tanh(4w/\ell))$, de Sitter space before it and $t_0 = 2\ell$ after it.
- Conformal diagram (`register_conformal`): $t_* = \int dt/g = \frac14\ln|t - 1| - \frac18\ln(t^2 + t + 2) + \frac{5}{4\sqrt7}\arctan\frac{2t + 1}{\sqrt7}$, Kruskal's $UV = W(t) = e^{4t_*}/S$ with the sign of $t - 1$, $S$ chosen so the singularity is $UV = -1$, and $p, q = \arctan U, \arctan V$, as `conformal.ab_metrics` draws A II: the singularity on $X = \pm\pi/2$, infinity on the spacelike curve $UV = e^{5\pi/(2\sqrt7)}/S$, reaching $T = 2.609$ on the axis, Chang, Kleban, and Levi's Fig. 2 with its curved infinities (their footnote 2).
- Embedding diagram (`register_embedding`): the plane of $\rho$ and $\phi$ at $t = 2\ell$, $x = 0$, the hyperbolic plane of radius $t$, drawn in three dimensional Minkowski space as `milne`'s and `topological_black_hole`'s are; it meets the plane of $x$ and $t$ in one point, marked there and on the conformal diagram, and the plane of $w$ and $t$ nowhere fixed, since $w$ fixes $x$ only up to a constant (`exceptions/colliding_bubbles.json`).
- Curvature figure (`register_curvature`): $K$ and $R$ of the chart of positive vacuum energy against $t$, with de Sitter space's $K = 24/\ell^4$ beside it; $K$ leaves its panel at $10^6/\ell^4$, at $t = 0.1906\,\ell$.

The whole collision, the five regions of Freivogel, Horowitz, and Shenker's Fig. 3 joined across the two shells and the wall on the plane of the orbits of SO(2,1), is not drawn.
Its conformal diagram would need the wall's path, solved from $V_{\mathrm{eff}}$ for a chosen tension, matched between the maps of four regions, two of which are other pages' charts; each new piece is drawn in its own diagram, and the joined spacetime stays with the History.
