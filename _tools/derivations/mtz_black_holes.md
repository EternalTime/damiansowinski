# The black holes of Martínez, Troncoso and Zanelli

Five metrics, each taken from a founding article that we read in full, and each solved again here against its own field equations.

## Sources

- de Sitter, conformal coupling: Martínez, Troncoso and Zanelli, Physical Review D 67, 024008 (2003), arXiv:hep-th/0205319, eqs. (1) to (11).
- Hyperbolic, minimal coupling: Martínez, Troncoso and Zanelli, Physical Review D 70, 084035 (2004), arXiv:hep-th/0406111, eqs. (2.1) to (2.7).
- Hyperbolic, conformal coupling: the same article, appendix, eqs. (A.1) to (A.4).
- Three dimensions, minimal coupling: Henneaux, Martínez, Troncoso and Zanelli, Physical Review D 65, 104007 (2002), arXiv:hep-th/0201170, eqs. (2.1), (3.1), (3.3) and (3.4).
- Three dimensions, conformal coupling: the same article, eq. (3.2) and the metric below eq. (3.9).

## Units and letters

Factors of $c$ and $G$ are kept throughout.
In four dimensions the scalar fields carry $\sqrt{3c^4/(4\pi G)}$, so that $4\pi G\phi^2/(3c^4)$ is a pure number.
In eq. (8) of the 2003 article the field is $\phi = \sqrt{3/(4\pi)}\,GM/(r - GM)$, which solves the field equations only at $G = 1$; with $G$ kept the field is $\sqrt{3c^4/(4\pi G)}\,m/(r - m)$ with $m = GM/c^2$, the normalization of eq. (A.4) of the 2004 article.
The quartic coupling is $\alpha = -2\pi G\Lambda/(9c^4)$, the article's $-2\pi\Lambda G/9$ with $c$ restored.
In three dimensions Henneaux and coauthors normalize the action with $1/(\pi G)$ in front and a dimensionless field; their field times $\sqrt{c^4/(\pi G)}$ is the field written here, so that every metric solves $G_{\mu\nu} + \Lambda g_{\mu\nu} = (8\pi G/c^4)T_{\mu\nu}$ with the stress tensor of its own Lagrangian.
The potential of the frame of minimal coupling in three dimensions holds the cosmological constant, $8\pi GV/c^4 = -1/l^2$ at zero field, so its equations are $G_{\mu\nu} = (8\pi G/c^4)T_{\mu\nu}$.
In the frame of conformal coupling the term $+\nu\hat\phi^6/(8l^2)$ of their Lagrangian becomes $+\nu\pi^2G^2\phi^6/(8c^8l^2)$; a first check with the opposite sign failed.

The conformally coupled fields are $\phi$ and the minimally coupled ones $\psi$, so one letter names one coupling across the five metrics; the azimuth is $\varphi$.
The length $l$ is the radius of the de Sitter or anti-de Sitter space the cosmological constant fixes, $\Lambda = 3/l^2$ for the de Sitter hole, $-3/l^2$ for the hyperbolic hole and $-1/l^2$ in three dimensions.

## The charts

The de Sitter metric is the lukewarm Reissner-Nordström-de Sitter metric with $r_s = 2m$ and $r_q = m$, and its horizons are the roots of $(1 - m/r)^2 = \Lambda r^2/3$: $r_- = (l/2)(\sqrt{1 + 4m/l} - 1)$, $r_+ = (l/2)(1 - \sqrt{1 - 4m/l})$ and $r_c = (l/2)(1 + \sqrt{1 - 4m/l})$, real for $0 < 4m < l$, with the pole $r = m$ of the field between $r_-$ and $r_+$.
Where $1 - 4\pi G\phi^2/(3c^4)$ vanishes, $m/(r - m) = 1$, at $r = 2m$.

The two hyperbolic metrics differ by the factor $r(r + 2\mu)/(r + \mu)^2 = 1/\cosh^2(\sqrt{4\pi G/(3c^4)}\,\psi)$, with $\phi = \sqrt{3c^4/(4\pi G)}\tanh(\sqrt{4\pi G/(3c^4)}\,\psi)$.
$F = r^2/l^2 - (1 + \mu/r)^2$ vanishes at $r_+ = (l/2)(1 + \sqrt{1 + 4\mu/l})$, real for $\mu \ge -l/4$; for $-l/4 < \mu < 0$ it vanishes also at $(l/2)(1 - \sqrt{1 + 4\mu/l})$ and $(l/2)(\sqrt{1 - 4\mu/l} - 1)$, both at or behind $r = -2\mu$, where the factor vanishes, so the frame of minimal coupling holds one horizon and the frame of conformal coupling three, with the pole $r = -\mu$ between the innermost two.
The squared mass of the field is $V''(0) = -2/l^2$, and at $\mu = 0$ the metric is the hyperbolic vacuum hole of zero mass, at the temperature $\hbar c/(2\pi k_B l)$.

In three dimensions $H = (r + \sqrt{r^2 + 4Br})/2$ obeys $H^2 = r(H + B)$, and along $r = \rho^2/(\rho + B)$ it is $\rho$; the two metrics differ by $(\rho/(\rho + B))^2$.
$H$ and $F$ are kept as names with their declared slopes, $dH/dr = (H + B)^2/(H(H + 2B))$ and $dF/dr = 2(H + B)^2(H^3 + (1 + \nu)B^3)/(l^2H^3(H + 2B))$.
The relation $H^2 = r(H + B)$ binds $r$ to $H$, and the comparison with sympy writes $r$ as $H^2/(H + B)$ on both sides, so the Ricci and Kretschmann scalars of that metric stand in $H$ alone, found from the conformally related metric in the radius $H$, and agree with the computed ones at points as well.
The Ricci scalar is $8\pi G/c^4$ times $(\partial\psi)^2 + 6V$, $2B(H + B)F/H^4 - 6((H + B)^3 + \nu B^3)/(l^2H^3) = -2\left(3H^5 + 8BH^4 + 8B^2H^3 + (1 + \nu)B^3(6H^2 + 5BH + 2B^2)\right)/(l^2H^5)$, and the Kretschmann scalar is $4\left(H^6(3H^4 + 16BH^3 + 40B^2H^2 + 48B^3H + 24B^4) + 2(1 + \nu)B^3H^5(6H^2 + 13BH + 10B^2) + (1 + \nu)^2B^6(36H^4 + 100BH^3 + 115B^2H^2 + 60B^3H + 12B^4)\right)/(l^4H^{10})$.
Through $F$ and its first two derivatives in $H$ the Kretschmann scalar runs to more terms than in $H$ alone, so it stands in $H$.
At $B = 0$ the square root $\sqrt{r^2}$ is $|r|$, which is $r$ on the chart, and the metric is the BTZ metric of zero mass.
At $\nu = 0$ the metric of conformal coupling is the conformally dressed black hole of Martínez and Zanelli with $\rho$ for its radius.

Each chart is checked as its tensors are computed: Einstein's equations and the scalar equation at points in forty digits with $G = 7/5$ and $c = 3/2$, so that a misplaced factor of either fails; the horizons; the frame maps; and the comparisons at $r_s = 2m$, $r_q = m$ with Reissner-Nordström-de Sitter, at $\mu = 0$ with the hyperbolic topological hole, at $B = 0$ with the BTZ hole and at $\nu = 0$ with the dressed hole.

## The drawings

The de Sitter hole is drawn at $m = 1$ and $\Lambda = 27/(256m^2)$, so $l = 16m/3$, $r_- = (4\sqrt{7} - 8)m/3 = 0.861m$, $r_+ = 4m/3$ and $r_c = 4m$: the lukewarm Reissner-Nordström-de Sitter hole drawn at $r_s = 1$, in units of $2m$.
Its conformal diagram is Kottler's map of that hole, which reads the horizons from $g^{rr}$, with the pole $r = m$ of the field drawn in each black and white hole.
Its embedding diagram is the moment $t = 0$ on the equator from the throat $r_+$ to the widest circle $r_c$, where $f < 1$, and on into the next static region, as Kottler's slice is drawn.

The hyperbolic hole is drawn at $l = 1$ and $\mu = 2l$, where $F = (r - 2l)(r + l)(r^2 + lr + 2l^2)/(l^2r^2)$ has the one horizon $r_+ = 2l$; positive mass keeps one horizon in both frames, and the factor between the frames is positive for $r > 0$.
Both frames share the tortoise coordinate $\int dr/F$ and so one conformal diagram, drawn as Schwarzschild-anti-de Sitter's is, with the singularity $r = 0$ on straight lines and the conformal boundary bowed outward; the map is checked against each frame's own metric.
The moments of the hyperbolic hole are not embedded, since each leaf of constant $t$ and $r$ is a hyperbolic plane, and its two spacetime diagrams and conformal views carry no slice.

The family of three dimensions is drawn at $l = 1$, $B = l/2$ and $\nu = 1$, where $\hat F = (\rho + 1)(\rho^2 - \rho - 1/2)/(l^2\rho)$ has the one horizon $\rho_+ = (1 + \sqrt{3})l/2$, which is $r_+ = l$ in the frame of minimal coupling.
Its conformal diagram is drawn in the same way, the frame of minimal coupling through $H(r) = \rho$.
Its embedding diagram is the moment $t = 0$ of the frame of conformal coupling through both exteriors, in Euclidean space from $\rho_+$ to the level circle $\hat F = 1$, the largest root of $2\rho^3 - 5\rho - 1$, and in Minkowski space beyond, as the dressed hole's is drawn; the frame of minimal coupling is another metric, and its drawings carry no slice of it.

In the curvature figure are the Kretschmann scalars of the de Sitter metric, of both hyperbolic metrics, and of the metric of conformal coupling in three dimensions, each against its radius.
The metric of minimal coupling in three dimensions holds its scalars in the name $H$, which has no value along $r$ until it is written out, and is left out of the figure; its Kretschmann scalar is the one above.
