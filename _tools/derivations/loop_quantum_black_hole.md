# The loop quantum black hole: derivation notes

The page holds three charts of one metric, Leonardo Modesto's semiclassical black hole of loop quantum gravity, "Semiclassical Loop Quantum Black Hole", Int. J. Theor. Phys. 49, 1649 (2010), arXiv:0811.2196 (M10), in the normalisation of Leonardo Modesto and Isabeau Prémont-Schwarz, "Self-dual black holes in loop quantum gravity: Theory and phenomenology", Phys. Rev. D 80, 064041 (2009), arXiv:0905.3170 (MP09), and of Emanuele Alesci and Leonardo Modesto, "Particle creation by loop black holes", Gen. Relativ. Gravit. 46, 1656 (2014), arXiv:1101.5792 (AM14).
The effective stress is the one Sabine Hossenfelder, Leonardo Modesto and Isabeau Prémont-Schwarz print, "Model for nonsingular black hole collapse and evaporation", Phys. Rev. D 81, 044036 (2010), arXiv:0912.1823 (HMP10).
Equation numbers are the labels of the arXiv texts, which were read in full; the journal texts of M10 and AM14 were not reached.
Every chart is in the signature $(-,+,+,+)$; `loop_quantum_black_hole.py` beside this file holds the charts and their checks, and `loop_quantum_black_hole_drawings.py` the drawings.

## What the metric is

M10 solves the effective equations of the Kantowski-Sachs interior of Schwarzschild's black hole for a family of Hamiltonian constraints with holonomies of fixed length, chooses the member whose solution is flat far away, and continues it across both horizons to every radius (M10 Sec. II and III).
MP09 (3) and (4) and AM14 (2) write the result as
$ds^2 = -G\,c^2dt^2 + dr^2/F + H\,d\Omega^2$ with $G = (r - r_+)(r - r_-)(r + r_\star)^2/(r^4 + a_0^2)$, $F = (r - r_+)(r - r_-)r^4/((r + r_\star)^2(r^4 + a_0^2))$, $H = r^2 + a_0^2/r^2$,
$r_+ = 2m$, $r_- = 2mP^2$, $r_\star = \sqrt{r_+r_-} = 2mP$, and $P = (\sqrt{1 + \gamma^2\delta^2} - 1)/(\sqrt{1 + \gamma^2\delta^2} + 1)$, with $\delta$ the polymeric parameter and $\gamma \approx 0.2375$ the Barbero-Immirzi parameter (MP09 below (4)).
MP09 set $a_0 = A_{\rm min}/(8\pi)$ with $A_{\rm min} = 4\sqrt{3}\pi\gamma\ell_P^2$, the area of one edge of spin $1/2$, so $a_0 \approx 0.2\ell_P^2$; AM14 (1) take the same $A_{\rm min}$.
M10 itself writes $a_0 = 2\sqrt{3}\pi\gamma\ell_P^2$ for the area and has the spheres bounce on $a_0/(4\pi)$ (M10 (26)); the page keeps the normalisation of MP09 and AM14 throughout, in which the least sphere has area $8\pi a_0 = A_{\rm min}$.
The metric solves no vacuum field equations: HMP10 Sec. II and MP09 below (4) read its Einstein tensor as an effective stress, $G^\mu{}_\nu = 8\pi GT^\mu{}_\nu/c^4$.

The page writes every chart in $m$, $P$ and $a_0$ alone, with $(r - 2m)$, $(r - 2mP^2)$ and $(r + 2mP)$ in place of the three named radii, so that each printed value is a rational function of $r$ and the three parameters.
$r_+$ and $r_-$ are named in the parameter description of $m$, and $r_\star$ is not used.
The tortoise coordinate is not given a letter, since AM14 (17) use $r^*$ for it beside $r_*$ for $2mP$; the null coordinates are defined by their differentials.

## The charts and their sources

- `static`: MP09 (3), AM14 (2).
- `eddington_finkelstein_ingoing`: $dv = c\,dt + dr/\sqrt{FG}$, AM14 (10) and HMP10 (4), $ds^2 = -G\,dv^2 + 2\sqrt{G/F}\,dv\,dr + H\,d\Omega^2$; since $G/F = (1 + r_\star/r)^4$, $\sqrt{G/F} = (1 + 2mP/r)^2$, and $\sqrt{FG} = (r - r_+)(r - r_-)r^2/(r^4 + a_0^2)$ with its sign, so the chart runs across both horizons.
- `eddington_finkelstein_outgoing`: $du = c\,dt - dr/\sqrt{FG}$, AM14 (48), the same with the sign of the cross term reversed.

No chart is printed for Christian Böhmer and Kevin Vandersloot's interior in the improved scheme, arXiv:0709.2129, which they solve numerically; for Rodolfo Gambini and Jorge Pullin's spacetime of arXiv:0805.1187, whose lapse they find only by numerical quadrature; for Abhay Ashtekar and Martin Bojowald's and Modesto's quantum interiors of 2006, given by difference equations; for Dah-Wei Chiou's schemes; for the Ashtekar-Olmedo-Singh spacetime, a later page of the 2020s list; or for rotating versions.

## The checks of each chart

`chart_check` holds each chart at points, in thirty digits and with no symbolic simplification, and runs beside every property a control, a nearby false statement, that has to fail.

- The mixed Einstein tensor is HMP10 (19) in every chart: $G^v{}_v = G^t{}_t$, $G^r{}_r$ and $G^\theta{}_\theta = G^\phi{}_\phi$, written there in $r_\pm$ and $r_*$; in the null charts $G^v{}_r = (G^r{}_r - G^v{}_v)/\sqrt{FG}$ and $G^u{}_r = (G^u{}_u - G^r{}_r)/\sqrt{FG}$, and $G^r{}_v = G^r{}_u = 0$. Control: the vacuum, $G^\mu{}_\nu = 0$.
- $g_{tt}$ and $g^{rr}$ vanish at $r = 2m$ and $r = 2mP^2$. Controls: $g_{tt}$ at $r = 2mP$, $g^{rr}$ at $2m(1 + P)^2$.
- $\kappa = \sqrt{G'F'}/2$ at the horizons is AM14 (22), $\kappa_+ = 4m^3(1 - P^2)/(16m^4 + a_0^2)$ and $\kappa_- = 4m^3P^4(1 - P^2)/(16m^4P^8 + a_0^2)$. Control: Schwarzschild's $1/(4m)$.
- Far away $r(1 - g^{rr}) \to 2m(1 + P)^2$, the ADM mass $m(1 + P)^2$ of AM14 Sec. II, and $r(1 + g_{tt}) \to 2m(1 - P)^2$. Control: $2m$.
- $dH/dr = 0$ and $H = 2a_0$ at $r = \sqrt{a_0}$ (MP09 (12)). Control: $dH/dr$ at $1.1\sqrt{a_0}$.
- Self-duality, MP09 and AM14 Sec. II: with $R = a_0/r$, $m' = a_0/(4mP^2)$ and $c\,dt' = (4m^2P^2/a_0)\,c\,dt$ the metric is unchanged. Control: $m' = m$.
- At $P = a_0 = 0$ the static chart is Schwarzschild's published chart with $r_s = 2m$. Control: $P = 1/7$.
- The null charts are the static chart pulled back along $c\,dt = dv - dr/\sqrt{FG}$ and $c\,dt = du + dr/\sqrt{FG}$. Control: the cross term with $(1 + P)^2$ for $(1 + 2mP/r)^2$.

A metric with $(r + mP)^2$ for $(r + 2mP)^2$ is refused by every chart, at its first check, the stress.
The Kretschmann scalar is printed as the sum of squares of the four distinct curvature components of the static chart, $K = 4(R^{tr}{}_{tr})^2 + 8(R^{t\theta}{}_{t\theta})^2 + 8(R^{r\theta}{}_{r\theta})^2 + 4(R^{\theta\phi}{}_{\theta\phi})^2$, each numerator grouped by the monomials in $r$, $m$ and $a_0$ with each coefficient, a polynomial in $P$, factored, as $m\,r^{10}(P - 1)^2$; it is 1,475 characters where the expanded scalar is 3,923, the same text on the three charts, each read back against its own chart's scalar.
Each chart printed in under 8 seconds with `--budget 1200`, with the scalar in that form: static 7.38 s of wall time and 7.30 s of processor time, ingoing 7.74 s and 7.66 s, outgoing 7.63 s and 7.56 s; its checks take under half a second.

## The physics the History and the drawings state, checked in the page tests

- Temperature: $T = \hbar c\kappa_+/(2\pi k_B)$ grows as $m^3$ for a light hole and falls as $(1 - P^2)\hbar c/(8\pi k_Bm)$ for a heavy one, greatest where $16m^4 = 3a_0^2$ (AM14 (22)).
- Mass seen from the second flat region: in $R = a_0/r$, $R(1 - g^{RR}) \to 2m'(1 + P)^2$, a mass $a_0(1 + P)^2/(4mP^2)$ inversely proportional to $m$ (MP09, AM14 Sec. II).
- Stability bound of Eric Brown, Robert Mann and Leonardo Modesto, arXiv:1006.4164 (32): $\kappa_- \le \kappa_+$ exactly when $m(1 + P)^2 \le \sqrt{a_0}(1 + P)^2/(2P)$, since $\kappa_- = \kappa_+$ at $m = \sqrt{a_0}/(2P)$.
- Curvature: the published Kretschmann scalar is finite everywhere and greatest at a radius of the order of $\sqrt{a_0}$ whatever the mass (M10 Sec. III); at $P = 0.01$ and $a_0 = 0.01$ the greatest value lies at $r = 0.102$, $0.148$, $0.095$ and $0.095$ for $m = 10$, $10^3$, $10^5$ and $10^7$, the second where the inner horizon $r_- = 0.2$ is near.
- Energy conditions: with $\rho = -G^t{}_t/(8\pi)$, $p_r = G^r{}_r/(8\pi)$ in units $G = c = 1$, $\rho + p_r < 0$ outside the outer horizon (at $m = 10$, $P = 0.01$, $a_0 = 0.01$ and $r = 30$), so the null energy condition fails there; at $P = 0.1$ the density is negative inside $r_-$, for $0.0073 < r < 0.12$, as MP09 Fig. 1 shows; in HMP10 Sec. II the entries "violate the positive energy condition".

## The drawings

Every drawing is at $m = 1$, $P = 1/2$ and $a_0 = 1/16$, so $r_+ = 2m$, $r_- = m/2$, $\sqrt{a_0} = m/4$ inside $r_-$, and $2mP = m$.
$P = 1/2$ is far above the bound $P < 5.5 \times 10^{-6}$ of Tao Zhu and Anzhong Wang, arXiv:2008.08704, and is taken so that the two horizons and the least sphere stand apart on one drawing.
The tortoise coordinate is $r_* = r + (4097/1536)\ln|r/2 - 1| - (17/96)\ln|2r - 1| + (5/512)\ln r - 1/(256r)$, whose derivative is $(r^4 + a_0^2)/(r^2(r - r_+)(r - r_-))$, with the residues $1/(2\kappa_+)$ and $-1/(2\kappa_-)$, $\kappa_+ = 768/4097$ and $\kappa_- = 48/17$; $r_* \to -\infty$ as $r \to 0$.

- Spacetime diagrams: one for each chart, the static chart oriented by its ingoing rays, the ingoing chart by its ingoing rays and the outgoing chart by its outgoing rays; $v - r$ is not a time function here, since $2\sqrt{G/F} < G$ near $r = 0.12m$, so neither null chart is oriented by $v - r$ or $u + r$. The rays are checked against the closed forms $ct \pm r_*$, $v$ and $v - 2r_*$, $u$ and $u + 2r_*$; the null charts are traced in steps of 0.001 of the drawing, since at the default 0.0025 the closed form of the rays that cross from the second flat region drifted by $1.5 \times 10^{-5}$, past the tolerance $10^{-5}$, and at 0.001 it drifts by $9.5 \times 10^{-7}$.
- Embedding diagrams: the equator of the slice $t = 0$, with $\rho = \sqrt{H}$ and $dz^2 = dr^2/F - d\rho^2$, positive on both static regions (least value 0.12 outside $r_+$ and 6.99 inside $r_-$). Outside $r_+$ two sheets join at the outer bifurcation sphere. Inside $r_-$ the slice runs through the inner bifurcation sphere, its widest circle, narrows on each side to the throat $r = \sqrt{a_0}$ of radius $\sqrt{2a_0}$, and opens into a flat region as $r \to 0$; it is drawn to $r = m/48$, where $\rho = 3.00m$. Each profile is checked against an independent quadrature of $\sqrt{g_{rr} - \rho'^2}$ in $s = \sqrt{|r - r_\pm|}$, in which the integrand stays finite at the horizon. Between the horizons a slice of constant $t$ is no moment of space.
- Conformal diagrams: Reissner and Nordström's tower, as Hayward's is drawn (`conformal.hayward`), placed by the Kruskal coordinate of the outer horizon. The tool's tower takes $-g_{tt}g_{rr} = 1$ and $1/f$ as 1 plus simple poles, neither of which holds here, so the drawing subclasses it with the closed form of $r_*$ above and checks $(dr_*/dr)^2FG = 1$, the roots and both surface gravities against the published metric. Since $r_* \to -\infty$ as $r \to 0$, each inner cell is a whole diamond, a second flat region with $r \to 0$ at its spatial infinity, the corner $(p, q) = (0, \pi)$, and null infinity on its two outer edges, as M10 Fig. 10, AM14 Fig. 1 and HMP10 Fig. 1 draw it. Across $r_-$ the map is continuous and not smooth; on either side the coordinate that changes along a ray closes on the edge of its cell with $\tan$ of its distance proportional to $|r - r_-|^{\kappa_+/\kappa_-}$, the power 0.066, which is checked at $|r - r_-| = 2^{-27}$ and $2^{-43}$ in place of comparing the two sides.
- Curvature figure: both published scalars of the static chart against $r$ from 0 to $4m$ beside Schwarzschild's with $r_s = 2m$, drawn by `curvature.py` from the stored scalars; the null charts publish the same scalars. The Kretschmann scalar is greatest, $487/m^4$, at $r = 0.217m = 0.87\sqrt{a_0}$, and falls below its panel only toward $r \to 0$; the Ricci scalar changes sign at $r = 0.096m$ and $0.281m$.

No movie is drawn, so there is no MOVIES or STACKS entry, and every moment lies on every drawing.

## The Related entries

Eight spacetimes answer this one: Schwarzschild's (generalisation), Kantowski and Sachs's (composite), Reissner and Nordström's (family), the bounce of loop quantum cosmology (programme), Nariai's (family), the quantum Oppenheimer-Snyder collapse (family), the black hole fireworks (family) and mass inflation (family).
This spacetime's text for Kantowski and Sachs's says only that the region between the horizons is a Kantowski-Sachs universe: its least sphere $r = \sqrt{a_0}$ lies between the horizons only when $r_- < \sqrt{a_0}$, the case M10 describes after its (19), and for a heavy hole with $P$ near its bound it lies inside $r_-$, at the throat of the inner region.
