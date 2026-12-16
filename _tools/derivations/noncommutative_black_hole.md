# The noncommutative geometry inspired black hole: derivation notes

The page holds three charts of the black hole of Piero Nicolini, Anais Smailagic and Euro Spallucci, "Noncommutative geometry inspired Schwarzschild black hole", Phys. Lett. B 632, 547 (2006), arXiv:gr-qc/0510112 (NSS06), a chart of its charged member and a chart of its member in five dimensions.
Equation numbers are the labels of the arXiv texts, which were read in full.
Every chart is in the signature $(-,+,+,+)$ and in units with $G = c = 1$, as NSS06 write it, the charged chart with $4\pi\epsilon_0 = 1$ as well and the chart in five dimensions with Newton's constant of five dimensions $G = 1$; `noncommutative_black_hole.py` beside this file holds the charts and their checks, and `noncommutative_black_hole_drawings.py` the drawings.

## What the metric is

Anais Smailagic and Euro Spallucci, J. Phys. A 36, L517 (2003), arXiv:hep-th/0308193, average fields over the coherent states of a plane with $[x, y] = i\theta$, and a Dirac delta in the coordinates becomes a Gaussian of width $\sqrt\theta$.
NSS06 (2) put that Gaussian in place of a point mass, $\rho = M e^{-r^2/(4\theta)}/(4\pi\theta)^{3/2}$, keep Einstein's tensor, and take an anisotropic fluid with $p_r = -\rho$ and $p_\perp = -\rho - (r/2)\,d\rho/dr$, which conservation fixes (NSS06 (3) and (4)).
NSS06 (6) and (7) give $ds^2 = -f\,dt^2 + dr^2/f + r^2d\Omega^2$ with $f = 1 - (4M/(r\sqrt\pi))\,\gamma(3/2, r^2/(4\theta))$, $\gamma$ the lower incomplete gamma function.
With $\gamma(3/2, x) = (\sqrt\pi/2)\,\mathrm{erf}(\sqrt x) - \sqrt x\,e^{-x}$, the form Davide Batic and Denys Dutykh print in Eur. Phys. J. C 84, 622 (2024), arXiv:2406.03353, (7), $f = 1 - 2m/r$ with $m = M\,\mathrm{erf}(r/(2\sqrt\theta)) - (Mr/\sqrt{\pi\theta})\,e^{-r^2/(4\theta)}$.

The page holds $\rho$ and $m$ as names with declared slopes, `HELD` and `RATES` in the module, $d\rho/dr = -r\rho/(2\theta)$ and $dm/dr = 4\pi r^2\rho$, as Born and Infeld's page holds its mass function; the reader checks each slope against the name's definition.
Every printed value is then rational in $r$, $m$, $\rho$ and $\theta$.
The reader gained `\mathrm{erf}` for the definition of $m$, read as sympy's `erf`.
$\theta$ is the area of the commutator on the page and in its History, so the polar angle of every chart is $\vartheta$, which the reader and the printer gained as a Greek name.

## The charts and their sources

- `static`: NSS06 (6).
- `eddington_finkelstein_ingoing`: $v = t + r_*$ with $dr_*/dr = 1/f$, $ds^2 = -f\,dv^2 + 2\,dv\,dr + r^2d\Omega^2$, Yun Soo Myung, Yong-Wan Kim and Young-Jai Park, JHEP 02 (2007) 012, arXiv:gr-qc/0611130, (13).
- `eddington_finkelstein_outgoing`: $u = t - r_*$, the same with the cross term reversed, Leonardo Modesto and Nicolini, Phys. Rev. D 82, 104035 (2010), arXiv:1005.5605, (11), written there in the signature $(+,-,-,-)$ as the seed of their rotating hole.

## The checks of each chart

`chart_check` holds each chart at points, in thirty digits and with no symbolic simplification, and runs beside every property a control, a nearby false statement, that has to fail.

- The mixed Einstein tensor is $8\pi$ times the fluid's, $G^t{}_t = G^r{}_r = -8\pi\rho$ and $G^\vartheta{}_\vartheta = G^\phi{}_\phi = -8\pi\rho(1 - r^2/(4\theta))$, with no off-diagonal part, in every chart; $\rho$, $m$, $r$ and $\theta$ are drawn independently, since no relation among them is left once the slopes are written. Controls: the vacuum, and an isotropic fluid with $p_\perp = -\rho$.
- $\rho$ is the Gaussian, $m$ the written mass function, and $dm/dr = 4\pi r^2\rho$. Control: $dm/dr = 2\pi r^2\rho$.
- The extremal hole by root-finding in forty digits: $M_0 = 1.904119075627\sqrt\theta$ and $r_0 = 3.022437112655\sqrt\theta$, against NSS06's 1.9 and 3.0, Stefano Ansoldi's 1.9041 and 3.0225 (arXiv:0802.0330) and Batic and Dutykh's $M_0 = 1.904119076$; $f(r_0) = 0$ at $M_0$, and $f$ has no root at $M = 1.8\sqrt\theta$. Control: $f(3\sqrt\theta) = 0$ at $M_0$.
- At $M = 3\sqrt\theta$ the horizons are $r_- = 1.6026\sqrt\theta$ and $r_+ = 5.9973\sqrt\theta$.
- Near the centre $2m/r \to \Lambda r^2/3$ with $\Lambda = M/(\sqrt\pi\,\theta^{3/2})$, and $R(0) = 32\pi\rho(0) = 4\Lambda$, NSS06 (14). Control: $2m/r \to \Lambda r^2$.
- $m \to M$ far away.
- As $\theta \to 0$ the static chart is Schwarzschild's published chart with $r_s = 2M$. Control: $\theta = 1$.
- Each null chart is the static one pulled back along $dt = dv - dr/f$ or $dt = du + dr/f$. Control: the cross term with its sign reversed.

The Ricci scalar is printed as $4\pi\rho(8\theta - r^2)/\theta$, which changes sign at $r = 2\sqrt2\sqrt\theta$, and the Kretschmann scalar as $(16/r^6)\left((m - \pi r^5\rho/\theta)^2 + (m - 4\pi r^3\rho)^2 + m^2\right)$, the squares of the three distinct components of the Riemann tensor in the frame of a static observer; `print_charts.py` checks both against the computed scalars.

## The charged hole

- `charged`: Stefano Ansoldi, Nicolini, Smailagic and Spallucci, "Non-commutative geometry inspired charged black holes", Phys. Lett. B 645, 261 (2007), arXiv:gr-qc/0612035 (ANSS07), (13), with the Gaussian charge of their (1), its field (5), and $M$ the mass-energy measured far away of their (12).
With $\gamma(1/2, x) = \sqrt\pi\,\mathrm{erf}(\sqrt x)$ the line element is the static one with $m = (M - Q^2/\sqrt{8\pi\theta})(\mathrm{erf}(r/(2\sqrt\theta)) - (r/\sqrt{\pi\theta})e^{-r^2/(4\theta)}) + (Q^2/\sqrt{8\pi\theta})\,\mathrm{erf}(r/\sqrt{2\theta}) - (Q^2/(2r))\,\mathrm{erf}(r/(2\sqrt\theta))^2$, the mass inside $r$ with the field's energy, and $Q^2/\sqrt{8\pi\theta}$ is the energy of the field of the smeared charge.
The chart holds $\rho$, $\rho_e$, $m$ and $E$ with $d\rho_e/dr = -r\rho_e/(2\theta)$, $dE/dr = 4\pi\rho_e - 2E/r$ and $dm/dr = 4\pi r^2\rho + r^2E^2/2$; $E$ is declared after $m$, since the reader reads $e^x$ through sympy's $E$, which a parameter $E$ declared first would replace.
ANSS07 and the review of Nicolini (arXiv:0807.1939, its (79) to (84)) say the fluid is that of the neutral hole; the metric solves the Einstein-Maxwell equations only with the electric force on the smeared charge in its tangential pressure, $p_\perp = -\rho(1 - r^2/(4\theta)) - r\rho_eE/2$, which conservation with the Lorentz force fixes.
The check holds $G^\mu{}_\nu = 8\pi(T_\mathrm{fluid} + T_\mathrm{field})$ with that pressure, and the neutral fluid's pressure is its control, which fails; `verify_charged.py` in the scratch folder did the same to forty digits before the chart was written.
The check also holds the chart to ANSS07's (5) and (13) through `lowergamma`, with their (6) at the bare mass as the control, to $m \to M - Q^2/(2r)$ and $E \to Q/r^2$ far away, and to Reissner and Nordstrom's published chart as $\theta \to 0$.
The least mass with a horizon is $M_0$ at $Q = 0$ and grows with $Q$: 1.904, 2.047, 2.470 and 3.145 $\sqrt\theta$ at $Q$ = 0, 1, 2 and 3 $\sqrt\theta$, and about $Q$ for large $Q$.
Near the centre $2m/r \approx \Lambda r^2/3$ with $\Lambda = (M - Q^2/\sqrt{8\pi\theta})/(\sqrt\pi\,\theta^{3/2})$, the bare mass alone, as ANSS07 (11) has it; at the extremal hole that mass is negative from about $Q = 5\sqrt\theta$, so the convention says de Sitter's core for $\Lambda > 0$.

## The hole in five dimensions

- `hyperspherical_five`: Thomas G. Rizzo, "Noncommutative inspired black holes in extra dimensions", JHEP 09 (2006) 021, arXiv:hep-ph/0606051, his (4), (5), (7) and (11) at $n = 1$, where his $F_1 = \gamma(2, x) = 1 - (1 + x)e^{-x}$.
His Einstein equations (9) have $8\pi G = M_*^{-3}$; with $G = 1$ the line element is $-f\,dt^2 + dr^2/f + r^2 d\Omega_3^2$ with $f = 1 - 8m/(3\pi r^2)$, $m = M\gamma(2, r^2/(4\theta))$, $dm/dr = 2\pi^2r^3\rho$, and $p_\perp = -\rho(1 - r^2/(6\theta))$, his (7) at $n = 1$.
The check holds Einstein's equations with that fluid, the four-dimensional pressure as the control, his (11), the least mass $15.79\,\theta$ where $q = r^2/(4\theta)$ solves his (17), $e^q = 1 + q + q^2$, and Tangherlini's published chart as $\theta \to 0$.
His $m \gtrsim 400$ at $y = n = 1$ is that least mass in his units: $M_* = (8\pi)^{-1/3}$, $\theta = 1/M_*^2$, and $m = M/M_* = 8\pi \times 15.79 = 396.9$.
In these units $M$ is a length squared and $\rho$ is $1/L^2$, as in four dimensions.

## The drawings

`noncommutative_black_hole_drawings.py` draws the neutral hole at $\theta = 1$ and $M = 3\sqrt\theta$, where $r_- = 1.6026$ and $r_+ = 5.9973$, $\kappa_- = 0.40166$ and $\kappa_+ = 0.082739$, and de Sitter's core has $\Lambda = 3/\sqrt\pi$ and radius $\ell = \sqrt{3/\Lambda} = \pi^{1/4}$.
The tortoise coordinate has no closed form: $r_* = r + A_+\ln|r/r_+ - 1| + A_-\ln|r/r_- - 1| + h(r)$ with $A_\pm = 1/f'(r_\pm)$, and $h$ the integral of the smooth remainder of $1/f$ by a 24-point Gauss-Legendre rule on steps of 0.005 out to $r = 14$, with the horizons among the nodes, a cubic spline between them, and Schwarzschild's form beyond, where $m = M$ to a part in $10^{21}$.
Within $10^{-4}$ of each horizon the remainder, where $1/f$ and its pole cancel to a few digits, is the straight line between its values on either side.
$r_*$ agrees with a quadrature of $1/f$ to $2\times10^{-15}$ and its slope times $f$ is 1 to $4\times10^{-9}$; $r_*(0) = 0$, so the centre is the vertical line $X = \pi/2$ of each inner cell of the conformal diagram, Reissner and Nordstrom's tower with a regular centre, as Arraut, Batic and Nowakowski draw it (arXiv:1001.2226, their Fig. 1) and as Hayward's drawing has it.
The Eddington-Finkelstein views are drawn on $0 \le r \le 10\sqrt\theta$, against $v - r$ from $-9$ to $3$ and $u + r$ from $-3$ to $9$, so that the moment $t = 0$ outside $r_+$, where $A_+ = 6.04$ makes $r_* - r$ large and negative, lies in the window.
The charged chart is drawn at $Q = \sqrt\theta$, where $r_- = 1.682$ and $r_+ = 5.824$, and the chart in five dimensions at $M = 24\theta$, where $r_- = 1.508$ and $r_+ = 4.410$; they are other spacetimes than the neutral hole's moments, which `exceptions/noncommutative_black_hole.json` keeps off their views.
Their causal structure is the neutral hole's, two horizons and a regular centre, so the conformal diagram is drawn once, for the three neutral charts.
The embedding diagram draws $t = 0$ outside $r_+$, through the outer bifurcation sphere into a second exterior, and inside $r_-$, from the cap $z = r^2/(2\ell)$ of de Sitter's sphere at the centre through the widest circle into a second region; $g_{rr} = 1/f \ge 1$ wherever $f > 0$, so flat space holds both.
The curvature figure draws both published scalars of the static chart beside Schwarzschild's at $r_s = 2M$: $K$ is greatest at the centre, de Sitter's $8\Lambda^2/3 = 7.639/\theta^2$, and falls outward, and $R$ changes sign at $r = 2\sqrt{2\theta}$ alone.
The published $K$ divides by $r^6$, so at the point $r = 0$ itself it evaluates to nothing, which its panel check allows.
`null_rays.numeric_modules` evaluates the error function through scipy, as it does Bessel functions, and the areal radius of a view reads $\vartheta$ where $\theta$ names a parameter.
