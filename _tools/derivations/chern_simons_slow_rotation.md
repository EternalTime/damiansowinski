# The slowly rotating black holes of dynamical Chern-Simons gravity

`chern_simons_slow_rotation.py` beside this file defines both charts and their checks, and `chern_simons_slow_rotation_drawings.py` the drawings.

## Step 1. The theory and its units

Yunes and Pretorius write the action, their (2) to (7), as $\kappa\int R + \tfrac{1}{4}\alpha\int\vartheta\,{}^*\!RR - \tfrac{1}{2}\beta\int(\nabla\vartheta)^2$ with $\kappa = 1/(16\pi G)$, signature $(-,+,+,+)$, $\epsilon_{tr\theta\phi} = +\sqrt{-g}$, ${}^*R^a{}_b{}^{cd} = \tfrac{1}{2}\epsilon^{cdef}R^a{}_{bef}$ and ${}^*\!RR = {}^*R^a{}_b{}^{cd}R^b{}_{acd}$.
The field equations are $G_{ab} + (\alpha/\kappa)C_{ab} = T_{ab}/(2\kappa)$ with $C^{ab} = v_c\epsilon^{cde(a}\nabla_eR^{b)}{}_d + v_{cd}{}^*R^{d(ab)c}$, $v_c = \nabla_c\vartheta$, $v_{cd} = \nabla_c\nabla_d\vartheta$ and $T_{ab} = \beta(v_av_b - \tfrac{1}{2}g_{ab}v^2)$, and $\beta\,\Box\vartheta = -\tfrac{1}{4}\alpha\,{}^*\!RR$.
In units with $G = c = 1$ the dimensions of $\alpha$, $\beta$ and $\vartheta$ are tied by one choice, their Sec. II; the page takes their natural one, $\vartheta$ and $\beta$ pure numbers and $\alpha$ an area, so that $\xi = \alpha^2/(\beta\kappa)$ is a length to the fourth power, as their (37) says of $\xi$.
The charts keep $c$ and write the mass as the length $m = GM/c^2$, so every term of the metric is a length or a number as in every other black hole of the collection.

Konno, Matsuyama and Tanda's action of 2009 is Yunes and Pretorius's with $\alpha = \ell/(16\pi)$, $\beta = 1$ and $\kappa = 1/(16\pi)$, so $\xi = \ell^2/(16\pi)$; their frame dragging, with $J = ma$, is the first chart's, which the check holds, and their scalar has the opposite sign, from their Riemann tensor of the opposite sign.

## Step 2. The first chart

Yunes and Pretorius's solution to first order in $a$ and in $\xi$: Schwarzschild's metric with $g_{t\phi} = -2am\sin^2\theta/r + \tfrac{5}{8}\xi a r^{-4}(1 + 12m/(7r) + 27m^2/(10r^2))\sin^2\theta$, from their (38), and the scalar of their (35), $\vartheta = \tfrac{5}{8}(\alpha/\beta)(a\cos\theta/(mr^2))(1 + 2m/r + 18m^2/(5r^2))$.
`vm.ORDERS` keeps the first order in $a$; every $\xi$ of the metric stands beside $a$, so the tensors are linear in $\xi$ at that order.
The check, in forty digits or more at points:

- the field equations at first order in $a$ from the chart's own Einstein tensor and the C-tensor of the scalar on Schwarzschild's background, with $\xi = \alpha^2/(\beta\kappa)$; the term $v_c\epsilon^{cde(a}\nabla_eR^{b)}{}_d$ is of second order, since the Ricci tensor vanishes at $a = 0$, and $T_{ab}$ is of second order; only $C_{t\phi}$ is nonzero, $\tfrac{15}{8}(\alpha/\beta)a(r - 2m)(3r^2 + 8mr + 18m^2)\sin^2\theta/r^9$, and $G_{t\phi}$ is its negative times $\alpha/\kappa$; the control is $\xi$ a tenth too small;
- the whole metric, uncut, against the field equations at $a = 10^{-10}$ and $2 \times 10^{-10}$: the residual quadruples, so it is of second order in $a$; with $5/8$, $12/7$ or $27/10$ changed it doubles;
- the Pontryagin density of Kerr's metric at first order in $a$, $288m^2a\cos\theta/r^7$ (Yagi, Yunes and Tanaka's (25)), beside $287$; the scalar's equation at $\xi = 0$, beside the scalar with $5/9$ or $17/5$; and through first order in $\xi$ with their next correction (39), beside $25/449$ for its $25/448$;
- at $a = 0$ Schwarzschild's metric for every $\xi$, with a Pontryagin density of zero, so a constant scalar solves the theory; at $\xi = 0$ Kerr's metric cut to first order in $a$;
- $\omega = -g_{t\phi}/g_{\phi\phi} = 2ma/r^3 - \tfrac{5}{8}\xi ar^{-6}(1 + \dots)$, below Kerr's for $\xi > 0$; Konno, Matsuyama and Tanda's form; $\omega = (a/(4m^2))(1 - \tfrac{709}{7168}\xi/m^4)$ at $r = 2m$, Yagi, Yunes and Tanaka's (45) at first order, beside $710$; and $2ma/r^3$ far away;
- $g^{rr}$ and $g_{tt}$ vanishing at $r = 2m$, so the horizon and the ergosurface stand there, as Yunes and Pretorius's Sec. IV says;
- the dipole: $r^2\vartheta \to \tfrac{5}{8}(\alpha/\beta)a\cos\theta/m$ far away.

The chart printed and checked in 59 seconds on 16 December 2026; its Kretschmann scalar is $48m^2/r^6$ and its Ricci scalar $0$ at this order.

## Step 3. The second chart

Yagi, Yunes and Tanaka's metric of 2012, their (40) to (44) as corrected in the arXiv version 4, Kerr's metric in Boyer and Lindquist's coordinates plus $g_{t\phi}$ of the first chart and their $g^{CS}_{tt}$, $g^{CS}_{rr}$, $g^{CS}_{\theta\theta}$ and $g^{CS}_{\phi\phi} = \sin^2\theta\,g^{CS}_{\theta\theta}$, read from the article with $\zeta = \xi/m^4$ and $\chi = a/m$, so that $\zeta\chi^2m^3/r^3 = \xi a^2/(m^3r^3)$.
The five radial polynomials are named $A_t$, $B_t$, $A_r$, $B_r$ and $A_\theta$, and $A_\theta$ is read whole through `vm.READ_WHOLE`.
`vm.ORDERS` counts $a$ as second order and $\xi$ as first and keeps the fifth, which keeps $a^2$, $a\xi$ and $a^2\xi$ and drops $a^3$; it drops no term the metric holds to its order, since every $\xi$ in the metric stands beside $a$, so a term in $\xi^2$ carries $a^2$ as well and is of the sixth order.

Before the chart was written, a prototype held the whole metric, uncut, with Kerr's part whole, against the field equations at $(a, \xi) = (\lambda^2a_0, \lambda\xi_0)$ for $\lambda = 10^{-4}$ and $2 \times 10^{-4}$ in eighty digits: the residual grew 64 times, so every term through the fifth order cancels and the reading of the article's coefficients holds; it took 730 seconds and is not repeated in the check.
The check:

- $G_{ab} + \xi\hat C_{ab} - \tfrac{1}{2}\xi\hat T_{ab} = 0$ through the fifth order, where $\hat C$ and $\hat T$ are the C-tensor and the stress tensor of the scalar with $\alpha/\beta = 1$, so that $(\alpha/\kappa)C = \xi\hat C$ and $T/(2\kappa) = \tfrac{1}{2}\xi\hat T$; $\hat C$ needs the metric through first order in $a$ at $\xi = 0$ and $\hat T$ Schwarzschild's; the controls are $201/1793$ in $g_{tt}$ and $25/385$ in $g_{rr}$, each the linear change of the Einstein tensor on Schwarzschild's metric, from `fluid_gravity.ricci_at`;
- at $\xi = 0$ Kerr's metric through second order in $a$, and through first order in $a$ the first chart;
- no term in $a^2$ in the Pontryagin density, so the scalar gains none at that order, as Yunes and Pretorius's $\vartheta^{(2,0)} = 0$ says;
- the horizon of their (55), $g_{tt}g_{\phi\phi} - g_{t\phi}^2 = 0$ at $r_H = m + \sqrt{m^2 - a^2} - \tfrac{915}{28672}\xi a^2/m^5$, beside $916$, and the ergosurface of their (56), beside $2837/915$.

The correction to $g_{rr}$ diverges at $r = 2m$, as Yagi, Yunes and Tanaka say of their (40), so the chart's domain is $r > 2m$ and its drawings start at $r = 5m/2$.

## Step 4. The drawings

`chern_simons_slow_rotation_drawings.py` records each choice in its docstring: the plane of $t$ and $r$ on the axis of each chart, where $g_{t\phi}$ vanishes and the plane is totally geodesic; the equatorial slice $t = 0$ of each chart embedded, the first being Schwarzschild's slice of the same mass; no conformal diagram, since each metric solves the field equations only to an order in $a$ and in $\xi$ and no source gives the causal structure of either beyond its chart; and the curvature figure of the second chart, since the first chart's Kretschmann scalar is Schwarzschild's.
The exceptions file names the two axis planes, on which neither equatorial slice lies.
