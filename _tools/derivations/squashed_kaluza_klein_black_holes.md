# The squashed Kaluza-Klein black holes: charts, checks and drawings

The page `squashed_kaluza_klein_black_holes` has the charts that printed within an hour of processor time, printed by `print_charts.py` through `squashed_kaluza_klein_black_holes.py` and checked there at points before anything is written.
Every chart keeps factors of $c$ explicit, with its time having dimensions of time, and its components are printed in the chart $x^0 = ct$ or $x^0 = cT$.

## Step 1. The theory and the check

Both sources take the action $S = (16\pi G)^{-1}\int d^5x\sqrt{-g}\,(R - F_{\mu\nu}F^{\mu\nu})$, their (1), whose equations are $G_{\mu\nu} = 2(F_{\mu\lambda}F_\nu{}^\lambda - \tfrac{1}{4}g_{\mu\nu}F^2)$ and $\nabla_\mu F^{\mu\nu} = 0$, their (2) and (3).
The trace gives $R = F^2/3$ in five dimensions, so `residuals` holds the trace-reversed form $R_{\mu\nu} = 2F_{\mu\lambda}F_\nu{}^\lambda - \tfrac{1}{3}g_{\mu\nu}F^2$, the form the page `bmpv` checks for minimal supergravity.
`residuals` takes the derivatives of the metric and the potential symbolically, evaluates them at an event and builds the Christoffel symbols and the Ricci tensor there in 40 digits, with no simplification; it also returns $\epsilon^{\mu\nu\rho\sigma\tau}F_{\nu\rho}F_{\sigma\tau}$, the source a Chern-Simons term would add to Maxwell's equation, which vanishes in every chart because every component of $F$ has one index along the time.
`check_chart` first holds the metric read from the printed line element to the metric `metric()` builds from the source's equations, then the field equations to $10^{-25}$ of the largest Ricci component, and then the control: with the potential's coefficient $\sqrt{3}/2$ replaced by $1$ a third of the Maxwell stress is left unbalanced, and the check fails unless that residual passes $10^{-12}$ at every event.
A control at $10^{-3}$, tried first, passed at two events of the asymptotic chart far from the hole, where the field is weak, and the threshold was set at $10^{-12}$, still thirteen orders above the residual of the true potential.

## Step 2. The squashed chart

Source: Ishihara and Matsuno, Prog. Theor. Phys. 116, 417 (2006), hep-th/0510094, eqs. (3)-(5) and (8), with $\sigma_3 = d\psi + \cos\theta\,d\phi$ and $(\sigma_1)^2 + (\sigma_2)^2 = d\theta^2 + \sin^2\theta\,d\phi^2$, $0 \le \theta < \pi$, $0 \le \phi < 2\pi$, $0 \le \psi < 4\pi$, $0 < r < r_\infty$ and $0 < r_- \le r_+ < r_\infty$.
The potential is their $A = \pm(\sqrt{3}/2)(r_+r_-/r^2)\,dt$, written $c\,dt$ with $t$ a time.
Printed in 21 seconds; the Kretschmann scalar is 742 characters, and the Ricci scalar is $-2r_+^2r_-^2/(r^6k^2) = F^2/3$.
Their (17) prints the power of $k_0$ as $8$; the printed scalar times $r^{12}k_0^4/(r_+^4r_-^4)$ tends to $508$ as $r \to 0$ and the same with $k_0^8$ does not, so the page states nothing from (17) and the test holds the fourth power.

## Step 3. The asymptotic chart

Source: their (10)-(14), $\rho = \rho_0r^2/(r_\infty^2 - r^2)$, $\rho_0 = (r_\infty/2)\sqrt{k_0}$, $k_0 = (r_\infty^2 - r_+^2)(r_\infty^2 - r_-^2)/r_\infty^4$, $\rho_\pm = \rho_0r_\pm^2/(r_\infty^2 - r_\pm^2)$ and $T = \sqrt{k_0}\,t = 2\rho_0t/r_\infty$.
Their $V$, $K^2$, $R^2 = \rho^2K^2$ and $W^2 = (\rho_0 + \rho_+)(\rho_0 + \rho_-)K^{-2}$ are written out, since $V$ is the Gibbons-Hawking function of the last two charts, $K$ the letter of the Kretschmann scalar and $R$ their radius.
Their potential in $T$ is $(\sqrt{3}/2)\sqrt{\rho_+\rho_-}(\rho + \rho_0)/(\rho_0\rho)\,dT$, since $r_+r_- = 2r_\infty\sqrt{\rho_+\rho_-}$; less the constant $(\sqrt{3}/2)\sqrt{\rho_+\rho_-}/\rho_0$ it is the chart's $(\sqrt{3}/2)(\sqrt{\rho_+\rho_-}/\rho)\,c\,dT$.
`check_pullback` holds the chart to the squashed one pulled back along $r = r_\infty\sqrt{\rho/(\rho + \rho_0)}$ and $t = r_\infty T/(2\rho_0)$, with $r_\infty = 2\sqrt{(\rho_0 + \rho_+)(\rho_0 + \rho_-)}$ and $r_\pm^2 = r_\infty^2\rho_\pm/(\rho_0 + \rho_\pm)$.

## Step 4. The extremal hole on the Taub-NUT space

Source: Ishihara, Kimura, Matsuno and Tomizawa, Class. Quantum Grav. 23, 6919 (2006), hep-th/0605030, eqs. (4)-(11), with their $L$, the radius of the circle at infinity, written $r_\infty$, so $\zeta \sim \zeta + 2\pi r_\infty$ and $N = nr_\infty/2$.
Ishihara and Matsuno's own harmonic form, their (25)-(27) in $\bar r^2 = r^2 - r_+^2$, is the same hole at $n = 1$; the checker's reader takes no barred letter for a coordinate, and this chart, with the letters of the two-hole chart, also covers $n \ge 2$.
At $n = 1$ and $M < N$ it is the asymptotic chart at $\rho_+ = \rho_- = M$ and $\rho_0 = N - M$ with $\rho = R + M$ and $\zeta = N\psi$, which `check_pullback` holds; the run by hand of 15 December 2026 also held their (25)-(27) to the squashed chart at $r_- = r_+$ along $\bar r^2 = r^2 - r_+^2$.
Printed in 4 seconds; the Ricci scalar is $-M^2/(2(R + M)^3(R + N))$.

## Step 5. Two holes on the Gibbons-Hawking space

Source: their (21)-(24), the first hole at $R = 0$ and the second at $R = a$ on $\theta = \pi$, with $N_i = n_ir_\infty/2$, the field $A = \pm(\sqrt{3}/2)H^{-1}c\,dT$, and the harmonic functions $H = 1 + M_1/R + M_2/\sqrt{R^2 + a^2 + 2aR\cos\theta}$ and $V^{-1} = 1 + N_1/R + N_2/\sqrt{R^2 + a^2 + 2aR\cos\theta}$.
The print of 16 December 2026, with `--budget 3600` under a limit of one hour of processor time, stopped in its first step, `chart`, which builds the chart's tensors from the line element: it did not finish inside 3600 s, so the chart was neither checked nor written.
The page has no chart of the two holes; the History states the solution and its lens-space horizons from the source.

## Step 6. The drawings

`squashed_kaluza_klein_black_holes_drawings.py` draws the squashed and asymptotic charts at one member, in units of $r_\infty$: $r_+ = 3r_\infty/4$ and $r_- = 9r_\infty/16$.
The member was chosen so that both charts have rational parameters: $(r_\infty^2 - r_+^2)(r_\infty^2 - r_-^2) = 1225r_\infty^4/4096$ is a square, so $k_0 = 1225/4096$, $\rho_0 = 35r_\infty/128$, $\rho_+ = 45r_\infty/128$, $\rho_- = 81r_\infty/640$ and $T = 35t/64$.
It has $k = 25/16$ on the outer horizon and $16/25$ on the inner one, and the ratio of the surface gravities is $\kappa_-/\kappa_+ = (r_+/r_-)^3k(r_+)^2 = 625/108$, which leaves the lines inside $r_-$ of the conformal diagram apart.
On the plane of $t$ and $r$ the tortoise coordinate has $dr_*/dr = k/f$, a rational function with simple poles at $\pm r_\pm$ and double poles at $\pm r_\infty$; its residues and the coefficients of the double poles were found as limits in sympy, and
$r_* = \tfrac{75}{56}\ln|(4r - 3)/(4r + 3)| - \tfrac{81}{350}\ln|(16r - 9)/(16r + 9)| - \tfrac{787}{700}\ln((1 - r)/(1 + r)) + r/(2(1 - r^2))$, zero at $r = 0$.
`make_tower` checks it against the published metric, $(dr_*/dr)^2 = -g_{rr}/g_{tt}$, with the residues $1/(2\kappa_\pm)$, $\kappa_+ = 28/(75r_\infty)$ and $\kappa_- = 175/(81r_\infty)$, from the published $g_{tt}$ and $g^{rr}$.
As $r \to r_\infty$, $r_* \to \infty$ as $r_\infty^2/(4(r_\infty - r))$, so $r_\infty$ is null infinity of the plane and the conformal diagram is the tower of Reissner and Nordström with every exterior ending at $r_\infty$; `conformal.TowerDrawing` draws it with its outer range cut at $r_\infty$, and each cell is held to the published metric of both charts, the asymptotic chart through $t = T/\sqrt{k_0}$ and $r = r_\infty\sqrt{\rho/(\rho + \rho_0)}$.
Inside $r_-$ the squashed chart's $g_{rr} = k^2/f$ vanishes as $r^4$ toward $r = 0$, so the check samples its region III from $r = r_\infty/20$, where its two null directions are still resolved, and the asymptotic chart's, whose $g_{\rho\rho}$ vanishes only as $\rho$, from $\rho = 10^{-3}r_\infty$.

The embedding diagram is the Hopf fibre over the pole $\theta = 0$ at $t = 0$, swept with $\psi = \phi$ so that $d\psi + d\phi$ turns once round the period $4\pi$: its circles have the radius $r$, and the profile rises at $\sqrt{k^2/f - 1}$, real between $r_+$ and $r_\infty$ since $k > 1 > f$ there.
The surface runs through the outer bifurcation surface into a second exterior and is drawn out to $r = 0.95r_\infty$; its height grows as $\sqrt{k_0}\,r_\infty^2/(4(r_\infty - r)) = 35r_\infty^2/(256(r_\infty - r))$, as the asymptotic chart's $\rho$ does, so far from the hole it is a cylinder of radius $r_\infty$, the circle at infinity of Step 3.
The base sphere of the same slice, of radius $r\sqrt{k}/2$, grows without bound and is the sphere of the flat space of four dimensions far away; the fibre is drawn, since its radius is the size of the fifth dimension.
Between the horizons $g_{rr} < 0$ and a slice of constant $t$ is no moment of space; the region inside $r_-$ is not embedded.

The extremal hole on the Taub-NUT space is drawn at $n = 1$, $N = M = r_\infty/2$, on its plane $\theta = \pi/2$.
Its horizon is degenerate and has no bifurcation surface, and it is another member than the hole embedded, so its spacetime diagram has no moment, as `exceptions/squashed_kaluza_klein_black_holes.json` records, and its chart has no conformal diagram of its own.

The curvature figure plots the published $K$ and $R$ of the squashed chart against $r$ at the same member, checked against the asymptotic chart's at the same events.
$K$ is positive, $51.8/r_\infty^4$ on the outer horizon and $3.12 \times 10^4/r_\infty^4$ on the inner one, grows as $r^{-12}$ toward $r = 0$ and falls as $(r_\infty - r)^6$ toward $r_\infty$; $R = -2r_+^2r_-^2/(r^6k^2)$ is negative, $-512/(625r_\infty^2)$ on the outer horizon.
