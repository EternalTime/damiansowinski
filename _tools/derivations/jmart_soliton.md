# The JMaRT solitons: charts, checks and drawings

The page `jmart_soliton` carries the chart that printed within an hour of processor time, printed by `print_charts.py` through `jmart_soliton.py` and checked there against the field equations of its theory at points before anything is written.
Every chart keeps factors of $c$ explicit, with $t$ having dimensions of time, and its components are printed in the chart $x^0 = ct$.

## Step 1. The integers

The integers $m$ and $n$ are those of Jejjala, Madden, Ross and Titchener's conditions for smoothness, their (3.19), which Gimon, Levi and Ross restate as their (2.9) through $j = \sqrt{a_2/a_1}$ and $s = \sqrt{s_1s_5s_p/(c_1c_5c_p)}$: $(j + j^{-1})/(s + s^{-1}) = m - n$ and $(j - j^{-1})/(s - s^{-1}) = m + n$.
$m = n + 1$ is the supersymmetric member, the geometries of Giusto, Mathur and Saxena.
The page uses $m$ and $n$ for nothing else, and $k$, the order of an orbifold in the History, appears on no chart, since every chart draws the basic family $k = 1$.
In the check of Gimon, Levi and Ross's form two of their letters are renamed for that reason: their length scale $c$, an area, is written $\ell^2$, since $c$ is the speed of light, and their rotation one-form $k$ is written $\omega$, since $k$ is the order of an orbifold.

## Step 2. Gimon, Levi and Ross's form in eleven dimensions, checked and not printed

Source: Gimon, Levi and Ross, JHEP 08 (2007) 055, arXiv:0705.1238, eqs. (3.1), (3.5)-(3.7), (3.13), (3.17), (3.18) and (3.24)-(3.26), in their adapted coordinates $(t, \rho, x, \phi, \psi)$ with $x = \cos 2\bar\theta$.
Their (3.13) is $V = f(f - M)/(4c^2)$; with their (3.11), $f - M/2 = 2c\,P$, $P = 2\rho^2 + 1 - (m^2 - n^2)x$, and their $M^2/4 = 4c^2[(m^2 - n^2)^2 - 2(m^2 + n^2) + 1]$, this is $V = P^2 - (m^2 - n^2)^2 + 2(m^2 + n^2) - 1$; expanded, it is their (3.13) term for term.
`glr_fields` builds the metric of eleven dimensions and the 3-form potential, and `eleven_residuals` holds them at an event to $R_{MN} = \tfrac{1}{12}(G_{MPQR}G_N{}^{PQR} - \tfrac{1}{12}g_{MN}G^2)$ and to the 4-form's equation, $\partial_M(\sqrt{-g}\,G^{Ma z z'}) = \kappa\,\epsilon^{abcde}F_{bc}F'_{de}$ in the symbol of five dimensions, where the full Chern-Simons term of eleven dimensions, $\nabla_M G^{MNPQ} = \pm\tfrac{1}{1152}\epsilon^{NPQ\ldots}GG$, gives $|\kappa| = 1/4$.
The members are built with integer $m$ and $n$ from the general family: $s^2$ from their (2.10), $j$ from $(j + j^{-1}) = (m - n)(s + s^{-1})$, $M = a_1a_2nm(s^{-2} - s^2)^2$ by their (2.11), the boosts with $\tanh\delta_1\tanh\delta_2\tanh\delta_3 = s^2$, $Q_i = M\sinh\delta_i\cosh\delta_i$ and $\ell^2 = (r_+^2 - r_-^2)/4$, and the supersymmetric member by their (3.29); each $E_i$ is checked to be $M\cosh(2\delta_i)/(4\ell^2)$, the value their $H_i = f + M\sinh^2\delta_i$ asks, and with equal boosts $\ell^2$ is checked to be their (3.33).
Run by hand at one event of each of three members, $(m, n) = (3, 1)$, $(5, 2)$ and the supersymmetric $(3, 2)$, the Einstein residuals were $2.5\times10^{-40}$, $8.6\times10^{-40}$ and $4.3\times10^{-41}$ with three different charges and $9.2\times10^{-41}$, $3.0\times10^{-40}$ and $5.6\times10^{-41}$ with three equal ones, and every ratio of the 4-form's equation was $-1/4$.
At an $\ell$ chosen apart from the charges the Einstein equation failed, by 15 and by 0.65 at the two members tried, so $\ell$ is the length their (3.32) fixes.
The control reverses $A_1$: the Einstein equation is quadratic in each potential and still holds, and the 4-form's equation fails.
At $\rho = 0$ the norm of $m\partial_\phi - n\partial_\psi$ vanishes, including its part along $c\,dt + \omega$, since $m\omega_\phi - n\omega_\psi = 0$ there.

Its Einstein metric of five dimensions is not a chart of the page: with three different charges `print_charts.py` did not finish the step that computes the tensors in 1800 seconds of processor time, and with three equal charges, $(H_1H_2H_3)^{1/3} = H$ and every value rational in $\rho$ and $x$, the run was stopped by its limit of one hour of processor time, at 3601 seconds, before writing anything (Step 6).
The History names their form, and `_tools/test_jmart_soliton.py` holds it, with three equal charges, to the equations of eleven dimensions at an event of the member $(3, 1)$ and of the supersymmetric $(3, 2)$.

## Step 3. The two-charge chart (`two_charge`)

Source: Jejjala, Madden, Ross and Titchener, Phys. Rev. D 71, 124030 (2005), arXiv:hep-th/0504181, eq. (3.8), their (2.1) at $a_2 = 0$ and $\delta_p = 0$, which Katsimpouri, Kleinschmidt and Virmani, JHEP 12 (2014) 070, write again as their (4.6)-(4.7).
The boosts enter only through $M\sinh^2\delta_i$, $M\cosh\delta_1\cosh\delta_5$ and $M\sinh\delta_1\sinh\delta_5$, so the chart takes $\mu_i = M\sinh^2\delta_i$ for its parameters, with $M\cosh\delta_1\cosh\delta_5 = \sqrt{(M + \mu_1)(M + \mu_5)}$ and $M\sinh\delta_1\sinh\delta_5 = \sqrt{\mu_1\mu_5}$, and no hyperbolic function of a parameter stands in a printed value.
Their (3.11), (3.13) and (3.14) give $m = a/\sqrt{a^2 - M}$, $n = 0$ and $R = \sqrt{\mu_1\mu_5/(a^2 - M)}$, and the circle of $\partial_y - (m/R)\partial_\phi$ shrinks at $r = 0$.
The check lifts the chart to ten dimensions on the 4-torus, $\sqrt{H_1/H_5}\,dz_i\,dz_i$, with the dilaton $e^{2\Phi} = H_1/H_5$ of their (2.4) and the 2-form of their (2.5) at $a_2 = 0$, $\delta_p = 0$, and holds it to the equations of type IIB supergravity in the string frame with `fuzzball.residuals`, at six events of each of two members; the residuals are near $10^{-41}$, and the control, with the electric part of $C_2$ reversed, fails by 0.046 in the Einstein equation and 0.18 in the form's.

## Step 4. Giusto, Mathur and Saxena's members, checked and not printed

Source: Giusto, Mathur and Saxena, Nucl. Phys. B 701, 357 (2004), arXiv:hep-th/0405017, eqs. (4.21)-(4.24), the extremal limit $M \to 0$ of the general family with their (4.10), $\gamma_1 = -an$ and $\gamma_2 = a(n + 1)$, which is the member $m = n + 1$, with equal charges of the D1-branes and D5-branes, $Q_1 = Q_5 = Q$, Lunin's minimal supergravity of six dimensions, so that $h = 1 + Q/f$, the dilaton is constant and the 4-torus is flat.
The chart with two different charges was not printed: after the three-charge chart of Gimon, Levi and Ross ran past its budget, the root $\sqrt{(1 + Q_1/f)(1 + Q_5/f)}$ beside five parameters was judged unlikely to print within the hour, and equal charges were taken at once.
Their coordinate $r_N$ of (4.17) with $\beta^2 = \eta a^2/2$ of (4.19) leaves $r_N^2(r_N^2 + \eta a^2)$ in the denominator of $dr_N^2$, their (4.20), only when $Q_p = n(n + 1)a^2$; at $Q_p = 3/2$ with $a = 3/5$, $n = 2$ and two different charges the Einstein equation fails by 0.024, so $Q_p$'s description says so, and $\eta$, their (4.15), $Q/(Q + 2Q_p)$ for equal charges, is a parameter of its own with its description.
`gms_fields` lifts the metric to ten dimensions with their (4.22) and (4.23) and `fuzzball.residuals` holds it to the equations of type IIB supergravity in the string frame, run by hand at one event, residuals of $1.8\times10^{-40}$, $8.0\times10^{-41}$ and $1.1\times10^{-41}$; the control, with $C_2$ along $dt\wedge dy$ reversed, fails by 0.20 in the Einstein equation and 1.0 in the form's.
With two different charges the same check passed too before the chart was narrowed: residuals of $2.4\times10^{-40}$, $5.2\times10^{-41}$ and $2.0\times10^{-41}$.
Their (5.5) and $R = \sqrt{Q_1Q_5}/a = Q/a$ make the circle of $\partial_y - (n/R)\partial_\phi + (m/R)\partial_\psi$ shrink at $r_N = 0$; their angles are named the other way round from Jejjala and coauthors', which the two conventions state.
With equal charges its metric is not a chart of the page: the print was stopped by its limit of one hour of processor time, at 3602 seconds, inside the step that computes the Riemann tensor, before writing anything (Step 6); every one of $t$, $y$, $\phi$ and $\psi$ mixes with the others.
The History names the members, and `_tools/test_jmart_soliton.py` holds their metric to the equations of type IIB supergravity and $\partial_t + \partial_y$ to being null everywhere.

## Step 5. What is not printed

Jejjala and coauthors' general metric (2.1), with three charges and both rotations in six dimensions, is not printed.
Its cap lies at $r^2 = r_+^2 = -a_1a_2s_1s_5s_p/(c_1c_5c_p) < 0$, their (3.16), so their radius $r$ does not reach it, and its boosts enter through products of hyperbolic functions that the checker writes as exponentials.
Gimon, Levi and Ross's adapted coordinates reach the cap at $\rho = 0$, and their form did not print within the hour (Step 2); Giusto, Mathur and Saxena's members did not either (Step 4).
The two-centre solution of Berglund, Gimon and Levi is the supersymmetric member, which the History names.
So the page prints the two-charge members, $n = 0$, and its History describes the others.

## Step 6. Timings

Each print ran once under `ulimit -t 3600`, one hour of processor time, with its own `--budget` per step; wall and processor seconds from `/usr/bin/time`.

- Gimon, Levi and Ross, three different charges, `--budget 1800`: the step that computes the tensors stopped at 1800 s (1796.6 s of processor time); nothing written.
- Gimon, Levi and Ross, three equal charges, `--budget 3600`: stopped by the processor limit at 3601.5 s (3635 s wall); nothing written.
- The two-charge chart, `--budget 3600`: printed and checked in 3032.5 s of processor time (5629 s wall, the machine shared); its Riemann tensor took 1369.0 s and 2696.9 s of wall time in its two index positions and its Weyl tensor 770.2 s.
- Giusto, Mathur and Saxena, equal charges, `--budget 3600`: stopped by the processor limit at 3601.8 s (3609 s wall), inside the Riemann tensor; nothing written.

## Step 7. Drawings

`jmart_soliton_drawings.py` draws them, and its docstring records every choice; every length is in units of $a$, at $\mu_1 = \mu_5 = a^2$ and $M = 3a^2/4$, the member $m = 2$, $n = 0$, with $R = 2a$.
The spacetime diagram is the plane $\theta = \pi/2$, where the circle of $\psi$ shrinks and $g_{ty} = g_{t\phi} = g_{t\psi} = 0$; its tortoise coordinate $r_* = r + \tfrac{7}{2}a\arctan(2r/a)$ is finite at $r = 0$, and the conformal diagram is the triangle whose left edge is the centre of the cap.
The embedding diagram is the surface of $r$ and the circle of $\partial_y - \partial_\phi$ at $t = 0$ on $\theta = \pi/2$, which shrinks smoothly to a point at $r = 0$ when $R = 2a$.
Its circles grow exactly as fast as the distance out to them at $r = 0$ and faster everywhere beyond, since the orbit winds twice round $\phi$: $(d\rho/dr)^2 - g_{rr}$ was sampled at 4000 radii from $0.001a$ to $4a$ and is positive at every one, so no surface of revolution in flat space holds it, and it is drawn in three dimensional Minkowski space, as anti-de Sitter space's slice is.
The curvature figure plots the stored Kretschmann scalar on the axis $\theta = 0$, through the ergoregion $r < \sqrt{M}$, and on the plane $\theta = \pi/2$, on a signed scale: on the axis it falls from $210/a^4$ at $r = 0$ and keeps one sign, and on the plane it starts at $4.12/a^4$ and is negative between $r = 0.63a$ and $1.33a$.
The Ricci scalar vanishes at $\mu_1 = \mu_5$, where the dilaton is constant.
