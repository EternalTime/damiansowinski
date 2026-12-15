# Spacelike branes: derivation notes

The page holds three spacetimes: the S0-brane of Einstein-Maxwell theory in four dimensions (charts `s0_brane` and `s0_rn`), the SM5-brane of eleven-dimensional supergravity (charts `sm5_brane` and `sm5_kmp`), and Townsend and Wohlfarth's universe in the Einstein frame of four dimensions (chart `tw_einstein`).
`spacelike_branes.py` prints and checks the charts and `spacelike_branes_drawings.py` draws them.

## The charts

`s0_brane` is Gutperle and Strominger's (5.15), hep-th/0202210, with $F = Q\epsilon_2$ of their (5.3) on the unit hyperbolic plane, solving the equations of their action (5.1), $G_{\mu\nu} = 2F_{\mu\alpha}F_\nu{}^\alpha - \tfrac12 g_{\mu\nu}F^2$ and $\nabla_\mu F^{\mu\nu} = 0$, which the check holds at points with a control at $1.1Q$.
`s0_rn` is Wang's (2.1), hep-th/0403094, at $M = 0$ and $e = Q$, Wang's $\tau$ and $z$ written $\rho$ and $w$ so that $\tau$ has the meaning of the first chart; $\rho = Q\tau/\tau_0$ and $w = \tau_0z/Q$ map it onto the first chart, which the check holds component by component.
`sm5_brane` is Gutperle and Strominger's (5.26), their $t$ and $t_0$ written $\sigma$ and $\sigma_0$, with $F = q\,\mathrm{vol}(H_4)$ and their equation (5.19); their $(q^2/24)^{1/3}$ is written $\ell^2$, a length, $q = 2\sqrt6\,\ell^3$, and their $x_i$ is written $\sqrt\ell\,x_i$, so that every term of the line element is a length squared, as the checker's units require; written with $(q^2/24)^{1/3}$ the printer set $2\cdot3^{1/3}$ as the digits 23.
`sm5_kmp` is Kruczenski, Myers, and Peet's (28) with (12) and (25), hep-th/0204144, at $k_1 = -\tilde k = \sqrt{8/3}$, their $t$ and $\theta$ written $u$ and $\gamma$ and their $x$ written $y_i$, since the map scales them; $u$, $\omega$ and $y_i$ are lengths.
The map, worked out here and held at points in 11 slots: $(\omega/u)^3 = \tanh(3\sigma/2)$, which at $\omega = 1$ is theirs after (28), $x_i = y_i/(\sin2\gamma)^{1/6}$, $\ell = \omega(2\sin2\gamma)^{1/3}$, so $q = 4\sqrt6\,\omega^3\sin2\gamma$, and $\sigma_0 = \ln(\tan\gamma)/(2\sqrt6)$; their field (27) has the magnitude $6\sin\gamma\cos\gamma(k_1 - \tilde k)\omega^3 = 4\sqrt6\,\omega^3\sin2\gamma$.
`tw_einstein` is Townsend and Wohlfarth's (10) to (13), hep-th/0303097, in comoving polar coordinates, times $L^2$, the length their units set to one, with $S$ of (11) and (12) and $m$ of (14) held, $dS/dt = -(n+2)Sm/(2(n-1))$ and $dm/dt = 3 - (n+2)(m-1)^2/n$.
The scalar is $\psi = (2/n)(\ln S - t)$, from $e^{2\psi} = e^{-6t/(n-1)}K^{2/(n-1)}$, the factor of their internal metric in (9), which is Emparan and Garriga's (2), hep-th/0304124, with $d\Sigma^2 = \kappa^2 d\hat s^2$.
The check holds Emparan and Garriga's equations from their action (3) with $V = n(n-1)\kappa^2e^{-(n+2)\psi}/L^2$, their (4) at $b = 0$ and $\sigma = -1$ with the curvature $\kappa^2/L^2$ put back, at $n = 7, 2, 3$, with a control.

The held names make every curvature value a rational function of them: the SM5-brane's $A, a, B, b$, Kruczenski, Myers, and Peet's $f, h$, and Townsend and Wohlfarth's $S, m$; the Reader checks each declared rate against the name's definition.

## The drawings

The moment's slices are labelled $\tau = 2\tau_0$ and $\rho = 2Q$, and the shared slice tests hold that moment by name, as they hold the other fixed moments.
The spacetime diagrams are the plane of the time and $\chi$ at the origin of the rest, each a function of the time times $-dT^2 + B^2d\chi^2$, so the rays are at constant $\chi \mp \int dT/B$: $\mathrm{arcosh}(\tau/\tau_0)$, $\mathrm{arcosh}(\rho/Q)$, $\tfrac13\ln\tanh(3\sigma/2)$ and $\ln u$.
Townsend and Wohlfarth's plane of $t$ and $r$ is traced, $dr/dt = \pm S^2$, at $n = 7$, $\kappa = 1$.
The embedding diagram is the S0-brane's hyperbolic plane at $\tau = 2\tau_0$, radius $2Q$, in Minkowski space, since $d(R\sinh\chi)/(R\,d\chi) = \cosh\chi \ge 1$; its moment is the line $\tau = 2\tau_0$ on `s0_brane` and $\rho = 2Q$ on `s0_rn`, and the three diagrams of the other two spacetimes are hidden from it (`exceptions/spacelike_branes.json`).
The conformal diagram is the S0-brane's plane of $\tau$ and $\chi$ through $T = \mathrm{arcosh}(\tau/\tau_0)$, $X = \chi$, the quarter $T, X \ge 0$ of Minkowski's plane.
The curvature figure draws the stored Kretschmann scalars of `s0_brane` against $\tau$ and of `tw_einstein` against $t$.
