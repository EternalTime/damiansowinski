# The exterior of a rotating neutron star: derivation notes

The page holds the four-parameter electrovacuum field of V. S. Manko, E. W. Mielke, and J. D. Sanabria-Gómez, Phys. Rev. D 61, 081501 (2000), gr-qc/0001081, in two charts.
`rotating_neutron_star_exterior.py` beside this file holds the charts and their checks, and `rotating_neutron_star_exterior_drawings.py` the drawings.
The letters are the source's, with one change: their $\delta = (\mu^2 - M^2b^2)/(M^2 - (a - b)^2)$ of eq. (4) is written $\sigma$, since $\delta$ is Tomimatsu and Sato's parameter in the history.
The units are $G = c = 1$, in which the source writes; $M$, $a$, $b$ and $k$ are lengths, $\mu$, $\sigma$ and $d$ are lengths squared, and $E$, $D$ and $L$ have length dimensions eight, eight and nine.

## The charts and their sources

- `prolate_spheroidal`: their line element (9) with $f = E/D$, $e^{2\gamma} = E/(16k^8(x^2 - y^2)^4)$ and $\omega = (y^2 - 1)L/E$ of eq. (10), and $d$, $k$ of eqs. (4) and (7).
  The page writes $h = e^{2\gamma}$ and leaves $f$, $\omega$ and $h$ free in the tensors, as the chart of `quevedo_mashhoon` does, with their closed forms in the parameters.
  The text file of the arXiv version loses one bracket of $L$: the bracket that opens after the second $x$ closes after $-8k^2Mb(kx + M)(x^2 - 1)$.
  The raw layout of eq. (10) prints it so, and M. Stute and M. Camenzind, MNRAS 336, 831 (2002), eq. (17), and E. Berti and N. Stergioulas, MNRAS 350, 1416 (2004), eq. (27), print the same function at $Q = \mu = 0$; with the bracket read any other way the vacuum member with $b \ne 0$ fails the field equations.
- `weyl`: Weyl and Papapetrou's coordinates of their eqs. (1) and (7), $x = (r_+ + r_-)/(2k)$, $y = (r_+ - r_-)/(2k)$ with $r_\pm = \sqrt{\rho^2 + (z \pm k)^2}$.

The source's Boyer-Lindquist form, their eq. (13), $kx = R - M$ and $y = \cos\theta$, which Stute and Camenzind's eq. (44) prints as a line element, is not on the page: its tensors do not print within the page's budget, and the two charts above hold the same metric.
Printed with the same free $f$, $\omega$ and $h$, the Weyl and prolate spheroidal charts took 10 s and 108 s, and the Boyer-Lindquist chart ran past the step budget of 1500 s in its first run, its Weyl tensor alone taking 748 s, and was stopped in a second run with a budget of 4000 s.

The domain is the subextreme range $k^2 > 0$, which the source names as the one for neutron stars, with $x > 1$.
$f \ne 0$ stands in the domains because the line element divides by $f$; the metric components themselves stay finite on the ergosurface $E = 0$.

## The electromagnetic field

Sibgatullin's method gives the Ernst potentials $\mathcal{E} = (A - 2MB)/(A + 2MB)$ and $\Phi = 2i\mu C/(A + 2MB)$ with the polynomials $A$, $B$ and $C$ of their eq. (6), from the axis data of eq. (4),
$e(z) = \left((z - M - ia)(z + ib) + d - \sigma - ab\right)/\left((z + M - ia)(z + ib) + d - \sigma - ab\right)$ and $f(z) = i\mu/\left((z + M - ia)(z + ib) + d - \sigma - ab\right)$.
Kinnersley's potential $K$ of eq. (11) gives the magnetic potential, $A_\phi = \mathrm{Re}\,K$, and the electric potential is $A_t = -\mathrm{Re}\,\Phi$, so that $f = \mathrm{Re}\,\mathcal{E} + |\Phi|^2$.
With $F = dA$ the field equations are $G_{\mu\nu} = 2(F_{\mu\alpha}F_\nu{}^\alpha - \frac14 g_{\mu\nu}F_{\alpha\beta}F^{\alpha\beta})$ and $\partial_\mu(\sqrt{-g}F^{\mu\nu}) = 0$, Gaussian units with $G = c = 1$.
The page prints these equations in the shared convention and the potential in each chart's convention, with the polynomials $A$, $B$, $C$ and Kinnersley's $K$ written $\mathcal{A}$, $\mathcal{B}$, $\mathcal{C}$ and $\mathcal{K}$ among the parameters, since $A$ is the four-potential there.
`rotating_neutron_star_exterior.ernst` holds the same polynomials for the tests, and `test_the_printed_potential_is_the_sourced_one` reads the printed ones back and holds them to it.

## The checks

- Each chart is held, while it prints, to their line element (9) with the sourced $f$, $\omega$ and $h$ at two parameter sets with every parameter nonzero, in forty digits; the Weyl chart through the Jacobian of their map to $x$ and $y$.
- The polynomials $E$, $D$ and $L$ printed in the parameters are read back through the checker's reader and agree exactly with the code at random rational points.
- `_tools/test_rotating_neutron_star_exterior.py` holds the published Einstein tensor of the prolate chart, read back with the sourced functions, to the Maxwell stress of $A$ at three points, the potential to Maxwell's equations, the Ernst potentials on the axis to the axis data (4), the expansion of the axis data to the mass $M$, the angular momentum $Ma$ and the quadrupole (8), the member $a = b = \mu = 0$ to Zipoy and Voorhees's $\delta = 2$ with $k = M/2$, and the member $a = b = 0$ to the published metric of `bonnor_magnetic_dipole` with $M = 2m$ and $\mu = 2mb$ in Bonnor's letters.
- Before the page was written the field equations were also checked symbolically in Ernst's form at four parameter sets, among them the Tomimatsu-Sato limit $\mu = b = 0$ and the vacuum member with $b \ne 0$, each to $10^{-29}$.

## The drawings

Every drawing takes $M = 1$, $a = M/2$, $b = -M/5$ and $\mu = M^2/4$, which give $\sigma = 3/68$, $d = 51/400$, $k^2 = 1167/6800$, $k = 0.4143$, and $Q = -0.433M^3$, 1.73 times Kerr's $-Ma^2$ at the same spin: an oblate star with a modest dipole.
On the equator the ergoregion of those values lies between $x = 1.32$ and $x = 1.94$, and every drawing keeps to the equator from $x = 3$ to $x = 12$, outside the ergosurface, where $f > 0$ and $g_{\phi\phi} > 0$.
The functions and their first and second derivatives come from `rotating_neutron_star_exterior.figure_values`, jets of the sourced polynomials, declared to the drawing programs as `nsx_f`, `nsx_o`, `nsx_h` and their derivatives in the prolate chart and `nsw_` in Weyl's.

- Spacetime diagrams: one in each chart, the plane of $t$ and $x$ at $y = 0$, $2.5 \le x \le 12.5$, and the plane of $t$ and $\rho$ at $z = 0$, $1 \le \rho \le 5.5$, each with the circles of $\phi$ divided out, so the cones are those of rays of zero angular momentum projected onto the plane, as the chart of `quevedo_mashhoon` draws them.
  The Kretschmann scalar is not shaded on them; the curvature figure draws it.
- Embedding diagram: the slice $t = 0$, $y = 0$ from $x = 3$ to $x = 12$, embedded in flat space as a surface of revolution of circumference $2\pi\sqrt{g_{\phi\phi}}$, one sheet with no extension past its inner edge.
  Its moment is marked on both spacetime diagrams, at $x$ in the prolate chart and at $\rho = k\sqrt{x^2 - 1}$ in Weyl's.
- Conformal diagram: not drawn.
  The charts end at $x = 1$, inside the ergoregion, and no source gives the field's global extension, so there is no causal compactification to draw.
- Curvature figure: the stored Kretschmann scalar of the prolate chart along the equator, over the interval of the embedding, read with the declared functions, falling from $KM^4 = 0.46$ at $x = 3$ on a logarithmic scale from $10^{-3}$ to 1; the drawing program checks that it falls over the whole interval.
