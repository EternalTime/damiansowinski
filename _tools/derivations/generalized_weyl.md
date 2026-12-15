# The generalised Weyl solutions: derivation notes

Three charts: the static generalised Weyl form of five dimensions written for Henriette Elvang and Gary T. Horowitz's two black holes on a Kaluza-Klein bubble, Phys. Rev. D 67, 044015 (2003), hep-th/0210303; Roberto Emparan and Harvey S. Reall's black hole in the throat of a static bubble, their (4.51) in Phys. Rev. D 65, 084025 (2002), hep-th/0110258; and their loop of black string of six dimensions in the same throat, their (4.66), each read from its arXiv text.
Every chart keeps factors of $c$ explicit and solves the vacuum equations $R_{\mu\nu} = 0$.
$L$ is the circumference of the circle at infinity in every chart, as the History defines it; $T$, $S$, $h$ and $G$ stand in no chart.
`generalized_weyl.py` beside this file holds the charts and their checks, and `generalized_weyl_drawings.py` the drawings.

## The charts and their sources

- `weyl`, "Weyl, Two Holes on a Bubble": Emparan and Reall's form (2.18)-(2.25) in five dimensions as Elvang and Horowitz write it in their (2.2), $ds^2 = -e^{2U_1}c^2dt^2 + e^{2U_2}d\phi^2 + e^{2U_3}d\psi^2 + e^{2\nu}(dr^2 + dz^2)$ with $U_1 + U_2 + U_3 = \ln r$, written with $e^{2U_3} = r^2e^{-2U_1 - 2U_2}$.
  $U_1$, $U_2$ and $\nu$ stand free in every component; the vacuum equations are Laplace's equation with axial symmetry for $U_1$ and $U_2$ and Troels Harmark's quadrature (1.6) of Phys. Rev. D 70, 124002 (2004), hep-th/0408141, for $\nu$, which in $U_1$ and $U_2$ alone reads $\partial_r\nu = r((\partial_rU_1)^2 + \partial_rU_1\partial_rU_2 + (\partial_rU_2)^2 - (\partial_zU_1)^2 - \partial_zU_1\partial_zU_2 - (\partial_zU_2)^2) - \partial_rU_1 - \partial_rU_2$ and $\partial_z\nu = r(2\partial_rU_1\partial_zU_1 + 2\partial_rU_2\partial_zU_2 + \partial_rU_1\partial_zU_2 + \partial_rU_2\partial_zU_1) - \partial_zU_1 - \partial_zU_2$.
  The parameters define Elvang and Horowitz's functions (3.4)-(3.7) with their rod ends $(-c, -b, b, a)$ written $(a_1, a_2, a_3, a_4)$, as Elvang, Harmark and Obers write a sequence's ends in JHEP 0501, 003 (2005), hep-th/0407050, section 5, since $c$ is the speed of light here.
  Their (3.7) is ambiguous in the text file's layout; the reading $e^{2\nu} = Y_{41}Y_{32}(R_4 - z + a_4)/(4R_1R_2R_3R_4(R_1 - z + a_1))\sqrt{Y_{43}Y_{21}/(Y_{42}Y_{31})}$ in their letters is the one that solves the vacuum equations, at a residual of $10^{-39}$, where the two other readings leave residuals of order 1.
  $\phi$ is a length with the period (3.9), $L = 4\pi(a_3 - a_2)(a_4 - a_1)/\sqrt{(a_4 - a_2)(a_3 - a_1)}$, with which the circle of $\phi$ closes smoothly on the bubble; $\psi$ has the period $2\pi$ on both of its rods.
- `throat`, "Ring Coordinates, a Hole in the Throat": Emparan and Reall's (4.51) with $F(\xi) = 1 - \mu\xi$ written out; $\phi$ and $\psi$ have the period $2\pi$, as they state after (4.50), and near infinity, $x = y = -1$, $g_{\phi\phi}$ tends to $2(1 - \mu)/A^2$, so $L = 2\pi\sqrt{2(1 - \mu)}/A$.
- `six`, "Ring Coordinates, a String Loop, Six Dimensions": Emparan and Reall's (4.66), whose text file drops the superscripts; the reading with $2(y^2 - 1)\,d\psi^2$ and $2(1 + x)\,d\phi^2$ inside the braces is the one that solves the vacuum equations, and $\chi$, $\psi$ and $\phi$ have the period $2\pi$; $\chi$ is the circle at infinity, of circumference $L = 2\pi\sqrt{2(1 - \mu)}/A$.

Elvang, Harmark and Obers's sequences of more holes and bubbles are the Weyl chart's form with more rods, and the rotating solutions built from rods by the inverse scattering method hold their metrics in pages of their own, so the History tells of them and no chart holds them.

## The checks

`check_chart` holds the Weyl chart's stated equations to making every Ricci component vanish, at three sets of random values of every derivative the equations leave, and Elvang and Horowitz's functions at $(a_1, a_2, a_3, a_4) = (-2, -1, 1, 3)$ to making every Ricci component vanish at three points in forty digits; it holds each ring chart to $R_{\mu\nu} = 0$ in exact arithmetic at three points for two sets of parameters.

`_tools/test_generalized_weyl.py` holds the published charts to the sources and the statements of the History to the geometry: the potentials of Elvang and Horowitz's member are harmonic and add up to $\ln r$, $\nu$ solves the quadrature, $\psi$ closes with the period $2\pi$ on both of its rods and $\phi$ with the period $L$ all along the bubble, the inverse temperatures are those of Elvang, Harmark and Obers's (5.23), the area of each horizon is the inverse temperature times $Lh$, so that $TS = Lh/(4G)$, the two horizons are $L/4$ apart along the bubble, and the two ring charts close their circles with the period $2\pi$, have the temperature $A/(4\pi\sqrt{\mu})$ and the circumference $L$ at infinity.

## The drawings

Elvang and Horowitz's member is drawn at $(a_1, a_2, a_3, a_4) = (-2a_3, -a_3, a_3, 3a_3)$, their $a = 3$, $b = 1$, $c = 2$, two holes of different size, where $L = 20\pi a_3/\sqrt{3}$; the ring charts at $\mu = 1/2$ in units of $1/A$.

- Spacetime diagrams.
  The Weyl chart's plane of $t$ and $z$ on the bubble, $r = 0$ and $a_2 < z < a_3$, with $\phi$ and $\psi$ fixed, where the radicals $R_i$ are $|z - a_i|$ and $e^{2U_1} = (z - a_2)(a_3 - z)/((z - a_1)(a_4 - z))$, $e^{2\nu} = 25a_3^2/(3(z - a_2)(a_3 - z))$ and, to leading order in $r$, $e^{2U_2} = r^2/(4(z - a_2)(a_3 - z))$; nothing there depends on $r$ to that order, so the rays of the plane are null geodesics.
  The ring chart of the hole in the throat on its bubble $x = 1$, and the ring chart of the string loop on its axis $x = -1$, each a set of fixed points of one of the circles, so the rays with no momentum along the circles keep to it.
- Conformal diagrams.
  On the bubble $z_* = (5/\sqrt{3})(\arcsin((2z - 1)/5) + (\sqrt{6}/2)\ln|(13 - z + 2\sqrt{6Q})/(z - 1)| - \ln|(3z + 11 + 4\sqrt{Q})/(z + 1)|)$ with $Q = (z + 2)(3 - z)$ runs from $-\infty$ to $+\infty$, so the plane is a diamond whose four edges are the horizons of the two holes.
  On the bubble of the hole in the throat $Ay_* = -\sqrt{2}\,\mathrm{arsinh}(u/\sqrt{3}) - \arctan(u/(\sqrt{2}\sqrt{2 - y}))$ with $u = \sqrt{-1 - y}$ at $\mu = 1/2$ is zero at the tip and runs to $-\infty$ at the horizon, so the plane is a triangle with the tip on its right edge.
  The string loop's axis runs from its horizon to infinity, as the hole in the throat's does, and has no conformal diagram.
- Embedding diagrams.
  The bubble between the two holes at $t = 0$, the surface of $z$ and $\psi$, where the circle of $\psi$ has the radius $2\sqrt{(a_4 - z)(z - a_1)}$ and the metric is Elvang and Horowitz's (3.13), a tube of length $5\pi a_3/\sqrt{3} = L/4$, their (3.14), ending on circles of radius $4a_3$ and $2\sqrt{6}\,a_3$ where the slice crosses the horizons.
  The bubble of the hole in the throat at $t = 0$, the surface of $y$ and $\psi$ at $x = 1$, whose circle of $\psi$ has the radius $\sqrt{2(-1 - y)(2 - y)/3}/(A(1 - y))$, closing smoothly at the tip and tending to $\sqrt{2/3}/A$ at the horizon, drawn to $y = -400$.
  The moment $t = 0$ of each embedding is marked on the spacetime and conformal diagrams of its chart.
  The string loop's slices hold the circles of three directions, of which an embedding of two dimensions draws one, as the hole in the throat's bubble already shows.
- Curvature figure.
  The Kretschmann scalar of the hole in the throat against $y$ on its bubble and on the axis outside it, from the stored scalar of the ring chart; the Weyl chart's stored scalars hold the free functions and their derivatives across the axis, which the functions on the axis do not fix.
