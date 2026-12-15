# Bumpy black holes: derivation notes

Two black holes with a multipole moment off the value of Kerr's family, each a perturbation that solves the vacuum field equations only to an order in a small parameter.
The mass is the length $m = GM/c^2$ on both charts, the spin the length $a = J/(Mc)$, and $\mu$, $b$ and $\epsilon$ each have one meaning: the mass of the two point masses together, their distance parameter, and the departure of the quadrupole moment from Kerr's.

## The charts

- `point_masses`: Collins and Hughes (gr-qc/0402063), the line element (3.16) in the Schwarzschild coordinates of the unperturbed hole, $r = 2m\cosh^2(u/2)$ and $\theta = v$ their (3.15), with the two point masses of their section V, $\mu/2$ on the axis at $r = b + m$ on either side of the hole, $b > m$.
  $D_1$ and $D_2$ are their $D(r, \theta, b)$ and $D(r, \theta, -b)$ of (5.13), the distances in Weyl's coordinates $\rho = \sqrt{r^2 - 2mr}\sin\theta$ and $z = (r - m)\cos\theta$ from the points at $z = \pm b$; $\psi_1$ is their (5.14) and $\gamma_1$ their (5.15), with the constant $2\mu m/(m^2 - b^2)$ that makes $\gamma_1$ vanish at infinity.
  The line element writes their $-2\psi_1 = \mu/D_1 + \mu/D_2$ and $2\gamma_1 - 2\psi_1 = \mu\left((1 + \kappa(r - m - b\cos\theta))/D_1 + (1 + \kappa(r - m + b\cos\theta))/D_2 - 2\kappa\right)$ with $\kappa = 2m/(b^2 - m^2)$, so that $2\mu m/(m^2 - b^2) = -\kappa\mu$; $\psi_1$ and $\gamma_1$ are not names of the chart, since a name built on a held name is held too and needs rates, and the zero test of `SQUARED` takes square roots alone.
  $\psi = \psi_0 + \psi_1$ is exact, since Laplace's equation is linear, and $\gamma_1$ is the part of Weyl's second function linear in $\mu$; the part quadratic in $\mu$ is left out, so the vacuum equations hold to first order in $\mu$ and `ORDERS` counts $\mu$ as first order.
  $D_1$ and $D_2$ are held while the tensors are built, each derivative written by its rate and a value tested for zero with their squares written out (`HELD`, `RATES` and `SQUARED` of the module), as Alvi's distances are; written out as radicals, the Ricci tensor did not finish inside 300 seconds.
  On the axis between the horizon and each point $\gamma_1 = 2\mu m/(m^2 - b^2) \neq 0$, a conical singularity, the strut between the hole and the points; Collins and Hughes give it no name, and the chart's domains name it a strut as the live Bonnor magnetic dipole page does, with the tag `conical singularity`.
  Each value is printed as Schwarzschild's part plus $\mu$ times one part for each point mass and one for neither, each point's part by the powers of its distance, every coefficient reduced in $r$ through $D_i^2$ written as its radicand, and the part of the point at $\theta = \pi$ that of the point at $\theta = 0$ with $\cos\theta \to -\cos\theta$ (`point_mass_orders`); the Kretschmann scalar is written so in 1,282 characters.
  Such a value equals the computed one only through those squares, so `DIFFERENCED` names the chart and `verify_metrics.py` compares each of its values with sympy's by their difference, tested for zero by the squares.
- `quasi_kerr`: Glampedakis and Babak (gr-qc/0510057), Kerr's metric in Boyer and Lindquist's coordinates plus $\epsilon h$, their (2.13) to (2.16) with $F_1$ and $F_2$ of their (A9) and (A10), $Q = -ma^2 - \epsilon m^3$ their (2.3).
  Their $h^{ab}$ is contravariant; the line element lowers it with Schwarzschild's metric, which differs from lowering it with Kerr's by terms of order $\epsilon a$, and the inverse is their own $g^{ab}_K + \epsilon h^{ab}$.
  They drop every term of order $\epsilon a$ and $\epsilon^2$, so `ORDERS` counts $a$ as first order and $\epsilon$ as second and keeps every tensor through second order; my own computation at a numerical point (task folder, maths/qk_check.py) found the Ricci tensor of the line element of order $\epsilon^2$ at $a = 0$ and of order $\epsilon a$ at $a = 0.5m$.
  The metric and the inverse stand as written, Kerr's part whole; the connection and the curvature are polynomials through second order.
  At $a = 0$ the chart is Hartle and Thorne's exterior without rotation and with $q = \epsilon m^2$, through first order in $\epsilon$, $F_1 = -A$ and $F_2 = A - B$ with $A$ and $B$ as the live `hartle_thorne` chart writes them; through second order the whole chart is that exterior with $q = a^2 + \epsilon m^2$ in Boyer and Lindquist's coordinates, as Glampedakis and Babak built it.

Collins and Hughes's equatorial ring of section VI is not a chart: its $\psi_1$ is Newton's potential of a ring, an integral over the angle $\xi$ (their (6.1)), and its $\gamma_1$ is an integral over $\xi$ of $C(\xi) - f/(gh)$ (their (6.2) to (6.6)) with no closed form in their paper or in any work read for the page.
`verify_metrics.py` and `print_charts.py` evaluate the complete elliptic integrals $K$ and $E$, which the live `bach_weyl_ring` chart uses for the ring alone, and no integral over a parameter, so the ring with the hole would need a change to both shared programs.

## The checks (bumpy_black_holes.check)

Both charts: the Ricci tensor is zero to the order the chart keeps, computed by `verify_metrics.Geometry` with every product cut to that order.
`point_masses`: at $\mu = 0$ the chart is Schwarzschild's, and $\psi_1$ solves Laplace's equation in Weyl's coordinates, $\partial_r((r^2 - 2mr)\partial_r\psi_1) + \partial_\theta(\sin\theta\,\partial_\theta\psi_1)/\sin\theta = 0$, at three points in forty digits.
`quasi_kerr`: at $\epsilon = 0$ the chart is Kerr's through second order in $a$, and at $a = 0$ it is Hartle and Thorne's exterior with $q = \epsilon m^2$ at three points in forty digits.

## The drawings (bumpy_black_holes_drawings.py)

Collins and Hughes's chart is drawn at $m = 1$, $\mu = m/10$ and $b = 5m/2$, so $\kappa = 8/21$ and the point masses stand on the axis at $r = 7m/2$; the quasi-Kerr chart at $m = 1$, $a = 3m/10$ and $\epsilon = 1/10$.

- Spacetime diagrams, two of Collins and Hughes's chart and one of the quasi-Kerr chart, on its axis.
  The equatorial plane $\theta = \pi/2$ is fixed by $\theta \to \pi - \theta$, which exchanges the two points, and $\phi = 0$ by $\phi \to -\phi$, so the plane of $t$ and $r$ there is totally geodesic; on it $D_1 = D_2 = \sqrt{r^2 - 2mr + b^2}$, at least $b$, and the plane is drawn from the horizon $r = 2m$ to $r = 8m$.
  The axis $\theta = 0$ is the fixed set of the rotations in $\phi$, and on it $D_1 = |r - m - b|$ and $D_2 = r - m + b$, so beside the point mass $g_{tt}$ vanishes as $e^{-\mu/D_1}$ and $g_{rr}$ grows as $e^{\mu/D_1}$ and the light cones narrow to a line from either side; the plane is drawn from the horizon to $r = 5m$, across the strut, where Collins and Hughes's $\gamma_1$ is $2\mu m/(m^2 - b^2)$, and the point mass.
  The quasi-Kerr chart's axis $\theta = 0$ is the fixed set of the rotations in $\phi$ as well, so its plane of $t$ and $r$ is totally geodesic and $g_{t\phi}$ vanishes on it; there the departure from Kerr's metric has its angular factor $1 - 3\cos^2\theta = -2$, and $g_{rr}$ changes sign at $r = 2.127m$, so between there and the curvature singularity at $r = 2m$ both $t$ and $r$ are timelike.
  The plane is drawn from $r = 5m/2$, where $|\epsilon F_1| = 0.057$ and $|\epsilon F_2| = 0.035$, to $17m/2$.
  The equator is not drawn: there $g_{t\phi} \neq 0$, and the rays of zero angular momentum, lifted off the plane with the circles of $\phi$ divided out, are checked against the published Christoffel symbols, which keep terms through second order, so at these values they miss the geodesic equation by $1.4 \times 10^{-3}$, the terms of order $\epsilon a$ and $a^3$ the chart leaves out, past the tolerance $10^{-4}$.
- Embedding diagram, two views.
  The equatorial slice $t = 0$ of Collins and Hughes's chart, each circle of radius $r e^{\mu/D}$, $2m e^{\mu/b} = 2.082m$ at the throat $r = 2m$, drawn through the throat into a second exterior, its mirror image, out to $r = 8m$ on each sheet; its moment lies on the equatorial plane.
  The equatorial slice $t = 0$ of the quasi-Kerr chart from $r = 5m/2$ to $17m/2$, one sheet.
  Neither slice meets the axis, and `slices.FLAT` gives the two planes of the axis no moment; the equatorial plane of the point masses marks its own slice alone, the quasi-Kerr metric being another spacetime, which `hidden_views` in `exceptions/bumpy_black_holes.json` records.
- Curvature figure, by `curvature.py` from the stored scalars: Collins and Hughes's $K$ to first order in $\mu$ on the axis from $r = 2m$ to $8m$, positive wherever it is finite and growing without bound beside the point mass at $r = 7m/2$, drawn on a logarithmic scale from $10^{-4}$ to $10^2$; and the quasi-Kerr $K$ through second order on the equator from $r = 2m$ to $10m$, falling along the whole interval from its growth without bound toward $r = 2m$, where its term in $\epsilon$ grows as $\ln(r/(r - 2m))$.

`NOT_DRAWN` holds the conformal diagram: each metric solves the vacuum equations only to an order in its small parameter, Collins and Hughes's with Curzon's singularities at the two points and the quasi-Kerr metric with a curvature singularity at $r = 2m$, and no source gives the causal structure of either beyond its chart.
