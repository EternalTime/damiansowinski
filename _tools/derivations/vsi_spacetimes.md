# Spacetimes whose curvature invariants all vanish

Every Lorentzian spacetime of four dimensions in which every scalar built from the Riemann tensor and its covariant derivatives vanishes, found by Pravda, Pravdová, Coley and Milson in 2002.
The charts are written and checked by `vsi_spacetimes.py`, and the drawings by `vsi_spacetimes_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+)$ with $2\,du\,dv$ in the plane of the rays, so that $l = \partial_v$ is null and $l_a = g_{av}$ is $du$ (times $\ell^2$ in Petrov's chart).

- `canonical_recurrent`, coordinates $(u, v, x, y)$, all lengths, is the canonical form of Coley, Fuster, Hervik and Pelavas, hep-th/0611019, their (8), (20), (21) in four dimensions with $\epsilon = 0$: $W_1 = 0$ and $H = vH_1 + H_0$, with $W_2$, $H_1 = H^{(1)}$ and $H_0 = H^{(0)}$ free functions of $u$, $x$ and $y$.
  It is the founding article's (49) and Table 2, gr-qc/0209024, with $v \to -v$ and $\zeta = (x + iy)/\sqrt{2}$.
- `canonical_general` is the same form with $\epsilon = 1$: $W_1 = -2v/x$ and $H = v^2/(2x^2) + vH_1 + H_0$, on $x > 0$.
- `petrov`, coordinates $(u, v, x, y)$, all pure numbers, is Petrov's vacuum of type III in the coordinates of Hervik, Pravda and Pravdová, arXiv 1311.0234, their (61), times $\ell^2$ so that the line element has a length; it is the founding article's (A.40) with $v \to -v$, and Ortaggio and Pravda's (29) at $\kappa_0 = 0$, arXiv 1506.04538, with $u \to -u$ and $r \to -v$.
- `fuster_van_holten`, coordinates $(u, v, x, y)$, all lengths, is Fuster and van Holten's metric, gr-qc/0505159, their (1) with $P = 1$, (10b), (10c), $W^0 = gz$ and $H^0$ from their (14), turned to $(-,+,+,+)$ by $u \to -u$, with $z = (x + iy)/\sqrt{2}$, $g$ real, their free function $f$ set to zero and $z + \bar z$ measured in units of $\ell$ inside the logarithm.
  It contains their non-Abelian plane wave (13), whose energy is $2\gamma_{ab}\lambda^a\bar\lambda^b = \sigma - g^2$.
  Their $W^0 = gz$ puts $gx$ and $-gy$ into the coefficients of $2\,du\,dx$ and $2\,du\,dy$, so this chart is in their gauge, and the page's $W_1$, $W_2$, $H$, $H_1$ and $H_0$ are not used in it.

The symbols $\epsilon$, $H$, $W_1$, $W_2$, $H_0$ and $H_1$ have one meaning on every chart that uses them: $\epsilon$ is 0 or 1, $W_1 = -2\epsilon v/x$, $H = \epsilon v^2/(2x^2) + vH_1 + H_0$, and $W_2$, $H_1$ and $H_0$ are free functions of $u$, $x$ and $y$.
The History writes the last two $H_0$ and $H_1$, as the charts do, since the site's reader takes a numeral subscript as part of a function's name and a superscript as a power; Coley, Fuster, Hervik and Pelavas write them $H^{(0)}$ and $H^{(1)}$.

Units: in the canonical charts and Fuster and van Holten's, $u$, $v$, $x$ and $y$ are lengths, $W_1$, $W_2$, $H$ and $H_0$ pure numbers and $H_1$ an inverse length; $g$ is an inverse length, $\sigma$ an inverse area and $\ell$ a length.
In Petrov's chart the coordinates are pure numbers and $\ell$ a length.

The five-dimensional member of type III(a) of Coley, Fuster, Hervik and Pelavas, their (81) to (84), is left out: every chart on the page is of four dimensions, the theorem of the founding article is, and the higher dimensions are the History's.

## The checks

`check` in `vsi_spacetimes.py` holds each chart at three rational points in thirty digits, with test functions of $u$, $x$ and $y$ that are no special case:

- $\partial_v$ is null with $l_a$ along $du$, geodesic ($\Gamma^u{}_{va} = 0$), and free of expansion, shear and twist ($\Gamma^u{}_{ij} = 0$ on the front, since $\nabla_a l_b = -\Gamma^u{}_{ab}$).
- In the null frame of $l = \partial_v$, every component of the Riemann tensor of boost weight zero or more vanishes, which with the last item is the founding article's Theorem 1.
- A component of the Weyl tensor of boost weight $-1$ is alive, so each chart is of type III; at $g = 0$ Fuster and van Holten's chart has none, so it is of type N.
- The Ricci tensor: zero in Petrov's chart; $R_{uu} = 2(\sigma - g^2)$ alone in Fuster and van Holten's, which is their field equation with the Yang-Mills energy; and in the canonical charts every component but $R_{uu}$, $R_{ux}$ and $R_{uy}$ zero, so $R_{ab}l^b = 0$.
- Fuster and van Holten's chart is their metric built from their equations in $z$ and pulled back by $u \to -u$.
- $R = 0$ and $K = 0$.

An independent computation with concrete functions, in the task's scratch, found at two points each: $R$, $K$, $R_{ab}R^{ab}$, $C_{abcd}C^{abcd}$ and $\nabla_eR_{abcd}\nabla^eR^{abcd}$ zero with the Riemann tensor and its derivative alive; the mixed Ricci tensor nilpotent of index three in the canonical charts (Segre type $\{(31)\}$, which no field equation is assumed to exclude), of index two in Fuster and van Holten's ($\{(211)\}$, null radiation) and zero in Petrov's ($\{(1111)\}$).

## The drawings

- Each chart is drawn on its plane of $u$ and $v$ through $x = \ell$, $y = 0$ ($x = 1$, $y = 0$ in Petrov's), where the rays $\partial_v$ are at constant $u$ and the other family obeys $dv/du = -g_{uu}/(2g_{uv})$, under the time function $30u - v$, which is timelike over every box drawn.
- The canonical charts are drawn at $W_2 = H_0 = 0$ and $H_1 = xp/\ell^2$ with the pulse $p = e^{-4u^2/\ell^2}$, and Fuster and van Holten's at the vacuum member $\sigma = g^2$ with $g = p/\ell$; each is of type III, the Weyl component $C(l, n, n, e_x)$ being $p/2$ in the canonical members drawn.
- No conformal diagram is drawn: the functions of $u$, $x$ and $y$ are free, the class holds members of every Segre type its theorem allows, and no global structure is established for it to compactify.
- No embedding diagram is drawn: every wave front of constant $u$ and $v$ is the flat plane $dx^2 + dy^2$ in every member, and the class singles out no slice of constant time.
- No curvature figure is drawn: both stored scalars, $R$ and $K$, are zero in every chart, as every scalar of the curvature and its derivatives is, so there is nothing for a map to colour.
