# Two radial folds at the ferrofluid cancellation depth

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90363 | 19 December 2026 | Full solution for review

## 1. Statement

In the normalization of [1] put
$$
 Q=\log(1+\sqrt2),\quad L=\log(1/\delta),\qquad
 \rho=\sqrt{\delta L},\qquad \epsilon=\sqrt{\delta/L}.
$$
Thus $\rho\epsilon=\delta$. The parameter $\epsilon$ here is an amplitude scale, not the detuning of [2].

**Theorem.** For permeability $\mu=2$, every sufficiently small $\delta>0$ and each $\sigma=\pm1$, the problem in §2 has a nondegenerate radial fold. At the folds
$$
 \sigma(q-Q)\sim C\rho,\qquad \sigma u(0)\sim A\epsilon,
 \qquad \|u\|_W=O(\epsilon),
$$
$$
            1.89010127<C<1.89010128,\qquad
            1.61425227<A<1.61425228 .
$$
We give exact expressions in §3. On every fixed disk $u(x)/u(0)\to J_0(Q|x|)$ in $C^2$. The solutions are exponentially localized. For fixed $\delta$ the local radial solution set in $\mathbb R\times Y$ is a single $C^2$ curve parametrized by $h=u(0)$, with $q'(h)=0$, $\sigma q''(h)>0$ at the indicated point. We make no assertion of global uniqueness or stability.

**The issue at cancellation.** Hill, Lloyd and Turner [2, Fig. 5 and (7.36)] predict a double-root transition by formal matching. See their Future Work discussion and the open status in [3, §6.2]. In our proposal [1] we used the radial convolution of thin annuli to construct the outer spots. In the transition, the cubic estimate there is of leading order. Here we compute it, including both pair tangencies and the feedback from the noncritical frequencies. Our coefficient is computed from the actual transmission conditions. We do not import a cubic from a formal normal form or a spatially one-dimensional homoclinic theorem.

The leading reduction is a scalar cubic with a simple parameter dependence. The analytical points are to control it **with derivatives**, to include all nearby $Y$ solutions, and to return to the physical space without assuming differentiability of dilations on $Y$.

\newpage

## 2. Equation and function spaces

Let $x\in\mathbb R^2$. Use the convention
$$
 u(x)=\int e^{ik\cdot x}\widehat u(k)\,d^2 k,\qquad w_j(k)=(1+|k|)^j,\qquad
 \|u\|_W=\|w_6\widehat u\|_1,\quad
 \|u\|_Y=\|u\|_W+\|w_6\widehat u\|_2.
$$
Use real radial functions, with complexification for estimates. Write
$$
 T(r)=r\tanh r,\quad M=\frac{2q}{T'(q)},\quad G=MT(q)-q^2,\qquad
 H=M(\mu+1)/\mu,\quad m=\frac{\mu-1}{\mu+1},\quad g=\frac1{\mu+1}.
$$
The perturbation potentials $p^\pm$ are harmonic respectively above and below the graph $z=u(x)$ up to the lids $z=\pm1$, with zero normal derivative there. Take finite field energy modulo a common constant. With $\nabla$ horizontal and $\nabla_3$ spatial, on the interface we require
$$
 p^--p^+=u,\qquad j=\mu(p_z^--\nabla u\cdot\nabla p^-)=p_z^+-\nabla u\cdot\nabla p^+,
$$
$$
 (G+\delta^2)u-\operatorname{div}\frac{\nabla u}{\sqrt{1+|\nabla u|^2}}
 ={\cal P}(u)=H\left(\tfrac{\mu}2|\nabla_3 p^-|^2
      -\tfrac12|\nabla_3 p^+|^2+j(1-p_z^-+p_z^+)\right).
$$
All field derivatives are taken before restriction. This is the scaled problem of [1], from [2, (2.9)–(2.12)]. We require exponential localization in the norms specified in §12 below.

The reduced equation is
$$
 \lambda(|k|)\widehat u(k)=\widehat{N(u)}(k),\qquad
 \lambda(r)=G+\delta^2+r^2-M T(r), \tag{1}
$$
where $N$ is pressure minus its linearization $MTu$, plus
$\operatorname{div}(\nabla u/\sqrt{1+|\nabla u|^2}-\nabla u)$.
The function $T'(r)/r$ has strictly negative derivative on $r>0$. Thus the unique minimum is at $q$, $\lambda(q)=\delta^2$, and
$$
 \lambda''(q)/2=a(q)=1+M(q\tanh q-1)\operatorname{sech}^2 q>0 .
$$
Here $G>0$ by comparison with radius zero. We keep $q$ near $Q$.

\newpage

## 3. Constants and scaling

In the following definitions evaluate $M,G,a$ at $Q$ and use $\delta=0$ in the noncritical multipliers. Put $x_*=Q/\sqrt2$, and define
$$
 S=\frac{2x_*^4(243x_*^3-1299x_*^2+1135x_*-111)}
 {9(x_*-1)(x_*+1)(9x_*-1)} .
$$
This is a stress coefficient with the sign of the right side of (1), computed in §§6–7. In particular $-1.79158<S<-1.79157$. Set
$$
 J=\pi/\sqrt{a(Q)},\qquad K=\sqrt6\, M(Q)m Q^2,\qquad B=-2QS>0.
$$
Then
$$
 \boxed{\quad C=\frac{2\sqrt{B/J}}{K},\qquad A=\frac{2\pi Q}{\sqrt{BJ}}.\quad} \tag{2}
$$
All bounds on these elementary expressions can for example be checked by the enclosed ball calculation. The sign also follows directly using $0.6232<x_*<0.6233$.

**Fix the annulus.** Write
$$
 q=Q+\rho p,\qquad c=q/Q,\qquad u(x)=U(cx)
$$
with bounded real $p$; the scalar $p$ without a superscript is not a potential. A frequency in the new coordinates will be denoted $k$ and its radius $r$; the old frequency is $ck$. Write $N^c$ for the nonlinearity in these coordinates, with all horizontal differentiations scaled by $c$. Convolution uses ordinary plane measure in the new coordinates, with no Jacobian prefactor: $\widehat U(k)=c^2\widehat u(ck)$. Put
$$
 I=[Q-h_0,Q+h_0],\quad \Pi=\mathbf1_I(|k|),\quad
 \Lambda(r)=\delta^2+G+c^2r^2-M T(cr),\qquad
 d\omega(r)=\frac{\delta\,dr}{\Lambda(r)}\quad(r\in I).
$$
Take $h_0>0$ small and fixed so that any three radii in $I$ form a uniformly nondegenerate triangle, and sums of two collinear vectors of lengths $Q$ lie strictly outside the band.

The estimates will be uniform even for complex $p$ in any fixed disk, for $\delta$ sufficiently small. Complex $c$ means continuation of symbols, not evaluation of a solution at complex points. On $I$ the symbol is $\delta^2+(r-Q)^2 A_c(r)$ with $\operatorname{Re} A_c$ bounded below by a positive constant, since $cQ=q$ exactly and $A_1(Q)=a(Q)$ at the critical parameters. Off $I$, $|\Lambda(r)|\gtrsim (1+r)^2$ by compactness and high-frequency growth, uniformly near $c=1$.

\newpage

## 4. Analytic field elimination

We detail the estimates from [1, §§3–6] and the uniformity needed under scaling. Flatten by $z=y+\ell(y)U$, $\ell=1-|y|$ on $-1<y<1$, and write $V$ for the gradient of the pulled-back potentials using $(c\nabla,\partial_y)$. Let $d_0=1+\ell' U$, $v=\ell c\nabla U$. Physical gradients are $(V_x-vV_y/d_0,V_y/d_0)$. In the Dirichlet integral, apart from the constant horizontal change of area, the coefficient after the scalar weights $\mu,1$ is
$$
 I_3+D=\begin{pmatrix}d_0 I_2&-v\\-v^t&(1+v\cdot v)/d_0\end{pmatrix}.
$$
Use bilinear products for complex extensions. Let $P_c$ be the flat weighted projection onto gradients of continuous potentials across the seam, and $\mathcal J_c U$ the flat harmonic gradient for jump $U$. The latter potentials at distance $t=|y|$ have transforms
$$
 (g,-\mu g)\widehat U(k)\,\cosh(cr(1-t))/\cosh(cr)
$$
in lower, upper order. Thus the linear flux yields $MT(cr)$ in pressure. The weak field equation is
$$
                  V=\mathcal J_c U-P_c(DV). \tag{3}
$$
For positive real $c$ the correction is a continuous-potential gradient, and the full weighted flux is orthogonal to all such gradients. In field $L^2$ one can close gradients of global $H^1$ potentials: every finite-energy gradient with no jump is so obtained by restricting its horizontal modes to $1/n<|k|<n$ and recovering the potential from the horizontal gradient. Conversely a limit has a local potential by Poincaré modulo constants. For real small $U$ positivity gives uniqueness in field energy.

**Uniform projection.** Reflect the lower strip to the upper, reversing its vertical component. In the weighted average and difference channels the potential problems separate into natural endpoints and respectively Dirichlet at zero, natural at one. Extend by even reflection across natural endpoints and odd at Dirichlet endpoints for horizontal data, opposite parities for vertical data. The periodic projections of periods two and four restrict to these projections by parity and reflection of weak tests. At vertical frequency $l$ their matrices are
$$
               \frac{(ck,l)(ck,l)^t}{c^2r^2+l^2}.
$$
They are bounded at each $r>0$ on the vertical supremum norm uniformly for complex $c$ close to one. Indeed the periodic inverse of $c^2r^2-\partial_t^2$ has kernel the periodization of $e^{-cr|t|}/(2cr)$, with $L^1$ norm $O(r^{-2})$ and derivative norm $O(r^{-1})$. Write the last diagonal entry as one minus the corresponding resolvent term. One-sided traces exist on piecewise continuous data by translation continuity of these integrable kernels.

\newpage

## 5. Convolution bounds and exterior frequencies

The flat extension gradient costs $O(1+r)$ in vertical supremum, by the cosh ratio. With $F=w_6|\widehat U|$, the series for $D$ in (3) has degree $n$ majorant $C_0^n F^{*n}$ with weight $w_5$, by submultiplicativity. Iterating (3) gives a convergent series of the same form for $V$ with a larger constant (ordered compositions contribute at most exponentially). The stress uses the one-sided field values and local analytic factors. The curvature uses at most two derivatives. Thus
$$
              w_4|\widehat{N_n^c}(k)|\le C_1^n F^{*n}(k),\quad n\ge2 . \tag{4}
$$
These are bounds for ordered multilinear symbols as well: expand products with separate ordered inputs and take absolute values before integrating. In particular they hold with different majorants for different leaves. All operators are analytic for small $W$ norm, holomorphic also in $c$ near one by the uniform complex bounds and the symbol formulas. The $L^2$ versions follow by keeping one factor in $L^2$ and all others in $L^1$.

This construction yields classical fields. The weighted Fourier bounds give continuous horizontal derivatives through order five on each closed strip. The gradient identity $\partial_y V_x=c\nabla V_y$ and the weak divergence equation solve for the remaining first derivative, since the last diagonal coefficient is bounded away from zero. They also give $L^2$ bounds for first derivatives when $U\in Y$. Integration by parts recovers the conormal and lid conditions and the jump follows from (3).

Write $U=v+w$ with $v$ in the band, reusing $v$ now for a scalar. Solve
$$
                 w=(1-\Pi)\Lambda^{-1}N^c(v+w).
$$
For $z=\|\widehat v\|_1$ small this is a contraction in a $W$ ball of radius $C_2 z^2$ by (4) and two derivatives gained off the band. It has a unique small solution, analytic in $v$ and the parameters. With $f=|\widehat v|$,
$$
 w_6|\widehat w|\le\sum_{n\ge2} C_3^n f^{*n},\qquad
 w_4|\widehat{[N^c(v+w)]_n}|\le C_3^n f^{*n}. \tag{5}
$$
Here the bracket counts degree in $v$. Indeed a band leaf costs a bounded weight, and the sums over ordered trees are majorized by coefficients of the analytic solution $y=Ct+\sum_{j\ge2} C^j y^j$ near zero. The same series gives $Y$ convergence for band data in $L^2$. The effective cubic is
$$
 N_3^c(v)+2N_2^c\big(v,(1-\Pi)\Lambda^{-1}N_2^c(v)\big), \tag{6}
$$
using the symmetric polarization convention.

\newpage
## 6. Collinear value of the effective cubic

We need continuity of the **symmetrized** multiplier of (6) near collinear inputs of lengths $Q$ summing to an output of length $Q$. A pair sum can approach zero. All symbols below are given at physical frequencies; under scaling use horizontal vectors $ck_i$, radii $c|k_i|$ and (for exterior inversion) the fixed cutoff on the unscaled sum.

At first order the flat traces are $g u,-\mu g u$. Let $A_2,B_2'$ denote second-order Eulerian traces at the flat interface. Expanding the jump and flux gives
$$
 A_2-B_2'=m uTu,\qquad j_2=\mu(TA_2-gD_1)=-TB_2'+\mu gD_1,\qquad
 D_1=\operatorname{div}(u\nabla u)=\tfrac12\Delta(u^2).
$$
Indeed the first vertical derivatives are $gTu,\mu gTu$, and the shifted flux uses $p_{zz}=-\Delta p$. Thus $T(\mu A_2+B_2')=2\mu gD_1$. Substitution into pressure yields
$$
 N_2(u)=\frac{Mm}2\big((Tu)^2-|\nabla u|^2+2T(uTu)+2D_1\big).
$$
Its symmetric plane symbol for three lengths (output and two inputs) is
$$
 b_2(R,r,s)=\frac{Mm}2
 \left[T(r)T(s)+T(R)(T(r)+T(s))-\frac{r^2+s^2+R^2}{2}\right]. \tag{7}
$$

**At zero intermediate frequency.** The expression for $\mu A_2+B_2'$ uses $r^2/T(r)$ at the pair sum, which extends analytically at zero as an even function of $r$. At exactly zero a choice of common constant does not matter: only derivatives of these second-order potentials enter the third-order jump, conormal and pressure. At third order the remaining flat traces are obtained by solving the same two linear rows at the **final** frequency, bounded away from zero. This proves continuity, also in the complex scaling parameter. To justify the trace procedure one can differentiate (3) on smooth compact-frequency inputs: undo the coordinate shift by Taylor expansion to each order. In the interiors the Eulerian coefficients solve the flat Laplace equation with the unchanged lid condition, and have the stated interface Taylor rows. At each finite order the horizontal support is bounded and the vertical derivatives used in these expansions follow recursively from the strip equations. Equivalently the computations can be made on finite sums of plane waves in the fiber formulas. All symmetrized sums agree off null frequency sets by polarization. In the above collinear neighborhoods the exterior cutoff in (6) is identically one on all pair sums, with bounded inverse there.

\newpage

## 7. Evaluation by a two-mode input

By permutation and rotation invariance, at the critical parameters the symmetric symbol of (6) on any of the limiting collinear triples is $S/3$: exactly three ordered choices of signs of the unit-amplitude waves $E=e^{iQ x_1},E^{-1}$ contribute to mode one. Here is the calculation of $S$ from [1, §12], included to fix all normalizations.

Abbreviate $T=T(Q)$, $U_2=T(2Q)$; set $u=t(E+E^{-1})$ before exterior correction. For the second-harmonic traces $a_2,b_2'$ at order two, §6 gives
$$
 a_2-b_2'=mT,\qquad a_2+b_2'=-m^2T-2(1-m^2)Q^2/U_2=:Y_2 .
$$
Mean potential traces have zero derivatives. At order three, mode one, the flat-trace jump is $-U_2Y_2-3Q^2/2$. The contributions to each upward flux besides the unknown third trace derivative, prior to the lower permeability factor, are respectively
$$
        2Q^2a_2+gTQ^2/2,\qquad 2Q^2 b_2'+\mu gTQ^2/2 .
$$
These follow by extracting mode one in $-\partial_1(u_1\partial_1 p_2)-\partial_1(u_1^2\partial_1 p_{1,z})/2$, $u_1=E+E^{-1}$, using flat harmonicity. Elimination gives third flux $\mu g[(2Q^2-TU_2)Y_2-TQ^2]$.

The magnetic energy on a period, with normalized average, is $H\langle u j\rangle/2$ by Green's formula. Its derivative in direction $h$ is $\langle{\cal P}(u)h\rangle$: differentiating the domains gives the two squared-gradient terms, while integrating the potential variations by parts gives the remaining flux times their Eulerian jump $h(1-p_z^-+p_z^+)$. Hence the cubic pressure in mode one is twice $H$ times the third flux above. The curvature contributes $3Q^4/2$.

Put $d_0=b_2(0,Q,Q)$ and $d_2=b_2(2Q,Q,Q)$. The slaved mean and second harmonic are $2d_0/G$ and $d_2/\lambda(2Q)$, respectively, with $\delta=0$. By (7), the corrected result is
$$
 S=2M[(2Q^2-TU_2)Y_2-TQ^2]+\tfrac32 Q^4+
                4d_0^2/G+2d_2^2/\lambda(2Q). \tag{8}
$$
Using $T=x_*$, $U_2=8x_*/3$, $M=4x_*/(1+x_*)$ reduces (8) to §3. This calculation determines a multiplier value, not yet its weight in a radial problem.

\newpage
## 8. Resolving the radial layer

Set
$$
 \widehat v(r)=\epsilon\,\delta\,U_b(r)/\Lambda(r)\quad(r\in I),\qquad
 D_\delta(r)=1+(|r-Q|/\delta)^{1/4}+|r-Q|/\sqrt\delta .
$$
Use the Banach space with norm $\|U_b\|_*=\operatorname*{ess\,sup}|U_b|/D_\delta$. This norm is equivalent to the supremum norm at fixed $\delta$; all uniform estimates below are in the stated norm. Define
$$
 \ell_c(U_b)=\int_I U_b\,d\omega,\qquad
 \ell(U_b)=\int_I U_b(r)\frac{\delta\,dr}{\delta^2+a(Q)(r-Q)^2}.
$$
On the unit ball, uniformly for bounded complex $p$,
$$
 \int D_\delta |d\omega|=O(1),\qquad
 \int |r-Q|D_\delta|d\omega|=O(\sqrt\delta),\qquad
 \|\ell_c-\ell\|=o(1),\qquad \ell(1)\to J. \tag{9}
$$
Indeed scale $r-Q=\delta t$. The first two terms of the weight have integrable majorant $C(1+|t|^{1/4})/(1+t^2)$ for the mass; the last costs $O(\sqrt\delta L)$. Their first absolute moments cost $O(\delta L+\delta^{3/4}+\sqrt\delta)$. On bounded $t$ the rescaled denominators agree to $o(1)$ relative error. In particular the mass outside $|t|\le D$ has limsup $O(D^{-3/4})$ as $D\to\infty$.

With the exterior solution from (5), the band map is
$$
 \Phi_p(U_b)(R)=\frac{\widehat{N^c(v+w)}(R)}{\epsilon\delta},\qquad R\in I .
$$
For the quadratic term the angular Jacobian gives a radial kernel
$$
 \mathcal K_c(R,r,s)=2b_2(cR,cr,cs)/\sin\gamma,\qquad
 \cos\gamma=(R^2-r^2-s^2)/(2rs),
$$
using both mirror images and lengths in the new coordinates. It is smooth on the box and $\mathcal K_c(Q,Q,Q)=\sqrt3 M m q^2 (2\tanh^2 q-1)=K\rho p+O(\rho^2)$ since the last factor has derivative $\sqrt2$ at $Q$. Divide by $\rho$ for the quadratic band map. By (9) and $\sup|R-Q|/D_\delta(R)\le\sqrt\delta$, replacing this kernel by its center value after division costs $O(L^{-1/2})$ in star norm on fixed balls. Thus the quadratic map equals $Kp\,\ell(U_b)^2\,1+o(1)$.

\newpage

## 9. Two circle tangencies

Here is the logarithmic calculation. Let $f$ be a complex radial plane density supported on the band with
$$
 |f(r)|\le C\frac{\delta D_\delta(r)}{\delta^2+(r-Q)^2}.
$$
Write $Z=\int f(k)\,d^2 k$. Consider the planar triple convolution of $f$ with a bounded, rotation-invariant multiplier $b(k_1,k_2,k_3)$, where the sum is the output, and denote its value by $\mathcal T_b(f)$. Suppose the multipliers are uniformly bounded and tend to $b_*$ as $\delta\to0$ and the triple tends to any collinear triple in §6. We claim
$$
 \left\|\frac{\mathcal T_b(f)}L-\frac{3b_*}{4\pi^3 Q^2}Z^3\,1\right\|_*=o(1). \tag{10}
$$
Explicitly the multiplier is inserted under $\int f(k_1)f(k_2)f(k-k_1-k_2)\,d^2k_1d^2k_2$ with $k_3=k-k_1-k_2$. This is uniform with the indicated bounds and uniform limiting property. We first control tails, then compute on bounded scaled radii.

**A common majorant.** Let $\sigma_r$ be normalized arclength probability on the circle of radius $r$. Two such measures convolve to the plane density
$$
 H_{r,s}(x)=\frac{\mathbf1_{|r-s|<x<r+s}}
 {\pi^2\sqrt{((r+s)^2-x^2)(x^2-(r-s)^2)}},\qquad x=|k|. \tag{11}
$$
This follows from uniform relative angle and uniform orientation. Its $p'$-power has integral at most $C/(2-p')$ for $1\le p'<2$, by substituting $(x^2-(r-s)^2)/(4rs)$ in radial area. For the nonnegative majorant of $f$ above, both mass and supremum are bounded by $C$ and $C/\delta$ respectively. For a pair of those densities (possibly restricted to radial subbands), or one and a fixed $\sigma_R$, the convolution has supremum $O(1/\delta)$ and, by mixing circles, $L^{p'}$ norm at most $C(2-p')^{-1/p'}$ times the product of masses. With $p'=2-1/L$ this bounds the squared $L^2$ norm by $CL$ times the product of masses raised to $p'$.

Average the output over $\sigma_R$. Pairing the first two inputs against the last and the reflected output circle bounds the triple integral by the product of the two $L^2$ norms, times the multiplier bound. Thus it is $O(L)$ uniformly on the band. If any one input is outside $|r-Q|\le D\delta$, the limsup after division by $L$ tends to zero with $1/D$ by (9). Also, outside $|R-Q|\le D\delta$ the star weight alone suppresses both terms in (10) by $O(D^{-1/4})$. It suffices to fix $D$ on all four radii and then send it to infinity. The identical pairing without the output circle bounds the unweighted fourth convolution of the majorant by $CL$ **everywhere** by Cauchy–Schwarz; further convolutions cost just a mass factor.

\newpage
**Evaluation on the core.** For each input use the mixture $2\pi r f(r)\,dr$ of $\sigma_r$. With input radii $r_1,r_2,r_3$ and fixed output radius $R$, the positive angular integration in the output average has marginal
$$
          2\pi x\,H_{r_1,r_2}(x)H_{r_3,R}(x)\,dx . \tag{12}
$$
Indeed disintegrate the two independent pairs at the same sum vector, using the reflected third input in the second pair. More explicitly $k_1+k_2=k_{\rm out}-k_3$, with angle of this sum uniform, and given the sum each pair has the two mirror preimages with equal weights. Average $b$ on these configurations in (12). This formula follows also by two ordinary changes of angular variables away from the tangencies. Use Tonelli first with the density majorants; (11) and the preceding $L^2$ estimates justify the formula for the integrated inputs even if a fixed four-radius integral is infinite.

Let $D$ be fixed and $B_0>10(D+1)$ fixed. The endpoint layers $0\le x\le B_0\delta$ and $|x-2Q|\le B_0\delta$ contribute $O_{D,B_0}(1)$ **after mixing**. At zero use the two $O(1/\delta)$ supremum bounds and area $O_{B_0}(\delta^2)$. At $2Q$, each mixed pair density is $O_{D,B_0}(\delta^{-1/2})$: integrate $(r+s-x)^{-1/2}$ on its positive side in one variable of width $O_D(\delta)$ with radial mixing density $O(1/\delta)$, then use bounded mass for the other variable. Each pair has at least one mixed radius. Beyond these layers the support is confined between them.

For small fixed $\eta>0$ the middle $\eta\le x\le 2Q-\eta$ costs $O_\eta(1)$. On $B_0\delta<x<\eta$ and $B_0\delta<2Q-x<\eta$, the unweighted expression (12) equals
$$
            \frac{2\,dx}{\pi^3 x(4Q^2-x^2)}\,(1+O_D(1/B_0))
$$
by (11). Its logarithmic coefficients are $1/(2\pi^3 Q^2)$ and $1/(4\pi^3 Q^2)$, respectively. At the lower end the cosine of the angle of each vector in a pair with the sum is $O_D(x+\delta/x)$, by the cosine rule. Thus all vectors approach the same unoriented perpendicular line. At the upper end both pairs approach alignment along the sum. In each case, undoing the reflection of the third input leaves a collinear triple of the required type in the limit. Hence $b$ differs from $b_*$ by arbitrarily little for large $B_0$, small $\eta$ and small $\delta$, uniformly at fixed $D$. Integrate against the three complex mixing measures of bounded total variation. After division by $L$ the two logarithms give the sum in (10) times the cube of the truncated mass. Taking $\delta\to0$ first, improving $B_0,\eta$ and finally letting $D\to\infty$ proves (10).

\newpage
## 10. The exact reduced map and its folds

Apply (10) with $f=\widehat v/\epsilon$ and the symmetric effective symbol (6). We have $Z=2\pi Q\ell(U_b)+o(1)$ by (9), $b_*=S/3$ by §§6–7, and the cubic prefactor in $\Phi_p$ is $\epsilon^2/\delta=1/L$. Thus the cubic contributes
$$
 \frac{3(S/3)}{4\pi^3 Q^2}(2\pi Q)^3\ell(U_b)^3\,1+o(1)
             =-B\ell(U_b)^3\,1+o(1).
$$
Degrees at least four cost $O(\epsilon^4 L/(\epsilon\delta))=O(\epsilon)$ by (5) and the global fourth-power bound in §9. For the normalized physical height set $\mathcal H_p(U_b)=(v+w)(0)/(2\pi Q\epsilon)$. The exterior contributes $O(\epsilon)$ by (5). In combination, on each bounded ball,
$$
 \Phi_p(U_b)=\left(Kp\,\ell(U_b)^2-B\ell(U_b)^3\right)1+o(1),
 \qquad \mathcal H_p(U_b)=\ell(U_b)+o(1). \tag{13}
$$
Here $1$ is the constant band function. The first error is measured in star norm. These estimates hold on complex balls: the annulus and all angular changes of variables were fixed in real scaled frequencies, only symbols and inputs were continued. Equations (3)–(5) give analytic dependence; for the band supremum use the absolutely convergent estimates above, or two $L^2$ leaves at each fixed $\delta$. Cauchy's formula on lines and polarization therefore give $o(1)$ also for all derivatives through any fixed finite order in $p,U_b$ on smaller balls. This avoids differentiating an error estimate on a shrinking real interval.

**Height as coordinate.** Put $J_\delta=\ell(1)$, $\mathcal Q U_b=U_b-1\,\ell(U_b)/J_\delta$. Write
$$
       U_b=y\,1/J_\delta+Z_b,\qquad \ell(Z_b)=0,\qquad
       Z_b=\mathcal Q\Phi_p(y\,1/J_\delta+Z_b). \tag{14}
$$
The projection is uniformly bounded by (9). For bounded $p,y$ the last map and its derivative in $Z_b$ tend to zero on the unit ball. Thus there is a unique small $Z_b=o(1)$, analytic and $o(1)$ also in derivatives on smaller parameter sets, by uniform contraction. It is real for real data, by uniqueness and conjugation symmetry. The actual normalized height is $s=y+o(1)$ in $C^k$ for every fixed $k$ by (13). Thus $y$ can equivalently be solved for locally in terms of $(s,p)$, on fixed smaller neighborhoods, with $y=s+o(1)$ in $C^2$ (or higher).

\newpage

After (14) the full equation is precisely
$$
 0=F_\delta(s,p):=\ell(U_b-\Phi_p(U_b))
      = s-J(Kp\,s^2-Bs^3)+o(1) \quad\text{in }C^2. \tag{15}
$$
Near each nonzero turning height of interest the limiting parameter derivative is $-JKs^2<0$. The limiting graph is
$$
 p=P(s)=\frac1{JKs}+\frac{Bs}K,\qquad
 s_\sigma=\frac{\sigma}{\sqrt{BJ}},\quad P(s_\sigma)=\sigma C,\quad
 P'(s_\sigma)=0,\quad P''(s_\sigma)=\frac2{JKs_\sigma^3}.
$$
On small fixed intervals about $s_\sigma$ the exact equation gives a single graph $p=P_\delta(s)$ converging in $C^2$ to $P$, by the implicit function theorem and (15). In detail, use a thin fixed tube about the limiting graph; the parameter derivative is bounded away from zero there and values at the two sides have opposite signs. Implicit differentiation twice gives the stated convergence. The first derivative changes sign once there by strict signed curvature. Its zero tends to $s_\sigma$, and
$$
 h=2\pi Q\epsilon s,\qquad q=Q+\rho P_\delta(s),\qquad
 \frac{d^2q}{dh^2}=\frac{\rho}{(2\pi Q\epsilon)^2}P_\delta''(s).
$$
This proves both asymptotics and the curvature sign in (2) and §1.

**Local core.** In physical coordinates the band height at a point $x$ is
$$
 2\pi\epsilon\int_I r J_0(cr|x|) U_b(r)\,d\omega(r).
$$
On a fixed disk the radial average of the plane wave and its spatial derivatives through order two are Lipschitz in the bounded radial frequency. By (9) we may replace $r$ by $Q$ and $c$ by one in this smooth factor with $o(\epsilon)$ error in $C^2$. Also $\|w\|_W=O(\epsilon^2)$ and physical dilations here have uniformly bounded norms. Hence $\|u\|_W=O(\epsilon)$, $|u|<1$, and division by the nonzero central height gives the claimed Bessel limit. At fixed parameters the bounded band data have finite weighted Fourier $L^2$ norm and so does the full interface by (5).

## 11. Local uniqueness and regularity in physical coordinates

Two points need care: (14) uses a supremum norm, and the passage from scaled to physical coordinates includes a parameter-dependent dilation. The following arguments are local at each fixed sufficiently small $\delta$.

\newpage

**All nearby solutions are represented.** The maps $u(\cdot)\mapsto u(\cdot/c)$ are strongly continuous in $Y$ for $c>0$ by density and local boundedness. The scaled interface along the constructed graph is continuous in $Y$ by the bounded band data and the exterior series. Thus the physical graph is continuous in $Y$. Conversely, for any nearby solution in $\mathbb R\times Y$, (3) represents its fields by energy uniqueness. The scaled band numerator is $\widehat{N^c(U)}$ and is continuous as a function of $(c,U)$ into the band $L^\infty$ norm. Indeed (4) has at least two factors: put two weighted Fourier factors in $L^2$ and the others in $L^1$. The difference bound follows by telescoping and the parameter bound by the same complex symbol estimates. Thus $U_b=\widehat{N^c(U)}/(\epsilon\delta)$ on $I$ varies continuously among solutions. The exterior solution is the small one by (5). Therefore every nearby solution belongs to the local reduction, which gives just one graph.

**Twice differentiable lift.** Fix any solution on the local graph, of parameter $q_0$, and freeze the spatial scaling at $c_0=q_0/Q$. In these fixed coordinates keep the same band, replacing only the physical parameters by those at $q$. Use
$$
 \Lambda_0(r;q)=\delta^2+G(q)+c_0^2r^2-M(q)T(c_0r)
$$
in the band ansatz and exterior solve. This gives analytic maps locally in $q$ at fixed $\delta$: the band denominator has no zero in a sufficiently small complex neighborhood, the exterior inverse retains its bound, and the field and stress estimates are unchanged. Uniformity of this neighborhood in $\delta$ is not needed.

At $q=q_0$ the fixed-coordinate maps agree as functions of $U_b$ with the maps in (13). In the fixed coordinates solve **only** the projected equation and the prescribed height, with independent parameters $q,s$. The derivative in $(Z_b,y)$ of the two residuals
$$
                Z_b-\mathcal Q\Phi,\qquad \mathcal H-s
$$
at the chosen point is identity plus $o(1)$ by (13)–(14), hence invertible. The implicit solution is analytic in $(q,s)$ with values lifting analytically to $Y$ by the fixed band and (5). Every nearby actual solution satisfies these two equations in the frozen coordinates and is close in the band norm by the same numerator argument. In particular the previously obtained continuous physical graph coincides with this lift along $q=Q+\rho P_\delta(s)$. The graph is therefore $C^2$ in $Y$. Its parametrization is regular since central evaluation is continuous and $h$ is the parameter. We never differentiated a moving sharp cutoff or a dilation on arbitrary $Y$ data.

\newpage
## 12. Exponential localization

We give the details from [1, §10] in physical coordinates because a horizontal projection at zero vertical frequency requires care. Write $V$ for the flattened field of §4 now without dilation ($c=1$ in the gradient), $D$ its matrix perturbation. We already have
$$
 (u,V)\in\mathcal X=H^2(\mathbb R^2)\times
       \big(H^1(\mathbb R^2\times(-1,0))^3\oplus H^1(\mathbb R^2\times(0,1))^3\big)
$$
by §5 and the $Y$ bound. We show membership also after multiplication by $\exp(\sigma_0\sqrt{1+|x|^2})$ for some $\sigma_0>0$ depending on the solution.

Let $\widetilde P$ denote the projection formula in §4 with vertical zero mode replaced by identity on the horizontal components and zero on the vertical one. On $DV$ this gives exactly the original result: its horizontal vector is equivariant under all planar orthogonal transformations by uniqueness and radiality, hence its Fourier vector is parallel to $k$ almost everywhere. This follows by reflection about the frequency line for radially truncated fields, followed by an $L^2$ limit. The vertical average has the same property. The modification is made **before** any exponential weighting.

For real vectors $\tau$ of sufficiently small length use the norm after multiplication by $e^{\tau\cdot x}$. On nonzero vertical modes replace $k$ by $\zeta=k+i\tau$; $|\zeta\cdot\zeta+l^2|\gtrsim |k|^2+l^2$ since $|l|\ge\pi/2$. The matrices act boundedly on vertical $L^2$ by Fourier series, also for horizontal derivatives. For $Y_0=\widetilde P F_0$ in either reflected channel, the identities in the strip interior at the shifted frequency are
$$
 \partial_t (Y_0)_x=i\zeta (Y_0)_t,\qquad
 \partial_t(Y_0)_t=\partial_t(F_0)_t+i\zeta\cdot((F_0)_x-(Y_0)_x).
$$
They follow distributionally by the matrices including the replaced constant mode. They give the full piecewise $H^1$ bound without requiring reflected data to be continuous through seams.

For fixed $\delta,q$, $\lambda^{-1}$ maps the weighted plane $L^2$ to weighted $H^2$ for small $|\tau|$, and the flat gradient $\mathcal J_1$ maps the latter to the weighted field space. Indeed $r\tanh r$ and the cosh ratio are even analytic functions of $r$ near zero; on a bounded real frequency region use compactness and positivity of $\lambda$. At large frequencies use the branch of $r=\sqrt{\zeta\cdot\zeta}$ with real part comparable to $|k|$. Then $\lambda$ grows quadratically and derivatives of the extension factor through order two are $O((1+|k|)^2)$. The horizontal matrices at nonzero vertical frequency interpolate the real ones holomorphically; at zero vertical frequency we have a constant matrix. There is no shift of $k k^t/|k|^2$ through its singularity. These shifts are justified first on smooth horizontally compact data by contour displacement, pairing with vertical tests if necessary; the symbols are holomorphic with polynomial bounds in the smaller tube. Density gives the same operators on intersections with the unweighted spaces.

\newpage

**Absorption at infinity.** In the scalar equation collect in $R_0$ all terms of pressure except $H\mu V_y^-(0)$, together with the curvature remainder. These are local terms at least quadratic in the jets of $u$ through order two and the boundary field values. Set $F_0=DV$. Our unweighted solution obeys
$$
 u=\lambda^{-1}\left[R_0-H\mu(\widetilde P F_0)_y^-(0)\right],
 \qquad V=\mathcal J_1 u-\widetilde P F_0 .
$$
The linear map $\mathcal L$ on the right sends plane $L^2$ and piecewise field $H^1$ to $\mathcal X$ in the stated norms, by the preceding estimates and the trace bound.

Freeze all factors but one at the solution to express $(R_0,F_0)=\mathcal B(u,V)$ with $\mathcal B$ linear. Keep $V$ free for $F_0$ and integrate the differential along the segment from the zero jet for $R_0$. All resulting coefficients tend uniformly to zero at horizontal infinity, including one derivative for $D$, by the Fourier $L^1$ bounds and Riemann–Lebesgue. Uniformity in strip height follows from continuity into Fourier $L^1$ on each compact interval. Split the coefficients by a smooth large-radius cutoff into inner and outer parts. By the product rule and trace bound the norm of $\mathcal L\mathcal B_{\rm out}$ is below $1/2$ on $\mathcal X$ and for the four weights $\tau=\pm\tau_0 e_i$, $i=1,2$, for small fixed $\tau_0>0$ and sufficiently large cutoff. The inner source is horizontally compact. Apply the same Neumann series in all five spaces to its image under $\mathcal L$. Unweighted uniqueness identifies the resulting pair with our solution. The axial weights imply the radial weight for $\sigma_0<\tau_0/\sqrt2$ by the product rule. Conversion to pulled-back physical gradients preserves this estimate since the coefficients and their first derivatives are bounded.

This completes the lift of both folds to localized classical solutions of the full problem.

## 13. Checks on the coefficient

The one-dimensional calculation of Groves, Lloyd and Stylianou [4] and the radial formal matching of [2] concern different reductions. In [1, §12] we compared two printed combinations, which give different numbers with the substitutions there. The theorem here is about the precise targets in [1]; it does not require a claimed equivalence between these printed coefficients. Equation (8) comes from the boundary conditions and the two logarithmic weights in (10) come from planar integration.

\newpage

**Supplementary tests.** The proof is analytic. For the elementary sign and constants, **balls.py** uses ball arithmetic, checks the two limiting double roots and the parameter and curvature signs, and tests removing a tangency or miscounting the permutation factor. **mixed.py** independently computes the symmetrized cubic from three separately tagged incoming plane waves by Taylor expansion of the moving interface. Each tag squares to zero. The coefficient of their product is divided by six. The program solves the magnetic traces at each degree, cancels the second-order stress and recalculates. It checks collinear data and near-opposite pairs at two precisions; dropping the induced mean changes the result.

**circles.py** checks the two angular weights independently on three circles of radius $Q$ with output circle radius $Q+\eta$. The squared pair radius has common interval $[b,c_1]$ with $b=\eta^2$, $c_1=4Q^2$, $d_1=(2Q+\eta)^2$. The mass from (12) becomes
$$
 \frac{1}{\pi^3}\int_b^{c_1}
 \frac{dx}{\sqrt{x(x-b)(c_1-x)(d_1-x)}} .
$$
It is evaluated by separate endpoint quadratures and as a complete elliptic integral. For instance substitute $x=b+(c_1-b)\sin^2 t$ and rescale $\tan t$ by $\sqrt{b/c_1}$ to get the formula in the script. This finite test neither asserts a uniform estimate for four fixed radii nor substitutes for mixing the radii in §9.

## Sources

[1] X. Zhang and Z. Cui, [Physics Commons PC-90363, proposal #3371](https://github.com/OpenRSI-Foundation/physics-commons/issues/3371), December 2026. [A radial spike before the magnetic fold](https://github.com/DelicateNorman/ferrofluid-spot-fold/blob/c48a09abc4395979c1dd8d48aaf17131ea186ec5/proof.md), §§2–13. Our starting point for the field estimates, outer annulus argument, stripe calculations, localization and precise question.

[2] D. J. Hill, D. J. B. Lloyd and M. R. Turner, [Localised Radial Patterns on the Free Surface of a Ferrofluid](https://arxiv.org/pdf/2003.12324v4), J. Nonlinear Sci. **31**, 79 (2021). Equations (2.9)–(2.12), (5.15), (7.36), Fig. 5 and Future Work.

[3] J. J. Bramburger, D. J. Hill and D. J. B. Lloyd, [Localized Patterns](https://arxiv.org/pdf/2404.14987v2#page=58), SIAM Rev. **68** (2026), 217–292, §6.2 (p. 58 of v2).

[4] M. D. Groves, D. J. B. Lloyd and A. Stylianou, [Pattern formation on the free surface of a ferrofluid: spatial dynamics and homoclinic bifurcation](https://arxiv.org/pdf/1610.07760v1#page=23), Physica D **350** (2017), 1–12. See p. 23 of v1 for the constant-permeability case.
