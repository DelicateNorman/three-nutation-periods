# Three stationary nutation periods are the limit

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Fix both conserved angular momentum components of a symmetric top. Vary only its energy. Even when there is just one potential well, the time for the axis to nod down and back can have two separate peaks.

## Question

Consider the harmonic Lagrange top with transverse moment of inertia one. Write $u=\cos\theta$ for the vertical component of the symmetry axis. The external potential in our units is $u+\gamma u^2$ with $\gamma>0$. Let $j$ and $s$ be the vertical and body-axis angular momenta, and take
$$
       A=(j-s)^2/4>0,\qquad B=(j+s)^2/4>0.
$$
With a constant subtracted from the energy the motion satisfies
$$
 \tfrac12\dot\theta^2+V(u)=h,\qquad
 V(u)=u+\gamma u^2+\frac A{1-u}+\frac B{1+u}.
$$
Let $h_0=\min_{-1<u<1}V(u)$. For $h>h_0$ the two turning points $a<b$ in $(-1,1)$ solve $V(u)=h$. Define the nutation period by
$$
 T(h)=\sqrt2\int_a^b
       \frac{du}{\sqrt{(1-u^2)(h-V(u))}} .
$$

**For every fixed $A,B,\gamma>0$, does $T'(h)$ have at most three distinct zeros on $h_0<h<\infty$?**

The count excludes steady precession at $h=h_0$. The derivative is taken at fixed momenta.

\newpage

## Answer

**Yes.** For every fixed $A,B,\gamma>0$, the number of zeros is at most three, even when counted with multiplicities. For each fixed $\gamma>1/2$ and all sufficiently small $A,B>0$, three simple zeros occur. Two local maxima of the period are then separated by a local minimum.

This is a computer-assisted proof for review, following our [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14318). Sections 1–4 reproduce the reduction from our [earlier note](https://github.com/DelicateNorman/nutation-period-turns/blob/024c28cedc66ea6a1a7fddc2df6b7b6ff324a77e/proof.pdf). That argument by itself gives an upper bound of five.

## What gives the improvement

A sextic controls the stationary count. Five positive roots after shifting the energy would force all six roots to be real. We combine sign variation, inequalities on real roots and a cancellation near the limit where the potential minimum tends to a pole. The contradiction is verified over the full parameter domain using two independent integer calculations.

Sections 5–8 give this new step. Section 9 recalls why the result is sharp. The programs check the finite algebraic exclusion. The passage between period and polynomial, including the treatment of multiple roots, is analytic.

\newpage

# 1. Mechanical reduction and endpoints

The rotational kinetic energy in Euler angles is
$$
 \tfrac12(\dot\theta^2+\dot\phi^2\sin^2\theta)
     +\tfrac12 I_3(\dot\psi+\dot\phi\cos\theta)^2,\qquad I_3>0.
$$
The momenta conjugate to $\phi,\psi$ are $j,s$. At fixed values the energy includes
$$
   \frac{(j-su)^2}{2(1-u^2)}+\frac{s^2}{2I_3}
   =\frac A{1-u}+\frac B{1+u}
                         +\frac{s^2}{2I_3}-\frac{s^2}{2}.
$$
Subtracting the last two terms gives the stated energy $h$. All positive $A,B$ are realized, for instance by $j=\sqrt A+\sqrt B$, $s=\sqrt B-\sqrt A$. Their positivity keeps the motion away from the Euler angle singularities at either pole.

For $\gamma\ge0$ the function $V$ diverges at both ends and $V''>0$ in the interior. There is a unique nondegenerate minimum at $u_0$. The equation for $u$ is $\dot u^2=2f(u)$ with
$$
 \begin{aligned}
 f(u)&=(1-u^2)(h-V(u))\\
     &=\gamma u^4+u^3-(h+\gamma)u^2+(B-A-1)u+h-A-B.
 \end{aligned} \tag{1}
$$
Doubling the travel time between the two roots gives the period in the question. It is the period of the tilt, regardless of how much the top precesses during one cycle.

For $\gamma>0$ the roots of $f$ are
$$
                     l<-1<a<b<1<r,
$$
since $f(-1)=-2B$, $f(1)=-2A$ and the leading coefficient is positive. At $h=h_0$ the interior pair coalesces and the two outer roots remain simple. For $\gamma=0$ there are three roots $a,b,r$ with $r>1$ and the same coalescence.

\newpage

## Analyticity

For $h>h_0$ the roots are simple. Factoring out $(u-a)(b-u)$ in the integral and mapping $[a,b]$ affinely to $[-1,1]$ proves real analyticity of $T$. Its derivative also has a finite limit at $h_0$. Indeed near $u_0$ use the analytic coordinate
$$
         v=(u-u_0)\sqrt{\frac{V(u)-h_0}{(u-u_0)^2}}
$$
with positive derivative. After putting $v=\sqrt{h-h_0}\,y$ the period is the integral of an analytic function of $v$ times $(1-y^2)^{-1/2}$ on $[-1,1]$. Odd terms integrate to zero, giving analyticity in $h-h_0$.

# 2. Elliptic invariants

In this section and through Section 4 assume $\gamma>0$. For $f=a_4 u^4+a_3u^3+a_2u^2+a_1u+a_0$ use
$$
 \begin{aligned}
 I&=12a_4a_0-3a_3a_1+a_2^2,\\
 J&=72a_4a_2a_0+9a_3a_2a_1-27a_4a_1^2\\
   &\hspace{19mm} -27a_3^2a_0-2a_2^3 .
 \end{aligned}
$$
Writing $x=h+7\gamma$ and $\tau=108\gamma$, substitution of (1) gives
$$
             I=x^2+p,\qquad J=2x^3-\tau x^2+q x+w \tag{2}
$$
for coefficients $p,q,w$ independent of $x$. A prime on a function of energy will mean $d/dh=d/dx$.

Let $\alpha=f'(l)$, $\beta=f''(l)/2$, $\chi=f'''(l)/6$ where these three derivatives are in $u$. Set
$$
             X=\frac{\alpha}{4(u-l)}+\frac{\beta}{12}.
$$

\newpage

Here $\alpha<0$, so $X$ increases on $[a,b]$. The identities
$$
 \begin{aligned}
 P(X)&=4X^3-gX-v,\qquad g=I/12,\quad v=J/432,\\
 P(X)&=\frac{\alpha^2 f(u)}{16(u-l)^4},\qquad
 \frac{dX}{\sqrt{P(X)}}=\frac{du}{\sqrt{f(u)}}
 \end{aligned} \tag{3}
$$
follow by expansion. For example $I=\beta^2-3\alpha\chi$ and $J=9\alpha\beta\chi-27\gamma\alpha^2-2\beta^3$ in the expansion about $l$. Let $e_1<e_2<e_3$ be the images of $a,b,r$ respectively. These are the three real roots of $P$. Put
$$
 d=e_3-e_1,\qquad z=(e_2-e_1)/d,\quad
 M=1-z+z^2,\qquad
 K(z)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-z\sin^2\theta}} .
$$
We use the parameter convention for $K$. Substitution of $X=e_1+(e_2-e_1)\sin^2\theta$ gives
$$
              T=\frac{\sqrt2}{\sqrt d}K(z),\quad
              I=16d^2 M,\quad
              Y:=\frac J{2I^{3/2}}=
              \frac{(1+z)(1-2z)(2-z)}{2M^{3/2}} . \tag{4}
$$
The last two identities follow from $e_1+e_2+e_3=0$.

## Signs of the derivatives

The parameter $0<z<1$ gives
$$
                \frac{dY}{dz}=-\frac{27z(1-z)}{4M^{5/2}}<0.
$$
Hence $-1<Y<1$. Also $M^{1/4}K(z)$ is strictly increasing with positive derivative for $0<z<1$. Indeed $K'/K\ge1/4$ by log convexity of the integral and its value and derivative at zero.

\newpage

For log convexity, each positive integrand is log convex in $z$, and integrating preserves this by Hölder's inequality. Adding $(2z-1)/(4M)$ to the bound $1/4$ gives a strictly positive result. Thus $T$ is a positive constant times $I^{-1/4}$ times a strictly decreasing function of $Y$ with strictly negative derivative.

Define
$$
   L=4I^3-J^2,\qquad D=2IJ'-3JI'.
$$
Then $L>0$ and $Y'=D/(4I^{5/2})$. We obtain the following sign rules.
$$
 \begin{array}{lll}
 x\ge0,\ D\ge0,\ (x,D)\ne(0,0) &\Longrightarrow&T'<0,\\
 x\le0,\ D\le0,\ (x,D)\ne(0,0) &\Longrightarrow&T'>0.
 \end{array} \tag{5}
$$

At $x_0=h_0+7\gamma$ we have $I>0$, $L=0$ and $D<0$. In fact $z$ vanishes like a positive constant times $\sqrt{x-x_0}$ by the nondegenerate minimum and the regular transformation (3). Formula (4) gives $Y=1-27z^2/8+O(z^3)$ there. This gives the strict sign by the formula for $Y'$.

If $x_0\le0$ we also have $D<0$ throughout $[x_0,0]$. At $x_0$ the sign of $D$ implies $J'<0$ since $J>0$ and $I'\le0$. On this interval $J''=12x-2\tau<0$, hence $J'<0$ throughout. As long as $J>0$,
$$
                    D'=2IJ''-I'J'-6J<0 .
$$
If $J$ reaches zero the expression for $D$ itself stays strictly negative while $J\le0$. This proves the claim.

In particular all poles introduced by dividing by $D$ on the open energy interval occur at $x>0$, and $T'$ is strictly negative at every such pole.

\newpage

# 3. A differential equation for the period

Let $T_0=T$ and
$$
                  T_1=\sqrt2\int_{e_1}^{e_2}\frac{X\,dX}{\sqrt{P(X)}} .
$$
For $x>x_0$ their derivatives satisfy
$$
 \binom{T_0'}{T_1'}=
 \begin{pmatrix}
       U & W\\ -gW/12& -U
 \end{pmatrix}
 \binom{T_0}{T_1},
 \qquad
             U=-\frac{L'}{12L},\qquad W=\frac{2D}{L}. \tag{6}
$$
Here and below $P(X)$ is the cubic of (3).

To justify differentiation, at any fixed energy take a small contour enclosing the first two roots and avoiding the third. A branch of the square root exists along a neighborhood of the contour since it encloses two zeros. The contour integrals equal twice the real integrals up to a common sign, by shrinking around the cut. Locally in energy the contour stays fixed, so differentiation under the integral is allowed.

For $i=0,1$ let $(u_i,w_i)$ denote the corresponding row of the matrix in (6), and put
$$
 \begin{aligned}
 H_0&=-2W X^2+2U X+g W/3,\\
 H_1&= 2U X^2-g W X/6-v W/2 .
 \end{aligned}
$$
Direct expansion gives
$$
 X^i(g'X+v')=2(u_i+w_iX)P+2P\partial_X H_i-H_i\partial_X P .
$$
For this check use $g^3-27v^2=L/6912$ and
$W=3(2gv'-3vg')/[2(g^3-27v^2)]$.
Divide by $2P^{3/2}$ and integrate. The last two terms give the exact differential $d(H_i/\sqrt P)$, proving (6).

\newpage

## Scalar form

Where $D\ne0$, eliminating $T_1$ yields
$$
 T''-\frac{W'}W T'
  =\left(U'+U^2-\frac{g W^2}{12}-U\frac{W'}W\right)T .
$$
Consequently
$$
          \left(\frac{L T'}D\right)'=\frac{R}{D^2}\,T,\tag{7}
$$
where
$$
 R=D\left(\frac{9I(I')^2-(J')^2}{36}-\frac{L''}{12}\right)
                    +\frac{L'D'}{12}. \tag{8}
$$
For the cancellation use
$$
       (L')^2-4I D^2=4L\big(9I(I')^2-(J')^2\big)
$$
by inserting the definitions of $L,D$. In particular (8) is polynomial even at the apparent singularities in (7).

By (2),
$$
 \begin{aligned}
   L&=4\tau x^5+O(x^4),\qquad D=2\tau x^3+O(x^2),\\
   9I(I')^2-(J')^2&=24\tau x^3+O(x^2),\\
   R&=-2\tau^2 x^6+O(x^5).
 \end{aligned}
$$
Thus $R$ has degree six and is eventually negative. At a root of $D$ with $x>x_0$ we have
$$
          L'=\frac{3I'}I L>0,\qquad R=\frac{L'D'}{12}. \tag{9}
$$
Indeed $J'=3JI'/(2I)$ there, and $x>0$ by Section 2. These signs will keep some of the sextic roots outside every interval where $T'$ might vanish.

\newpage

# 4. Counting zeros, including multiple poles

Let $m$ be the number of components of $\{x>x_0:D<0\}$. It is at least one since $D(x_0)<0$, and every component is bounded since $D$ is eventually positive. By (5) and the signs for $x\le0$, all zeros of $T'$ occur in these components.

Suppose $N$ is the total multiplicity of the zeros of $R$ inside the components. Then
$$
       \#\{\text{zeros of }T'\text{ with multiplicity}\}
                      \le N+m-1 . \tag{10}
$$
Indeed apply Rolle's theorem to $L T'/D$ separately on each component. The derivative has exactly the zeros of $R$ there with the same multiplicities by (7) and positivity of $T$. A zero of order $k$ contributes $k-1$ derivative zeros there and two consecutive distinct zeros require an intervening derivative zero. The first component gives one extra derivative zero if there is any interior zero, since $L T'/D$ extends to zero at $x_0$ by Section 1. This also bounds any finite selection of zeros and excludes an infinite count.

## The roots outside

At least $m$ distinct zeros of $R$ on $x>x_0$ are outside the open negative components.

- Consider the gap between any two successive components, including the endpoints of the gap. If $D$ has a multiple zero in it then $R=0$ there by (9). This includes a gap consisting of a single point. Otherwise $D$ crosses from negative to positive and then from positive to negative at the two ends. By (9), $R$ has opposite signs there.
- At the right end of the last component a multiple root again gives a zero of $R$. A simple crossing gives $R>0$, and $R$ is eventually negative.

These gaps are disjoint. Thus $N+m\le6$, which with (10) gives the earlier bound of five. More generally the count is at most the total real root multiplicity of $R$ on $x>x_0$, minus one.

\newpage

# 5. Moving the minimum to zero energy

We prove that $R$ has at most four roots above $h_0$, counted with multiplicities. Divide the energy and the potential by $\gamma$. Write the resulting potential as
$$
       u^2+\lambda u+\frac{A_1}{1-u}+\frac{B_1}{1+u}.
$$
Initially $\lambda=1/\gamma$. We may reflect $u$ to change its sign and interchange $A_1,B_1$. Reflection preserves $I,J$. Under division by $\gamma$, the old $I,J,L,D,R$ equal the new ones times $\gamma^2,\gamma^3,\gamma^6,\gamma^4,\gamma^8$, respectively, at corresponding energies. This follows from their degrees and one inverse factor of $\gamma$ per derivative in the original energy. In particular the root counts agree.

Let $m$ minimize this potential, reusing the letter from Section 4. After reflection if necessary we may write
$$
 A_1=a(1-m)^2,\qquad B_1=(a+b)(1+m)^2,\qquad a>0,\quad b\ge0.
$$
Here $a,b$ are parameters, no longer turning points. The derivative condition and evaluation at the minimum give the linear coefficient and the normalized energy $E$ at excess energy $t$:
$$
 \lambda=b-2m,\qquad E=t+2a+b+2mb-m^2 .
$$
Use both $m=v$ and $m=-v$ with $0\le v<1$. We can allow all these parameters in the polynomial test, including $\lambda=0$.

Apply (8) with primes in $t$ to the quartic with descending coefficients
$$
              (1,\lambda,-E-1,B_1-A_1-\lambda,E-A_1-B_1).
$$
Write $F(t)=-36R=\sum_{i=0}^6 C_i t^{6-i}$. We have $C_0=839808$ and each $C_i$ is an integer polynomial in $a,b,v$. We use
$$
         P=C_4,\qquad Q=C_5/(1-v^2),\qquad Z=C_6/(1-v^2)^2 .
$$
Both divisions are exact polynomial identities, checked by expansion in the programs. All three signs are unchanged.

\newpage

# 6. Necessary inequalities

Suppose that $F$ has at least five positive roots counting multiplicities. The remaining root must also be real, since nonreal roots come in conjugate pairs. We use two consequences.

## Sign variation

By Descartes' rule there are at least five variations after omitting zeros. Thus for some $r\in\{0,\ldots,6\}$ every nonzero coefficient has sign
$$
           \operatorname{sign}(C_i)=(-1)^{i+\mathbf1_{\{i>r\}}}.
$$
Indeed, with all entries present there can be at most one failure of alternation. If there is a zero there can only be one, and the remaining entries alternate. Filling that position with either sign still gives at least five variations. In the computation we discard a choice of $r$ only when a strictly signed coefficient contradicts it.

## Real roots

For $i=0,\ldots,6$ put $c_i=60 C_i/\binom6i$. The following quantities must be nonnegative:
$$
 \begin{aligned}
 N_i&=c_i^2-c_{i-1}c_{i+1} &&(i=3,4),\\
 G_i&=4(s^2-ru)(u^2-sw)-(su-rw)^2 &&(i=0,1),
 \end{aligned}
$$
where $(r,s,u,w)$ in $G_i$ denotes $(c_i,c_{i+1},c_{i+2},c_{i+3})$.

Indeed, homogenize $60F$ in two variables. Differentiating in either variable preserves real splitting or gives zero, by Rolle's theorem applied in the corresponding affine chart, with possible factors at infinity retained. To select a block of $d+1$ consecutive normalized coefficients starting at $i$, differentiate $i$ times in the second variable and $6-d-i$ times in the first. Up to a positive factor, the result has those same coefficients in binomial normalization of degree $d$. For quadratics and cubics, division of the discriminant by 4 and 27 respectively gives the stated tests. Repeated and infinite roots cause no exception, also by continuity of the discriminant.

\newpage

## Power sums

For the six real roots $t_j$ set
$$
  p_k=\sum_{j=1}^6 (C_0 t_j)^k,\qquad
  S_k=\sum_{j=1}^6 (6 C_0 t_j-p_1)^k .
$$
With $p_0=6$ Newton's identities give, for $1\le k\le6$,
$$
 p_k=-k C_k C_0^{k-1}-\sum_{i=1}^{k-1} C_i C_0^{i-1}p_{k-i}.
$$
In particular the programs only use integer polynomials. The Hankel matrix $(p_{i+j})_{0\le i,j\le3}$ is a Gram matrix. Its determinant $H_4$ and the leading minor $6p_2-p_1^2$ are nonnegative. Both $S_4$ and $S_2^2-S_4$ are nonnegative by expansion in the centered roots.

Write $[f]$ for division by the positive gcd of the coefficients of a nonzero polynomial in $a,b,v$. The test
$$
     M=[S_2^2-S_4]+2048 b[6p_2-p_1^2]\ge0
$$
combines two necessary inequalities. Its weight is chosen to simplify sign checks near $a=b=v=0$. There is no claim of optimality.

## A cancellation for $m=-v$

The difficult region for these tests alone occurs near $v=1$. Suppose the sign tests have left only $r=0$. In that case $C_3\ge0$, $P\le0$, $Q\ge0$. Put
$$
 V_1=\frac{Q-2(a+b)P}{1-v},\qquad
 H=54(a+2)^2 C_3+V_1 .
$$
Then $V_1,H\ge0$. For this sign of $m$, the numerator defining $V_1$ vanishes at $v=1$ as an identity in $a,b$.

\newpage

Define two boundary polynomials by exact division:
$$
   j=\frac{H|_{v=1}}{2a-b+6},\qquad
   P_0=\frac{-P|_{v=1}}{2a-b+6}
          =419904(a+b)(8a+b^2+4b+4)^2>0.
$$
For example, along $v=1,\ b=2a+6$, the values of $C_3,V_1$ are respectively
$$
 -3359232(7a-16)(a+2)^2(a+8)^2,\qquad
 181398528(7a-16)(a+2)^4(a+8)^2 .
$$
This explains the factor $54(a+2)^2$ in the cancellation. The quotients are polynomials even when $2a-b+6=0$. No inequality is divided by this factor.

Finally put
$$
 W_*=\frac{P_0 H+jP}{1-v},\qquad
 K_*=\frac{2(a+b)P_0 H+jQ}{1-v}.
$$
Both numerators vanish at $v=1$ by the boundary identities, including $Q|_{v=1}=2(a+b)P|_{v=1}$. All these identities of divisibility are checked exactly. If $j\le0$ then $W_*\ge0$. If $j\ge0$ then $K_*\ge0$. Hence it is impossible for both polynomials to be strictly negative in this case. The sign of $j$ itself never has to be certified.

# 7. Finite exclusion

Parametrize the whole domain for either sign by
$$
  a=x(x+2),\qquad b=y(1+x),\qquad v=z/(1+z),
  \qquad x>0,\qquad y,z\ge0 .
$$
Here and below all three coordinates are finite. This is onto by solving first for $x=\sqrt{1+a}-1$. Clear powers of $1+z$ separately for each test polynomial. Positive constant divisions at this stage have no effect.

\newpage

## Box algorithm

At a node, a polynomial has certified strict sign if all its nonzero coefficients have that sign and its constant term is nonzero. When the first local coordinate is strictly positive, a nonzero coefficient of any pure power of that coordinate suffices in place of the constant term. These tests follow by evaluating the monomials on the indicated domain. All other sign requests return unknown.

Visit both signs of $m$. At each node apply the first successful test below, using the indicated order.

1. Discard incompatible templates using the strict signs among $C_1,C_2,C_3,P,Q,Z$. Stop the node if no template remains.
2. Stop on a strictly negative value among $M,S_4,N_3,N_4,H_4$ for $m=v$, or $M,G_0,G_1$ for $m=-v$.
3. Only for $m=-v$ with exactly template zero remaining, stop if $V_1<0$, or if both $W_*<0$ and $K_*<0$.

If none applies, split along the next coordinate, cycling through $x,y,z$ starting with $x$. In that coordinate use the two substitutions
$$
          w_{\rm old}=w/(2+w),\qquad w_{\rm old}=1+2w.
$$
For polynomial degree $d$ in that coordinate, multiply the first result by $(2+w)^d$. Both transformations preserve the sign. Starting with $w\ge0$, the two images are $[0,1)$ and $[1,\infty)$. If zero was excluded, use $w>0$ only on the lower child. Thus the first local coordinate is strictly positive exactly when no upper branch has yet been taken in that coordinate.

Every internal seam belongs to a child and is subject to the strict sign test there. This matters because a fifth root of the sextic could in principle occur through a multiple root. No limiting argument from generic inputs is used.

\newpage

# 8. Verification and conclusion

The first program, [verify.py](verify.py), uses multivariate integer polynomials. In degree $d$ the lower substitution can be implemented by reversing coefficients, substituting $1+2w$ and reversing again in degree $d$. This sends $f$ to $(2+w)^d f(w/(2+w))$. The initial change of $v$ uses 1 in place of 2.

The second program, [independent.py](independent.py), starts from the quartic in the displacement $u-m$, checking its translation, and evaluates the expression
$$
       3D L''-D\frac{(L')^2-4I D^2}{4L}-3L'D'
$$
by exact polynomial division. This gives $F$ by Section 3. It uses the Schur complement at $p_0=6$ to test $36 H_4$ and integer arrays for the transformed coefficients. The lower and upper substitutions send $w^i$ to $w^i(2+w)^{d-i}$ and $(1+2w)^i$ respectively. The matrices are obtained by expanding these binomials. This calculation handles templates by integer bounds on $r$.

Both programs generate the following terminal counts without reading a stored tree. Each checks both branches of every split and fails on any unresolved node at its depth limit (25 and 24, respectively).
$$
\begin{array}{c|rr}
 \text{reason}&m=v&m=-v\\ \hline
 \text{sign variation}&152&132\\
 M&11&12\\
 S_4,\ N_3,\ N_4,\ H_4&10+20+23+35&0\\
 G_0,\ G_1&0&23+33\\
 V_1&0&12\\
 W_*,K_*\ \text{together}&0&6\\ \hline
 \text{leaves}&251&218\\
 \text{maximum depth}&19&21
\end{array}
$$
Each terminal result contradicts a necessary condition in Section 6. Therefore $F$ has at most four positive roots counted with multiplicities. Section 4 gives at most **three** zeros of $T'$ with multiplicities, as claimed.

\newpage

# 9. Sharpness


Fix $\gamma>1/2$. At $A=B=0$ the external potential $V_*(u)=u+\gamma u^2$ has its minimum at $-1/(2\gamma)$, strictly inside the physical interval. The limiting minimum and the two pole energies are
$$
 h_*=-1/(4\gamma),\qquad
 h_-=\gamma-1,\qquad h_+=\gamma+1,
 \qquad h_*<h_-<h_+.
$$
As $A,B\downarrow0$, $h_0\to h_*$ by comparison with the value at the limiting minimizer, and $h_0\ge h_*$.



The limiting polynomial in (1) is
$$
              f_*(u)=(1-u^2)(h-V_*(u)).
$$
For any fixed $h>h_*$ distinct from $h_-,h_+$ its four roots are real and distinct. The two middle roots enclose exactly the physical interval where $f_*>0$ inside $(-1,1)$. The roots and the nonsingular factors in the period integral converge by continuity. Thus $T(h)$ has a finite positive limit at each such $h$.

At $h=h_-$ the pole $u=-1$ becomes a double root, and $f_*(u)$ is positive just to its right with a quadratic zero there. The integral of $1/\sqrt{f_*}$ diverges logarithmically on that side. At $h=h_+$ the same occurs from the left of $u=1$. In both cases
$$
                  T(h)\longrightarrow\infty\qquad (A,B\to0^+).
$$
Indeed on each compact subinterval where $f_*>0$ in the physical interval, the corresponding part of the integral converges. Those limiting integrals can be made arbitrarily large near the double root.

Choose fixed energies $H_1,H_2,H_3$ so that
$$
            h_*<H_1<h_-<H_2<h_+<H_3.
$$
For all sufficiently small $A,B>0$, the five energies are in the open energy interval and the four successive differences of $T$ have signs $+,-,+,-$. The mean value theorem gives four ordered points where $T'$ has these signs. Hence $T'$ has at least three distinct zeros. Since our upper bound also counts multiplicity, the three zeros are simple and give two maxima separated by a minimum.

The argument does not require a relationship between the rates at which the two parameters approach zero.

\newpage

## References

S. R. Dawson, H. R. Dullin and D. M. H. Nguyen, [The Harmonic Lagrange Top and the Confluent Heun Equation](https://arxiv.org/abs/2111.14052v2), Section 5 and the subsequent analysis of the critical values of the energy-momentum map. Their classification includes a change at a quadratic-to-linear potential ratio of $1/2$. Here we vary energy at fixed momenta within a regular family and ask about stationary values of its period.

H. R. Dullin, [The Lagrange top and the fifth Painlevé equation](https://arxiv.org/abs/2310.05533v1), equations (3)–(4), gives the kinetic energy, cyclic momenta and reduced potential convention. We use time-independent coefficients.
