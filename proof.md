# Can vacuum quasisymmetry be purely local and asymmetric?

**A test on the magnetic potential and two rigidity results**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions. Research note for review, 26 December 2026.

## 1. The question and the results

Fumito Chiba [1, Section 12; 2, p. 130] asks whether a vacuum field can be strongly quasisymmetric near a point yet have no Killing symmetry. On **some open ball** in Euclidean three-space seek smooth real fields and a smooth real flux satisfying
$$
 \nabla\cdot B=\nabla\cdot u=0,\quad \nabla\times B=0,\quad
 B\times u=\nabla\psi\ne0,\quad B\cdot u=C\ \text{constant}.
 \tag{1}
$$
The last condition is $\mathcal L_u B^\flat=0$ in vacuum. Both signs of $C$ and zero are allowed. Require that the only field $K=a+\omega\times x$ with $[K,B]=0$ be zero. No condition on $K\psi$ is imposed. We use $[V,W]=V\cdot\nabla W-W\cdot\nabla V$. Only existence on some ball matters; we may shrink and move its center.

**Theorem 1.** If (1) holds and $B=\nabla\Phi$ with $\Phi$ a polynomial on the ball, then $B$ has a translation or rotation symmetry. In fact, after a rigid change of coordinates either $\Phi$ is independent of the azimuth around a line or $\Phi= cx+F(y,z)$. There is no degree bound.

**Theorem 2.** Suppose (1) holds and the harmonic potential on the ball extends harmonically to a connected open set containing a critical point with invertible Hessian. Then $\Phi$ has a rotation symmetry. Only the potential need extend. The critical point itself cannot belong to the regular ball in (1).

These theorems are partial results. We also give an equivalent sequence of finite real feasibility tests with uniform bounds (Sections 2–3), a family of misleading finite jets (Section 4), and exact arithmetic checks. Sections 5–12 prove the theorems without computational assumptions. The unrestricted question is open to our knowledge.

**Why the distinction matters.** The guiding-center symmetry in magnetic confinement does not by definition act by rigid motions [3]. Take $\Phi=xy$, $\psi_0=(x^2-y^2)/2$, $u=e^{\psi_0}e_z$ and $\psi=e^{\psi_0}$ off the $z$-axis. Then (1) holds with $C=0$; $u$ is not Killing but $B$ is translation invariant. Taking $\Phi=xy+z$, $u=e_z$ and $\psi=\psi_0$ gives $C=1$.

\newpage

## 2. Two identities in one unknown

Write $B=\nabla\Phi$ on a ball. The vacuum equations say precisely that $\Phi$ is harmonic, hence real analytic. Introduce
$$
 h=B\cdot B,\qquad J=B\cdot\nabla h,\qquad
 X=\nabla h\times\nabla J,\qquad D=B\cdot X.
$$
A nonconstant harmonic potential on a connected open set admits (1) on some sub-ball **if and only if** throughout that set
$$
 X\cdot\nabla D=0,\qquad D[X,B]+(B\cdot\nabla D)X=0. \tag{2}
$$
This packages the local reconstruction in [1, Lemma 10.1] as polynomial differential tests, including the case of dependent gradients. It does not assert reconstruction at a prescribed singular point.

**Necessity.** Taking the curl of $B\times u$ gives $[u,B]=0$. Thus $u\Phi=C$ implies $uh=u(B\Phi)=0$ and then $uJ=0$; a vector acting on a function denotes directional differentiation. Wherever $D\ne0$, these three equations force $u=C X/D$ with $C\ne0$, since $u$ cannot vanish. Now $\operatorname{div}X=0$ by the cross product formula. Clearing denominators in $\operatorname{div}u=0$ and $[u,B]=0$ gives (2). If $D$ vanishes identically on the ball, both equations hold trivially. Otherwise they hold on an open subset. Analyticity propagates them throughout any connected harmonic extension in either case.

**Sufficiency when $D$ is not identically zero.** Where $D\ne0$ put $u=X/D$. This has $u\Phi=1$, zero divergence and $[u,B]=0$. So $B\times u$ is curl free. It cannot vanish throughout an open set there: $X$ parallel to $B$ would imply $J=0$ there, hence $X=0$. Restrict to a ball where the cross product is nonzero and take a primitive.

**Sufficiency when $D=0$ identically.** Work near a point with $B\ne0$. Put $n=\nabla h-(J/h)B$. If $n\ne0$ somewhere, restrict there. Since $\operatorname{curl}n=-\nabla(J/h)\times B$, $n\cdot\operatorname{curl}n=-D/h=0$. The Frobenius theorem gives $\nabla\psi$ nonzero parallel to $n$ locally. If $n$ is identically zero locally, take any regular local first integral $\psi$ of the nonvanishing field $B$ by straightening its flow. Either way $B\psi=0$ and $\nabla h,B,\nabla\psi$ are coplanar. Put
$$
 u=-B\times\nabla\psi/h.
$$
Then $B\times u=\nabla\psi$, $B\cdot u=0$, and $\operatorname{div}u=h^{-2}\nabla h\cdot(B\times\nabla\psi)=0$. This proves the equivalence.

\newpage

## 3. A compact sequence of finite problems

**Certifying absence of symmetry.** For Euclidean Killing fields,
$[K,\nabla\Phi]=\nabla(K\Phi)$, since the derivative of $K$ is skew. At any one point taken as origin, form six columns of Taylor coefficients of
$$
 (\nabla\Phi,\ x\times\nabla\Phi)
$$
with the constant row deleted. Here $x$ denotes the position vector. A fixed nonzero linear combination vanishes precisely if $K\Phi$ is constant near the point, hence throughout the connected domain. Therefore absence of symmetry is equivalent to **one nonzero six-row minor**: rows in a six-dimensional space span it if and only if some six do. This also excludes a Killing symmetry anywhere on a smaller open set. To use coefficients of $\Phi$ through total degree $n$, keep rows of degrees $1$ through $n-1$ only.

**A quantified version.** An affirmative answer to Section 1 is equivalent to existence of fixed positive integers $L,M$ such that for **every** $n\ge\max(4,L+1)$ the following finite system is feasible, possibly with unrelated witnesses for different $n$. The variables are real coefficients $c_\alpha$ of a polynomial $Q_n$ of total degree at most $n$.

1. $\Delta Q_n=0$, $Q_n(0)=0$, $|\nabla Q_n(0)|^2\ge1/M$, and $|c_\alpha|\le M^{|\alpha|+1}$ for every multi-index.
2. Some six-row minor from degrees 1 through $L$ has absolute value at least $1/M$.
3. With $\Phi=Q_n$, all four scalar expressions on the left of (2) vanish through degree $n-4$, inclusive.

Each test involves just polynomial equalities and inequalities with rational constants. The last cutoff works because (2) uses derivatives through order four only.

**Proof.** A solution supplies all truncations, using convergence of the potential's Taylor series to bound the coefficients geometrically. Fix one nonzero minor and enlarge $M$ as necessary. Conversely take any sequence of witnesses with $n$ tending to infinity. By successive compact subsequences and diagonal selection, all coefficients converge individually along a subsequence. The bounds ensure absolute convergence of the limit power series in, for instance, the cube $|x_i|<1/(2M)$, also after differentiation on smaller cubes. Every coefficient equation passes to the limit as it involves only finitely many coefficients. The finite union of the closed minor conditions is closed. Thus the limiting harmonic function satisfies (2) and has no symmetry. Section 2 produces a regular ball, perhaps off the center.

Neither a single feasible system nor feasibility with diverging bounds or a drifting rank witness gives this conclusion. This criterion does not bound $L,M$ or give a terminating decision procedure.

\newpage

## 4. Delayed failures at arbitrarily high orders

Here is a trap specific to the tests of (2), not a claim about truncating (1) in its original variables. For $m\ge3$, let $P$ be the harmonic homogeneous polynomial of degree $m$ starting in transverse degree one with
$$
 P=xz^{m-1}+(x^2-y^2)z^{m-2}+\cdots .
$$
Use the sum of the two solid harmonics obtained by continuing the displayed terms separately. For a planar harmonic $T_l(x,y)$ homogeneous of degree $l$, continue $z^{m-l}T_l$ by adding multiples of $(x^2+y^2)^j z^{m-l-2j}T_l$. The coefficient starts at 1 and is multiplied at step $j\to j+1$ by
$$
 -\frac{(m-l-2j)(m-l-2j-1)}{4(j+1)(l+j+1)}.
$$
This follows by applying the Laplacian, and stops before any negative power.

Take the degree $n=m+1$ jet $\Phi=z+P$ (including zero degree $m+1$ part). Its symmetry test has rank six. Indeed degree one forces a rotation vector parallel to $e_z$; degree $m-1$ kills all translations since $P_x,P_y,P_z$ are independent by their constant and linear transverse terms. Degree $m$ then kills rotation about $z$.

**Yet no extension exists.** Even allowing arbitrary terms above degree $m$, $X,D$ start no earlier than degree $2m-5$. Their parts of that degree are
$$
 W=g\times\partial_z g,\qquad W_z,\qquad g=2\nabla P_z,
$$
where $W_z$ denotes the third component. This follows by keeping the first possible nonconstant terms $2P_z$ of $h$ and $2P_{zz}$ of $J$. Both tests in (2) thus vanish below degree $4m-11$, which exceeds $n-4=m-3$. But the first test at degree $4m-11$ equals $W\cdot\nabla W_z$.

At $z=1$, write $g=g_0+g_1+\cdots$ by transverse degree. With $a=2(m-1)$ and $b=4(m-2)$,
$$
 g_0=(a,0,0),\quad g_1=(bx,-by,(m-2)ax).
$$
Since $\partial_z g$ multiplies these two terms by $m-2,m-3$ respectively at $z=1$, $W$ starts with $-g_0\times g_1=(0,(m-2)a^2x,ab y)$. Thus $W\cdot\nabla W_z$ has coefficient $(m-2)a^3 b\ne0$ at $xz^{4m-12}$. No higher term can repair it. The checker also tests this leading order for jets with a first nonlinear term of degree $m\ge3$.

\newpage

## 5. An extremal homogeneous term

We now prove the rigidity results. In the polynomial case take the **highest** term $P$ of $\Phi$, of degree $m\ge2$. (An affine potential gives a constant field.) In the extension case subtract the critical value, move the critical point to zero and take the **lowest** term $P$, also of degree $m\ge2$. Each homogeneous part is harmonic. Use a subscript $P$ for the quantities of Section 2 built from $P$ alone.

Degrees of $B_P,h_P,J_P,X_P,D_P$, when nonzero, are respectively
$$
 m-1,\qquad 2m-2,\qquad 3m-4,\qquad 5m-8,\qquad 6m-9.
$$
Consequently the top or bottom possible degree in the first identity of (2) gives
$$
 X_P\cdot\nabla D_P=0. \tag{3}
$$
This extraction is valid even if a leading expression vanishes: replacing any factor by a derivative of a different homogeneous degree shifts the total degree strictly in the same direction.

**Lemma.** Equation (3) forces $D_P=0$ identically.

First consider a direction $\omega$ on the unit sphere where $\nabla P$ vanishes. By Euler's identity $P$ also vanishes there. Rotate $\omega$ to the north pole. In Cartesian coordinates grouped by degree in $x,y$, write the first nonzero term as $z^{m-k}T_k(x,y)$, $2\le k\le m$. Harmonicity gives $\Delta_{xy}T_k=0$ by looking at transverse degree $k-2$. Thus $T_k$ is a nonzero real linear combination of the real and imaginary parts of $(x+iy)^k$. Its gradient has magnitude a positive constant times $\rho^{k-1}$ for $\rho=\sqrt{x^2+y^2}$.

If $k=m$ the polynomial is independent of $z$, so $D_P=0$. Otherwise, near this pole on the sphere, $|\nabla P|\ge c\rho^{k-1}$ and $|P|\le C_1\rho^k$, by the leading terms. We claim that outside the already finished planar case, for $H,\epsilon>0$ the closed set
$$
 \{h_P=H,\quad |P|\ge\epsilon\} \tag{4}
$$
is bounded. For an unbounded sequence $R\omega'$ with $R\to\infty$, pass to a convergent subsequence of directions. Since $|\nabla P(\omega')|=\sqrt H/R^{m-1}$, its limit is a critical direction. In the corresponding coordinates the bounds imply
$$
 |P(R\omega')|\le C_2 R^{m-k(m-1)/(k-1)}\longrightarrow0
$$
because $k<m$. This proves the claim, including when there is no critical direction.

\newpage

## 6. A pole of largest absolute value

To finish the lemma, if $D_P$ is not identically zero, choose a point with $P D_P\ne0$; then $h_P>0$. Along $X_P$, $h_P$ is constant and (3) makes $D_P$ constant. Since $X_P P=D_P$, choose the forward direction of $X_P$ or $-X_P$ so $|P|$ grows linearly. The trajectory stays in a compact set (4) with $\epsilon$ the initial $|P|$. A smooth vector field admits continuation for all forward time on such a trajectory, contradicting boundedness of $P$. This proves the lemma.

**An extremum bound.** Rescale $\Phi$, possibly changing sign, and rotate coordinates so that $P(0,0,1)=1$ and $|P|\le1$ on the sphere. The zero tangential derivative at the pole and diagonalization give
$$
 P=z^m+z^{m-2}(a x^2+b y^2)+\cdots,\qquad
 a+b=-m(m-1)/2. \tag{5}
$$
The trace follows from harmonicity. In fact **both $a,b$ are nonpositive**. To see this, restrict to $(\sin t,0,\cos t)$ and average the values at $\pm t$. The result is a polynomial $Q(\cos t)$ of degree at most $m$, bounded by one in absolute value, with $Q(1)=1$. The second derivative at $t=0$ gives $Q'(1)=m-2a$.

For completeness, interpolate $Q$ at $s_j=\cos(j\pi/m)$ for $0\le j\le m$. The cardinal polynomials $\ell_j$ have derivatives at 1 of sign $(-1)^j$: for $j>0$ differentiate the factor $s-1$ in the numerator and count negative factors in the denominator, and $\ell_0'(1)$ is positive. Thus
$$
 Q'(1)\le\sum_j|\ell_j'(1)|=T_m'(1)=m^2,
$$
using the Chebyshev polynomial $T_m(\cos t)=\cos(mt)$ which alternates on these nodes. So $a\ge -m(m-1)/2$, hence $b\le0$. Exchange the two axes to get $a\le0$.

**Plan of the classification.** We will show that $(5)$ and $D_P=0$ allow only two quadratic patterns, and that each determines the entire homogeneous polynomial. We will then compare $\Phi$ against its extremal term in (2). In particular we will not assume $D_\Phi=0$ merely because $D_P=0$.

\newpage

## 7. Two quadratic patterns

Near the pole take $(p,x,y)$ as coordinates with $p=P$ and let $s=p^{1/m}$, using the positive root. More generally use $p=\Phi$ for any potential under consideration with $\Phi_z\ne0$ there. Let $H$ denote $h$ in these coordinates and $V$ the two original Cartesian components $(\Phi_x,\Phi_y)$ expressed in the new coordinates. Write $\partial=(\partial_x,\partial_y)$ at **fixed $p$**. The chain rule and the Jacobian determinant give
$$
 J=H H_p+V\cdot\partial H,\qquad
 D=\Phi_z(H_x J_y-H_y J_x). \tag{6}
$$
Indeed $B$ acts on $p$ by $h$, and the Jacobian of $(p,x,y)$ with respect to $(x,y,z)$ is $\Phi_z$.

For (5), indices below denote transverse homogeneous degrees. There are no linear terms in $H,J$. Substituting
$z=s-(a x^2+b y^2)/(ms)+O(\rho^3)$ gives
$$
 \begin{aligned}
 H_0&=m^2s^{2m-2}, & V_1&=2s^{m-2}(ax,by),\\
 H_2&=s^{2m-4}(c_a x^2+c_b y^2),& c_t&=2t(2t-m),\\
 J_0&=m^3(2m-2)s^{3m-4}. &&
 \end{aligned}
$$
In $H_2$ the $x^2$ coefficient after removing the power of $s$ is $4a^2+2m(m-2)a-2m(m-1)a$; the final term comes from holding $p$ fixed. In (6), $\partial_p=(ms^{m-1})^{-1}\partial_s$, so
$$
 J_2=s^{3m-6}\left\{
 [m(4m-6)+4a]c_a x^2+[m(4m-6)+4b]c_b y^2
 \right\}.
$$
At $s=1$, the $xy$ coefficient of $D_P$ is $16m c_a c_b(b-a)$. By the lemma and the sign bound, either

* $a=b=-m(m-1)/4$: compare to the normalized axial harmonic $Z$ of degree $m$ from the recursion of Section 4 with $T_0=1$; or
* after swapping transverse axes, $a=0$, $b=-m(m-1)/2$: compare to the planar harmonic $F=\operatorname{Re}(z+iy)^m$.

Both backgrounds have $D=0$ by symmetry: all three scalar gradients are in a common two-plane off the axis, or in a fixed two-plane, respectively. We next rule out deviations at higher transverse degree.

\newpage

## 8. A transverse variation formula

Let a degree $m$ background have expansion (5) with either pattern from Section 7. Put $\beta=a$ in the axial case and $\beta=b$ in the planar case. Then $J_2=\lambda H_2$ with
$$
 \lambda=[m(4m-6)+4\beta]s^{m-2}.
$$
Vary the potential by a homogeneous polynomial $R$ of degree $k$ whose first transverse degree is $l\ge1$:
$$
 R=z^{k-l}T_l(x,y)+\cdots,\qquad
 T_l=\sum_{j=0}^l t_j x^{l-j}y^j .
$$
Use $\delta$ for the derivative at zero in the family $\Phi+\epsilon R$, expressed at fixed $(p,x,y)$. Define $M_j=a(l-j)+bj$ and $d_j=4M_j+2m(k-l-m+1)$. Then
$$
 (\delta H)_l=s^{m+k-l-2}\sum_j d_j t_j x^{l-j}y^j,\quad
 (\delta V)_{l-1}=s^{k-l}\partial T_l.
$$
There are no lower terms. Indeed $\delta z=-R/\Phi_z$, with leading term $-s^{k-l-m+1}T_l/m$. In $2\nabla\Phi\cdot\nabla R+h_z\delta z$ the two transverse derivatives give $4M_j$, the longitudinal derivative gives $2m(k-l)$ and the coordinate correction gives $-2m(m-1)$. In $\delta V$ the coordinate correction is of higher order because $V$ vanishes on the axis.

By (6), at $s=1$ the coefficient multiplier in $(\delta J-\lambda\delta H)_l$ is
$$
 L_j=\left[m(k-m-l+2)+2M_j-4\beta\right]d_j
       +2\left[c_a(l-j)+c_b j\right]. \tag{7}
$$
In fact $\delta H\,H_{0,p}$, $H_0(\delta H)_p$ and $V_1\cdot\partial\delta H$ contribute respectively $m(2m-2)$, $m(m+k-l-2)$ and $2M_j$ times $d_j$. The last summand in (7) comes from $\delta V\cdot\partial H_2$.

The bracketed determinant in (6) starts above degree two since $J_2=\lambda H_2$, and $\delta\Phi_z$ at fixed $p$ has order at least $l$. Therefore the first possible transverse term of $\delta D$ is degree $l$ and, at $s=1$, equals
$$
 2m\left(c_a x\partial_y-c_b y\partial_x\right)
 \sum_{j=0}^l L_j t_j x^{l-j}y^j . \tag{8}
$$
At a background with $D=0$ identically, this is also the variation at fixed Cartesian coordinates evaluated in the background chart, since the extra term $D_z\delta z$ vanishes.

\newpage

## 9. Classification of the homogeneous term

For the axial pattern all $L_j$ are the same. Inserting $a=b=-m(m-1)/4$ into (7) gives
$$
 L=2m^2\left[r(r-m)+\frac{(m^2-1)l}{4}\right],
 \qquad r=k+1-\frac{(m+1)l}{2}. \tag{9}
$$
For $l\ge2$ the discriminant of the bracket as a quadratic in $r$ is $m^2-(m^2-1)l<0$. For $l=1$ the bracket equals $(k-m)(k-m+1)$. These two exceptional degrees will matter when we compare different homogeneous terms.

Take the appropriate comparison polynomial $P_*=Z$ or $F$ of Section 7. If $P\ne P_*$, let $R=P-P_*$ with $k=m$. By construction its first transverse degree is $l\ge3$. The first transverse term $T_l$ is planar harmonic by looking at $\Delta R$ at degree $l-2$.

**Why a linear calculation suffices here.** Interpolate by $P_*+tR$ for $0\le t\le1$. The pole, its longitudinal derivative and all data in (5) are unchanged. Each potential has its own fixed-$p$ chart; along the path the coefficients of the implicit expansion at $p=1$ are smooth in $t$ because the longitudinal derivative there is $m$. Formula (8) gives the derivative of the degree $l$ part of $D$ in those charts. It is independent of $t$, and so equals the change in that part between the two endpoints. Both endpoints have $D=0$; hence (8) must vanish.

For $Z$, (8) is a nonzero multiple of $(x\partial_y-y\partial_x)T_l$ by (9). A nonzero planar harmonic of degree $l\ge1$ cannot be rotation invariant, giving a contradiction.

For $F$, (7) at $k=m$ gives
$$
 L_0=-2m^2(2m-l)(l-1),\qquad L_1=2m^2(l-1)(l-2).
$$
They are nonzero since $3\le l\le m$. The differential operator in (8) is now $-2m c_b y\partial_x$. It sends the terms with $j=0,1$ to distinct monomials with nonzero multipliers, which cannot arise from other terms. Therefore $t_0=t_1=0$, impossible since these two coefficients determine a planar harmonic of degree $l$.

This proves $P=P_*$. In particular the case $m=2$ needs no variation argument once (5) is fixed.

\newpage

## 10. The axial case and the critical point

Suppose $P=Z$. The field $X_Z$ is azimuthal and not identically zero. Indeed write $q=x^2+y^2$ in the chart of Section 7. At $p=1,q=0$ one has
$$
 H_pJ_q-H_qJ_p
 =m(2m-2)c_a\,[m(4m-6)+4a-m(3m-4)]
 =-m^2(2m-2)c_a\ne0.
$$
Here $H,J$ are analytic in $p,q$ near the pole by axial symmetry and the implicit function theorem. Slightly off the axis, $dp,dq$ are independent, so $X_Z$ is nonzero on an open set.

In the polynomial case first translate the transverse origin so that the degree $m-1$ term of $\Phi$ has no transverse linear term. A translation adds a linear combination of $Z_x,Z_y$ to that homogeneous part, whose transverse linear coefficients are $2a z^{m-2}$ along the corresponding coordinates. This is invertible. No such step is needed for a lowest term at a critical point.

Suppose some homogeneous term is not axial. Take the first such term moving from $Z$ down in degree for the polynomial, up in degree at a critical point. Call its degree $k$, and denote by $R$ its difference from its angular average. This nonzero homogeneous harmonic has zero angular average. Its first transverse term $T_l$ is harmonic with $l\ge1$. In the polynomial case $k=m-1,l=1$ has already been removed.

Let $E=\delta D_Z[R]$ denote the Cartesian first variation. The first **possible** contributing part of $D_\Phi$ is $E$, in degree $6m-9+(k-m)$. Indeed all terms formed solely from axial components sum to zero (their gradients are meridional), and among products containing a nonaxial component, the smallest absolute degree shift uses $R$ once and otherwise only $Z$. The same degree comparison in (2) gives
$$
 X_Z\cdot\nabla E=0.
$$
It follows on an open set and then identically that $(x\partial_y-y\partial_x)E=0$. Yet $E$ has zero angular average: the linearization at $Z$ commutes with rotations about the axis, since $D$ is equivariant under proper rotations. Hence $E=0$.

Equations (8)–(9) contradict this: $k\ne m$, the other exceptional pair has been excluded, and $T_l$ is not constant in angle. Thus all terms are axial. At a nondegenerate critical point $m=2$ and $F$ is impossible because its Hessian has a kernel. The convergent axial series gives a local rotation symmetry, which extends by analyticity. This proves Theorem 2 and the axial part of Theorem 1.

\newpage

## 11. A polynomial with planar highest term

Let $P=F=\operatorname{Re}(z+iy)^m$, and write $r^2=y^2+z^2$. Then
$$
 h_P=m^2 r^{2m-2},\qquad J_P=2m^3(m-1)r^{2m-4}P=G(P,h_P).
$$
Define $G(p,h)$ by replacing $r$ in this formula by $(h/m^2)^{1/(2m-2)}$, working off $r=0$. Therefore $X_P=-G_p\,\nabla P\times\nabla h_P$ is parallel to $e_x$ and nonzero on an open set, since $P$ has angular dependence and $G_p>0$.

If the only possible dependence on $x$ in $\Phi$ is a term $cx$, the theorem follows. Otherwise take the highest homogeneous component $R$ depending on $x$, of degree $2\le k<m$. The highest possible nonzero part of $D_\Phi$ is $E=\delta D_P[R]$ of degree $5m+k-9$, by the degree comparison of Section 10 with $x$-independence in place of axial symmetry.

**The leading variation cannot vanish.** In the determinant defining $D$ replace $J$ by $J-G(\Phi,h)$, which does not change it. The replacement vanishes identically at the background. Hence
$$
 \begin{aligned}
 E&=(\nabla P\times\nabla h_P)_x\,\mathcal A(\partial_x R),\\
 \mathcal A S&=\nabla S\cdot\nabla h_P+B_P\cdot\nabla V_S-G_p S-G_h V_S,
 \qquad V_S=2B_P\cdot\nabla S .
 \end{aligned} \tag{10}
$$
The subscript $x$ on the cross product means its first component. In (10) we used that $\mathcal A$ involves only $y,z$ derivatives and coefficients; it commutes with $\partial_x$.

Take the coefficient $S(y,z)$ of the highest power of $x$ in $\partial_x R$. It is a nonzero planar homogeneous harmonic: apply $\Delta$ and collect that power. Its degree satisfies $0\le d\le k-1<m-1$. For the basis elements $\operatorname{Re}(z+iy)^d$ and $\operatorname{Im}(z+iy)^d$ respectively, the constant and linear coefficients in $y$ of $\mathcal A S$ at $z=1$ are
$$
 2m^2[d(d+1)-m(m-1)],\qquad 2m^2 d(d-m)(d-m+1). \tag{11}
$$
Use the second only for $d\ge1$. These are nonzero and parity separates the two tests. Thus $\mathcal A(\partial_xR)$ is not identically zero, which proves the claim about $E$. We give the calculation next.

\newpage

## 12. The final obstruction

To check (11), take $q=0$ for the even basis element and $q=1$ for the odd one. The coefficient of $y^q$ at $z=1$ is $v=1$ or $d$, respectively. Acting by $B_P\cdot\nabla$ on a homogeneous function of degree $n$ of this parity multiplies this coefficient by $m(n-mq)$: the relevant terms of $(P_y,P_z)$ at $z=1$ are $(-m(m-1)y,m)$. The radial derivative gives $\nabla S\cdot\nabla h_P=2m^2(m-1)r^{2m-4}dS$. At the pole $G_p=2m^3(m-1)$ and $G_h=2m(m-2)$. Since $V_S$ has degree $m+d-2$, (10) gives the coefficient
$$
 [2m^2(m-1)d-2m^3(m-1)]v
 +[m(m+d-2-mq)-2m(m-2)]\,2m(d-mq)v .
$$
This simplifies to (11).

**Using both identities.** Take the highest possible terms in (2), using $D_P=0$ and $E\ne0$. They give
$$
 X_P\cdot\nabla E=0,\qquad E[X_P,B_P]+(B_P\cdot\nabla E)X_P=0.
$$
The first implies $\partial_x E=0$. On an open set where the quotient is defined, the second gives $[X_P/E,B_P]=0$. Write $X_P/E=f(y,z)e_x$. Since $B_P$ is independent of $x$, this says $B_P\cdot\nabla f=0$. But $f$ is a nonzero rational homogeneous function of degree $(5m-8)-(5m+k-9)=1-k$.

Put $z=r\cos\theta,\ y=r\sin\theta$ and $f=r^{-b}A(\theta)$, with $b=k-1$. Taking the gradient of $P=r^m\cos(m\theta)$ in polar coordinates gives
$$
 b\cos(m\theta)A+\sin(m\theta) A'=0 .
$$
This identity holds as a rational trigonometric identity by clearing denominators. At $\theta=0$, $A$ has an integer Laurent order $j$ since it is a quotient of nonzero trigonometric polynomials. The leading coefficient requires $b+mj=0$, impossible since $1\le b\le m-2$. This excludes every offending term $R$ and proves Theorem 1.

The degree restriction was essential here. This proof gives no general conclusion for an analytic critical point whose **lowest** harmonic is planar and whose higher Taylor terms never terminate.

\newpage

## 13. What remains and how to check it

An affirmative construction must work on a three-dimensional open set. A harmonic function with (2) there and one nonsingular minor of Section 3 would suffice. A proof of nonexistence must handle nonpolynomial potentials, including ones without a usable critical point in their harmonic extension. Requiring compact toroidal surfaces, periodic flow or small perturbations of a reference field would change the problem.

Chiba [1] reports finite numerical searches in Section 12, discusses non-Killing generators in Section 10 and gives a local rank test for rigidity near certain backgrounds. In [2], Theorem A asserts axisymmetry on a **toroidal shell** for the vacuum conditions (1). The local constructions in Proposition 2.7 concern force-free fields and pressure equilibria. The vacuum germ question is still listed in the open questions. These are reports of the preprints' statements. Our proofs use no shell rigidity theorem or numerical search result.

**Independent checks.** The accompanying scripts include direct Cartesian polynomial differentiation through background degree eight, checks of the degree-dependent factorizations, a delayed obstruction calculation and a rational jet filter. The filter can reject a jet or witness absence of symmetry for any extension, but it never certifies the existence of an extension. See the reproduction guide for test cases, including false positives at low order. The proofs above cover all degrees by hand.

**Sources**

1. Fumito Chiba, [Rigidity of strong quasisymmetry near axisymmetric magnetic fields on toroidal shells](https://doi.org/10.5281/zenodo.25502019), 22 December 2026. Definition 2.1, Lemma 10.1 and Section 12 (p. 18). Source of the question and generator formulas.
2. Fumito Chiba, [Axisymmetry of exactly quasisymmetric magnetic fields without a magnetic axis: vacuum, force-free and sheared equilibria](https://doi.org/10.5281/zenodo.25574479), 24 December 2026. Theorem A, Proposition 2.7 and p. 130.
3. J. W. Burby, N. Kallinikos and R. S. MacKay, [Some mathematics for quasi-symmetry](https://arxiv.org/abs/1912.06468v1), 2019 preprint. Guiding-center motivation and the related question about the generator.

**Credits.** The original question belongs to Fumito Chiba. The two proposers contributed equally to this note, including supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, mathematical derivation, code and writing. Text and data CC BY 4.0; code Apache-2.0.
