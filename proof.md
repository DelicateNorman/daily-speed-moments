# How much of a dark matter speed moment survives daily modulation?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. Proposed problem with partial results for review.

## 1. A two-frequency velocity scan

Use a stationary distribution of dark matter velocities in the solar frame. Measure speeds in units of the orbital speed. Idealize both motions as circular, neglect focusing, take independent annual and sidereal phases $a,b$, and write $s=2/5$, $c=\sqrt{21}/5$. The laboratory velocities are
$$
 P_\epsilon(a,b)=(\cos a,\sin a,0)+\epsilon(\cos b,c\sin b,s\sin b),\qquad
 0<\epsilon<1/4 .
$$
Thus $s$ is a fixed idealized sine of the obliquity and $\epsilon$ is the ratio of the local daily rotation speed to the orbital speed. The observation uses all phases and has no directional information.

For two smooth compactly supported probability densities on $\mathbb R^3$, let $f$ denote their difference and set
$$
 Q_j(x)=\int |v-x|^{2j} f(v)\,d^3v .
$$
Take $n=2m-1$, $m\ge1$. Require $Q_j(P_\epsilon)=0$ at all phases for $0\le j<n$ and $Q_n\not\equiv0$. Define the least visible fraction of the first differing moment as
$$
 S_m(\epsilon)=\inf_f
 \frac{\max_{a,b}|Q_n(P_\epsilon(a,b))|}{\max_{|x|\le1}|Q_n(x)|}.
$$
The denominator is a reference scan over all boosts of speed at most one. It avoids imposing a common absolute size on differences of high moments.

**Question.** Along every joint limit $m\to\infty,\ \epsilon\downarrow0$, is
$$
 S_m(\epsilon)^{1/m}/\epsilon\ \longrightarrow\ 7/10\ ?
$$

**Results.** The joint lower limit is exactly $7/10$ by Section 9. The joint upper limit lies between $7/10$ and $6^{-1/8}<4/5$. For each fixed $m$ we obtain
$$
 S_m(\epsilon)\sim C_m\epsilon^m,\qquad
 C_m=\frac{(7/5)^m-(3/5)^m}{2m\int_0^1(2-t^2)^{m-1}\,dt}.
$$
In particular $C_m\sim\sqrt{2/(\pi m)}(7/10)^m$. The fixed-order limit does not decide the joint question.

\newpage

## 2. Reduction to harmonic polynomials

For the mean inverse speed difference $\eta(u,x)=\int_{|v-x|>u} f(v)/|v-x|\,d^3v$, direct integration gives
$$
 Q_j(x)=(2j+1)\int_0^\infty u^{2j}\eta(u,x)\,du.
$$
This uses an ideal scan over the full threshold range. See [Lee, Lisanti and Safdi](https://arxiv.org/abs/1307.5323v3), Eq. (1.1), Fig. 4 and Section 4, for the observation model and the velocity contributions. No noise, detector threshold or uncertainty in particle parameters is included.

We use the moment argument of [Kuchment and Kunyansky](https://arxiv.org/abs/0704.0286v2), Lemma 1 and Eqs. (6)–(7). In coordinates $(X,Y,Z)=(x_1,x_2-cx_3/s,x_3/s)$ the observed surface at fixed $Y\in[-1,1]$ is a pair of circles of radius $\epsilon$ centered at $(X,Z)=(\pm\sqrt{1-Y^2},0)$. It contains the boundary of the nonempty bounded open set where
$$
 (X^2+1-Y^2+Z^2-\epsilon^2)^2-4X^2(1-Y^2)<0. \tag{1}
$$
Indeed there is no strict negativity at $|Y|\ge1$ and the expression factors into the two circle equations otherwise. A harmonic polynomial vanishing on the surface vanishes everywhere by the maximum principle and polynomial identity. As $\Delta Q_j=2j(2j+1)Q_{j-1}$ and $Q_0=0$, induction gives $Q_j\equiv0$ for all $j<n$, and $Q_n$ is harmonic.

Its degree is at most $n$. Each homogeneous term of degree above $n$ in the binomial expansion is divisible by $|x|^2$. A harmonic homogeneous polynomial divisible by $|x|^2$ is zero. For example, use the positive polynomial inner product $A(\partial)B(0)$ in which multiplication by $|x|^2$ is adjoint to $\Delta$.

### Realizing all harmonic directions

For any homogeneous harmonic $H_l$ of degree $l\le n$ apply the functional
$$
 p\longmapsto\left[H_l(\partial_v)\Delta_v^{n-l}p\right]_{v=0}.
$$
On $|v-x|^{2n}$ it gives $(2n+1)!(-2)^l l!H_l(x)/(2l+1)!$, and on lower powers it vanishes. Indeed after the Laplacians only the term with $l$ linear factors can contribute, since $|v|^2$ terms pair to zero against $H_l$. Linear combinations therefore realize any target. Represent the functional on polynomials of degree at most $2n$ by a polynomial times a smooth probability bump positive on a ball, using its positive definite Gram matrix. Its integral is zero. A sufficiently small multiple added to the bump preserves nonnegativity, giving two admissible densities. Thus $S_m$ is exactly the minimum of the surface norm on real harmonic polynomials of degree at most $2m-1$ with unit ball norm one.

\newpage

## 3. How much vanishing fits on the annual circle?

Write $(x,y,z)$ for ordinary Cartesian coordinates, $\rho^2=x^2+y^2$ and $u=(\rho^2-1)/2$. A harmonic polynomial $H$ is determined by $F=H|_{z=0}$ and $G=\partial_z H|_{z=0}$. For a polynomial $f(x,y)$ define
$$
 \mathcal O f=z\,\mathbb E f(x+i z \xi,y+i z \eta),
$$
where $(\xi,\eta,\tau)$ is uniform on the unit sphere. Then
$$
 H=\partial_z\mathcal O F+\mathcal O G. \tag{2}
$$
The coefficients of $\mathcal O f$ at powers $z^{2j+1}$ are $(-1)^j\Delta_{xy}^j f/(2j+1)!$, by rotation invariance and the uniform law of one coordinate on $[-1,1]$. This proves (2) and its Cauchy data directly.

Use local coordinates $(a,\rho-1,z)$ near the annual circle. If $H$ vanishes to transverse order at least $m$, then $F$ is divisible by $(\rho^2-1)^m$ and $G$ by $(\rho^2-1)^{m-1}$. Indeed a planar polynomial of degree $N$ has the Fourier decomposition
$$
 \sum_{k=-N}^N e^{ika}\rho^{|k|} f_k(\rho^2-1),\qquad
 \deg f_k\le\left\lfloor(N-|k|)/2\right\rfloor ,
$$
by expansion in $x\pm i y$. Since $N\le2m-1$ for $F$ and $N\le2m-2$ for $G$, this leaves only multiples of
$$
 H_0=\mathcal O[(\rho^2-1)^{m-1}].
$$
Its leading transverse term is $2^{m-1}\operatorname{Im}(\rho-1+i z)^m/m$. To see this, the lowest transverse term is harmonic in the normal plane by the cylindrical Laplacian, with the stated trace and derivative. Equivalently, expand (2).

### Exact reference norm

Let $D_m=\int_0^1(2-t^2)^{m-1}\,dt$. At the north pole $H_0=(-1)^{m-1}D_m$. This gives its full ball norm. Indeed each $\mathcal O(\rho^{2k})$ is a rotationally symmetric harmonic homogeneous polynomial of degree $2k+1$. Its pole value is $(-1)^k\int_0^1(1-t^2)^k dt$. The normalized polynomial is the angular average of $(z+i x\cos\phi+i y\sin\phi)^{2k+1}$, by uniqueness of the axial harmonic with prescribed pole value. This uniqueness follows by applying the Laplacian to successive powers of $\rho^2$ in a homogeneous polynomial. Each integrand has modulus at most one on the ball. In the binomial expansion all signed pole values agree in sign, proving the assertion.

\newpage

## 4. A uniform lower bound and its limitation

For the full degree range we prove
$$
 \max_{|p|\le1}|H(p)|\le A^m\epsilon^{-m}\max_{a,b}|H(P_\epsilon(a,b))| \tag{3}
$$
for an absolute $A$. In this section $A$ may be increased by a fixed factor at each estimate. Denote the surface maximum by $M$.

For $|a|\le\pi/6$, a Euclidean ball of radius $\epsilon/100$ about $(\cos a,\sin a,0)$ lies in (1). Indeed the changes in $X,Y,Z$ are each below $\epsilon/25$, the positive center $\sqrt{1-Y^2}$ changes by at most $2|\Delta Y|$, and the opposite center is more than $\epsilon$ away. Thus $|H|\le M$ throughout these balls.

Along the arc, each coefficient
$$
 h_{jk}(a)=[t^j z^k]H((1+t)\cos a,(1+t)\sin a,z)
$$
has modulus at most $A^m M\epsilon^{-j-k}$. To verify this use the square $|t|,|z|\le\epsilon/200$ in the ball. After scaling it to $[-1,1]^2$ the tensor Chebyshev coefficients are bounded by $4M$ by cosine orthogonality. The absolute sum of the monomial coefficients of $T_l$ is at most $3^l$ by its recurrence. Summation and rescaling give the estimate.

The same bound with enlarged $A$ holds on the entire circle. Each $h_{jk}$ is trigonometric of degree at most $N=2m-1$. After multiplication by $e^{iNa}$ interpolate the ordinary polynomial in $e^{ia}$ on $2N+1$ equispaced angles of the arc, endpoints included. Chord distances are at least the index difference divided by $3N$. The sum of Lagrange basis moduli on the unit circle is at most
$$
 (6N)^{2N}\sum_{l=0}^{2N}\frac1{l!(2N-l)!}
 =\frac{(12N)^{2N}}{(2N)!}\le(6e)^{2N}.
$$

For $F,G$ it now suffices to retain $k=0,1$ and $0\le j\le m-1$. Their bounds cost at most $A^m M\epsilon^{-m}$. In each angular Fourier mode of Section 3 substitute $t=\sqrt{1+w}-1$ in this truncated radial Taylor series and multiply by $(1+w)^{-|k'|/2}$ for angular index $k'$. This recovers all coefficients of $f_{k'}$ through its full degree, since discarded terms start at $w^m$. On $|w|=1/2$ one has $|t|\le1/2$ and the multiplier is at most $2^{N/2}$. Cauchy's estimate costs only another exponential factor. Expanding $(x\pm i y)^{|k'|} f_{k'}(x^2+y^2-1)$ therefore bounds the monomial coefficient sums of $F,G$ by $A^m M\epsilon^{-m}$. Equation (2) now gives (3), since its complex arguments on the ball have coordinates bounded by two and one differentiation costs at most a degree factor.

\newpage

## 5. The unavoidable highest daily frequency at fixed order

Take $m$ fixed. The polynomial $H_0/D_m$ already gives $M=O_m(\epsilon^m)$, by its order of vanishing. Along any sequence $\epsilon\downarrow0$, take minimizing polynomials of unit ball norm and pass to a coefficientwise convergent subsequence by finite dimensionality. The coefficient bounds in Section 4 force every $h_{jk}$ with $j+k<m$ to vanish in the limit. By Section 3 the limit is $\pm H_0/D_m$.

For a daily displacement at annual phase $a$, put
$$
 W=\cos a\cos b+(c\sin a+i s)\sin b=A e^{ib}+B e^{-ib},
$$
$$
 A=(\cos a+s-i c\sin a)/2,\qquad B=(\cos a-s+i c\sin a)/2 .
$$
Then $\rho-1+i z=\epsilon W+O(\epsilon^2)$ on the surface. At bounded polynomial coefficients, the terms of order $j$ in $\epsilon$ on this surface have daily frequencies of magnitude at most $j$, because the Cartesian displacement is linear in the daily sine and cosine. In particular, after division by $\epsilon^m$, the frequencies above $m$ tend uniformly to zero. The frequency $m$ comes to leading order only from the limiting polynomial. Dependence of the minimizing coefficients on $\epsilon$ cannot change it.

For a real trigonometric polynomial of degree at most $m$, the uniform norm is at least the amplitude of its top harmonic. Take the alternating mean at its $2m$ equally spaced extrema, which kills the lower harmonics. Applied at fixed $a$ and using Section 3, this gives
$$
 \liminf_{\epsilon\downarrow0} \frac{S_m(\epsilon)}{\epsilon^m}
 \ge\frac{2^{m-1}}{m D_m}\max_a |A^m-\overline B^{\,m}|.
$$
Writing $Z=\cos a-i c\sin a$ shows this difference is $2^{-m}[(Z+s)^m-(Z-s)^m]$. The coefficients of the polynomial in $Z$ are nonnegative, $|Z|\le1$, and $Z=1$ occurs. Thus the bound is $C_m$ of Section 1.

### Why the limiting polynomial alone is insufficient

The pointwise lower bound concerns the top daily harmonic only. The leading pattern $\operatorname{Im}W^m$ generally contains lower frequencies as well. The freedom to vary the polynomial with $\epsilon$ removes these other terms. The next construction achieves that removal while retaining total degree at most $2m-1$.

\newpage

## 6. Constructing a matching trial polynomial

For two numbers with sum $w$ and product $L$, the sum of their $m$th powers is the polynomial
$$
 R_0=2,\qquad R_1=w,\qquad R_j=wR_{j-1}-L R_{j-2}.
$$
Set
$$
 L(y)=\tfrac14(c+i s y)^2,\qquad B_m=2^{m-1}/m,\qquad
 P(w,y)=R_m(w,\epsilon^2 L(y)).
$$
With $u=(x^2+y^2-1)/2$ choose the two planar data
$$
 F_\epsilon=B_m\operatorname{Im} P(u,y),\qquad
 G_\epsilon=B_m\operatorname{Re}(\partial_w P)(u,y),
$$
and extend by (2) to $H_\epsilon$. The leading monomial $w^m$ contributes zero to $F_\epsilon$ and gives $(\rho^2-1)^{m-1}$ in $G_\epsilon$. In other terms $w^j$ with $j\le m-2$, the coefficient is $\epsilon^{m-j}$ times a polynomial in $y$ of degree at most $m-j$. Thus $F_\epsilon$ has degree at most $2m-2$ and $G_\epsilon$ at most $2m-2$. The extension has degree at most $2m-1$ and tends to $H_0$ at fixed $m$.

The term corresponding to $\epsilon^{m-j}w^j$ has leading transverse order $j$ after removing the $\epsilon$ factor. Its homogeneous transverse term is the imaginary part of the same coefficient at $y=\sin a$ times $(\rho-1+i z)^j$, with the common real multiplier $B_m$. This follows by (2), or by matching the planar value and $z$ derivative in the normal plane. Derivatives of the coefficient enter only higher orders. The assertion includes $j=0$, for which there is no derivative contribution. Hence uniformly in both phases
$$
 H_\epsilon(P_\epsilon)=
 B_m\epsilon^m\operatorname{Im} R_m(W,L(\sin a))+O_m(\epsilon^{m+1}).
$$
The identity $L(\sin a)=AB$ gives
$$
 R_m(W,L(\sin a))=A^m e^{imb}+B^m e^{-imb}.
$$
The surface maximum of this leading imaginary part is exactly the maximum in Section 5. Normalization proves the fixed-order equivalent.

Finally $D_m=2^{m-1}\int_0^1(1-t^2/2)^{m-1}\,dt\sim2^{m-1}\sqrt{\pi/(2m)}$ by Gaussian scaling and dominated convergence. This proves the stated large-$m$ equivalent for $C_m$. The remainder just used has no joint uniform guarantee.

\newpage

## 7. An upper bound uniform in both parameters

This construction uses different polynomials from Section 6. Let
$$
 \mathcal K=\{w\in\mathbb C: |w|\le1,\ |\operatorname{Im} w|\le2/5\}.
$$
For $(x,y,z)=P_\epsilon(a,b)$ let $\tilde x=x+i z\xi,\ \tilde y=y+i z\eta$ in the spherical average (2). Then
$$
 \frac{\tilde x^2+\tilde y^2-1}{2\epsilon}
 =\cos a\cos b+\big(c\sin a+i s(\xi\cos a+\eta\sin a)\big)\sin b+O(\epsilon).
$$
The main term belongs to $\mathcal K$. Its real part has square at most $\cos^2 b+c^2\sin^2 b$ and the imaginary part has modulus at most $s|\sin b|$. This argument permits both signs of the imaginary shift.

Use the real monic polynomial
$$
 p(w)=w^8-1.938w^6+1.605w^4-0.534w^2+0.0293
$$
with exact decimal coefficients. Section 8 verifies $\max_{\mathcal K}|p|<1/6$. Put $m-1=8k+j$, $0\le j<8$, and use
$$
 G=(2\epsilon)^{m-1}p(u/\epsilon)^k (u/\epsilon)^j,
 \qquad H=\mathcal O G,\qquad u=(x^2+y^2-1)/2.
$$
The degree of $H$ is at most $2m-1$. From (2) the surface norm is bounded by
$$
 s\epsilon (2\epsilon)^{m-1}(1/6+C\epsilon)^k(1+C\epsilon)^j .
$$

At the north pole the shifted $u$ equals $-(2-\tau^2)/2$. Here $|u|\ge1/2$, so $p(u/\epsilon)/(u/\epsilon)^8\ge1-C\epsilon^2>0$ for all sufficiently small $\epsilon$, with an absolute constant. All terms of the average have the same sign and therefore
$$
 \max_{|x|\le1}|H(x)|\ge D_m(1-C\epsilon^2)^k.
$$
Divide the bounds and take $m$th roots. Since $D_m^{1/m}\to2$ and $k/m\to1/8$, the joint upper limit is at most $6^{-1/8}$. It is at least $7/10$ by choosing one sufficiently small $\epsilon_m<1/m$ at each fixed $m$ in the equivalent of Section 6. The same diagonal gives a joint lower limit at most $7/10$. Together with (3), before the improvement in Section 9, this gives
$$
 0<\liminf\frac{S_m(\epsilon)^{1/m}}{\epsilon}
 \ \le\ \frac7{10}\ \le\
 \limsup\frac{S_m(\epsilon)^{1/m}}{\epsilon}
 \ \le\ 6^{-1/8}<\frac45 ,
$$
where both limits refer to $m\to\infty,\ \epsilon\downarrow0$.

\newpage

## 8. A rational certificate and further checks

### Bounding the monic polynomial

By the maximum modulus principle it suffices to treat the arcs and chords. Write $p(w)=\sum_{j=0}^4 a_j w^{2j}$. On a circular arc with $w=e^{i\theta}$ the squared modulus is
$$
 \sum_{j,l} a_j a_l T_{|j-l|}(t),\qquad t=\cos2\theta\in[17/25,1].
$$
For a horizontal chord put $w=x+2i/5,\ t=x^2\in[0,21/25]$ and expand $p(w)=R(t)+i x I(t)$. Use $R^2+t I^2$. Conjugation covers the opposite chord.

For each of these two polynomials $q$ of degree $d$, divide its interval into four equal parts $[u,v]$. With $b_j=[z^j]q(u+(v-u)z)$ compute
$$
 B_i=\sum_{j=0}^i b_j\binom{i}{j}/\binom{d}{j},\qquad 0\le i\le d .
$$
These are coefficients in the basis $\binom di z^i(1-z)^{d-i}$ by the binomial theorem. This basis is nonnegative and sums to one on $[0,1]$. The maximum coefficient over all pieces of each boundary type is
$$
 \frac{8531221893}{312500000000}<\frac1{36}.
$$
The file **clip_bound.py** reproduces these computations with rational arithmetic. The last comparison $6^{-1/8}<4/5$ is equivalent to $1/6<(4/5)^8$.

### Testing the fixed-order construction

For $m=1,\ldots,6$, **exact.py** uses the Laplacian recurrence from Section 3 and checks the degree, harmonicity, pole normalization at $\epsilon=0$, and leading restriction as polynomial identities. The restrictions are reduced using the two circle relations and $(\sqrt{21})^2=21$. At $\epsilon=2^{-24}$ the same examples satisfy
$$
 \frac{\|H_\epsilon\|_{\rm surface}}{\|H_\epsilon\|_{\rm ball}}
 < 1.001\, C_m\epsilon^m .
$$
Indeed the code bounds the remainder in the numerator and the pole correction in the denominator by absolute coefficient sums, using the bound 5 for $\sqrt{21}$. These are feasible upper bounds on six finite instances.

The script **constants.py** compares the integral defining $D_m$ with two rational sums through selected orders up to 400. The fixed-degree proofs rely on neither these samples nor a numerical optimization. Our open question concerns simultaneous growth of the order and weakening of the daily motion.
\newpage

## 9. The sharp joint lower limit

We now prove
$$
 \liminf_{m\to\infty,\ \epsilon\downarrow0}
 S_m(\epsilon)^{1/m}/\epsilon=7/10. \tag{4}
$$
The diagonal in Section 7 proves one direction. For the other, work along any such sequence and take any real harmonic $H$ of degree at most $2m-1$ with surface norm one. We will show $\limsup \epsilon\|H\|_{\rm ball}^{1/m}\le10/7$. All estimates below apply to varying $H$.

### Local geometry

Fix $0<d<1/4$. Write $E$ for the filled ellipse with axes along the real and imaginary directions and semiaxes $1,s$. At annual angle $a$ use the orthonormal radial, tangential and vertical vectors $e_r,e_t,e_z$. Define
$$
 U(X,Z,Y)=H(e_r+\epsilon X e_r+\epsilon Z e_z+\epsilon Y e_t).
$$
For some $h>0$, all $|a|\le h$ and sufficiently small $\epsilon$,
$$
 |U|\le1\quad\text{if}\quad X+iZ\in(1-d)E,\qquad
 |Y|\le L=h/\sqrt\epsilon. \tag{5}
$$
Indeed in the coordinates of (1), the second coordinate is
$y'=\sin a+\epsilon(X\sin a+Y\cos a-cZ/s)$. Subtract $\sqrt{1-(y')^2}$ from the first coordinate and divide by $\epsilon$. Taylor expansion gives
$$
 X/\cos a-(c/s)Z\tan a+O(\epsilon(1+Y^2)).
$$
The third scaled coordinate is $Z/s$. The squared sum is strictly below one for $h$ small, and the point is outside the opposite circle. Apply the maximum principle in (1).

The increasingly long cylinder in (5) allows us to remove the effect of the third variable at subexponential cost. We give details because using only a real interval inside the ellipse would lose the sharp factor.

\newpage

### Extracting the planar harmonic part

Write $w=X+iZ,\ v=X-iZ$, regarded as independent in polynomial identities. Put
$$
 V(w,v,Y)=U(w,0,Y)+U(0,v,Y)-U(0,0,Y)
$$
where $U$ on the right is expressed in these variables. Write $D=\partial_w\partial_v=-\partial_Y^2/4$ on harmonic polynomials. The following sums terminate:
$$
 V=U+\sum_{j\ge1}\frac{(-wv)^j}{j!(j-1)!}
 \int_0^1 [t(1-t)]^{j-1}(D^j U)(tw,tv,Y)\,dt ,
 \tag{6}
$$
$$
 U=V+\sum_{j\ge1}\frac{(-wv/4)^j}{j!(j-1)!}
 \int_0^1 (1-t)^{j-1}(\partial_Y^{2j} V)(tw,tv,Y)\,dt .
 \tag{7}
$$
In (6) a mixed monomial $w^p v^q$ is multiplied by
$$
 \sum_{j=0}^{\min(p,q)}(-1)^j
 \frac{\binom pj\binom qj}{\binom{p+q-1}j}=0 .
$$
This is inclusion-exclusion for the probability of a uniform $p$-subset of $p+q-1$ objects missing a given $q$-subset. Pure monomials are unchanged. For (7), the coefficient of $w^{p+j}v^j$ from $w^p$ has multiplier $(-1/4)^j p!/(j!(p+j)!)$ on the $2j$th derivative in $Y$, exactly the recursion from $4U_{wv}=-U_{YY}$. The other direction follows by interchange, counting the constant only once.

If a degree at most $2m$ polynomial is bounded by $B$ for real $|Y|\le L$, its modulus at distance at most $\sqrt L$ from $[-L/2,L/2]$ is at most $B\exp(o(m))$. Indeed expand in $T_k(Y/L)$ with coefficients bounded by $2B$. The imaginary part of $\arccos(Y/L)$ is $O(L^{-1/2})$ there. Cauchy's estimate for the $2j$th derivative costs at most $(2j)!L^{-j}$ in addition. The same holds with $L/2$ in place of $L$.

\newpage

### Growth outside the ellipse

On the real slice $v=\bar w$, $w\in(1-d)E$, (5) and (6) bound $V$ by $\exp(o(m))$ for $|Y|\le L/2$. Indeed the derivative bound applies along every radial segment, and $(2j)!/(4^j j!(j-1)!)\le j$ gives a summable majorant $jL^{-j}$ for the extra terms.

For each such real $Y$ write $V=P(w)+\overline P(v)$ with conjugation of coefficients and a real half-constant in $P$. On $(1-2d)E$ we have $|P|\le\exp(o(m))$. To see this, integrate $V$ against the first circular harmonic on a small circle of fixed radius inside $(1-d)E$ about each point of $(1-2d)E$. This bounds $P'$ there. Integrate from zero and use the bound at the center.

We can truncate $P$ at degree $m+o(m)$ with negligible error on any fixed disk. Indeed (3) and the tensor Chebyshev argument on a fixed cube in the unit ball bound the Cartesian coefficient sum of $H$ by $C^m\epsilon^{-m}$. Translation to $e_r+\epsilon Y e_t$ and rotation cost at most another fixed exponential. Hence
$$
 |[w^p]P|\le C_1^m\epsilon^{p-m}.
$$
Terms above $m+\lceil m/\sqrt{\log(1/\epsilon)}\rceil$ have sum with $m$th root tending to zero even on a fixed larger disk.

Put $A=(1-2d)(1+s)/2$, $B=(1-2d)(1-s)/2$. On substituting $w=A\zeta+B/\zeta$ in the truncated polynomial, each Laurent coefficient is at most $\exp(o(m))$ by the boundary estimate on $|\zeta|=1$. For $|w|\le R$, $R>2$, the two roots have modulus at most $(R+B)/A$ (use the equation for any root of modulus at least one) and the larger modulus is at least $\sqrt{B/A}$. Since the negative Laurent coefficients are $(B/A)^j$ times the corresponding positive ones, we have
$$
 |V(w,v,Y)|\le [(R+B)/A]^m\exp(o(m))
 \quad (|w|,|v|\le R,\ |Y|\le L/2,\ Y\text{ real}).
$$
Formula (7) and the derivative estimate with $L/2$ give this bound also for $U$ at $Y=0$, since $\sum_{j\ge1}j(2R^2/L)^j$ stays bounded.

\newpage

### From the short arc to the full circle

For $b=0,1$ define $h_{ib}$ as in Section 4. Cauchy's estimate on $|X|\le R-1, |Z|\le1$ now gives for every $i=m+o(m)$
$$
 \limsup\left(\max_{|a|\le h}
 |\epsilon^{i+b}h_{ib}(a)|\right)^{1/m}
 \le\frac{R+B}{(R-1)A}.
$$
To pass to the full circle, use the planar Fourier decomposition of $F,G$. Write the term of frequency $k$ as
$$
 e^{ika}\rho^{|k|}\sum_l d_{klb}u^l,\qquad
 u=(\rho^2-1)/2,\qquad 2l+|k|\le2m-1-b.
$$
In particular $l+b\le m$. Section 4 gives
$|d_{klb}|\le C^m\epsilon^{-l-b}$: substitute $t=\sqrt{1+2u}-1$ into the radial series through degree $l$, multiply by $(1+2u)^{-|k|/2}$ and use Cauchy's estimate on $|u|=1/4$.

Returning to $t=\rho-1$, the contribution of this term to $\epsilon^{i+b}h_{ib}$ is thus bounded by $C_2^m\epsilon^{i-l}$ per summand, with $l\le i$. Discard frequencies
$$
 |k|> 4|m-i|+4m/\sqrt{\log(1/\epsilon)}+4 .
$$
Their sum has $m$th root tending to zero since $i-l\ge 2m/\sqrt{\log(1/\epsilon)}$ there. The retained polynomial has degree $o(m)$ in the angular variable. The interpolation argument of Section 4 on the fixed arc $[-h,h]$ costs only $\exp(o(m))$. This gives the same bound on the entire circle. Taking $R$ arbitrarily large and then $d$ arbitrarily small proves
$$
 \limsup \left(\max_a|\epsilon^{i+b}h_{ib}(a)|\right)^{1/m}
 \le 10/7\qquad(i=m+o(m)). \tag{8}
$$
The arc may shrink with $d$ because the sequence limit is taken first.

\newpage

### Recovering the reference norm

We claim for every sequence of admissible indices that
$$
 \limsup (\epsilon^m |d_{klb}|)^{1/m}\le 10/7. \tag{9}
$$
Indeed the radial substitution above expresses this scaled coefficient as a sum over $0\le i\le l$ of the $k$th Fourier coefficient of $\epsilon^{i+b}h_{ib}$ times
$$
 \epsilon^{m-i-b}\,[u^{l-i}]
 \left(\frac{2}{1+\sqrt{1+2u}}\right)^i(1+2u)^{-|k|/2}.
$$
Take a largest term and pass to subsequences on which $i/m$ converges. If its limit is less than one, Section 4 and the coefficient bound on $|u|=1/4$ give a vanishing $m$th root. Otherwise $i=m+o(m)$, $l-i=o(m)$ and $|k|=o(m)$. Taking a fixed small radius $r$ gives a coefficient bound $r^{-(l-i)}\exp(O(rm))$ with an absolute implicit constant. Use (8), $\epsilon^{m-i-b}\le1$ and then $r\downarrow0$ to get (9).

On the unit ball, the shifted arguments $\tilde x=x+i z\xi,\tilde y=y+i z\eta$ in (2) obey
$$
 |\tilde x|^2+|\tilde y|^2\le1,\qquad
 |(\tilde x^2+\tilde y^2-1)/2|\le1.
$$
Thus extending $(x\pm i y)^{|k|}u^l$ by either operator in (2) costs at most $C(m+1)2^{|k|/2}$ in ball norm by direct differentiation. For $l/m\to1$ this is subexponential. For $l/m$ bounded away from one the rough bound $C^m\epsilon^{-l-b}$ absorbs this cost after multiplication by $\epsilon^m$, with vanishing $m$th root. Taking a largest term among polynomially many, and subsequences as above, proves the claimed ball estimate and hence (4).

The calculation **trace.py** checks both polynomial identities with exact arithmetic. The unresolved direction is a matching joint upper bound or a sequence forcing a larger value.
