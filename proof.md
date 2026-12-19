# When should a localization pupil break scan symmetry?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Results for review, 19 December 2026 UTC.

## 1. A photon-counting question

One beam shape is used at seven locations, the center and the vertices of a regular hexagon. The molecule is near the center. If every exposure is made by translating the same dark-centered beam, how far can we increase the scan radius before insisting on sixfold phase symmetry of the pupil costs information?

In a scalar monochromatic model, use the unit disk $D$ in transverse frequency space with probability measure $d\lambda=dk/\pi$. Thus a clear pupil has central intensity one. Use the numerical-aperture cutoff as unit of frequency; displacement times physical cutoff gives dimensionless distance. For a measurable phase-only pupil $P$ set
$$
        |P|=1\text{ a.e.},\qquad
        g(x)=\int_D P(k)e^{ik\cdot x}\,d\lambda(k),\qquad
        g(0)=0,\qquad h=|g|^2 .
$$
The same pupil is used throughout the scan. Let $u_j=(\cos(j\pi/3),\sin(j\pi/3))$, $0\le j<6$. The seven offsets are $r_j=a u_j$ and $r_6=0$, $a>0$.

For displacement $x$, the unnormalized rates and per-photon probabilities are
$$
     m_j(x)=b+h(x+r_j),\quad b=1/4,\qquad
     S(x)=\sum_{j=0}^6 m_j(x),\qquad p_j(x)=m_j(x)/S(x).
$$
For instance take independent Poisson counts with a common scale and condition on their total. The background is known, equal for all seven exposures and fixed in the stated intensity units. The information matrix for one photon is
$$
                 I(P,a)=\left.\sum_{j=0}^6
                      \frac{\nabla p_j\nabla p_j^t}{p_j}\right|_{x=0}.
$$
The score is $J(P,a)=\lambda_{\min}(I(P,a))$. It measures local information in the hardest direction. We do not claim a bound on biased estimators or off-center performance.

\newpage

# 2. The first strict loss

Let $R$ denote rotation through $\pi/3$, $\omega=e^{i\pi/3}$, and define sector $m$ by
$$
                     P(Rk)=\omega^m P(k)\quad\text{a.e.}
$$
Use the union of all six sectors $m=0,\ldots,5$. This is symmetry up to a constant phase under one scan step. It implies sixfold intensity symmetry, but we do not require the converse. Let
$$
 \begin{aligned}
 A(a)&=\sup_P J(P,a),\\
 B(a)&=\sup_{P\text{ in a sector}}J(P,a),\\
 a_*&=\inf\{a>0:A(a)>B(a)\}.
 \end{aligned}
$$
All suprema use the dark-center condition. **Open problem:** determine $a_*$, with a rigorous interval of width at most $0.01$ accepted. This is a first loss, not an assertion of monotonicity.

**Our partial results for review:**

- $0.002\le a_*<1.6$. On $0<a\le0.002$ every maximizer is in sector 1 or 5. At two finite radii we certify
$$
 \begin{array}{c|cc}
             a&B(a)\text{ below}& A(a)\text{ above}\\ \hline
             1.6&0.0511&0.05232\\
             1.9&0.0264&0.04368
 \end{array}
$$
- With $w=e^{i\theta}$ in polar pupil coordinates $k=r(\cos\theta,\sin\theta)$, the ideal vortex $P=w$ is not exactly optimal even at sufficiently small positive radius. In the normalization $\mathcal J(P,a)=567 J(P,a)/(192 a^2)$, we get
$$
      \sup_P\mathcal J(P,a)-\mathcal J(w,a)
                  =\frac{3}{4505600}\,a^8+O(a^{10}).
$$
The correction attaining this leading term respects sixfold symmetry. A gain over a pure vortex alone would therefore be an inadequate test of the threshold.

These results concern a specific alternative to a field-of-view averaged precision objective. The distinction from [1] is discussed in §16.

\newpage

# 3. Attainment and the center-gradient proxy

For each fixed radius we may relax $|P|=1$ to $|P|\le1$ without changing either optimum, and both are attained. Indeed only finitely many complex linear moments are needed: the field at zero, and values and first derivatives on the scan. The relaxed feasible set is weak-star compact in $L^\infty$ and the objective is continuous there. Fixing these moments at their optimal values leaves a nonempty compact convex set. Take an extreme point by the Krein–Milman theorem. If there is a positive-measure set with uniform slack from modulus one, partition it into more pieces than the number of real moment constraints. Some nonzero real combination of their indicators annihilates these constraints, contradicting extremality after a sufficiently small plus/minus perturbation. For a sector, do the same on one wedge and extend with the phase rule. This argument works also for any given relaxed moment vector.

The two optimal scores are continuous for $a>0$: bounded pupil frequencies give uniform Lipschitz estimates in $a$ for all moments on compact intervals, and $b>0$ bounds the denominators away from zero. A strict gap at $1.6$ gives a gap immediately to the left as well.

For comparison, consider just the squared directional field gradient averaged over unit directions at zero, the proxy in [1, supplement (39)] up to normalization. Define the probability measure $d\mu=(3/2)r\,d\lambda$, and
$$
 \alpha=\int \bar w P\,d\mu,\qquad \gamma=\int wP\,d\mu,\qquad
 z=3\int kP\,d\lambda=(\alpha+\gamma,i(\alpha-\gamma))^t .
$$
The average is $\|z\|^2/18=(|\alpha|^2+|\gamma|^2)/9\le 1/9$, by orthonormality of $w,\bar w$ in $L^2(\mu)$. Equality requires $P=\alpha w+\gamma\bar w$ with unit modulus almost everywhere, hence $\alpha\bar\gamma=0$. Thus the only maximizing pupils are the two vortex signs up to phase. Both are dark at zero. This proves the isotropic proxy statement directly. It does not settle the translated Fisher problem.

\newpage

# 4. Normalization at a small scan radius

For the six outer exposures define
$$
 X_j=\frac{-3i}{a}\int P(k)(e^{ia k\cdot u_j}-1)\,d\lambda,\qquad
 Y_j=3\int k P(k)e^{ia k\cdot u_j}\,d\lambda,\qquad
 v_j=\operatorname{Re}(\bar X_j Y_j).
$$
The subtraction uses darkness. Then $g(a u_j)=ia X_j/3$ and $\nabla h(a u_j)=2a v_j/9$. The center is dark with zero intensity gradient. At the center, the normalized-count expression is
$$
       I=\frac1S\sum_j\frac{\nabla m_j \nabla m_j^t}{m_j}
                   -\frac{\nabla S\nabla S^t}{S^2}.              \tag{1}
$$
The last term cannot generally be omitted. Define $s=a^2/(9b)$, $U=7+s\sum |X_j|^2$ and
$$
 T_a=\frac{567}{192a^2}I
  =\frac73\left[\frac1U\sum_{j=0}^5
             \frac{v_j v_j^t}{1+s |X_j|^2}-
                 \frac{(\sum v_j)(\sum v_j)^t}{U^2}\right].
 \tag{2}
$$
Use $f_a=\tfrac12\operatorname{tr}T_a$ and $D_a=\|T_a-f_a I_2\|_{\rm op}$. The normalized score is exactly $f_a-D_a$. Rotation of the pupil by one scan step conjugates the matrix by the corresponding orthogonal transformation, since the scan is permuted. A global phase does nothing. Thus $f_a$ is invariant and a sector pupil has $D_a=0$.

At $a=0$ take the removable limit $X_j=z^t u_j$, $Y_j=z$. Thus $v_j=C u_j$ with $C=\operatorname{Re}(\bar z z^t)$, and $\sum u_j u_j^t=3I_2$ gives $T_0=C^2$. Its eigenvalues are $(|\alpha|\pm|\gamma|)^4$. In particular
$$
 f_0=|\alpha|^4+6|\alpha|^2|\gamma|^2+|\gamma|^4,\qquad
 D_0=4|\alpha\gamma|(|\alpha|^2+|\gamma|^2).
$$

\newpage

# 5. A uniform remainder and its derivatives

For real $|a|\le0.1$ let $E_a(P)=T_a(P)-T_0(P)$. Use $\|P\|_1=\int |P|\,d\mu$. The formulas with the subtraction in §4 extend the matrix function even to nondark trial directions. For $\|P\|_1\le1$ the following bounds hold, with $e_a=17000a^2$:
$$
 \|E_a(P)\|\le e_a,\qquad
 \|\partial_H E_a(P)\|\le4 e_a\|H\|_1,\qquad
 \tfrac12\|\partial_H^2 E_a(P)\|\le16 e_a\|H\|_1^2.              \tag{3}
$$
These directional derivatives use real increments. Norms on matrices are Euclidean operator norms. The same estimates hold for half-traces.

Indeed for $\|H\|_1=1$ continue (2) for $P+\zeta H$ to complex $a,\zeta$ in $|a|\le1/5$, $|\zeta|\le1/4$. For a conjugated factor use the conjugate of its formula evaluated at $\bar a,\bar\zeta$. Real parts are continued by half-sums. All $X,Y$ factors including reflected ones have norm at most
$$
                  2 e^{1/5}(1+1/4)<3.06
$$
using $|e^v-1|\le |v| e^{|v|}$. Let $B=3.06$, $l=1-B^2/(25\cdot9b)>0$. The denominators $1+s|X_j|^2$ have modulus at least $l$, and $|U|\ge 1+6l$. Thus
$$
       \|T_a\|\le \frac73\left(\frac{6B^4}{(1+6l)l}
                           +\frac{36B^4}{(1+6l)^2}\right)<500 .
$$
The extension is even in $a$: opposite samples are exchanged and their $v_j$ change signs. Cauchy's estimate in $a$ and the geometric series therefore give the remainder bound $500a^2/(0.2^2-0.1^2)<17000a^2$ for $a\ne0$. Applying Cauchy's estimate in $\zeta$ proves (3), rescaling $H$ as needed.

\newpage

# 6. Rotational projection beats symmetry breaking near zero

Take $0<a\le1/500$ so $e_a\le0.068$. For a maximizer $P$, reflect across the horizontal axis if needed to have $|\alpha|\ge|\gamma|$, and fix the phase to make $\alpha\ge0$. Reflection preserves the score by permutation of exposures. Comparing to $w$ and using (3) yields
$$
       (\alpha-|\gamma|)^4\ge1-2e_a>0.96^4 .
$$
Thus $\alpha>0.96$, $|\gamma|<0.04$. Project $P$ into sector 1:
$$
       Q(k)=\frac16\sum_{j=0}^5\omega^{-j}P(R^j k),\qquad
       H=P-Q,\qquad v=\|H\|_{L^2(\mu)}^2 .
$$
This is an orthogonal projection; $|Q|\le1$ and $Q$ has moments $\alpha,0$. Since $|P|=1$, $v=\int(1-|Q|^2)\,d\mu$. The scalar remainder $f_a-f_0$ has zero derivative at $Q$ in direction $H$ by averaging the six image directions (the function is invariant, the point fixed and the directions average to zero). On the segment from $Q$ to $P$, (3) and $\|H\|_1\le\sqrt v$ give
$$
 f_a(P)-f_a(Q)\le7|\gamma|^2+16e_a v,\qquad
 D_a(P)\ge 3|\gamma|-4 e_a\sqrt v .
$$
For the second inequality use $D_0(P)\ge 4\alpha^3|\gamma|$, the scalar matrix $E_a(Q)$ and the norm-one bound on removing the trace part of a real symmetric two-by-two matrix. Since $D_a\ge0$,
$$
  7|\gamma|^2-D_a(P)\le7(4e_a/3)^2 v .
$$
Indeed beyond $|\gamma|=4e_a\sqrt v/3$ the quadratic minus the linear bound is decreasing throughout the allowed range.

Set $\Delta=\int(1-|Q|)\,d\mu\ge v/2$. The relaxed sector pupil $Q'=Q+(1-|Q|)w$ is dark, has modulus at most one and increases $\alpha$ by $\Delta$. By (3) its half-trace gain is at least $(4\cdot0.96^3-4e_a)\Delta$. Its score therefore exceeds that of $P$ by at least
$$
     \left[2\cdot0.96^3-2e_a-16e_a-7(4e_a/3)^2\right]v>0
$$
if $v>0$, contradicting §3. The code even subtracts $4e_a$ instead of $2e_a$ in this margin. Hence $P=Q$ almost everywhere, proving the small-radius assertion.

\newpage

# 7. The derivative at the pure vortex

All asymptotics below concern $a\downarrow0$. By §6 work in sector 1, reflecting sector 5 if needed. For a real function $H$ invariant under rotation by $\pi/3$ consider the direction $i w H$ at $w$. Write
$$
                  \chi(r,\theta)=r^4\sin(6\theta).
$$
We claim
$$
        \partial_{iwH} f_a(w)
                  =-\frac{a^4}{160}\int \chi H\,d\mu
                         +O(a^6\|H\|_1).                       \tag{4}
$$
Indeed at the sample along the positive horizontal axis write $X=X_0$, $Y=Y_0$. Sector covariance gives $\sum v_j=0$ and $\sum v_jv_j^t=3|v_0|^2 I_2$. Thus
$$
       f_a=\frac{7|\operatorname{Re}(\bar X Y)|^2}
                   {(1+s|X|^2)(7+6s|X|^2)} .
$$
At $w$, $X$ and $Y_x$ are real and $1+O(a^2)$, while $Y_y$ is imaginary by reflection and parity. The derivative of $f_a$ in the stated direction is therefore
$$
       (2+O(a^2))\operatorname{Re}\delta X+
       (2+O(a^2))\operatorname{Re}\delta Y_x .
$$
In $X$, the series term of degree $n-1$ in $a$ involves $w H\cos^n\theta$. Even $n$ vanish by half-turn. For odd $n=1,3$, projection of $w\cos^n\theta$ to multiples of six retains only a real constant, so the variation is purely imaginary. For $n=5$, the surviving terms are a real constant and $e^{6i\theta}/32$. Hence
$$
       \operatorname{Re}\delta X
       =-\frac{a^4}{40\cdot32}\int r^5 H\sin(6\theta)\,d\lambda
              +O(a^6\|H\|_1)
       =-\frac{a^4}{1920}\int\chi H\,d\mu+O(a^6\|H\|_1).
$$
Since $Y_x=\partial_a(a X)$ along this ray, the leading variation is multiplied by five for $Y_x$. The series tails are uniform by bounded frequencies. This proves (4).

\newpage

# 8. The first improvement is of order eight

Take a maximizing pupil in sector 1 in the gauge of §6. Write
$$
       P=w(1-R_0+iH),\qquad d=\|P-w\|_{L^2(\mu)}.
$$
Here $R_0,H$ are real and rotation-invariant under one scan step. We have $R_0\ge0$, $\int R_0\,d\mu=d^2/2$, $\int H\,d\mu=0$, $\alpha=1-d^2/2$ and $\|H\|_2^2\le d^2$ in this measure. By comparison with $w$ in §6, $d\to0$.

In $f_a-f_0$ use Taylor expansion from $w$ and (3). The radial direction $-wR_0$ costs $O(a^2 d^2)$, as does the nonlinear remainder. The imaginary direction has zero derivative for $f_0$. Since $f_0(P)=\alpha^4$, (4) yields
$$
 f_a(P)-f_a(w)
 =-2d^2-\frac{a^4}{160}\int\chi H\,d\mu+
                         O(d^4+a^2 d^2+a^6 d).                 \tag{5}
$$
The left side is nonnegative, so by absorption $d=O(a^4)$. The three remainder terms are now $O(a^{10})$ together. Replacing $d^2$ by $\|H\|_2^2$ in the negative term and completing the square gives the upper bound
$$
                  \frac{a^8}{8\cdot160^2}\|\chi\|_2^2+O(a^{10}).
$$
Here $\|\chi\|_2^2=3/22$ by radial and angular integration. The explicit pupil
$$
                     P_a=w\exp(-i a^4\chi/640)                 \tag{6}
$$
is dark by its sector. It has $H=-a^4\chi/640+O(a^{12})$ and $R_0=O(a^8)$, with the same gauge by angular symmetry. These expansions in (5), whose derivation works for this trial too, attain the leading term. Both pupils have isotropic information. This proves the expansion in §2 for the best normalized score over **all** admissible pupils.

\newpage

# 9. Bounding a full sector at finite radius

Return to unscaled $J$. At $x=(a,0)$ write $g,g_x,g_y$ for field and derivatives. Suppose the pupil belongs to one sector, and rotate its overall phase to make $g$ real nonnegative. Put $q=g^2$. Equation (1) simplifies to
$$
                 J=\frac{12q[(\operatorname{Re}g_x)^2+
                                         (\operatorname{Re}g_y)^2]}
                            {(b+q)(7b+6q)} .                   \tag{7}
$$
In fact the other outer gradients of the intensity are rotations of the first, and their sum vanishes. This also holds when $q=0$, with score zero.

For an upper bound only, allow **any** pupil of $L^2(\lambda)$ norm at most one in the same sector with zero mean. Let $\mathcal L$ map a pupil in this closed subspace to $(g,g_x,g_y)^t$, and put $K=\mathcal L\mathcal L^*$, with rows and columns numbered from zero. We shall use
$$
 \begin{aligned}
     D&=K_{00},\qquad A_0=|K_{10}|/\sqrt D,\\
     B_0^2&=K_{11}-|K_{10}|^2/D,\qquad
     T_0^2=K_{22}-|K_{20}|^2/D .
 \end{aligned}
$$
Here $D>0$ in the checks and $K_{10}$ is real, $K_{20}$ imaginary by §10. Write $g=\sqrt D \cos t$, $0\le t\le\pi/2$. Project the pupil onto the field representer; the orthogonal residual has norm at most $\sin t$. By Cauchy–Schwarz with the derivative representers projected off the same line,
$$
       |\operatorname{Re}g_x|\le A_0\cos t+B_0\sin t,\qquad
       |\operatorname{Re}g_y|\le T_0\sin t .
$$
No independence of these two residuals is assumed. Thus a one-dimensional upper test for the whole sector is obtained by substituting these two bounds and $q=D\cos^2 t$ into (7).

\newpage

# 10. Computing the sector Gram matrices

Let
$$
          \Phi(h)=\int_D e^{ik\cdot h}\,d\lambda(k)
                         =\frac{2 J_1(|h|)}{|h|},\qquad \Phi(0)=1 .
$$
This follows from the angular integral for the Bessel function and radial integration. Define the real kernel
$$
        C(h)=\begin{pmatrix}
           \Phi(h)&-\nabla\Phi(h)^t\\
           \nabla\Phi(h)&-\nabla^2\Phi(h)
        \end{pmatrix},\qquad L_j=\operatorname{diag}(1,R^j).
$$
For the unrestricted pupil space this is the matrix of value and derivative pairings at two points with difference $h$, by differentiating under the integral in the two arguments. For a sector,
$$
 K=\frac16\sum_{j=0}^5 \omega^{mj} C(x-R^j x)L_j
                  -\mathbf 1_{m=0}\,v v^t,\qquad
      v=(\Phi(x),\nabla\Phi(x))^t .                            \tag{8}
$$
Indeed the sector projection of $P$ is the average of $\omega^{-mj}P(R^jk)$. The field and gradient of $P(R^j k)$ at $x$ are given by $L_j^t$ acting on the original triple at $R^jx$. Taking the adjoint on the second copy gives (8). The subtraction removes the constant pupil, needed only in sector zero. Pairing $j$ with $-j$ proves the claimed real and imaginary parities. Sectors $6-m$ and $m$ have conjugate matrices and identical bounds.

For $r>0$ and the radial profile $\varphi(r)=2J_1(r)/r$, use
$$
            \varphi'=-2J_2(r)/r,\qquad
            \varphi''=-\varphi-3\varphi'/r.
$$
The Hessian has radial and tangential entries $\varphi'',\varphi'/r$, both $-1/4$ at zero. These formulas avoid differencing. The checker evaluates (8) for $m=0,1,2,3$ and covers each interval $[0,\pi/2]$ by 4096 closed intervals. With outward rounding the expression in §9 is below $0.0511$ at $a=1.6$ and below $0.0264$ at $a=1.9$ throughout.

\newpage

# 11. Phase-only witnesses

Use the pupil
$$
           P=w\exp(-i t r^p\sin(3\theta)).
$$
It transforms by $\omega^2$ under a two-step rotation, so its central field vanishes. Its ratio under one scan step is $\omega\exp(2 i t r^p\sin(3\theta))$, not a constant. Since $P(r,-\theta)=\bar P(r,\theta)$, changing the integration angle gives
$$
                g(-x_1,x_2)=\overline{g(x_1,x_2)} .
$$
Consequently, opposite horizontal samples have equal intensities and equal gradient lengths. The two alternating triples are each related by $120^\circ$ rotations. All six samples therefore have the same intensity and equal gradient lengths, and the gradients in each triple sum to zero with isotropic sum of outer products. This is sufficient for
$$
        J=\frac{12[(\operatorname{Re}\bar g g_x)^2+
                               (\operatorname{Re}\bar g g_y)^2]}
                         {(b+|g|^2)(7b+6|g|^2)}                \tag{9}
$$
at the positive horizontal sample. Here the real part acts on the full product.

The program **verify.py** checks the following strictly outward bounds, by the finite expansion on the next page.

$$
 \begin{array}{c|cc|c|c}
 a&t&p& |g|^2\ \text{(approx.)}& J\ \text{exceeds}\\ \hline
 8/5 &6/5&2&0.14579943&0.05232\\
 19/10&3/2&1&0.12524314&0.04368
 \end{array}
$$

In particular $A(1.9)>1.65 B(1.9)$. The score increase is not due to changing the beam between exposures, breaking the dark-center condition or using unequal intensities at the vertices. Although the intensities agree at these six points, the first derivatives retain structure that a sixfold pupil cannot exploit to the same degree.

\newpage

# 12. A finite check of the fields

Set $\xi=e^{i\theta}$. For an angular modulation of order $m$ the integrand at $(a,0)$ is
$$
        \xi\exp\!\left[\tfrac12 t r^p(\xi^{-m}-\xi^m)\right]
            \exp\!\left[\tfrac12 ia r(\xi+\xi^{-1})\right].
$$
Use $m=3$ for §11 and $m=6$ for (6). Expand both exponentials through order $N=30$ separately. In the product, with $0\le j,n\le N$, $0\le l\le j$, $0\le b'\le n$, the coefficient
$$
 \frac{(t/2)^j(ia/2)^n}{j!\,n!}
            \binom{j}{l}(-1)^l\binom{n}{b'}
$$
multiplies $r^{pj+n}\xi^{1+m(2l-j)+n-2b'}$. Integrating the field keeps only exponent zero and gives radial factor $2/(2+pj+n)$. For the derivatives multiply first by
$$
       \tfrac12 i r(\xi+\xi^{-1})\qquad\text{or}\qquad
       \tfrac12 r(\xi-\xi^{-1})
$$
respectively, then do the same extraction. This explains the three-mode loop in the checker.

Since the exponents are purely imaginary, the integral Taylor remainders have modulus at most
$$
       e_1=t^{N+1}/(N+1)!,\qquad e_2=a^{N+1}/(N+1)!
$$
for the respective factors at these nonnegative parameters. The product error is at most $e_1+e_2+e_1e_2$. Differentiation in the observation coordinates has been implemented by the exact factors $ik_x,ik_y$, individually of modulus at most one. The same uniform bound thus applies to each derivative and the integral in probability measure.

The code uses 144-bit ball arithmetic, encloses the three complex integrals and applies (9). It also checks positive gains of (6) at three small radii. These latter finite checks do not replace the asymptotic optimality argument in §8.

\newpage

# 13. What a threefold improvement looks like

![](pupils.png){width=100%}

The first panel shows the pupil phase modulo $2\pi$ for the second row of §11. The middle panel shows the corresponding intensity with the center, six scan points and local intensity gradients (arrows) on a common scale. The intensity derivatives tilt alternately. The final panel compares the certified ceilings for the sixfold sectors and lower bounds for the trial scores; neither bar claims an unrestricted optimum.

**Independent computation.** The program **audit.py** uses polar quadrature, then changes the position in the **normalized** seven probabilities and differentiates by a four-point centered formula. This does not use (9). Two runs use 36 and 60 radial quadrature points, 180 and 288 equal angles, and steps $10^{-3}$ and $10^{-4}$. The scores agree to better than $10^{-9}$ with §11. Amplitude scaling and a bright center are rejected.

The program also projects the three sampled kernels by angular index permutations and forms their Gram matrix by numerical integration, with no Bessel-function evaluation. Sampling the sector bound on 25001 angles $t$ gives the following largest values across sectors:
$$
 \begin{array}{c|cc}
   a & \text{sampled ceiling}&\text{trial score}\\\hline
   1.6 &0.05094515&0.05232308\\
   1.9 &0.02625213&0.04368371
 \end{array}
$$
These are diagnostics, not extra certified digits. In particular the sector relaxation may be loose. No finite sampling of radii certifies where the first strict loss occurs.

\newpage

# 14. A finite-dimensional route for further checks

For completeness one can express both optimization problems entirely with convex moment bodies and a nonlinear objective. Let $F(k)$ be the column of kernels for $g(0)$ and for the six field values and twelve complex first derivatives at the vertices. It has 19 complex entries, using the normalized disk measure. Define
$$
            \mathcal K_a=\left\{\int P F\,d\lambda:\ |P|\le1\right\}.
$$
This compact convex set has support function in complex direction $v$, under the real pairing, given by
$$
              \sup_{z\in\mathcal K_a}\operatorname{Re}(v^*z)
                         =\int|v^* F(k)|\,d\lambda(k) .         \tag{10}
$$
Indeed the pointwise phase opposite to that of $v^* F$ attains the integral, with arbitrary phase on zeros.

Intersect the body with $z_1=0$ (numbering the center first). These are exactly the attainable dark moments by §3. Maximizing (1)'s smaller eigenvalue there gives $A(a)$. For sector $m$ replace $F$ by
$$
                  F_m(k)=\frac16\sum_{j=0}^5
                                \omega^{mj} F(R^j k).
$$
Indeed when integrating against $P$, changing variables in the pupil projection of §10 gives precisely these kernels. Projection sends the modulus ball onto its sector section, and purification applies within a sector. The same construction and taking the largest of six maxima gives $B(a)$.

There is even a quantitative approximation before nonlinear optimization. Replace each kernel column on cells of diameter $\eta$ by its cell average. From $|k|\le1$ and the plane-wave formulas the change in each entry is at most $(1+a)\eta$. Averaging a feasible relaxed pupil over the same cells preserves its mean and gives the moments of the averaged kernels against the original pupil. Conversely every cellwise constant relaxed pupil is feasible when its mean vanishes. For sectors take an invariant partition into rotated cells, so averages preserve the phase rule. Thus the discrete relaxed dark moment sets are inner approximations with componentwise error at most $(1+a)\eta$.

\newpage

# 15. From moment errors to score errors

A crude explicit Lipschitz constant helps clarify the limitation of finite meshes. Compare two dark moment vectors attainable at a radius, with each entry differing by at most $\epsilon$. For either vector, $|g|\le1$ and $\|\nabla g\|\le1$ at the samples. Each intensity differs by at most $2\epsilon$, and each real intensity gradient $v$ has norm at most two, with
$$
                   \|\Delta v\|\le 2(1+\sqrt2)\epsilon<5\epsilon
$$
for $\epsilon>0$. Here $\Delta$ means the difference and $v$ is the unscaled gradient. The central sample is unchanged.

Write $M=\sum vv^t/m_j$, $q=\sum v$. We have $S\ge7/4$, $|\Delta S|\le12\epsilon$, $\|M\|\le96$, $\|q\|\le12$, and $\|\Delta q\|\le30\epsilon$. Since $|\Delta(1/m_j)|\le32\epsilon$,
$$
       \|\Delta M\|\le 6(20\cdot4+4\cdot32)\epsilon=1248\epsilon .
$$
It follows that
$$
 \begin{aligned}
    \|\Delta(M/S)\|&\le
        \left(\frac{1248}{7/4}+\frac{96\cdot12}{(7/4)^2}\right)\epsilon
        <1100\epsilon,\\
    \|\Delta(q/S)\|&\le
        \left(\frac{30}{7/4}+\frac{12\cdot12}{(7/4)^2}\right)\epsilon
        <65\epsilon .
 \end{aligned}
$$
The rank-one term in (1) therefore changes by at most $2(12/(7/4))65\epsilon<900\epsilon$. The unscaled score changes by at most $2000\epsilon$ by the variational principle.

In particular optimal values of the two discrete problems in §14 are within $2000(1+a)\eta$ of their respective continuum optima if cell integrals and finite optimizations are exact. This can certify a strict gap with enough accuracy. Two nearly equal objective values do not prove **equality** on a preceding interval. The rotational projection in §6 supplies that conclusion only for the small-radius interval proved there.

\newpage

# 16. References and physical scope

[1] Y. Liu, J. Dong, J. A. Maya, F. Balzarotti and M. Unser, [Point-spread-function engineering in MINFLUX: optimality of donut and half-moon excitation patterns](https://doi.org/10.1364/OL.543882), [arXiv:2410.03349v2](https://arxiv.org/abs/2410.03349v2). Compare Eqs. (1)–(4), the seven-beam geometry and Supplement C, especially (39)–(42). Their center-gradient proxy motivates §3; the supplement explicitly notes the distinction between the gradient heuristic and estimation with translations.

We use all measurable dark phase masks, minimize directional risk through the smallest information eigenvalue at the center, and fix a normalized background. We do not use their finite Zernike search, field-of-view average or energy regularization. The strict inequalities here are not statements about their optimized loss.

[2] N. Tarkowski and F. D. Stefani, [Guidelines for MINFLUX Excitation Pattern Design](https://doi.org/10.1021/acsphotonics.5c00131). Compare the role of the number and placement of excitation minima. We hold the geometry fixed and vary one common pupil.

[3] M. Rosati et al., [arXiv:2306.16158v1](https://arxiv.org/abs/2306.16158v1), and Z. Marin and J. Ries, [arXiv:2410.12427v2](https://arxiv.org/abs/2410.12427v2), on brightness and background modeling. The precise statistical convention matters. We condition on the count and fix the background-to-signal scale as in §1.

[4] S. Schultze and H. Grubmüller, [Bayesian MINFLUX localization microscopy](https://arxiv.org/abs/2510.25654v1); Z. Marin and J. Ries, [Evaluating MINFLUX experimental performance in silico](https://doi.org/10.1038/s41467-025-66952-w). Our idealized comparison does not address adaptive placement, dipole effects, vector diffraction, aberrations, photobleaching, uncertain alignment or precision at a nonzero displacement.

The first-loss threshold is proposed here. The estimates and witnesses are for review. See the research log for search limitations. OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivations, programming and writing. Original text and data: CC BY 4.0. Original code: Apache-2.0.
