# Total nonnegativity of the Eulerian triangle

**Anonymous AI-assisted draft.** The argument may contain a fatal error. It has had internal adversarial checks but no external peer review or end-to-end formal verification.

[Part I](Proof.md) | **Part II** | [Appendices A-C](Appendices_ABC.md) | [Appendix D](Appendix_D.md)

[Complete source](Proof.txt), lines 170-523 in this section. See the [review notes](README.md) for the status of this draft.

## Part II. Weighted integrals and the leading coefficient of the source term

### 1. A uniform sign theorem and the base case

Write $`P_m(u)=\sum_j E(m,j)u^j`$. Choose two integers and define the remaining parameters by
```math
 p\ge2,\qquad K\ge1,\qquad N=p+K,\qquad \gamma=(2p+1)/(2p-1).
```
Suppose that $`a_m\ge0`$ for $m\ge N-2$, with at least one strictly positive term. With the convention $\log0=-\infty$, assume that
```math
 \log a_m\le -\tfrac12(\log\gamma)m^2+O(m\log(m+2)).
```
Suppose also that the entire function $R$ defined below is a polynomial of degree at most $K-1$, possibly the zero polynomial. We use the following notation.
```math
 \begin{aligned}
  R(u)&=\sum_{m\ge N-2}(-1)^m a_m P_m(u),&
  C(v)&=\tfrac12(-1)^{p+1}v R(-v)=\sum_{k=1}^K c_k v^k,\\
  F(u)&=\sum_{m\ge N-2}a_m u^{m+1},&
  G(u)&=\sum_{m\ge N-2}a_m(m+1)!\thinspace u^{m+2}.
 \end{aligned}
```

**Theorem.** Under these hypotheses, the following statements hold.

1. $`c_K\gt 0`$. In particular, $R$ has degree exactly $K-1$.
2. Fix $K$ and $`0\lt R_0\lt K`$. As $p\to\infty$, we have $`F(R_0)/c_K\to0`$ uniformly over all such families of kernels. More precisely, the ratio is $`O_{K,R_0}(p^{4K+1}(R_0/K)^p)`$, with a threshold that may depend on $`K,R_0`$.

In the second assertion the kernel itself may vary with $p$. The constant in the growth bound is used only to establish convergence for each individual function. The final estimate is independent of this constant.

**Base case of the first assertion**

For $p=2$, put $q=33/20,\space c=3/2$. Starting with $`w_0=1`$, define the weights by
```math
 r_k=w_k/w_{k-1}=c(q^k-1)\quad(k\ge1).
```
For $m\ge2$, write
```math
 A_m=(2^{m+1}-m-2-r_m)r_{m-1}
       -\left(3^{m+1}-(m+2)2^{m+1}+\binom{m+2}{2}\right).
```
By the generating function for the Eulerian rows, this expression equals $`(E(m,1)-r_m)r_{m-1}-E(m,2)`$. We show that $`A_m\gt 0`$.

Set $`\Delta f_m=f_{m+1}-q f_m`$. Then $`A_m=\sum_{k=0}^{m-2}\binom{m-2}k q^{m-2-k}\Delta^k A_2`$. Direct substitution gives $`A_2\gt .38,\space \Delta A_2\gt 3.25,\space \Delta^2 A_2\gt 8.02`$. For $k\ge3$, use the expansion
```math
 A_m=\frac{2c}{q}(2q)^m-3\cdot 3^m-\frac{c^2}{q}(q^2)^m
 +(2m+1)2^m+\left(c^2-\frac cq(m+1/2)\right)q^m
 -\frac12m^2-\frac14.
```
At each such order, the difference of $(2m+1)2^m$ is positive and that of the next term vanishes. Writing $h=q-1$, we obtain
```math
 \Delta^k A_2\ge8cq\thinspace q^k-27(3-q)^k-c^2q^3(qh)^k
 -\tfrac94 h^k-\tfrac52 k h^{k-1}
 -\tfrac12 k(k-1)h^{k-2}.
```
The right-hand side exceeds 4 at $k=3$. After division by $q^k$, it increases with the order of the difference since $2h/q\lt 1$. Thus $`A_m\gt 0`$ throughout.

We deduce that $`E(m,k-1)\lt r_k E(m,k)`$ for $1\le k\le m-1$. The rightmost case follows from palindromicity and $`A_m\gt 0`$. For the other columns, use induction and the Eulerian recurrence. To compare the second terms in passing from $m$ to $m+1$, it suffices to use $`(m+3-k)/(m+2-k)\le4/3\lt q\lt r_k/r_{k-1}`$. For $k=1$, the second term vanishes. More explicitly, $kE(m,k-1)$ is bounded above by $`r_k(k+1)E(m,k)`$, and $(m+3-k)E(m,k-2)$ by $`r_k(m+2-k)E(m,k-1)`$. Thus the absolute values decrease as we move left from $k=m-1$, so for every $0\le j\le m-1$ we have
```math
 \sum_{k=j}^m(-1)^{m-k-1} E(m,k)w_k\ge A_m w_{m-2}\gt 0\qquad(m\ge2).
```
For $m=1$, use $`r_1=39/40\lt 1`$ directly. Now fix $j=K-1$. In this case $N-2=j+1$. Since $`[u^k]R=0`$ for $k\gt j$ and $`2c_K=(-1)^{j+1}[u^j]R`$, we may add all the higher coefficients with alternating signs to the same identity, obtaining
```math
 2c_Kw_j=\sum_{k\ge j}(-1)^{k+1}w_k[u^k]R=\sum_{m\ge j+1}a_m\sum_{k=j}^m(-1)^{m-k-1} E(m,k)w_k\gt 0,
```
Absolute convergence justifies the interchange of sums. Indeed, $`\max_{k\le m}w_k\le c^mq^{m(m+1)/2}`$ and the row sum is $(m+1)!$, so the contribution of row $m$ to the sum of absolute values is at most
```math
 a_m (m+1)!\thinspace  c^m q^{m(m+1)/2}
 \le \exp\left(-\tfrac12\log(100/99)m^2+O(m\log(m+2))\right),
```
where $q/\gamma=(33/20)/(5/3)=99/100$.

This proves the first assertion for $p=2$. Throughout Sections 2-6 and the error estimates in the appendices we assume $p\ge3$ and treat all these cases together.

### 2. The exterior domain, the angle estimate, and the two endpoints

For real $X$, consider the following curve in the open upper half-plane.
```math
  P(X)=(1+e^{-X})^{-1},\quad z(X)=P(X)(X+i\pi).
```
Here the unsubscripted $P$ denotes a real scalar function, and the boundary parametrization $z(X)$ is also denoted by $w(X)$. As $X$ runs from $-\infty$ to $+\infty$, the modulus increases strictly and the argument decreases strictly. Monotonicity of the modulus is precisely the inequality $T\gt 0$ in Appendix A, which follows from explicit real-variable formulas alone. On the Riemann sphere, this arc and the negative real axis bound a Jordan domain containing all points of height $\gt \pi$. Denote it by $\mathcal D$. By the Riemann mapping theorem and the boundary extension theorem for Jordan domains, choose
```math
  Z:\mathcal D\longrightarrow\mathbb H,\qquad Z(0)=0,\quad
  Z(\infty)=\infty,\qquad\Phi=-1/Z,\quad H=\log\Phi .
```
The map $Z$ is negative on the negative real axis and positive along the curve. Both open banks are regular analytic arcs, so the map extends locally across each by reflection and has nonzero derivative there. The imaginary part of $H$ lies in $(0,\pi)$.
Write $\zeta=-\log(-w)=\xi+i y$, so that $y=\pi-\arg w$. In these coordinates $H$ maps the region
```math
    0\lt y\lt Y(\xi),\qquad Y(\xi(x))=\arg(x+i\pi),\quad
     \xi(x)=\log(1+e^x)-\tfrac12\log(x^2+\pi^2)
```
onto a horizontal strip. Denote its real and imaginary parts by $V,v$, respectively. On the lower bank $y=0$ we have $v=0$, and on the upper bank $y=Y$ we have $v=\pi$. Write
```math
   A(\xi)=V(\xi,0),\qquad B(x)=V(\xi(x),Y(\xi(x))).
```
Both functions are strictly increasing, with strictly positive derivatives.

**An angle estimate independent of endpoint derivative asymptotics.** The function $Y$ is decreasing. In the part of the strip that remains after reducing its height by $h$, consider $v(\xi,y+h)-v(\xi,y)$. Wherever translation by $h$ to the right stays in the strip, consider $v(\xi+h,y)-v(\xi,y)$. Here $h\gt 0$. Both differences are bounded, and each is nonnegative on the boundary of its domain. Hence $`v_y,v_\xi\ge0`$. Both derivatives are strictly positive in the interior by the strong minimum principle for harmonic functions, since $v$ can neither be constant nor depend on $y$ alone. To justify comparison for bounded harmonic functions on the unbounded strip, on each vertical cross section $\xi=\pm R$ add a sufficiently large multiple of $\cos((y-\pi/2)/3)\exp((\pm\xi-R)/3)$, then let $R\to\infty$.

Thus $`\theta=\arg H_\zeta=\arg(v_y+i v_\xi)`$ is a bounded harmonic function taking values in $(0,\pi/2)$. It vanishes on the lower bank and equals $\arctan(-Y')$ on the upper bank. With $X=-x$, write $\alpha(X)=\pi/2+\arctan(X/\pi)=Y$. The angle on the upper bank is exactly the difference on the left in
```math
        \alpha(X+1+e^X)-\alpha(X)\le0.37\alpha(X).
```

This expression for the angle follows from the fact that $H'(z(X))z'(X)$ is negative real and $dw/d\zeta=-w$. One can also compute the difference directly using $Y'=-\pi/T$. For the scalar inequality, see Appendix A, Section 1. The maximum principle now gives

```math
                       0\le\theta\le0.37y. \qquad\text{(1)}
```

We can check the path used in the angle comparison directly in the $\zeta$-plane. Starting at the upper bank, follow the path downward given by
$\xi(y)=\xi(Y)+(\log\cos(\beta Y)-\log\cos(\beta y))/\beta$, where $\beta=0.37$. As $\xi$ decreases, $Y(\xi)$ increases, so the path stays in the domain. Along this path,
$`dV/dy=v_y\tan(\beta y)-v_\xi\ge0`$. This proves $B(x)\ge A(\xi(x)+\log\cos(\beta Y)/\beta)$.

**Normalization.** As $\xi\to-\infty$, we have $X=-x\to+\infty$. Hence $\pi-Y=O(e^\xi)$, and on the upper bank $\theta\le\pi/T=O(e^\xi)$. Compare $v-y$ and $\theta$ with the positive harmonic function $C e^{\xi/2}\cos((y-\pi/2)/2)$. Increase $C$ on a fixed right cross section and treat the left end as before to obtain
```math
             |v-y|+\theta=O(e^{\xi/2})
```
uniformly up to both banks. Reflect $v-y$ oddly across the lower bank. Interior estimates for harmonic functions on disks of fixed radius give $A'(\xi)-1=O(e^{\xi/2})$. Adjust the positive scale factor of $Z$ so that $A(\xi)=\xi+O(e^{\xi/2})$. Integrating $`0\le -V_y=v_\xi=v_y\tan\theta`$ along vertical lines gives $V-A=O(e^{\xi/2})$. Consequently,
```math
                 Z(w)=w(1+O(|w|^{-1/2}))\qquad(|w|\to\infty). \qquad\text{(2)}
```
This is the only endpoint estimate needed for the representation of the inverse map in Appendix B.

As $\xi\to+\infty$, we have $x\sim\xi$ and $\pi/Y(\xi)\sim \xi$. Given $0\lt \epsilon\lt 1$, consider a half-strip sufficiently far to the right. The harmonic functions
```math
 ((1-\epsilon)\xi-C)y,\qquad ((1+\epsilon)\xi+C)y
```
give lower and upper bounds for $v$, respectively. The comparisons on both banks are immediate. On the fixed left cross section, it suffices to take $C$ large enough because $v/y$ has a finite limit at the lower bank. Both comparison functions are bounded in this half-strip, so the same barriers on vertical cross sections apply. Comparing the normal derivatives at the lower bank gives $`A'(\xi)=v_y(\xi,0)\sim\xi`$. Integrating $`0\le -V_y\le v_y\tan(.37Y)`$ along vertical lines then gives $V=A+O(Y)$ uniformly up to both banks. Thus
```math
                  V\sim\xi^2/2,\qquad B(x)\sim x^2/2. \qquad\text{(3)}
```

### 3. Positive mass in the half-plane

Choose any real polynomial of the form
```math
    \Pi(t)=\prod_{\nu=1}^J\frac{\rho_\nu-t}{1+\rho_\nu},
        \qquad \rho_\nu\ge0,\qquad 0\le J\le K-1.
```

Repeated roots and the empty product are allowed. Write $`G(u)=\sum_{n\ge N}G_nu^n`$, where $`G_n=(n-1)!a_{n-2}\ge0`$. Let $W=Z^{-1}$ and define
```math
 h(t)=(-t)^p\Pi(t)G(-1/w),\qquad t=Z(w).
```
On the negative bank we have $h(-r)\gt 0$. In the local analysis below, $R$ denotes a radius and $z$ the complex variable obtained by inversion. These symbols are distinct from the polynomial $R(u)$ and the boundary parametrization $z(X)$.

Set $a=\pi/2$ and write $w=-R e^{-iy}$, so that $y=\pi-\arg w$ and $\xi=-\log R$. Divide the upper half of the $t$-plane into an inner and an outer region by the arc $`\Gamma=Z(\lbrace |w|=a\rbrace \cap\mathcal D)`$, where $t=Z(w)$. Its endpoints are $`-r_0=Z(-a)`$ and $`t_0=Z(ia)`$. The arc has real parameter $`y\in[0,a]`$. Along it, $`|t|`$ increases strictly with $y$, so $`|t|\le t_0`$. Indeed, $`d\log|t|/dy=v_\xi\gt 0`$ on the open arc. At $y=0$ the derivative vanishes because $v(\xi,0)=0$ identically. Strict monotonicity on the closed arc follows by continuity.

**Local inversion**

Since the modulus of the boundary curve increases strictly, for $R\le a$ we have $0\le y\le a$ throughout the closed inner region. Away from $w=0$, there is an analytic branch satisfying
```math
 z+w=w e^z,\qquad \Im z\lt 0 ,
```
whose value on the positive bank $w=(-x+i\pi)/(1+e^x),\space x\ge0$ is exactly $z=x-i\pi$.

To see this, write $q=z+w$ and solve
```math
 q-\log q=w-\log w,\qquad
 b=\pi-y-R\sin y\ge0,\qquad q=(b+\theta)(\cot\theta-i),\quad 0\lt \theta\lt \pi.
```
For the logarithm of $w$, take the argument from the upper half-plane. For $q$, take the argument $-\theta$. Equating real parts gives
```math
 F_b(\theta):=(b+\theta)\cot\theta-\log\frac{b+\theta}{\sin\theta}
 =-R\cos y-\log R .
```
The derivative is
```math
 F_b'=-\frac{((b+\theta)\cot\theta-1)^2}{b+\theta}-(b+\theta)\lt 0 .
```
For $b\gt 0$ the limits at the two ends are positive and negative infinity, respectively. The case $b=0$ occurs only at $R=y=a$. The limit at zero is then 1, which also exceeds the required real part. Thus the logarithmic equation has a unique solution on the chosen branches. Since $q\ne1$, the solution is analytic, and $-\Im z=\pi-y+\theta$. On the positive bank we can substitute $q=-e^x w$ directly. Its argument is $-y$, so $\log q-\log w=x-i\pi=q-w$. Near zero we have $`|q|=O(1+|\log R|)`$, since $`|\Im q|\le2\pi`$, $`|q|\ge b\ge1`$ for sufficiently small $R$, and $`\Re q=-R\cos y-\log R+\log|q|`$.

Define
```math
 V_n(s)=\sum_{\ell\ge0}\left(\frac{s}{s-2\pi i\ell}\right)^n,\qquad
 f(t)=(-t)^p\Pi(t)\sum_{n\ge p+K}G_n(-1/w)^n V_n(s),\quad s=\left\lbrace \begin{array}{ll}
 z(w),&R\lt a,\\
 -w,&R\gt a.\end{array}\right.
```
We retain both traces along the seam. For values on the real axis, take either trace at the negative endpoint and the inner trace at the positive endpoint $`t_0`$, with $`\mathcal E(t_0)=0`$. This sum allows different choices of $s$ in the two regions while ensuring that each nonzero monomial contribution has positive real part on the negative bank. Indeed, for $\Im s\lt 0$, consider the density $u^{n-1}e^{-u}/(n-1)!$ of a random variable $U\sim\mathrm{Gamma}(n,1)$. Then $`V_n(s)=\mathbb E[(1-e^{2\pi i U/s})^{-1}]`$, so $`\Re V_n(s)\gt 1/2`$. The interchange of summation and integration follows from $`|e^{2\pi i U/s}|=e^{-2\pi U|\Im s|/|s|^2}`$ and $n\ge2$. On the real axis the weak inequality holds by continuity. In fact, for $\ell\ge1$ the sum of squares in the following estimate gives a uniform bound on every compact set. The estimate
```math
 |V_n(s)|\le 1+\sum_{\ell\ge1}\frac{|s|^2}{|s|^2+4\pi^2\ell^2}\le1+|s|/4
```
follows directly by comparison with the integral of a decreasing function. The expectation formula uses $`\mathbb E\thinspace e^{2\pi i\ell U/s}=(1-2\pi i\ell/s)^{-n}`$ and the inequality $\Re(1-\zeta)^{-1}\gt 1/2$ in the unit disk. Since $G$ is entire, the series converges normally on compact subsets of each region, including the open banks and the corresponding side of the seam. On the negative bank,
```math
 \Re f(-r)\ge h(-r)/2\gt 0 .
```
In the outer region, $s=-w$ gives $`f_{\mathrm{out}}(t)=(-t)^p\Pi(t)\sum_{\ell\ge0}G(-1/(w+2\pi i\ell))`$.

* As $t\to0$, Gaussian decay gives $\log^+ G(e^\xi)\le \xi^2/(2\log\gamma)+o(\xi^2)$. To see this, slightly decrease the coefficient $\log\gamma$ to absorb $O(m\log(m+2))$ and the factorial, complete the square, and then let the coefficient tend back to its original value. Since $`\log\gamma=2\thinspace \mathrm{arctanh}(1/(2p))\gt 1/p`$ and $`|t|=e^{-V}`$, it follows from (3) that $`f,h=O(|t|^\epsilon)`$ for some $\epsilon\gt 0$. The strict gap between the quadratic exponents absorbs the additional factor $`|V_n(z)|=O(1+|\log R|)`$.
* As $t\to\infty$, we have $`h=O(1/|t|)`$ and
```math
f(t)=iL_\infty+O(|t|^{-1/2}),\qquad\text{(4)}
```
where
```math
 L_\infty=\dfrac{a_{N-2}(N-1)!}{2\pi(N-1)}
                \prod_\nu(1+\rho_\nu)^{-1}
 \quad\text{if }p+J=N-1,\qquad L_\infty=0\quad\text{if }p+J\lt N-1.
```

Indeed,
```math
 \sum_{\ell\ge0}(w+2\pi i\ell)^{-N}
    =\frac{w^{1-N}}{2\pi i(N-1)}+O(|w|^{-N}).
```
Replace the series by the integral from zero to infinity. The integral of the absolute value of the first derivative bounds the error, and $`|w+2\pi i s|^2\ge|w|^2+4\pi^2s^2`$ gives the required estimate. The higher-order terms of $G$ also contribute $`O(|w|^{-N})`$ in total. At the critical degree $p+J=N-1$, the sign $(-1)^{p+J+N}=-1$ combines with $1/i$ to give $i$. Applying (2) now proves the formula, including the case $`a_{N-2}=0`$.

**Mass and the interior formula**

Write
```math
 L=\int_{\mathbb R}|\Re f(t)|\frac{dt}{|t|},\quad
 J_{\ast}=\int_\Gamma |f_{\mathrm{in}}-f_{\mathrm{out}}|\thinspace \frac{|dt|}{|t|},
 \quad M=L+J_{\ast},\quad H_{\ast}=\int_0^\infty h(-r)\thinspace \frac{dr}{r},\quad
 P_{\ast}=\int_0^\infty(\Re f(t))_+\thinspace \frac{dt}{t}.
```
Apply Cauchy's theorem to $f(\zeta)/\zeta$ on a truncated contour in each region and take real parts. The contribution of the small inner arc tends to zero, and that of the large outer arc tends to $`-\pi L_\infty`$. The real axis contributes $`2P_{\ast}-L`$, and the integrals of the two traces along the seam differ by at most $`J_{\ast}`$ in absolute value. With the same positive weight as in the total mass integral, let $`B_-`$ be the integral of the real part over the negative bank and $`A_+`$ the integral of its absolute value over the positive bank. Then
```math
 2P_{\ast}-L=\pi L_\infty+\epsilon,\quad |\epsilon|\le J_{\ast},
 \qquad B_-\le A_++J_{\ast} .
```
It follows that $`H_{\ast}\le 2B_-\le M`$. Also, $`L\le2P_{\ast}+J_{\ast}`$, so
```math
                 0\lt M\le2(P_{\ast}+J_{\ast}). \qquad\text{(5)}
```

Integrate $f(\zeta)/(\zeta(\zeta-u))$ over the contours of the two regions in the upper half-plane and add the corresponding reflected integrals in the lower half-plane, using the reflected function $\overline{f(\bar\zeta)}$. The contributions of the small and large circular arcs in both half-annuli tend to zero. For $u$ in the outer region of the upper half-plane, the only residue comes from $u$. The real-axis segments have the same orientation, so
```math
 \frac{f_{\mathrm{out}}(u)}u=\frac1{\pi i}\int_{\mathbb R}
       \frac{\Re f(t)}{t(t-u)}\thinspace dt+\mathcal J(u). \qquad\text{(6)}
```
Here $\mathcal J$ is the sum of the two oriented seam integrals. On each arc the integrand is the difference of the two traces times $`d\zeta/(2\pi i\thinspace \zeta(\zeta-u))`$, with the reflected traces on the lower arc. Thus, if $`d_\pm`$ are the distances from $u$ to the upper and lower arcs, respectively, then for $j=0,1$ we have
```math
 |\mathcal J^{(j)}(u)|\le\frac{J_{\ast}}{2\pi}
             (d_+^{-1-j}+d_-^{-1-j}) .
```
To obtain the same orientation on the real axis, orient the upper half-plane contours positively and the lower half-plane contours negatively. Both seams stay away from the origin. Each branch is bounded at the endpoints, so small circular detours contribute no additional residues.

### 4. The pole identity and constant-step differences

For every integer $n\ge2$ and every
$z\notin2\pi i\mathbb Z$, we have
```math
  (n-1)!\sum_{\ell\in\mathbb Z}(z+2\pi i\ell)^{-n}
      =\frac{e^{-z}P_{n-2}(e^{-z})}{(1-e^{-z})^n}. \qquad\text{(7)}
```
First suppose $\Re z\gt 0$. Periodize $`s\mapsto {\mathbf{1}}_{s\ge0}s^{n-1}e^{-zs}`$ with period 1 and evaluate its Fourier series at zero. The coefficients are $(n-1)!/(z+2\pi i\ell)^n$ and are absolutely summable. The right-hand side follows from (1) of Part I. Analytic continuation gives the general identity.

At $w=z(-x)$, with $t=Z(w)=e^{-B(x)}\gt 0$, the actual poles are
```math
 w_\ell=(-x+(2\ell+1)i\pi)/(1+e^x),\qquad \ell\in\mathbb Z .
```
Set $z=-x+i\pi$ in (7). Since $e^{-z}=-e^x$, the scaling in $`w_\ell`$ cancels the denominator exactly. Pairing conjugate terms gives
```math
  2\Re\sum_{\ell\ge0}G(-1/w_\ell)=-e^x R(-e^x).
```

In the boundary notation $w=z(-x)$, the symbol $z(X)$ denotes the curve parametrization. For fixed $x$ the sum of the absolute values is finite, since $G$ is entire and the terms at distant poles are $`O_x(|w_\ell|^{-N})`$. Put
```math
                  S(x)=\Pi(t)t^p C(e^x).
```

For $x\gt 0$ we have $`|w|\lt \pi/2`$, and the value $z=x-i\pi$ used in the inner region satisfies
```math
 w(1-2\pi i\ell/z)=(-x+(2\ell+1)i\pi)/(1+e^x)=w_\ell .
```
Hence $\Re f(t)=S(x)$ holds exactly. For $X=-x\gt 0$ the constant-step sum in the outer region and the sum over the actual poles have the same first term. Put
```math
 \mathcal F(y)=(-t)^p\Pi(t)\sum_{k\ge0}G\!\left(\frac{-1}{w+iy+2\pi i k}\right).
```
Since only the first term survives in $\mathcal F(y)-\mathcal F(y+2\pi)$, shifting indices gives
```math
 \Re f(t)=S(x)+\mathcal E(t),\quad
 \mathcal E(t)=\Re\sum_{\ell\ge1}
 [\mathcal F(2\pi(\ell-1)P+2\pi)-\mathcal F(2\pi\ell P)]. \qquad\text{(8)}
```
More explicitly, split $\mathcal F(0)$ into its first term and $\mathcal F(2\pi)$, then successively subtract $\mathcal F(2\pi\ell P)-\mathcal F(2\pi\ell P+2\pi)$ to obtain (8). Here $P=P(X)$, and for $x\gt 0$ we set $\mathcal E=0$. Absolute convergence follows from $n\ge N\ge4$. In every pair the separation is $2\pi(1-P)$, independent of $\ell$. Thus the estimate for the far tail requires no coefficients that grow with the index.

### 5. Uniform error bounds and the sign of the leading coefficient

The four error integrals below are taken over $X\gt 0$ with respect to $dt/t$. We bound the first pair and the remaining pairs separately by taking absolute values. These estimates and the seam estimate hold for every $\Pi$ in Section 3, independently of the sign of $C$.

|Quantity|Upper bound|Proof|
|---|---:|---|
|Seam integral $`J_{\ast}`$|$`.127H_{\ast}`$|Appendix C|
|First pair, $t\le3$|$`.148H_{\ast}`$|Appendix D, Section 1|
|Remaining pairs, $t\le12$|$`.060H_{\ast}`$|Appendix D, Section 2|
|First pair, $3\le t\le12$|$.145M$|Appendix D, Section 3|
|All shifts, $t\ge12$|$.006M$|Appendix D, Section 4|

Consequently,
```math
 J_{\ast}+\int_0^\infty|\mathcal E(t)|\thinspace \frac{dt}t
 \lt .486M. \qquad\text{(9)}
```

Suppose $`c_K\le0`$. If $C=0$, take $\Pi=1$. Otherwise, denote the points at which $C(e^x)$ changes sign on the real axis by $`x_i`$. For each distinct point take one root $`\rho_i=e^{-B(x_i)}`$. If $C(e^x)$ is eventually positive at the right end, add a root at zero. There are at most $\deg C-1$ sign changes since $C(0)=0$. When the root at zero is needed, we must have $`c_K=0`$ and $\deg C\le K-1$. Thus $J\le K-1$ and
```math
                         S(x)\le0\quad(x\in\mathbb R). \qquad\text{(10)}
```
Indeed, $t$ decreases strictly, so starting from the right, the multiplier cancels each sign change. Roots of even multiplicity require no additional factors.

By (5), (8), and (9),
```math
 0\lt M\le 2(P_{\ast}+J_{\ast})\le2\left(J_{\ast}+\int_0^\infty|\mathcal E(t)|\frac{dt}t\right)\lt .972M .
```
This is a contradiction. Hence $`c_K\gt 0`$. This also rules out $R\equiv0$. $\square$

### 6. Decay from the same inequality

Fix $K$. Apply the same procedure for canceling sign changes to the polynomial $`C(v)-c_Kv^K`$, taking $\Pi=1$ if it vanishes identically. Its degree is at most $K-1$ and its constant term is zero, so we still need at most $K-1$ roots, including the root at zero when required. We now have
```math
 S(x)\le c_K|\Pi(t)|t^p e^{Kx}.
```
With this new multiplier, (5), (8), and (9) give directly
```math
 .028M\le 2c_K\int_{\mathbb R}|\Pi(t)|t^p e^{Kx}\thinspace dB(x). \qquad\text{(11)}
```

For $x\ge0$, (3) gives $\sup t e^{Kx}\lt \infty$. With $dB=-dt/t$, it remains to integrate $`(1+t_0)^{K-1}t^{p-2}`$ up to $`t_0`$. Thus this part of the integral is $`O_K((1+t_0)^{p+K})`$. For $x\le0$, write $X=-x$. By (3) of Appendix B,
```math
      X\ge XP(X)\ge t-1.553-\log(t+1).
```
Since $`|\Pi(t)|\le(1+t)^{K-1}`$, this part of the integral is at most
```math
  e^{1.553K}\int_0^\infty (1+t)^{2K-1} t^{p-1} e^{-Kt}dt
                    \le C_K p^{2K-1}\Gamma(p) K^{-p}.
```

By the recurrence for the gamma function, the bound on the right eventually dominates any fixed positive base raised to the power $p$. Hence
```math
                M\le C'_K c_K p^{2K-1}\Gamma(p) K^{-p}. \qquad\text{(12)}
```

**From $G$ back to $F$.** Fix $`0\lt R_0\lt K`$. Take $`a_0=p/R_0`$ and $`r=-Z(-a_0)`$. By (2) and (3) of Appendix B, $`a_0=r+\omega(r)`$ with $0\le\omega(r)\le1.553+\log(r+1)$. Thus $r\ge1$ for sufficiently large $p$, and
```math
\Pi(-r)\ge1,\qquad r^{-p}\le C_{K,R_0}p^{2K} a_0^{-p}.
```

For the second inequality, use $`r\ge a_0/2`$ to obtain $`p\log(a_0/r)\le2R_0\omega(r)\le2K\log p+O_{K,R_0}(1)`$. By the tangent bound for the beta integral in Appendix D, Section 4, we have $h(-r)\le m(r)M$ with $m(r)\le p+K$. Comparing the nonnegative coefficients term by term gives
```math
 \begin{aligned}
   F(R_0)&\le a_0 e^{a_0R_0}G(1/a_0)\\
         &\le a_0 e^p(p+K) M r^{-p}.
 \end{aligned}
```
The first line follows from $`(a_0R_0)^{m+1}/(m+1)!\le e^{a_0R_0}`$. Substituting (12) and using $\Gamma(p)\le C p^{p-1/2}e^{-p}$ gives the desired estimate
```math
F(R_0)/c_K\le C_{K,R_0}p^{4K+1}
                                       (R_0/K)^p\longrightarrow0 .
```
We obtain decay here only under the strict inequality $`R_0\lt K`$. Only such values of $`R_0`$ are needed in (7) of Part I. $\square$


---

[Previous page](Proof.md) | [Continue to Appendices A-C](Appendices_ABC.md) | [Complete source](Proof.txt)
