# Total nonnegativity of the Eulerian triangle

**Anonymous AI-assisted draft.** The argument may contain a fatal error. It has had internal adversarial checks but no external peer review or end-to-end formal verification.

[Part I](Proof.md) | [Part II](Part_II.md) | **Appendices A-C** | [Appendix D](Appendix_D.md)

[Complete source](Proof.txt), lines 524-812 in this section. See the [review notes](README.md) for the status of this draft.

## Appendix A. Boundary angles and harmonic comparison on the crosscut

In the coordinates of Part II, let
```math
 \begin{gathered}
 D=x^2+\pi^2,\quad \sigma=(1+e^{-x})^{-1},\quad T=D\sigma-x,\qquad
 \xi=\xi(x)=\log(1+e^x)-\tfrac12\log D,\quad \xi_x=T/D,\\
 Y=Y(\xi)=\arg(x+i\pi),\qquad q=q(\xi)=\pi/Y .
 \end{gathered}
```
We use $q$ for this geometric quantity only in this section. A subscript $x$ denotes differentiation with respect to $x$. Primes on $A,Y,q$ denote differentiation with respect to $\xi$, and primes on $B$ denote differentiation with respect to $x$. Write $\zeta=-\log(-w)=\xi+i y$, $H=V+iv=\log\Phi(w)$, with $0\le y\le Y(\xi)$. The negative real axis forms the lower bank. Thus
```math
   V(\xi,0)=A(\xi),\quad V(\xi,Y)=B(x),\quad
             v(\xi,0)=0,\quad v(\xi,Y)=\pi.
```

We begin with some elementary real-variable estimates. For $x\lt 0$, clearly $T\gt 0$. For $x\ge0$, the inequality $e^x\ge1+x$ gives
```math
 \sigma-\tfrac12\ge x/(4+2x)\ge x/D,\qquad
 \tfrac12\le\xi_x\lt 1,\qquad |Y'|=\pi/T\le 2/\pi .
```

### 1. A unimodality argument for the boundary angle

For every real $X$,
```math
 \alpha(X+1+e^X)\lt c\thinspace \alpha(X),\qquad
 \alpha(X)=\pi/2+\arctan(X/\pi),\quad c=1.37 .
```
It suffices to locate a single minimum. Let $f$ be the right-hand side minus the left-hand side, and put $`B_0=1+e^X`$. Since $\alpha'(X)=\pi/(X^2+\pi^2)$, the sign of $f'$ is the sign of
```math
 g(X)=c B_0(B_0+2X)+(X^2+\pi^2)(c-1-e^X)
```
On the nonnegative half-line, we have $g(0)\lt 0$, and all the other Taylor coefficients are positive. The linear and quadratic coefficients follow by direct expansion. For $k\ge3$,
```math
 g^{(k)}(0)=c(2^k+2+2k)-\pi^2-k(k-1)\gt 0
```
since consecutive values of the right-hand side differ by $c(2^k+2)-2k\gt 0$. Thus $g$ is strictly increasing on this half-line and has a unique zero $`X_{\ast}`$.

On the negative half-line, put $H(s)=-e^s g(-s)$. Expanding gives
```math
 H(s)=s^2+\pi^2+2c(s-1)-c e^{-s}
       -e^s\lbrace (c-1)(s^2+\pi^2)+c(1-2s)\rbrace .
```
The coefficients of degrees zero through two are positive. For $k\ge3$,
```math
 -H^{(k)}(0)=(c-1)(k(k-1)+\pi^2)+c(1-2k+(-1)^k).
```
The right-hand side is negative for $k=3,4,5$ and positive for $k=6,7$. Thereafter it increases along both the even and the odd subsequences. Thus $H(s)/s^5$ decreases strictly from positive infinity to negative infinity on $s\gt 0$. It follows that $f$ first increases and then decreases on the negative half-line, with $f(-\infty)=0$. It remains to show that $`f(X_{\ast})\gt 0`$.

Substituting $3.14159\lt \pi\lt 3.14160$, $1.4918\lt e^{0.4}\lt 1.4919$, and $1.5068\lt e^{0.41}\lt 1.5069$ gives $g(0.4)\lt -0.01$ and $g(0.41)\gt 0.01$. Since $\alpha$ is increasing,
```math
 f(X_{\ast})\ge c\thinspace \alpha(0.4)-\alpha(1.41+e^{0.41})\gt 2.325-2.320\gt 0 .
```
For the first term we use $\arctan z\ge z-z^3/3$. For the second we use $\arctan z=\pi/4+\arctan((z-1)/(z+1))$ and $\arctan(-u)\le -u+u^3/3$ for $u\ge0$. The two bounds on the exponentials follow from the Taylor polynomial of degree eight and a geometric bound on the remainder.

### 2. A single linear comparison on the crosscut

Put $`\xi_0=\xi(0)=-\log(\pi/2)`$. Throughout the strip,
```math
 v(\xi,y)\ge [1.5+(\xi-\xi_0)/2]y.
```
It suffices to apply the comparison principle for bounded harmonic functions where the expression in brackets is positive and to verify $`q=\pi/Y\ge1.5+(\xi-\xi_0)/2`$ on the upper bank. In the two cases below, $q(x)$ abbreviates $q(\xi(x))$.

* For $x\ge0$, we have $`\xi-\xi_0\le x`$. The function $q$ is increasing. Its value at $x=0$ is 2, and its values at $x=1,1.8,2$ exceed $2.4,2.5,3$, respectively. These bounds cover $`[0,1],[1,1.8],[1.8,2],[2,3]`$ in turn. Beyond these intervals, use $q\ge x$.
* For $x=-u\le0$, consider first $0\le u\le1.8$ and use $q\ge1.5$. For $1.8\le u\le3.2$, use $`\xi_0-\xi(-1.8)\gt .65`$ and $q(-3.2)\gt 1.3$. For larger values, use $`\xi_0-\xi(-3.2)\gt 1`$ and $q\gt 1$.

In particular, on the crosscut $`\xi=\xi_0`$ we have $v\ge1.5y$.

## Appendix B. Integral representation of the inverse map and radial comparison

### 1. The inverse map and two one-dimensional bounds

We retain the boundary parametrization of Part II,
```math
      P=P(X)=(1+e^{-X})^{-1},\quad w=z(X)=P(X)(X+i\pi),\qquad t=Z(w)\gt 0. \qquad\text{(1)}
```

Write $W=Z^{-1}$. On the positive real axis, $W(t)=z(X(t))$, where $X(t)$ increases strictly from $-\infty$ to $+\infty$. Let $\mu$ be the probability measure on $(0,\infty)$ with distribution function $P(X(t))$. Then
```math
 W(v)=v-\int_0^\infty\log(1-v/s)\thinspace d\mu(s),\qquad
 W'(v)=1+\int_0^\infty\frac{d\mu(s)}{s-v}\quad(\Im v\gt 0), \qquad\text{(2)}
```
where the logarithm is real for negative real $v$. Indeed, $\Im(W(v)-v)$ has boundary values $\pi P(X(t))$ on the positive half-line and zero on the negative half-line. By (2) of Part II, it is $`O(|v|^{1/2})`$ at infinity. Hence it is the Poisson integral of these bounded boundary values. To see this, subtract the Poisson integral and extend the difference by odd reflection across the real axis. The resulting entire harmonic function has sublinear growth and is therefore constant. Writing the boundary values as $`\int\pi{\mathbf{1}}_{t\gt s}d\mu(s)`$, we obtain $-\arg(1-v/s)$ as the harmonic extension of each step. Differentiating first at interior points, with the derivatives bounded by $1/\Im v$, gives the second identity in (2). Integrating along the negative axis from $-a$ to $-r$ and letting $a\downarrow0$, we obtain by monotone convergence and $W(0)=0$ that
```math
     -W(-r)=r+\omega(r),\qquad
                \omega(r)=\int\log(1+r/s)d\mu(s)\lt \infty .
```
The first identity follows by analytic continuation. We may also take boundary values of the real part on the positive half-line, since $\mu$ has a bounded continuous density on every compact subinterval.

**Radial bounds.** For $r\gt 0$,
```math
  \omega(r)\le 1.553+\log(r+1),\qquad
       \Re W(t)\ge t-\omega(t)\quad(t\gt 0). \qquad\text{(3)}
```

The second bound follows from $`|1-t/s|\le1+t/s`$. We prove the first in the next section.

### 2. Sharper bounds on both banks by beta averaging

We retain the notation $W,\mu,\omega$ of Appendix B. Put $`P_+(t)=\mu(0,t)`$. Then
```math
 A_+(t)=\Re W(t)=P_+(t)\log\frac{P_+(t)}{1-P_+(t)}
 = t-\int\log|1-t/s|\thinspace d\mu(s).
```
In this section, $P$ without an argument denotes $`P_+(t)`$. The only tangent line inequality we need is
```math
 A_+(t)\ge\alpha P_+(t)-.91,\qquad\alpha=\pi/\sqrt3.
```
Indeed, the function $v\log(v/(1-v))$ is strictly convex. Its tangent line of slope $\alpha$ has intercept $-b$, where $b+\log b=\alpha-1$. Direct substitution of $.91$ shows that $b\lt .91$.

Put
```math
 C_0(u)=-\log|1-u|+\tfrac12\log(1+u+u^2)
 -\sqrt3\left(\arctan\frac{2u+1}{\sqrt3}-\frac\pi6\right).
```
Then for $r\gt 0$ and any $u\gt 1$,
```math
 \boxed{\space \omega(r)\le1.553+\log(r+1),\qquad
 t\le u\lbrace A_+(t)+.91+P_+(t)C_0(u)\rbrace .\space }
```
The right-hand side of the second bound is known, since the parameter $X$ on the positive bank gives $`A_+(t)=XP,\space P=(1+e^{-X})^{-1}`$ without having to solve for $t$.

**Proof.** For $R\gt 0$, let
```math
 d\lambda(x)=\frac{\sqrt3}{2\pi}\frac{dx}{x^{2/3}(R-x)^{1/3}},
 \qquad 0\lt x\lt R .
```
This is a probability measure. Its Cauchy transform is $H(z)=\int(z-x)^{-1}d\lambda(x)=z^{-2/3}(z-R)^{-1/3}$, with the branch asymptotic to $1/z$ at infinity. One can verify this for real $z\gt R$ by substituting $x=Ry/(1+y)$ and then apply analytic continuation. In particular, on $(0,R)$ we have $\Re H(x+i0)=\alpha\lambda'(x)$.

For a real point $`b\notin[0,R]`$, put $d=1/H(b)$ and introduce the probability measure $`\mathrm d\lambda_b(x)=d\thinspace \mathrm d\lambda(x)/(b-x)`$. Its mean is $b-d$ and its Cauchy transform is $(1-dH(z))/(z-b)$. Let
```math
 J_b(s)=\log|b-s|-\int\log|x-s|\thinspace d\lambda_b(x)
            -\alpha\thinspace \lambda_b([s,R]).
```
This function is constant on $0\lt s\lt R$. Indeed, the principal value giving the derivative of the logarithmic potential is the real part of the new Cauchy transform, which cancels the derivatives of the other two terms. To justify differentiation at an interior point, it suffices to subtract the value of the density at that point in a neighborhood of it. Continuity at the endpoints follows from the integrability of the logarithmic singularities against the weights $x^{-2/3}$ and $(R-x)^{-1/3}$. For $s\gt R,\space s\ne b$,
```math
 J_b'(s)=\frac{d H(s)}{s-b},\qquad J_b(+\infty)=0.
```
Put $v=(b/(b-R))^{1/3}\gt 0$. Since $d=b/v$, integration gives
```math
 J_b(R)=-\mathrm{PV}\!\int_R^\infty \frac{d H(s)}{s-b}\thinspace ds
       =\mathrm{PV}\!\int_0^v \frac{3y}{1-y^3}\thinspace dy=C_0(v),
```
with the substitution $y=v(1-R/s)^{1/3}$. If $b\gt R$, the logarithmic singular parts agree on both sides of $b$, which justifies taking the principal value above.

Averaging the formula for the real part on the positive bank over $x$ with respect to $`\lambda_b`$ and using the tangent line as a lower bound gives
```math
 \int\log|1-b/s|\thinspace d\mu(s)
       \le b-d+.91+\int J_b(s)\thinspace d\mu(s).
```
We may interchange the integrals because $\omega(1)\lt \infty$, the logarithmic potential is continuous and bounded on compact intervals, and for $s\gt 2R$ the function $`\log|1-x/s|`$ is uniformly bounded.

For $b=-r$, take $R=3$. Then $d=-r/v$, and $`J_b`$ decreases on $s\gt R$. Hence
```math
 \omega(r)\le .91+r/v-r+C_0(v),\qquad v=(r/(r+3))^{1/3}.
```
The derivative of the right-hand side with respect to $r$ is $(1+3/r)^{1/3}-1\ge1/(1+r)$. Thus, after subtracting $\log(1+r)$, we obtain an increasing function with limit $.91+1+\tfrac12\log 3-\pi/(2\sqrt3)\lt 1.553$.

For $b=t$, take $R=t(1-u^{-3})$. On $R\lt s\lt t$, $`J_b`$ decreases, and on $s\gt t$ it increases to 0. Its integral with respect to $\mu$ is therefore at most $`P_+(t)C_0(u)`$. Substituting $d=t/u$ and identifying the left-hand side as $`t-A_+(t)`$ gives the second bound. This proves the claim.

**An angle bound for the inverse map.** For $a,b\gt 0$,
```math
                   0\lt \arg W'(a+ib)\le \pi/a . \qquad\text{(4)}
```
By (2), $W'$ has positive imaginary part, so its argument is a bounded harmonic function with boundary value zero on the negative half-line. On the positive half-line, the boundary value
```math
  \theta(t)=\arg z'(X(t))=\arg(X(t)+1+e^{X(t)}+i\pi)
```
decreases strictly to zero. The Poisson formula for bounded harmonic functions and monotone convergence give
```math
 \int_0^\infty\theta(t)dt
   =\lim_{b\to\infty}\pi b\arg W'(ib)=\pi .
```
The last equality follows from $b/(s-ib)\to i$ and dominated convergence in (2). Using the superlevel sets of $\theta$, write it as an integral of indicator functions of intervals $(0,L)$. For fixed $a,b$, we have
```math
 \int_0^L\frac{b\thinspace ds}{(s-a)^2+b^2}\le\frac{\pi L}{a}.
```
For $L\ge a$, simply extend the integral to the whole real line. For $L\le a$, the left-hand side is a convex function of $L$ on $`[0,a]`$ and vanishes at zero. A second application of the Poisson formula gives (4).

**Angle comparison.** For $A,v\gt 0$,
```math
        \arg W'(A+iv)\le\min\left\lbrace \frac{\pi}{A+v},\frac1v\right\rbrace . \qquad\text{(C2)}
```
The second bound follows immediately because the boundary argument integrates to $\pi$. Thus it suffices to consider $v\le A/(\pi-1)$. Using the same superlevel set decomposition of the boundary argument as above, we need only prove
```math
 \int_0^L \frac{v\thinspace dh}{(h-A)^2+v^2}\le \frac{\pi L}{A+v}.
```
For $0\lt L\le A$, the integral is convex in $L$ and hence at most $\pi L/(2A)$. For $L=A+u,\space u\ge0$, it is at most $\pi-\arctan(v/u)\le\pi-v/(u+v)$, with the value at $u=0$ understood by continuity. This suffices because
$v(A+v)\ge\pi v^2\ge\pi(v-u)(v+u)$.

### 3. A radial lower bound at the far end

We use this estimate only for $t\ge12$. Put $U(t)=1.553+\log(1+t)$. By (3), $X\ge XP\ge t-U(t)\gt 7.8$, so $P\gt .999$. For $y\ge2\pi P$, put $`r_{\ast}=-Z(-|w+iy|)`$. Then $`r_{\ast}\gt .6t`$. Indeed, evaluating at $t=12$ and comparing derivatives gives
```math
 XP\ge t-U(t)\gt .92t-3.2,\qquad .6t+U(.6t)\lt .674t+2.78.
```
Consequently,
```math
 |w+iy|^2\ge(XP)^2+(3\pi P)^2\gt
 (.92t-3.2)^2+9.4^2\gt (.674t+2.78)^2 .
```
For the last inequality, expanding the difference gives a quadratic with positive leading coefficient and negative discriminant. The claim now follows from $-W(-.6t)\le .6t+U(.6t)$.

## Appendix C. The seam integral

We use the local notation $a=\pi/2,\space w=-R e^{-iy},\space z=z(w)$ of Part II, Section 3. Here $R=a,\space 0\le y\le a$. We also write $`W_-(r)=-W(-r)=r+\omega(r)`$.

### 1. Real bounds for two parameters on the arc

Let $`\tau=y/a,\space h_0=1-\tau`$ and write $z=\chi-i\eta$. On $R=a$ we have
```math
 0\le\chi\le a\cos y,\qquad
 \pi-y+a\le\eta\le a(3.147-\tau).
```
Indeed,
```math
 F_b(a)+a\cos y+\log a=a\sin(ah_0)-\log(2+h_0-\cos(ah_0)).
```
Since $`\sin(ah_0)\ge h_0`$ and $`1-\cos(ah_0)\le a^2h_0^2/2`$, the first three terms of the exponential series show that this difference is nonnegative. Thus $\theta\ge a$, $\Re q\le0$, and $`e^\chi=|q|/a\ge(b+a)/a\ge1`$.

The chord bound for the sine gives $`1-\cos(ah_0)\ge h_0^2`$. We combine this with
```math
 \log(1+h_0+h_0^2)\ge h_0+h_0^2/2-2h_0^3/3,\quad
 a\sin(ah_0)\le a^2h_0-(a^4/6-a^6/120)h_0^3
```
where the first inequality follows by differentiation and the second by Taylor expansion. These estimates show that the difference above is less than $`.23a(1+h_0+h_0^2)`$. Indeed, $a^4/6-a^6/120\gt 2/3$, and it remains only to check that $`.361-1.107 h_0+.861h_0^2\gt 0`$. Since $`-F_b'(\theta)\ge b+a\ge a(1+h_0+h_0^2)`$ for $\theta\ge a$, we obtain $\theta\lt a+.23$, so $\eta=\pi-y+\theta$ satisfies the stated bounds.

### 2. Integral bounds for the individual terms

Write $`W_-(r)=-W(-r)=r+\omega(r)`$. By (2) of Appendix B, this function is strictly increasing and concave. On the negative bank we have the expansion
```math
 h(-r)=\sum_{m,n} c_{mn}D_{mn}(r),\qquad D_{mn}(r)=r^m W_-(r)^{-n},
 \quad c_{mn}\ge0,\quad p\le m\lt n,\quad n\ge p+K .
```
For any $s\gt 0$, set $`e=s W_-'(s)/W_-(s)\in(0,1)`$. Using the tangent line at $s$ as an upper bound gives
```math
 \int_0^\infty D_{mn}(r)\frac{dr}{r}
 \space \ge\space D_{mn}(s)\int_0^\infty\frac{u^{m-1}}{(1-e+eu)^n}\thinspace du
 =D_{mn}(s)\frac{\mathrm B(m,n-m)}{e^m(1-e)^{n-m}} .
```
It follows that
```math
 D_{mn}(s)\le C_n \int_0^\infty D_{mn}(r)\frac{dr}{r},\qquad
 C_n=\frac{(j/n)^j(1-j/n)^{n-j}}{\mathrm B(j,n-j)},\quad j=\lfloor n/2\rfloor .
```
To obtain this bound, maximize first over $e$ and then over $m$. In the second maximization, the ratio of consecutive terms is $A(m)/A(n-m-1)$, where $A(k)=(1+1/k)^{k+1}$ is decreasing. Moreover, $`C_{n+1}/C_n=A(\lfloor n/2\rfloor)/A(n)\lt 4/\exp(1)`$.

### 3. An explicit integral bound on the crosscut

Let $`\beta=.37,\space S=\sec(\beta a\tau),\space F=S^{1/\beta},\space v_0=3.147-\tau,\space Q=(v_0^2+\cos^2(a\tau))^{1/2}`$. Following the path used for the angle comparison in Part II down from a point on the arc to the negative bank gives $`|t|\le s`$, where $`W_-(s)=aF`$. Furthermore,
```math
 \frac{|dt|}{|t|}\le S\thinspace d v,\qquad
 v/\pi\ge\tfrac34\tau
```
by $`|dt|/|t|=\sec(\arg H_\zeta)\thinspace dv`$, (1) of Part II, and the linear comparison in Appendix A. Here $v$ is the harmonic coordinate of Part II. The terms with $\ell=0$ in the two kernels cancel. For $\ell\ge1$,
```math
 F\left|\frac{z}{z-2\pi i\ell}\right|\le\frac{FQ}{v_0+4\ell},
 \qquad
 F\left|\frac{-w}{-w-2\pi i\ell}\right|\le\frac{F}{\sin(a\tau)+4\ell}.
```
For the first bound, $(u^2+b^2)/(u^2+(b+4\ell)^2)$ is increasing in each variable on $0\le u\le1,\space b\ge2$. After substituting the upper bounds, drop $u^2$ from the denominator. For the second bound, it suffices to take the imaginary part of the denominator. Comparing terms as in Section 2, we find that $`J_{\ast}/H_{\ast}`$ is at most the supremum over $n\ge p+K$ of
```math
 \int_0^\pi I_n(\tau)\thinspace dv,\qquad
 I_n(\tau)=C_n S\sum_{\ell\ge1}
 \left[\left(\frac{FQ}{v_0+4\ell}\right)^n+
       \left(\frac{F}{\sin(a\tau)+4\ell}\right)^n\right].
```
The termwise comparison uses only $`|t|^m a^{-n}\le F^n D_{mn}(s)`$.

**Three endpoints suffice.** Each term of $`I_n`$ is log-convex in $\tau$. The reciprocals of both denominators are log-convex, and the second derivative of $\log F$ is at least $\beta a^2\gt .91$. Moreover,
```math
 (\log Q)''=\frac{1-a^2\cos(2a\tau)}{Q^2}
            -\frac{(2v_0+a\sin(2a\tau))^2}{2Q^4}\gt -.83 .
```
For $\tau\le1/2$, use $`v_0\ge2.647`$ and $`Q\ge v_0`$. For $\tau\ge1/2$, use the nonnegativity of the first term and $`v_0\ge2.147`$. Evaluating at the two endpoints shows that both ratios inside the brackets are less than $.57$. Since $`C_{n+1}/C_n\lt 4/\exp(1)`$, it follows that $`I_n`$ decreases with $n$.

It therefore suffices to take $n=4$. At $\tau=0,1/2,1$, the values of $`I_4`$ are less than $.0238,.0238,.0616$, respectively. To verify these bounds for each sum $`\sum_{\ell\ge1}(A/(B+4\ell))^4`$, apply the midpoint inequality for convex functions on each successive unit interval in $`[5/2,\infty)`$ to obtain the upper bound
```math
 \left(\frac A{B+4}\right)^4+\left(\frac A{B+8}\right)^4+
 \frac{B+10}{12}\left(\frac A{B+10}\right)^4 .
```
The piecewise linear interpolant $U(\tau)$ of the three bounds above is nondecreasing and, by convexity, is an upper bound. Using $v/\pi\ge.75\tau$ and integrating by parts, we obtain
```math
 \frac{J_{\ast}}{H_{\ast}}\le\int_0^\pi U(\tau)\thinspace dv
 \le\pi\left[\tfrac14 U(1)+\tfrac34\int_0^1 U(\tau)\thinspace d\tau\right]\lt .127 .
```
Here we use only that $\tau\mapsto v$ increases from 0 to $\pi$.


---

[Previous page](Part_II.md) | [Continue to Appendix D](Appendix_D.md) | [Complete source](Proof.txt)
