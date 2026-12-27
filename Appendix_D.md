# Total nonnegativity of the Eulerian triangle

**Anonymous AI-assisted draft.** The argument may contain a fatal error. It has had internal adversarial checks but no external peer review or end-to-end formal verification.

[Part I](Proof.md) | [Part II](Part_II.md) | [Appendices A-C](Appendices_ABC.md) | **Appendix D**

[Complete source](Proof.txt), lines 813-1213 in this section. See the [review notes](README.md) for the status of this draft.

## Appendix D. Constant-step differences

For $X=-x\gt 0$ we use (8) of Part II and the function $\mathcal F$ defined just before it. Here $w=P(X)(X+i\pi)$ and $t=Z(w)\gt 0$. Let $`W_-(r)=-W(-r)=r+\omega(r)`$. The path comparison and (3) of Appendix B give
```math
 2t-XP\le W_-(t)\le P\sqrt{X^2+\pi^2}\cos(.37\alpha(X))^{-1/.37}.
```
Extending this inequality to $X=0$ gives $`t_0\lt 1.28`$. Sections 1 and 2 below estimate the expansions with nonnegative coefficients directly. Section 3 also uses the formula for interior points outside the arc. Section 4 treats the unbounded real interval.

### 1. A uniform bound for the first pair of shifts on $X\ge0,\space t\le3$

On this interval, for $p\ge3$ we have
```math
 \int |\mathcal F(2\pi P)-\mathcal F(2\pi)|\thinspace dt/t
 \lt .148\int_0^\infty h(-r)\thinspace dr/r .
```
We first prove that
```math
 3\pi P\ge D(t):=\max\lbrace 4.71,\min(1.7t+2.54,1.12t+3.67)\rbrace .
```
The representation in Appendix B and the path comparison in Part II give
```math
 2t-XP\le t+\omega(t)\le
 P\sqrt{X^2+\pi^2}\cos(.37\alpha_X)^{-1/.37},\qquad
 \alpha_X=\pi/2+\arctan(X/\pi).
```
Thus $t\le P L(X)$, where $L$ is the arithmetic mean of $X$ and the product of the square root and the power of the cosine in the preceding display. The second derivative of this product is the product itself times $`1.37\pi^2\sec^2(.37\alpha_X)/(X^2+\pi^2)^2`$, so $L$ is positive, increasing and convex. Since $X=\log(P/(1-P))$ is increasing and convex for $P\ge1/2$, the product $P L(X)$ is also convex in $P$. At the three points $P=.5,.62,.75$ its values are less than $1.276,1.935,3.022$, respectively. Thus $1.7t+2.54\le9.42P$ on the first interval and $1.12t+3.67\le9.42P$ on the second. For $P\ge.75$ the claim follows from $t\le3$.

The expansions of $\Pi(-r)$ and $G$ with nonnegative coefficients reduce the proof to a termwise comparison for exponents $l\ge3,\space n=l+j,\space j\ge1$. Fix $\Re w=XP$ and let the imaginary part $y$ increase from $3\pi P+2k\pi$ to $\pi P+2\pi+2k\pi$. For the function $(XP+iy)^{-n}$, the ratio of the modulus of its derivative to the rate of decrease of its modulus is $\sqrt{1+(XP/y)^2}\le\sqrt{1+(X/(3\pi))^2}$. Since the intervals are disjoint, the sum of the integrals of the derivative modulus over them is at most
```math
 \sqrt{1+(X/(3\pi))^2}\left(P\sqrt{X^2+9\pi^2}\right)^{-n}
 \le (3\pi P)^{-n}\le D(t)^{-n}.
```
On the negative bank, taking the tangent to the right-hand side of $\omega(r)\le1.553+\log(1+r)$ at 2 gives $r+\omega(r)\le ar+c$, where $a=4/3,\space c=1.985$. The normalizing denominator is therefore at least
```math
 \int_0^\infty r^{l-1}(ar+c)^{-l-j}\thinspace dr=a^{-l}c^{-j}\mathrm B(l,j).
```
Thus the density of the normalized numerator with respect to $dt/t$ is at most
```math
 Q_{l,j}(t)=l\binom{l+j-1}{l}(at/D)^l(c/D)^j .
```
For fixed $l$, the ratio of successive terms in $j$ is $(1+l/j)c/D$, so a maximum is attained at $`j_l=1+\lfloor lc/(D-c)\rfloor`$. For fixed $j$ we have $`Q_{l+1,j}/Q_{l,j}=(1+j/l)at/D`$. Substituting $`j=j_{l+1}`$ gives the upper bound $(1+1/l)at/(D-c)$ for the ratio of successive maxima. For $l\ge4$ this bound is at most $5/(7.03-1.985)\lt 1$. In passing from 3 to 4, we have $`j_4`$ equal to 3 when $D\le3c$. In this case $t\le2.05$, so the ratio is at most $2at/D\lt 1$. When $D\gt 3c$ we have $`j_4=2`$, and the ratio is at most $5at/(3D)\lt 1$.

It therefore suffices to integrate the maximum for $l=3$. In the interiors of the four intervals determined by $0,217/170,1.425,113/58,3$, the values of $`j_3`$ are $3,3,2,2$, respectively. The corresponding integrals are strictly less than
```math
 .0354,\quad .0118,\quad .0361,\quad .0646.
```
Their sum is less than $.148$. All these comparisons involve only rational numbers. The constant piece can be integrated directly. On a linear piece $D=mt+b$, set $z=mt/(mt+b)$. Then $t^2D^{-3-j}dt=m^{-3}b^{-j}z^2(1-z)^{j-1}dz$, so we need only integrate polynomials of degrees two through four. This proves the bound.

### 2. The second and all subsequent pairs of shifts

Write $`M_0=H_{\ast}=\int_0^\infty h(-r)dr/r`$ and retain the constant-step function $\mathcal F$ of Part II. We restrict attention to $X\ge0,\space t\le12$. For $p\ge3$ we have
```math
 \int \sum_{\ell\ge2}
 \big|\mathcal F(2\pi\ell P)-\mathcal F(2\pi(\ell-1)P+2\pi)\big|
 \frac{dt}{t}
 \lt .060M_0.
 \qquad\text{(T)}
```
The definition of $\mathcal F$ still includes the factor $\Pi(t)(-t)^p$. In this section we use only the integral $`H_{\ast}`$ on the negative bank to bound the individual terms.

#### 1. Individual terms, tangents and grouping

Expand $\Pi(-r)$ and $G$ in series with nonnegative coefficients, omitting zero terms, and use $`|\Pi(t)|\le\Pi(-t)`$. Each term corresponds to
```math
 m=p+j\ge3,\qquad n\ge p+K\ge m+1,\qquad
 I=\int_0^\infty \frac{r^m}{(-W(-r))^n}\frac{dr}{r}.
```
It suffices to prove the same relative bound for every term. The two-bank beta average bound $\omega(r)\le1.553+\log(r+1)$ and the tangent to $\log(r+1)$ at $r=8$ give
```math
 -W(-r)\le\alpha r+\delta,\quad \alpha=10/9,\quad\delta=2.87,\quad
 I\ge\alpha^{-m}\delta^{m-n}\mathrm B(m,n-m).
```
In what follows, $B$ denotes the modulus of the shifted point. For $B\gt \delta$, write $`R=(B-\delta)/\alpha,\space e=1-\delta/B,\space P_{mn}=e^m(1-e)^{n-m}/\mathrm B(m,n-m)`$. Then
```math
 \frac{nt^m}{B^{n+1}I}\le (t/R)^m\frac{m}{B-\delta}P_{m+1,n+1}.
```
Here $`nP_{mn}=mP_{m+1,n+1}/e`$. We also have
```math
 P_{mn}\le\sqrt{\frac{m}{2\pi}\left(1-\frac{e}{1+e/m}\right)} .
 \qquad\text{(1)}
```
Indeed, first maximize over all integers $n\gt m$. Since $`P_{m,n+1}/P_{mn}=n(1-e)/(n-m)`$, the maximum is attained at an index satisfying $n\le m/e+1$. For any fixed $n$, we bound the value by its maximum over the parameter, attained at $e=m/n$. Stirling's upper bound for the binomial coefficient then gives $`P_{mn}\le\sqrt{m(1-m/n)/(2\pi)}`$. This bound follows directly from the positivity and monotone decrease of the logarithmic remainder in Stirling's formula. The latter also follows by writing the difference of successive remainders as $(n+\tfrac12)\log(1+1/n)-1\gt 0$.

Denote the shifts within $\mathcal F$ by $2\pi i k$ and group the terms by $h=\ell+k\ge2$. For fixed $h$, the integration intervals between the two real arguments in each pair join end to end, from $2\pi hP$ to $2\pi(P+h-1)$. Estimating each term by its derivative along the segment, we find that the total contribution divided by $I$ is at most
```math
 \sum_{h\ge2}\int_0^1
 \frac{2\pi(h-1)(1-P)nt^m}{I\thinspace |XP+i\pi((2h+1)P+2(h-1)(1-P)s)|^{n+1}}\thinspace ds .
 \qquad\text{(2)}
```
For fixed $t$ the right-hand side decreases as a function of $X$, since both the real and the imaginary parts in the denominator increase. We may therefore replace $X$ by a lower bound depending on $t$.

#### 2. Formulas for all four intervals

Choose the following five nodes for $X$.
```math
 (X_0,\ldots,X_4)=(0,1,2.5,4.5,7.5).
```
We construct two log-linear interpolants. The upper bound $T(X)$ lets us replace $X$ in (2) by a smaller value. The lower bound $`R_{\ast}(X)`$ estimates the radius on the negative bank corresponding to $`B_2`$. First compute both endpoint values separately on each interval $`[a,b]`$, with midpoint $q$. At each common endpoint take the larger of the upper bounds and the smaller of the lower bounds.

**Verification of the upper bound.** The representation in Appendix B gives $\omega(t)\ge t-XP$, while the path comparison gives $`t+\omega(t)\le P\sqrt{X^2+\pi^2}\cos(.37\alpha_X)^{-1/.37}`$, where $`\alpha_X=\pi/2+\arctan(X/\pi)`$. Thus on the first interval the actual value of $t$ is at most $P L(X)$, where
```math
 L(X)=\big(X+\sqrt{X^2+\pi^2}\cos(.37\alpha_X)^{-1/.37}\big)/2.
```
This function is convex. The second derivative of the product of the square root and the power of the cosine in parentheses is the product itself times $`1.37\pi^2\sec^2(.37\alpha_X)/(X^2+\pi^2)^2`$. On the last three intervals we use the positive-bank estimate from the lemma on beta averages on the two banks and set $`L(X)=u[X+.91(1+e^{-X})+v]`$. Take $u=1.65,1.30,1.15$, respectively, and $`v=C_0(u)`$. Each of these choices of $L$ is also convex.

Replace $L$ by its chord and take the tangent at the midpoint to the logarithm of the resulting product. Since $\log P$ and the logarithm of a positive affine function are both concave, the resulting upper bound has endpoint values
```math
 P(q)\frac{L(a)+L(b)}2
 \exp\left[\pm\left(\frac{b-a}2(1-P(q))
           +\frac{L(b)-L(a)}{L(b)+L(a)}\right)\right].
```
These give the two endpoint data for the upper interpolant.

**Verification of the radius and ratio bounds.** Put $`B_h=P\sqrt{X^2+(2h+1)^2\pi^2}`$ and $`R_h=(B_h-\delta)/\alpha`$. Use the tangent lower bound
```math
 B_2\ge B_{\ast} =P(X)\frac{25\pi^2+qX}{\sqrt{25\pi^2+q^2}} .
```
The function $`\log(B_{\ast}-\delta)`$ is concave because it is the sum of $\log P$ and the logarithm of the positive concave function $(25\pi^2+qX)/\sqrt{25\pi^2+q^2}-\delta(1+e^{-X})$. Using the values of $`(B_{\ast}-\delta)/\alpha`$ at $a,b$ as the two endpoint values of the lower interpolant therefore gives $`R_2\ge R_{\ast}(X)`$. On this interval take $`e_0=1-\delta/B_{\ast}(a)`$, so that $`1-\delta/B_h\ge e_0`$. Convexity of the square root expression as a function of $h$ also gives
```math
 R_h/R_2 \ge 1+c(h-2),\qquad
 c=\frac{2\pi}{\sqrt{b^2+25\pi^2}-\delta(1+e^{-b})}
              \frac{5\pi}{\sqrt{b^2+25\pi^2}}.
```
**Use of the bounds.** After combining the endpoint values as above, increase the last value of $T$ to 12. Denote the resulting nodal values by $`T_i,\mathcal R_i`$ and interpolate their logarithms linearly between successive nodes. The approximations below serve only to locate the nodes for ease of verification. The calculations use the formulas above.
```math
 T_i\simeq(1.347,3.052,5.772,8.281,12),\qquad
 \mathcal R_i\simeq(4.482,7.761,10.621,11.908,13.023).
```
Thus $T$ is increasing and $`T\lt R_{\ast}`$. For $`t\le T_0`$ set $X$ in (2) equal to 0. For $`T_0\lt t\le12`$ use the solution of $T(X)=t$. Since $T$ bounds the actual function $t(X)$ from above, the chosen $X$ does not exceed its true value, even when that value lies beyond the last node.

#### 3. Summation and integration

On each interval $`[a,b]`$, the tangent bound shows that the modulus in (2) is at least $`B_h(1+\eta s)`$, where
```math
 \eta=\frac{.4 e^{-b}}{1+(b/(5\pi))^2}.
```
Indeed, the relative slope is $2(h-1)e^{-X}/((2h+1)(1+(X/((2h+1)\pi))^2))$. Write $D=4$. The extra factor from integration along the segment is therefore at most $A(\eta)=(1-(1+\eta)^{-D})/(D\eta)$. We also have
```math
 \sum_{k\ge0}\frac{k+1}{(1+ck)^D}\le
 Q_D(c)=1+\frac{2}{(1+c)^D}
 +\frac1{c^2}\left(\frac{v^{2-D}}{D-2}
                    -(1-c)\frac{v^{1-D}}{D-1}\right),\qquad v=1+1.5c.
```
For $k\ge2$ we use the midpoint integral bound for a convex function. The second derivative is positive because $(D+1)c(k+1)-2(1+ck)\gt 0$ for $k\ge1.5$.

Let $`k=t/R_{\ast}(X)\lt 1`$ and $l=\max(3,-1.5/\log k)$. By (1), together with $`e\ge e_0`$, $m+1\ge D$, $`2\pi(1-P)/(B_2-\delta)\le .4e^{-X}/e_0`$ and $m\sqrt{m+1}\le m^{3/2}\sqrt{D/3}$, the expression in (2) is at most
```math
 J(X,t)=\frac{.4}{e_0}\sqrt{\frac{1-e_0/(1+e_0/D)}{2\pi}}
 Q_D(c) A(\eta)\sqrt{D/3}\space e^{-X} l^{3/2} k^l .
```
Here $`\sup_{m\in\mathbb Z,\space m\ge3}m^{3/2}k^m\le\sup_{v\in\mathbb R,\space v\ge3}v^{3/2}k^v=l^{3/2}k^l`$. On each interpolation interval, when $t=T(X)$, each term $e^{-X}k^v$ with fixed real $v$ is the exponential of an affine function of $\log t$, so the supremum is convex. The integral over the interval is therefore bounded by the arithmetic mean of the two endpoint values of $J$ times $`\log(T_{i+1}/T_i)`$. For $`t\le T_0`$ we have $l=3$. Using the parameters of the first interval with $\eta$ set equal to $.4$ gives the bound $`J(0,T_0)/3`$.

The integral over the initial interval $`t\le T_0`$, evaluated with $X=0$, is less than $.008$. Substitution into the original formulas gives trapezoidal bounds for the four intervals that are strictly less than the following values, respectively.
```math
 .027,\qquad .017,\qquad .005,\qquad .002 .
```
Including the initial interval, the sum is less than $.059$, proving (T).

### 3. The first pair of shifts on the middle interval

Normalize so that $M=1$. We prove that
```math
 \int_{3\le t\le12,\space X\ge0}|\mathcal F(2\pi)-\mathcal F(2\pi P)|\thinspace \frac{dt}{t}\lt .145.
```
We estimate the derivative on $2\pi P\le y\le2\pi$. When the presence of many real roots weakens the estimate from the interior formula, it simultaneously strengthens the estimate on the negative bank.

#### 1. Geometric quantities

Let $`b=w+iy,\space u=Z(b)=t+\delta+iY,\space D=\log(|u|/t),\space s=\delta/Y`$. Along the upward vertical ray from $w$, the function $\Re Z$ is strictly increasing. Since $\arg W'(Z)\le\pi/t\lt \pi/2$, the coordinate $Y$ also increases. The ray lies in the exterior domain because the real part of the curve is strictly increasing for $X\gt 0$ and is nonpositive for $X\le0$. Suppose $`t\in[A,B]`$. Subsection 5 explains how to ensure $`X\gt x_0`$. Set
```math
 P_0=P(x_0),\quad b_0=P_0\sqrt{x_0^2+9\pi^2},\quad h_0=2\pi(1-P_0),
 \quad r_0=(b_0-2.19)/1.25,\quad R_0=r_0/B.
```
We have $`|b|\ge b_0,\space \Im b\le3\pi`$, and the two arguments in the difference are at most $`h_0`$ apart. The integral representation of the inverse map gives
```math
 \pi(3P_0-1)=:H\le Y\le 3\pi,\qquad Y\ge H+\arctan(Y/(t+\delta)),
```
since each $-\arg(1-u/v)$ with $v\gt 0$ is at most $\pi-\arg u$.

For $A\lt 4$ take $l=1.5$, and otherwise take $l=2$. Set
```math
 I=\left\lbrace \begin{array}{ll}
 \tfrac l2(\tan(\pi/A)+\tan(\pi/(A+l))),& A\lt 4,\\
 A\tan(\pi/A)\log(1+l/A),& A\ge4,
 \end{array}\right.
 \qquad L(v)=I+\log(v/l)+.28/l^2 .
```
Here $Y\ge H\gt 3.8\gt l$. By $d\Re Z/dY=\tan\arg W'(Z)$ and the angle bound (C2), the increase in the real part from 0 to $l$ is at most $I$. For the two cases we use, respectively, the trapezoidal bound for the convex function $\tan(\pi/(A+v))$ and the monotonic increase of $\tan z/z$. Beyond this point we use $\tan(1/v)\le1/v+.56/v^3$, which follows from the positive coefficients of the power series for the tangent and the inequality $\tan1\lt 1.56$. Thus
```math
 \delta\le L(Y)\le L_{\ast}=L(3\pi),\quad Y\ge Y_{\ast}=H+\arctan\frac{H}{B+L_{\ast}},
 \qquad s\le S_{\ast}=L(Y_{\ast})/Y_{\ast},\quad Y/t\ge z=Y_{\ast}/B .
```
Here $L(v)/v$ decreases for $`v\ge Y_{\ast}`$ because $`L(Y_{\ast})\gt 1`$.

#### 2. Two quantities controlling all the roots

If any root equals $t$, the difference vanishes. Otherwise set
```math
 a=p+\#\lbrace \rho_\nu\lt t\rbrace ,\quad B_{\ast}=\sum_{\rho_\nu\gt t}\log\frac{r_0+\rho_\nu}{\rho_\nu-t},
 \quad L_u=(t/|u|)^p|\Pi(t)/\Pi(u)|,\quad
 L_r=(t/r_0)^p|\Pi(t)|/\Pi(-r_0).
```
For any $`r_0\gt 0`$, comparison one root at a time gives
```math
 \log L_r\le -a\log(r_0/t)-B_{\ast},\quad m_0=p+\sum_\nu\frac{r_0}{r_0+\rho_\nu}\le a+B_{\ast},
 \qquad \log L_u\le-aD+B_{\ast}\phi ,
```
```math
 \phi=\frac{\delta}{t+r_0}
 +\min\left(\frac{s^2}{1+s^2},\frac{s^2}{4(1-s^2)}\right). \qquad\text{(C1)}
```
Here $0\lt s\lt 1$. For roots less than $t$, use $`|u-\rho|/(t-\rho)\ge |u|/t`$. For $\rho\gt t$, set $`h=\rho-t,\space x=\delta/h,\space b_{\ast}=\delta/(t+r_0),\space c=(1-s^2)/s^2`$. We need only consider the case
```math
 1\gt F_{\ast}=\frac{|u-\rho|^2}{h^2}=1-2x+(2+c)x^2\ge e^{-2x}+cx^2.
```
Then $`\log F_{\ast}+2x\ge F_{\ast}-e^{-2x}\ge cx^2`$. Using $`\log(1+x/b_{\ast})\ge2x/(2b_{\ast}+x)`$ gives
```math
 \frac{\log(h/|u-\rho|)}{\log(1+(t+r_0)/h)}
 \le(1-cx/2)(b_{\ast}+x/2)\le b_{\ast}+\min(x/2,1/(4c)).
```
Since also $x/2\le s^2/(1+s^2)$, the claim follows.

#### 3. Cauchy's formula for a small logarithmic sum over the roots

Suppose $`B_{\ast}\le Qa`$, with $Q$ as in Subsection 5. Set
```math
 c_{\ast}=\min\left(\frac{S_{\ast}}{1+S_{\ast}^2},\frac{S_{\ast}}{4(1-S_{\ast}^2)}\right),
 \quad F(d)=\tfrac12\log((1+d)^2+z^2)
 -\tfrac32 Q\left(\frac d{1+R_0}+c_{\ast}\min(S_{\ast},d/z)\right).
```
Since $a/(a-1)\le3/2$, we have
```math
 D-\frac{a}{a-1}Q\phi\ge F(\delta/t)\ge
 g:=\min\lbrace F(0),F(S_{\ast}z),F(L_{\ast}/A)\rbrace -\frac{(z-1)_+^2}{16}.
```
The last step uses only concavity. On $0\le d\lt z-1$ replace the logarithmic term by its tangent at $z-1$ to obtain a lower bound that is concave on the entire interval. Since the original second derivative is at most $1/8$, this costs at most $`(z-1)_+^2/16`$. After subtracting the affine term on each of the two pieces, we need only compare the endpoint values.

Set $`F_0(u)=f_{\mathrm{out}}(u)/u`$. Cauchy's formula outside the arc and its derivative give, respectively,
```math
 |F_0(u)|\le1.06/(\pi Y),\qquad |F_0'(u)|\le1.06/(\pi Y^2).
```
In the derivative formula the reciprocal distance is replaced by its square. Since $`\Re u\ge t\ge t_0`$, the distance to the upper arc is at least $`|u|-t_0\ge\sqrt{t_0^2+Y^2}-t_0`$. By $`Y\gt 4.31,\space t_0\lt 1.28,\space J_{\ast}\lt .13`$, the correction factor for the upper arc is at most $\sqrt{1+(1.28/4.31)^2}+1.28/4.31\lt 1.35$, and that for the reflected arc is at most 1. Thus $1+.13(1.35^2-1)/2\lt 1.06$.

For $\rho\gt t$, the estimate $\log(1+x)\ge 2x/(2+x)$ and the Cauchy-Schwarz inequality give
```math
 \frac{Y}{|u-\rho|\log(1+(t+r_0)/(\rho-t))}
 \le \sqrt{\left(\tfrac12+\frac{\delta}{t+r_0}\right)^2+
                  \left(\frac Y{t+r_0}\right)^2}
 \le\kappa:=\sqrt{(\tfrac12+L_{\ast} /(A+r_0))^2+(3\pi/(A+r_0))^2}.
```
Here it suffices to substitute $\rho-t=(\rho-t-\delta)+\delta$. For $\rho\lt t$ use $`|u-\rho|\ge Y`$. Since $\Re W'(u)\ge1-1/(2Y)$, differentiating
$`\mathcal F(y)=(-t)^p\Pi(t)uF_0(u)/((-u)^p\Pi(u))`$ gives
```math
 |\mathcal F'(y)|\le\frac{1.06}{\pi(Y-.5)}
 \left[(p-1)+\frac{|u|}Y(1+a-p+\kappa B_{\ast})\right]L_u.
```
Substituting $p=3$ in the square brackets can only increase the bound. Using $`e^D L_u\le e^{-(a-1)g}`$ gives
```math
 |\mathcal F'(y)|\le\frac{1.06\thinspace e^{-(a-1)g}}{\pi(Y_{\ast}-.5)}
 \left[\frac2{\sqrt{1+z^2}}+\frac{a-2+\kappa Qa}{z}\right].
```
Set $E(v)=1$ for $v\ge1$ and $E(v)=e^{v-1}/v$ for $0\lt v\lt 1$. On each of the chosen intervals $2z/\sqrt{1+z^2}+\kappa Q\ge1$, so the bracketed expression divided by $a-1$ is nonincreasing in $a$. Maximizing $(a-1)e^{-g(a-1)}$ over real $a\ge3$ gives the first bound
```math
 U_C=\frac{1.06 e^{-2g}E(2g)}{\pi(Y_{\ast}-.5)}
 \left[\frac2{\sqrt{1+z^2}}+\frac{1+3\kappa Q}{z}\right].
```

#### 4. The beta integral for a large logarithmic sum over the roots

Suppose $`B_{\ast}\gt Qa`$. At $r=3$ take the tangent to $\log(1+r)$ to obtain $`W_-(r)\le1.25r+2.19`$. Applying the estimate for individual terms from the preceding section with $`e=1-2.19/b_0\gt .68`$ and $m\ge3$ gives
```math
 n\thinspace r_0^m b_0^{-n-1}\le
 \frac{.65\thinspace  m\sqrt{m+1}}{\sqrt{2\pi}(b_0-2.19)}
 \int_0^\infty D_{mn}(r)\thinspace \frac{dr}r ,
```
Here $\sqrt{1-.68/(1+.68/4)}\lt .65$. For the series defining $\mathcal F$, the term with index $k$ involves the modulus $`|b+2\pi i k|`$. On $`X\ge x_0,\space y\ge2\pi P`$ this modulus is bounded below by $`P_0\sqrt{x_0^2+(3+2k)^2\pi^2}`$, which is at least $`b_0(1+.46k)`$ since $`x_0\le6`$. Thus summing the derivatives introduces only the extra factor
```math
 \sum_{k\ge0}(1+.46k)^{-5}\le1+\frac{1.23^{-4}}{4\cdot.46}\lt 1.24.
```
Normalize the weights $`c_{mn}r_0^m b_0^{-n}n`$ to form a probability distribution. Since $`c_{mn}`$ is a product of two coefficients, the mean of $m$ is exactly $`m_0`$. Rewrite the preceding estimate for an individual term as a lower bound for the integral. Applying Jensen's inequality to the convex function $1/(m\sqrt{m+1})$ and using $`H_{\ast}\le1`$ gives
```math
 |\mathcal F'(y)|\le \frac{.82}{\sqrt{2\pi}(b_0-2.19)}
 L_r\thinspace m_0\sqrt{m_0+1} .
```
First use $`m_0\le a+B_{\ast}`$. Then, since $`(a+B_{\ast})\sqrt{a+B_{\ast}+1}\thinspace e^{-B_{\ast}}`$ decreases with $`B_{\ast}`$, evaluate it at $`B_{\ast}=Qa`$. Write $`q=Q+\log R_0\gt 0`$ and bound $\sqrt{1+1/((1+Q)a)}$ from above by its value at $a=3$. Maximizing $a^{3/2}e^{-qa}$ over real $a\ge3$ gives the second bound
```math
 U_R=\frac{.82\thinspace e^{-3q}E(2q)^{3/2}}{\sqrt{2\pi}(b_0-2.19)}
 \thinspace 3(1+Q)\sqrt{3(1+Q)+1}.
```

#### 5. Combining the estimates

Take $`[A,B]`$ to be each interval between successive nodes in the table below. Throughout, use
```math
 x_0=\max(.65A-.9,\space .8A-2),\qquad
 u_{\ast}=1+\frac1{A-1.5},\qquad
 Q=\min(2/3,(1+A)/10).
```
Substitution of $`x_0,u_{\ast}`$ into the positive-bank upper bound of Appendix B gives a value strictly less than $A$, so $`X\gt x_0`$. Evaluating the formulas above on each interval gives $`Y_{\ast}\gt 4.31,\space S_{\ast}\lt .73,\space L(Y_{\ast})\gt 1,\space g\gt .12,\space q\gt .14`$ and $2z/\sqrt{1+z^2}+\kappa Q\gt 1$. The table combines the two bounds for the derivative.

|$`[A,B]`$|$`[3,3.5]`$|$`[3.5,4]`$|$`[4,5]`$|$`[5,6]`$|$`[6,8]`$|$`[8,10]`$|$`[10,12]`$|
|---|---:|---:|---:|---:|---:|---:|---:|
|Upper bound for $`h_0\max(U_C,U_R)`$|.255|.160|.155|.092|.086|.028|.010|

For example, on the first interval $`x_0=1.05,\space u_{\ast}=5/3,\space Q=.4`$. The formulas above give $`4.319\lt Y_{\ast}\lt 4.320`$, $.395\lt g\lt .396$ and $.499\lt q\lt .501$. The two derivative bounds multiplied by $`h_0`$ are less than $.252,.236$, respectively. Multiplying the bound in each column by $\log(B/A)$ and summing gives a total less than $.145$.

### 4. The far tail and a pointwise bound on the negative bank

Again normalize so that $M=1$. We prove that
```math
 \int_{12}^\infty |\mathcal E(t)|\thinspace \frac{dt}t\lt .006.
```
We first record two estimates for repeated use. Write $`m(r)=p+\sum_\nu r/(r+\rho_\nu)`$. If $`\rho_\nu=t`$ for some index, the entire difference vanishes, so we can exclude this case when estimating differences below.

**The negative bank and the derivative.** For every $r\gt 0$, the tangent method of Appendix C and (1) of Section 2 give
```math
 h(-r)\le\sqrt{m(r)/(2\pi)}\thinspace H_{\ast}.
```
Indeed, the integral of $`D_{mn}(r)`$ is bounded below by $`\sqrt{2\pi/m}\thinspace D_{mn}(r)`$. After normalizing the weights $`c_{mn}D_{mn}(r)`$, the mean of $m$ is $m(r)$. It suffices to apply Jensen's inequality to $1/\sqrt m$.

Take $t\ge12$ and $y\ge2\pi P$, and retain the notation $b,u,Y,\delta$ of Section 3. In (C1) take $`r_0=r=-Z(-|b|)`$. By Section 3 of Appendix B, $r\gt .6t$. The inverse-map representation and the angle bound (4) of Appendix B, applied along the upward vertical ray as in Section 3, give $Y\gt 6$ and $0\lt \delta/Y\le\tan(\pi/t)\le3.25/t$. Since $r\gt 7.2$, we have $`|b|=W_-(r)\lt 1.52r`$.

Using the tangent to $`W_-`$ at $r$, take $`e=rW_-'(r)/|b|\ge r/|b|`$. The recurrence for the beta function in Section 2 gives
```math
 nD_{mn}(r)/|b|\le\frac{m\sqrt{m+1}}{\sqrt{2\pi}\thinspace r}
 \int_0^\infty D_{mn}(s)\frac{ds}{s}.
```
Summing the derivatives over the shifts introduces only the extra factor
```math
 \sum_{k\ge0}(1+4\pi^2 k^2/|b|^2)^{-5/2}
 \le1+\frac{|b|}{2\pi}\int_0^\infty(1+x^2)^{-5/2}dx
 \le1+|b|/9 .
```
Thus $`(1+|b|/9)/(\sqrt{2\pi}\thinspace r)\lt 1/8`$. As in Section 3, we may apply Jensen's inequality to $1/(m\sqrt{m+1})$ or first use $`|\Pi(t)|\le\Pi(-t)`$ and then estimate term by term. These give, respectively,
```math
 |\mathcal F'(y)|\le \tfrac18 L_r\thinspace m(r)\sqrt{m(r)+1},\qquad
 |\mathcal F'(y)|\le\tfrac18\sup_{m\in\mathbb Z,\space m\ge3}m\sqrt{m+1}(t/r)^m .
```
When $r\ge5t/4$, the second bound is at most $2(t/r)^3$. Indeed, the ratio of successive terms shows that $m\sqrt{m+1}(4/5)^{m-3}$ attains its maximum over the integers $m\ge3$ at 6, and this maximum is less than 16.

**Remaining cases.** Suppose $.6t\lt r\lt 5t/4$. Define $`a,B_{\ast}`$ as in Section 3 and set $Q=.4+\max(0,\log(t/r))\lt 1$. When $`B_{\ast}\gt Qa`$, the first bound is at most
```math
 \tfrac18(2a)\sqrt{2a+1}\thinspace e^{-.4a}\lt 1.
```
As before, first use monotonicity in $`B_{\ast}`$, then apply $2a+1\le7a/3$ and use the maximum of $a^{3/2}e^{-.4a}$.

When $`B_{\ast}\le Qa`$, set $v=Y/t,\space z=\delta/t$. We have $`v\le |b|/t\le5/4+U(5t/4)/t\lt 1.8`$, where $U(r)=1.553+\log(1+r)$. Hence $z\le(3.25/t)v\lt .5$. By (C1),
```math
 \phi\le z\left(\frac1{1.6}+
 \frac{3.25}{4\cdot6\lbrace 1-(3.25/12)^2\rbrace }\right)\lt .8z .
```
Also,
```math
 D=\log(1+z)+\tfrac12\log(1+v^2/(1+z)^2)
 \ge .8z+\tfrac18v^2 .
```
For the first term use $\log(1+z)\ge2z/(2+z)$. For the second, take the chord of $\log(1+v^2/2.25)$ as a function of $v^2$ on $`[0,1.8^2]`$. Thus $`L_u\le e^{-av^2/8}`$. Returning to the first estimate obtained by differentiating $\mathcal F$ in Section 3, we may now take
```math
 \kappa=\sqrt{(\tfrac12+\delta/(t+r))^2+(Y/(t+r))^2}\lt 1.5,\qquad
 |u|/Y\le\sqrt{(t/6+3.25/t)^2+1}\lt .22t .
```
Using $a e^{-av^2/8}\le8/(\exp(1)v^2)$ gives
```math
 |\mathcal F'(y)|\le\frac{1.06}{5.5\pi}(.22t)\cdot2.5\thinspace \frac{8t^2}{36\exp(1)}
 \lt \frac{t^3}{300}.
```
This upper bound also covers the two preceding cases.

**Summation.** For $\ell\le t/4$ use the uniform derivative bound. For $\ell\gt t/4$ we have $\ell\ge4$, and throughout the shift interval
```math
 |b|\ge(2\ell+1)\pi P\gt 5\ell+U(5\ell)
```
since $P\gt .999$ and we can check the inequality at 4 and then compare derivatives. Thus $r\gt 5\ell\gt 5t/4$, so we can use $2(t/(5\ell))^3$. Since $`\sum_{\ell\gt t/4}\ell^{-3}\le1/(2(t/4-1)^2)\le18/t^2`$ and the separation in each pair is at most $2\pi e^{-X}$, we obtain
```math
 |\mathcal E(t)|\le2\pi e^{-X}(t^4/1200+.288t).
```
Using $e^{-X}\le e^{U(t)-t}\le5.2t e^{-t}$, we bound the integral by
```math
 10.4\pi e^{-12}\left(29688/1200+.288\cdot13\right)\lt .006 .
```
This proves all the error bounds in Section 5 of Part II. $\square$

## Checking the estimates by hand

Treat terminating decimals as rational numbers. Use the original formulas for each interval. Approximations help locate the relevant values and should never be used as exact inputs. None of the tables enumerates minors by order, position or number of rows. The following procedures suffice for the scalar comparisons in the appendices.

* For logarithms, first remove an integer power of 2 and put $u=(x-1)/(x+1)$. For $1\le x\le2$, the first $m$ terms for $\log x$ sum to $`2\sum_{k=0}^{m-1}u^{2k+1}/(2k+1)`$. The remainder is nonnegative, vanishes at $x=1$, and is positive for $x\gt 1$. It is at most $2u^{2m+1}/((2m+1)(1-u^2))$. Use the same formula for $\log 2$.
* For exponentials, halve the argument repeatedly until its absolute value is at most $1/2$. Bound the Taylor remainder by twice the absolute value of the first omitted term and recover the result by repeated squaring. For sine and cosine, use the alternating series once the terms decrease in absolute value. For the arctangent, use the half-angle identity to reduce the absolute value of the argument to at most $1/3$. Compare square roots by squaring. For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$.
* Appendix C checks three endpoint values only for $n=4$. In Appendix D, Section 1 reduces to four integrals of rational functions, Section 2 uses four intervals, Section 3 uses seven intervals and Section 4 uses a single tail estimate. Analytic inequalities cover the interior of every interval without sampling.

**More generous bounds for hand calculations.** To check just the conclusion, replace the three endpoint bounds in Appendix C by $.024,.024,.063$. The seam bound remains below $`.13H_{\ast}`$. The four bounds in Appendix D, Section 1 can be relaxed to $.036,.012,.037,.065$, giving a sum strictly below $`.15H_{\ast}`$. For the seven bounds in Section 3 one can use
```math
 .26,\quad .16,\quad .16,\quad .10,\quad .09,\quad .03,\quad .01 .
```
After multiplying each bound by its corresponding $\log(B/A)$ and summing, the result is still below $.15$. Retaining the bounds in Sections 2 and 4 gives a total for the five terms of less than
```math
 (.13+.15+.06+.15+.006)M=.496M\lt \tfrac12 M.
```
Accordingly, replace $.972$ at the end of Part II, Section 5 by $.992$, and $.028$ in (11) of Section 6 by $.008$. The rest of the argument is unchanged.

**Review status.** This is a proposed derivation, from the infinite kernel of row relations to the original matrix and the strict positivity criterion. The two endpoints and the seam in the piecewise Cauchy formula, the logarithmic potential average in Appendix B, the mixed-root estimate in Appendix D, Section 3, and the limiting argument in Part I especially merit independent scrutiny. An error in any one of these steps could invalidate the conclusion.


---

[Previous page](Appendices_ABC.md) | [Return to the beginning](Proof.md) | [Complete source](Proof.txt)
