# Supplementary calculations for the earlier approach

> **Unverified AI-assisted material.** These notes document an optional computation. The [current manuscript](Proof.md) has a different proof of the sign assertion at every layer. No step in that argument requires this appendix. The review caveats in the [README](README.md) apply here as well.

The label F is retained to identify the calculation in the older programs. Part I, equations (2) and (4), and the first-failure construction have the same notation in the current text. The letter F in the calculations below denotes the translated coefficient array. The six older scalar checks in the Python runner were for separate analytic estimates and are outside this appendix.

## Appendix F. Integer certificates for layers 1 through 64

For each layer, we start at the smallest admissible index and verify the required matrix inequalities on every tail. The accompanying [direct certificate program](A/direct.py) uses only the Python standard library.

**Theorem.** In the notation of Part I, all pairs of indices satisfying
```math
                 1\le d\le64,\qquad j\ge0
```
have $`g_d[j]\gt 0`$. In this appendix $d$ is the layer and $a=d+1$ plays the role of $p$ in Part II. The program variable **p** denotes $d$ in the notation of this appendix.

### 1. Reduction from the kernel of row relations to all tails of a single infinite matrix

Suppose that the first failing layer $d$ is in this range and that its last failing index is $j$. Set
```math
       w_j=g_d[j],\qquad y_\ell=b_{j+d+\ell-1}.
```
Taking the coefficient of $u^k$ in (4) of Part I immediately gives
```math
      w_j E(j,k)=\sum_{\ell\ge1}(-1)^{\ell-1}
                y_\ell E(j+d+\ell-1,k)\qquad(k\ge j),
```
where $`y_\ell\gt 0`$. By (2) of Part I and the fact that $`((-1)^m b_m)_m\in\mathcal K_d`$, we have $`\log y_\ell\le-\tfrac12(\log\gamma)\ell^2+O(\ell)`$ with
$\gamma=(2a+1)/(2a-1)$.

Write $`P_m(z)=\sum_k E(m,k)z^k`$ and set
```math
 F(m,k)=[z^k]P_m(1+z)
       =(m+1-k)!\left\lbrace \begin{matrix}m+1\\m+1-k\end{matrix}\right\rbrace
           \quad(0\le k\le m),
```
and take all other entries to be zero. The Eulerian recurrence gives
```math
       F(m,k)=(m+1-k)(F(m-1,k)+F(m-1,k-1)),\qquad F(0,0)=1,
```
This also proves the formula in terms of Stirling numbers above. Right multiplication by the Pascal matrix preserves the row relation above with $E$ replaced in both places by $F$. Indeed, each column $k\ge j$ uses only original columns of index at least $j$. The sum of row $m$ of $F$ is at most $2^m(m+1)!$, so we may interchange the sums. This argument makes no assumption that individual minors retain their signs under translation.

Define the following rational quantities.
```math
     r=1+1/a+1/(2a^2),\qquad c_n=r^{n(n+1)/2},\qquad
     B_{mn}=(-1)^{m-n}\frac{c_n}{c_m a^{m+1}}F(m,n-d),
                           \qquad m,n\ge M=d .
```
We have $1+1/a\lt r\lt \gamma$. We shall show that for every $t\ge M$ there is a bounded real sequence $x^{(t)}$ satisfying
```math
 x_t^{(t)}\gt 0,\qquad
                   \sum_{n\ge t}B_{mn}x^{(t)}_n\gt 0\quad(m\ge t). \qquad\text{(1)}
```
Take $t=j+d$. In the row relation for $F$, multiply the identity for column $j+h$ by $`(-1)^h c_{t+h} x^{(t)}_{t+h}`$ and sum to obtain
```math
 w_j c_t x_t^{(t)}
   =\sum_{\ell\ge1} y_\ell c_m a^{m+1}
                 \sum_{n\ge t}B_{mn}x^{(t)}_n,\qquad m=t+\ell-1 .
```
On the left we have used $F(j,j)=1$. On the right, $n\le m+d$ and $r\lt \gamma$ ensure that Gaussian decay absorbs the row sums, giving absolute convergence. By (1), the term for each $\ell$ in the outer sum is strictly positive, contradicting $`w_j\le0`$.

### 2. A single finite factorization for all starting indices

Fix the layer and put
```math
       N=\max(3a^2,82a),\quad D=8a,\quad I=[M,N-1]\cap\mathbb Z .
```
For each $m\in I$ restrict the row to the band $m-D\le n\le m+d,\space n\ge M$. Denote the part with $n\in I$ by $`B_0`$ and the vector of row sums over $n\ge N$ by $T$. Thus $T$ is a finite column vector.

The certificate supplies an upper triangular matrix $U$, a unit lower triangular matrix $L$, a strictly positive column vector $f$, a unit lower triangular matrix $H$, and real numbers $`V_i`$ satisfying
```math
 \begin{aligned}
 R&=HL,\qquad
 V_i\ge\sum_{k\le i}|H_{ik} f_k|+\sum_{k\lt i}|R_{ik}|V_k,\qquad
 V_{\ast}=\max(1,\max_i V_i),\\
 \max_i\left(V_{\ast}\sum_{k\in I}|(B_0-UL)_{ik}|
             +|(Uf+T-\mathbf 1)_i|\right)&\lt 1/8. \qquad\text{(2)}
 \end{aligned}
```
For $M\le t\lt N$ set $`I_t=[t,N-1]\cap\mathbb Z`$ and define
```math
   x^{(t)}[I_t]=L[I_t,I_t]^{-1}f[I_t],\qquad
                          x^{(t)}_n=1\quad(n\ge N).
```
For $t\ge N$ take all entries equal to 1. The unit lower triangular system gives $`x_t^{(t)}\gt 0`$. On every tail, the restrictions of $HL$ and $UL$ equal the products of the respective restrictions because the right factor $L$ vanishes above the diagonal. Using (2) and the restricted system $HL x=Hf$, induction on the row index gives $`|x^{(t)}_i|\le V_i`$. The restricted identity $ULx=Uf$ then shows that for $`m\in I_t`$ the contribution from the band to the left-hand side of (1) exceeds $7/8$.

### 3. All off-band terms and the infinite tail

Bounding the number of surjections by the number of all maps gives
```math
 \begin{aligned}
 |B_{m,m+h}|&\le (1-h/a)^{m+1}r^{h(m+1)+h(h-1)/2},
                                     &&1\le h\le d,\\
 |B_{m,m-h}|&\le (1+h/a)^{m+1}r^{-h(m+1)+h(h+1)/2},
                                     &&h\ge1,\space m-h\ge M,\\
 B_{mm}&\ge 1-a(1-1/a)^{m+1}.
 \end{aligned} \qquad\text{(3)}
```
The diagonal lower bound subtracts the sum, over possible values, of the numbers of maps omitting each value. Both off-diagonal upper bounds strictly decrease with $m$ by $1+1/a\lt r\lt a/(a-1)$ and Bernoulli's inequality. For $h\gt d$ the entries in the first line vanish.

For $m-h\ge M$ and $h\gt D$, evaluating the bound at the smallest possible index $m=M+h$ gives
```math
 L_h=(1+h/a)^{M+h+1}r^{-h(M+1)-h(h-1)/2}.
```
We distinguish $`L_h`$ from the triangular matrix $L$ by the number of subscripts. The second derivative of $`\log L_h`$ for $h\ge D$ is
```math
    2/(a+h)-(M+h+1)/(a+h)^2-\log r\lt 0,
```
since $\log r\gt \log(1+1/a)\gt 1/(2a)$. The program verifies
```math
             2 L_{D+2}\lt  L_{D+1},\qquad
                     32 V_{\ast} L_{D+1}\lt 1. \qquad\text{(4)}
```
Thus the sum of the absolute values of the weighted off-band terms in each row is less than $1/16$. This proves (1) for $m\lt N$.

For $m\ge N$, denote the two upper bounds in (3) evaluated at $m=N$ by $R(h),S(h)$, respectively. The functions $\log R$ on $1\le h\le d$ and $\log S$ on $1\le h\le D$ are strictly concave, with second derivatives
```math
        -(N+1)/(a\mp h)^2+\log r\lt 0,
```
because $(N+1)a\gt (a+D)^2$ and $\log r\lt 1/a$. Put
```math
       V_{\mathrm{end}}=\max(1,\max_{N-D\le i\lt N} V_i).
```
For each layer the program verifies by exact rational arithmetic that
```math
 \begin{aligned}
  12R(2)&\lt R(1),\qquad 12S(2)\lt S(1),\\
  1-a(1-1/a)^{N+1}-1/16
           &\gt \tfrac{12}{11}\big(R(1)+V_{\mathrm{end}}S(1)\big). \qquad\text{(5)}
 \end{aligned}
```
For $d=1$ we have $R(2)=0$, and no log-concavity outside the indicated interval is needed. The weights on and to the right of the diagonal are all 1. Within the lower band only $`V_{\mathrm{end}}`$ is needed, and $N-D\ge M$. On that side we omit any columns lying outside the tail. Concavity bounds the sum on each side by $12/11$ times its first term. Together with (4) and (5) this proves (1) throughout the infinite tail.

### 4. Step-by-step integer error bounds

We use
```math
        b=\lfloor d/2\rfloor+12,\qquad B=23d+64,\qquad u=2^B
```
as the computational parameters. We always write the matrix entries $`B_{mn}`$ with both indices to distinguish them from the precision $B$. Unless otherwise stated, the program stores each grid value as an integer after scaling by $u$.

#### 4.1. Exact enclosures within the band

During generation we temporarily allow $m\lt M$. Write $`A_m(e)=|B_{m,m+e}|`$, using the defining formula only for $m+e\ge d$ and setting the remaining entries to zero. For $-D\le e\le d$ the recurrence closes within the band and takes the form
```math
 \begin{gathered}
    A_0(d)=r^{d(d+1)/2}/a,\qquad A_0(e)=0\quad(e\lt d),\\
    A_m(e)=\frac{a-e}{a}
             \big(r^e A_{m-1}(e)+r^{-m} A_{m-1}(e+1)\big).
 \end{gathered}
```
This follows from the recurrence for $F$ in Section 1 and the identity $`c_m/c_{m-1}=r^m`$. The program processes $e$ in increasing order, so both values on the right still belong to the previous row. It first encloses $(a-e)r^e/a$ and $1/r$ on the grid and then multiplies successively to bound $r^{-m}$ from above and below in each row. All quantities are nonnegative, so products and sums may be rounded down for lower bounds and up for upper bounds. Dividing by $a$ and $u$ in separate steps preserves the enclosure. The initial positions $e\lt d-m$ remain zero. At the right edge, the support convention for $F$ gives $`A_{m-1}(d+1)=0`$.

**Shortening the lower band.** Once the row index is sufficiently large, the program may enclose several of the leftmost offsets in $`[0,1/u]`$. Their errors remain in the error budget of (2). We use
```math
       \log(1+x)\le x-x^2/(2(1+x))\quad(x\ge0),\qquad
       1/a-1/(6a^3)\le\log r\lt 1/a,
```
where the lower bound on $\log r$ follows by integrating $(1+x)/(1+x+x^2/2)\ge1-x^2/2$ from 0 to $1/a$. We obtain
```math
 \log A_m(-h)\le -(m+1)C_h+h(h+1)/(2a),\quad
       C_h=\frac{h^2}{2a(a+h)}-\frac h{6a^3}\gt 0,\quad h\ge1 .
```
If $`m+1\gt (7B/10+h(h+1)/(2a))/C_h`$, the logarithm is less than $-B\log 2$. After rounding, the program even requires $m$ itself to exceed the fraction strictly. It tests one offset at a time, starting at the current left edge. It stops updating an offset only when this condition holds, so the bound remains valid in all subsequent rows. A discarded smaller $e$ never enters the recurrence for any retained larger $e$. The upper bound also holds for the zero entries with $m-h\lt d$.

For $m\in I$ the program uses the generated lower bound multiplied by $(-1)^e$ as the signed approximation. Let $`e_{\ast}`$ be the maximum over rows of the sum of the integer widths of the enclosures. The initial sum of absolute errors in each row is at most $`e_{\ast}/u`$, including both the part of the tail sum for $n\ge N$ and the discarded offsets.

#### 4.2. Reverse triangular factorization

Process the rows of $I$ from last to first. The entries of the current row $i$ from the diagonal through $n=N-1$ form row $i$ of $U$. The program checks that the diagonal integer satisfies $`t_i=uU_{ii}\gt 0`$. To the left of the diagonal it replaces each current integer $x$ by $`\lfloor xu/t_i\rfloor`$ as the corresponding integer in this row of $L$, with $u$ on the diagonal. In each row $j\lt i$ above it, subtract $`U_{ji}L_{ik}`$ in column $k\lt i$, rounding the product down to the grid. The bandwidth does not increase, since $`U_{ji}`$ can be nonzero only for $i-j\le d$ and we have $k\ge i-D\ge j-D$. Each entry undergoes at most $d$ updates. The part with $n\ge N$ receives no updates. Storage locations with column index less than $M$ cannot affect the calculation within $I$.

Interpret the resulting entries of $U,L$ as exact rational numbers. At each position of $`B_0`$, recover the initial approximation by adding the previously subtracted products to the remaining value. Each earlier product was rounded with error less than $1/u$. To the left of the diagonal, the final replacement of the remaining value by $`U_{ii}L_{ik}`$ incurs an error less than $`t_i/u^2`$ per entry. This gives an additive residual at each position without any assumption on the stability of floating-point elimination.

At the same time, solve $Uf=\mathbf 1-\widetilde T$ for a strictly positive column vector $f$, where $\widetilde T$ approximates the tail sum computed during generation. In each row the right-hand numerator is exact on the grid of denominator $u^2$. Division by $`t_i`$ followed by rounding down gives $`uf_i`$, which the program checks for strict positivity. The residual in that row equation is therefore at most $`t_i/u^2`$. Put $`t_{\ast}=\max_i t_i`$. Since $`V_{\ast}\ge1`$, we can include the error in $\widetilde T$ among the errors multiplied by $`V_{\ast}`$. Combining these estimates bounds the left-hand side of the second line of (2) by
```math
  \frac{e_{\ast}+(D+d+1)(d+1)+D(1+\lfloor t_{\ast}/u\rfloor)}u V_{\ast}
                        +\frac{t_{\ast}}{u^2}.
```
This is the program's integer **E** divided by $u^2$. The program verifies $8E\lt u^2$.

#### 4.3. Simultaneous bounds for all tail systems

To verify the first line of (2), choose at most $b$ positions in row $i$ of $H$, including the diagonal. If the sum of absolute values to the left of the diagonal in this row of $L$ is less than $4/5$, use only the diagonal. If the sum lies in $`[4/5,2)`$, use at most five positions. This choice only serves to sharpen the bound. All residuals below are computed exactly. Starting at $h=0$, set $`uH_{ii}=u`$ and process $h$ in increasing order. Let $`R[h]`$ be the entry of the current partial product at lower offset $h$ multiplied by $u^2$. For $h\gt 0$ set
```math
                 uH_{i,i-h}=-\lfloor R[h]/u\rfloor,
```
Each time we add an entry of $H$, we accumulate its products with all the entries in the band of the corresponding row of $L$. The residuals are exact on the grid of denominator $u^2$. Set
```math
     w=\sum_{k\le i}|uH_{ik}|\thinspace |uf_k|,\qquad
     u V_i=1+\left\lfloor
          \frac{wu+\sum_{1\le h\le i-M}|R[h]|\thinspace (uV_{i-h})}{u^2}
                          \right\rfloor ,
```
Off-band zeros need not be stored. This gives the first line of (2). The program uses a zero-based local row index in place of $i-M$ and allocates an array of length $D+b$ because $HL$ has at most $D+b-1$ nonzero subdiagonals.

### 5. Computation log and conclusion

In the directory containing the program, run

~~~text
python -I -B -S direct.py
~~~

to repeat the checks for all layers in succession. To check selected layers, append their indices, for example,

~~~text
python -I -B -S direct.py 1 32 64
~~~

The [full output](A/direct_checks.txt) combines the actual runs for individual layers in order. All assertions passed in each of the 64 layers. Three sample lines follow.

~~~text
p 1 bits 87 b 12 D 16 maxf 6 Vmax 6 residual -72 tail -52
p 32 bits 800 b 28 D 264 maxf 555 Vmax 555 residual -222 tail -410
p 64 bits 1536 b 44 D 520 maxf 1282 Vmax 1282 residual -214 tail -617
~~~

Here **Vmax** means that $`V_{\ast}`$ is strictly less than 2 raised to the displayed exponent. Likewise **residual** gives an exponent for a strict upper bound of this form on the residual in (2). The value **tail** is only a rough indication of scale based on integer bit lengths. The proof uses the exact rational checks in (4). Across all layers, **residual** is at most $-72$.

The proposed calculation excludes a first nonpositive layer in the range covered here, subject to the reductions and error bounds in these notes. The general argument in the current manuscript proceeds separately.
