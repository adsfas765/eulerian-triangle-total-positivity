# Total nonnegativity of the Eulerian triangle

**A candidate proof by Gamma integrals and piecewise analytic continuation**

**Anonymous AI-assisted draft.** The argument may contain a fatal error. It has had internal adversarial checks but no external peer review or end-to-end formal verification.

**Part I** | [Part II](Part_II.md) | [Appendices A-C](Appendices_ABC.md) | [Appendix D](Appendix_D.md)

[Complete source](Proof.txt), lines 1-169 in this section. See the [review notes](README.md) for the status of this draft.

We consider [Brenti's Conjecture 2.12](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10). A matrix is totally nonnegative if every finite minor is nonnegative.

The first layer has an explicit weight. All subsequent layers use the same Gamma kernel. The argument uses no layer-by-layer computer certificates. The last section gives instructions for checking the scalar inequalities by hand. Computer programs helped with exploration and numerical checks. No step takes the output of a program as a hypothesis.

## Main result

We index rows and columns starting at $0$. Let $E(m,j)$ count the permutations of $m+1$ letters with exactly $j$ descents. We set $E(0,0)=1$ and take entries outside the triangle to be zero. The recurrence is
```math
    E(m+1,j)=(j+1)E(m,j)+(m+2-j)E(m,j-1).
```
**Theorem.** For any two finite, strictly increasing sequences $`I=(i_1,\ldots,i_h),J=(j_1,\ldots,j_h)`$ of nonnegative integers of the same length, we have
```math
   \det E[I\mid J]\left\lbrace \begin{array}{ll}
       \gt 0, & i_a\ge j_a\quad(1\le a\le h),\\
       =0, & \text{otherwise}.
   \end{array}\right.
```
In particular, $`D(s,n)=\det E[s..s+n-1\mid0..n-1]\gt 0`$ for all $s\ge0,\space n\ge1$.

## Proof outline

1. Part I groups row relations of the infinite Eulerian triangle by their rate of decay. Suppose a contiguous initial-row minor is nonpositive. Choose the first layer where this occurs and the last such position in that layer. This produces a tail with nonnegative coefficients whose alternating sum of Eulerian polynomials equals a polynomial of low degree. The coefficient of the highest allowed power in its source polynomial must be nonpositive.
2. Part II gives a sign theorem valid in every layer. Elementary differences settle the first layer. Starting with the second layer, we use the real sign changes of a polynomial to choose the zeros of a multiplier. Two analytic functions treat the two endpoints separately. Near the cusp, local inversion gives the actual pole sum term by term. The other region uses constant-step differences. A Gamma integral gives the same positivity property on the negative bank in both regions.
3. The Cauchy integral forces a lower bound on the mass on the positive bank. Appendices A and B establish the geometry. Appendix C estimates the contribution from the seam between the two regions. Appendix D controls the error from replacing the actual steps by constant steps. The total error is strictly smaller than the required mass. Applying the same estimate after removing the highest term gives the decay needed in Part I. A limit of products of nonnegative bidiagonal matrices then yields the result.

Each appendix may reuse notation locally. $`P_m`$ is an Eulerian polynomial and $P(X)$ is a real scalar function. $`M_d`$ denotes a matrix and $M$ an integral representing mass. We write $\mathrm B$ for the beta function.

## Part I. From the kernel of row relations to the Eulerian triangle

We call the dimension $d$ of the kernel the layer. The corresponding integer in Part II is $p=d+1$.

### 1. Nested kernels of row relations

Write
```math
 P_m(u)=\sum_{j=0}^m E(m,j)u^j,\qquad
       J=\mathrm{diag}((-1)^m)_{m\ge0}.
```
The row polynomials are monic and palindromic, and $`P_m(1)=(m+1)!`$. For $`|u|\lt 1`$ we have
```math
 P_m(u)=(1-u)^{m+2}\sum_{k\ge1}k^{m+1}u^{k-1}. \qquad\text{(1)}
```
The first three properties follow from the definition and reversal of permutations. To obtain the last identity, start with $m=0$ and apply $d/du$ to the product of $u$ and the series. This gives the stated recurrence. For $j\ge0$ we also have $E(m,j)\le(j+1)^{m+1}$. Indeed, number the increasing runs in a permutation and record the run containing each letter. Sorting the letters within each run in increasing order recovers the permutation.

Fix $d\ge1$ and set
```math
    p=d+1,\qquad \gamma=\frac{2p+1}{2p-1},\qquad
    D_m=\gamma^{m(m+1)/2},\qquad G_m=p^{m+1}D_m .
```
Let $`\mathcal K_d`$ be the space of real row vectors $c$ satisfying
```math
          \sum_m G_m|c_m|\lt \infty,\qquad
                \sum_m c_m E(m,j)=0\quad(j\ge0). \qquad\text{(2)}
```
We then have the entire-function identity $`\sum c_mP_m(u)=0`$, with absolute convergence uniform on compact sets. Since $\gamma$ decreases strictly with $d$, the ratio of the weight $`G_m`$ at layer $d+1$ to the weight $`G_m`$ at layer $d$ is $`\exp(-c_d m^2+O_d(m))`$ for some $`c_d\gt 0`$. Thus $`\mathcal K_d\subset\mathcal K_{d+1}`$.

**Lemma 1.** We have $`\dim\mathcal K_d=d`$. There exists a real matrix $U$ with rows indexed from 1 and columns from 0 such that, writing $`U_d=U[1..d,:]`$, the rows of $`U_dJ`$ form a basis of $`\mathcal K_d`$ and
```math
          g_d(I)=\det U_d[:,I],\qquad
          g_d[k]=g_d([k,k+d-1])\gt 0\quad(k\text{ sufficiently large}). \qquad\text{(3)}
```
We list $I$ in the prescribed order, taken to be increasing unless otherwise specified. The empty determinant equals 1.

**Proof.** For $m\ge0,\space n\ge d$ set
```math
              A_{mn}=\frac{D_n}{G_m}E(m,n-d).
```
For $m\ge d$ we have $`\sum_{n\ge d}|A_{mn}-{\mathbf{1}}_{n=m}|\le C_d\omega_d^m`$, where $`0\lt \omega_d\lt 1`$. For the diagonal, use palindromicity and extract the coefficient of fixed degree $d$ in (1). The sum of the absolute values of the terms other than the leading one is $`O_d((m+2)^d d^{m+1})`$ before division by $p^{m+1}$. For positive offsets $1\le h\le d$ and negative offsets $1\le h\le m-d$ we use, respectively,
```math
 \begin{aligned}
 A_{m,m+h}&\le(1-h/p)^{m+1}\gamma^{h(m+1)+h(h-1)/2},\\
 A_{m,m-h}&\le(1+h/p)^{m+1}\gamma^{-mh+h(h-1)/2}.
 \end{aligned}
```
Entries at larger positive offsets vanish. The inequalities $1+1/p\lt \gamma\lt p/(p-1)$ and Bernoulli's inequality give geometric decay for each fixed $h$. For sufficiently large $h$, the bounds $\log(1+h/p)\le h\log\gamma/4$ and $h\le m$ give the summable majorant $\gamma^{-h(m+1)/4}$ for the second expression.

Choose $k$ sufficiently large and put $M=k+d$. Then $`A_{\ge M}=A[M..\infty\mid M..\infty]`$ differs from the identity by less than $1/3$ in the maximum absolute row-sum norm. Right multiplication by this tail matrix is invertible on the space of absolutely summable rows. The geometric series gives an inverse whose distance from the identity is less than $1/2$ in the same norm. In particular, each diagonal entry of the inverse is strictly positive.

Prescribe $`c_k,\ldots,c_{M-1}`$ arbitrarily and first use the equations in (2) with $j\ge k$. Solving the tail equation above for $`(G_m c_m)_{m\ge M}`$ suffices. Its right-hand side is determined by the $d$ prescribed coordinates and has finite support. Solve for the remaining coordinates in order $j=k-1,\ldots,0$ by back substitution, using $E(j,j)=1$. This proves the dimension assertion and the independence of any $d$ consecutive columns sufficiently far to the right.

Choose the bases successively, using the nesting of the spaces. To fix the orientation, prescribe $`c_k=1`$ and $`c_{k+1}=\cdots=c_{M-1}=0`$. In row $k$ the only nonzero entry for $j\ge k$ is a single 1. The right-hand side of the tail equation therefore has only its first entry $`-D_M`$ nonzero, giving $`c_M\lt 0`$. Express column $M$ of $`U_d`$ in terms of the columns indexed by $`[k,M-1]`$. Evaluation against this row relation gives $`(-1)^d c_M`$ as the coefficient of the first column. Shifting the remaining $d-1$ columns one place to the left contributes the sign $(-1)^{d-1}$. Hence
```math
                   \frac{g_d[k+1]}{g_d[k]}=-c_M\gt 0.
```
At each layer we can choose the sign of the new row once and for all so that (3) holds. $\square$

### 2. Signs forced by the first failure

**Initial-row lemma.** Suppose that on an interval of columns, the minor formed by the first $r$ rows and any $r$ consecutive columns is positive for each $1\le r\le d$. Then the minor formed by the first $r$ rows and any $r$ columns in increasing order is positive as well. It suffices to consider a finite interval. Divide each column by its first entry. Discard the first row and form the matrix of all adjacent column differences, subtracting each column from its successor. Its contiguous initial-row minors are the contiguous initial-row minors of the normalized matrix of one order higher, as seen by subtracting columns from right to left and expanding along the first row. For arbitrary selected columns, perform the same subtractions from right to left. Each resulting difference is a sum of adjacent differences between two successive selected columns. The intervals of differences are nonempty, disjoint, and ordered. Multilinearity in the columns and induction on the number of rows give the result.

Suppose now that $`g_d[j]\le0`$ for some pair of indices. Choose the least such $d$ and, in that layer, the greatest failing index $j$, which exists by (3). Define
```math
   b_m=\det U_d[:,\thinspace j+1,\ldots,j+d-1,m]\qquad(m\ge0),
```
where $m$ always comes **last**, without reordering the columns. The following are all the sign facts we use at this stage.

* For $r\lt d$ the initial-row lemma gives strict positivity of every $`g_r(I)`$ on increasing columns.
* We have $`g_d[k]\gt 0`$ for $k\gt j$. Applying the same lemma on $`[j+1,\infty)`$ gives $`b_m\gt 0`$ for $m\ge j+d$. This uses no assumption of positivity of $`g_d[j]`$.
* The entries $`b_{j+1},\ldots,b_{j+d-1}`$ vanish, and $`b_j=(-1)^{d-1}g_d[j]`$ may be zero. **We make no sign assumption on $`b_i,\space i\lt j`$.**

Set $K=j+1,\space N=p+K$ and take $`a_m=b_m`$ for $m\ge j+d=N-2$. Expanding along the last column gives $`((-1)^m b_m)_m\in\mathcal K_d`$, so
```math
 \begin{aligned}
   R(u)&=\sum_{m\ge N-2}(-1)^m a_m P_m(u)
              =-\sum_{m=0}^j(-1)^m b_m P_m(u),\\
   C(v)&=\tfrac12(-1)^{p+1}vR(-v)=\sum_{k=1}^K c_kv^k,\qquad
       c_K=\tfrac12(-1)^p b_j=\tfrac12 g_d[j]. \qquad\text{(4)}
 \end{aligned}
```
Here we used that $`P_j`$ is monic. The decay condition for the kernel in (2) gives, in particular,
$`\log a_m\le-\tfrac12(\log\gamma)m^2+O(m\log(m+2))`$.

These are precisely the hypotheses of the uniform sign theorem in Part II with $p=d+1\ge2$. Its first assertion gives $`2c_K=g_d[j]\gt 0`$, a contradiction.

Thus $`g_d[j]\gt 0`$ for every layer and starting index. Another application of the initial-row lemma shows that **all** $`g_d(I)`$ are strictly positive on increasing columns.

### 3. Approximating the Eulerian triangle by means of positive initial-row minors

We use no unproved sign condition on the minors of $E$. We construct unit lower triangular band matrices $`M_d`$ with column $k$ supported on $`[k,k+d]`$ and satisfying $`U_d J M_d=0`$. Set $`M_0=I`$. Given $`M_{d-1}`$, put
```math
       w_k=\frac{g_d[k]}{g_{d-1}[k+1]}\gt 0 .
```
Replace the first column of $`U_d[:,k..k+d-1]`$ by the linear combination of its columns with coefficients $`(-1)^k J M_{d-1}[:,k]`$. The first coefficient is 1, so the determinant is unchanged, and the top $d-1$ entries of the new column vanish. Expansion along the first column gives
```math
       (U_d J M_{d-1})_{d,k}=(-1)^{d-1+k}w_k .
```
We may therefore take
```math
      M_d=M_{d-1}B_d,\qquad (B_d)_{k,k}=1,\quad
            (B_d)_{k+1,k}=w_k/w_{k+1}, \qquad\text{(5)}
```
All other entries of $`B_d`$ vanish. A lower bidiagonal matrix with nonnegative entries is totally nonnegative because the only possible nonzero term in a minor corresponds to the order-preserving matching. The finite Cauchy-Binet formula on each leading square block now gives total nonnegativity of $`M_d`$.

Fix $j\ge0$ and, for the pair $d,j$, construct $`b_m,a_m,R,C`$ as in (4). We now have $`b_j\ne0,\space c_K\gt 0`$. Using $`b_{j+1}=\cdots=b_{j+d-1}=0`$, the bandwidth of $`M_d`$, and $`U_d J M_d=0`$, we obtain the **finite row identity**
```math
       (M_d^{-1})_{j,i}=(-1)^{j+i} b_i/b_j \qquad (0\le i\le j).
 \qquad\text{(6)}
```
Indeed, when we multiply the right-hand row vector by column $k\lt j$, the support of the column beyond $j$ extends at most to $k+d\le j+d-1$. Completing the row by its tail leaves the inner product unchanged, so it vanishes. Multiplication by column $j$ gives 1. No operator norm estimate on the infinite inverse is needed.

The second assertion of the theorem in Part II also gives, for each fixed $K=j+1$ and fixed $`0\lt R_0\lt K`$,
```math
      \frac{1}{c_K}\sum_{m\ge j+d}a_m R_0^{m+1}\longrightarrow0
                                                     \quad(d\to\infty).
```
For $k\lt j$ take $`R_0=k+1`$. By (6), (2), and the power bound for the Eulerian numbers, we obtain
```math
 \left|(M_d^{-1}E)_{j,k}\right|
    =\left|\sum_{m\ge j+d}(-1)^{m+j}a_m E(m,k)/b_j\right|
    \le \frac{\sum_{m\ge j+d}a_m(k+1)^{m+1}}{2c_K}
      \longrightarrow0 . \qquad\text{(7)}
```
The diagonal entries are identically 1 and the entries above the diagonal vanish. For $j=0$ only the diagonal entry remains. Thus $`M_d^{-1}E\to I`$ on every fixed leading square block. Inverting on that finite block alone gives $`M_d\to E`$. Total nonnegativity is preserved under entrywise limits, so all finite minors of $E$ are nonnegative.

### 4. Characterization of the strictly positive minors

To pass strict positivity to the limit, use the product structure in (5). Let $`I=(i_1\lt \cdots\lt i_h),\space J'=(j_1\lt \cdots\lt j_h)`$. If $`i_a\lt j_a`$ for some index, then the first $a$ selected rows have nonzero entries in at most $a-1$ selected columns, so the determinant vanishes. Suppose $`i_a\ge j_a`$ for all indices and set $`H=\sum_a(i_a-j_a)`$. In the Cauchy-Binet expansion of $`M_H`$, proceed from the rightmost factor to the left. Move the largest index $`j_h`$ down one row per layer until it reaches $`i_h`$, keeping the other indices fixed. Repeat in the order $a=h-1,\ldots,1$. No two indices coincide at any step, and the corresponding bidiagonal minors are strictly positive. For $H=0$ use the identity matrix. Hence $`\det M_H[I,J']\gt 0`$. Each subsequent multiplication on the right contributes a principal minor of 1 on $J'$, with all other contributions nonnegative, so this minor cannot decrease. By the convergence in (7),
```math
       \boxed{\quad \det E[I,J']\gt 0\quad\Longleftrightarrow\quad
                                 i_a\ge j_a\quad(1\le a\le h).\quad}
```
In particular, all the determinants $D(s,n)$ in the statement are strictly positive. Every admissible minor has a strictly positive lower bound already at a finite stage, and that lower bound persists. $\square$


---

[Review notes](README.md) | [Continue to Part II](Part_II.md) | [Complete source](Proof.txt)
