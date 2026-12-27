# A second integer check for layers 1 through 64

The primary certificate in [Appendix F](../Layer_checks.md) uses Python. The [C++ implementation](check_layers.cpp) regenerates the input from the defining recurrence, changes the grid and the truncation, and computes the final product residuals directly. It uses the same mathematical reduction and tail estimates as Appendix F. The two programs therefore offer a cross-check of the computation, with shared mathematical assumptions.

## 1. Parameters and coverage

Take $1\le d\le64$, $a=d+1$, $M=d$ and $r=1+1/a+1/(2a^2)$. Use the matrix $B$ of Appendix F with

```math
 D=8a,\qquad N=\max(84a,3a^2+a),\qquad
 P=24d+88,\qquad u=2^P,\qquad b=\lfloor d/2\rfloor+14.
```

The finite block runs from $M$ through $N-1$. For $-D\le e\le d$, enclose $`A_m(e)=|B_{m,m+e}|`$ by the recurrence

```math
 A_m(e)=\frac{a-e}{a}\bigl(r^eA_{m-1}(e)+r^{-m}A_{m-1}(e+1)\bigr).
```

Initially the only nonzero term is $`A_0(d)=r^{d(d+1)/2}/a`$. Enclose the powers $r^e$ and $r^{-1}$ on a grid of spacing $1/u$. Update the enclosure of $r^{-m}$ one row at a time. All factors are nonnegative. Use lower endpoints for the lower bound and upper endpoints for the upper bound. After multiplication and addition, divide the scaled numerator by $ua$. Take the floor on the lower side and the floor plus one on the upper side.

Finish the current row before swapping buffers. The only offsets skipped in the recurrence are the exact zeros $e\lt d-m$. Every other offset in the band is retained. For columns $n\ge M$ in each retained row take the lower endpoint times $(-1)^e$ as the grid approximation. Let $`e_A`$ be the maximum row sum of interval widths in integer grid units, including the contribution of columns $n\ge N$. The code calls this quantity `err`.

## 2. Products and residuals

Write $\widetilde B$ for the finite square block of grid approximations and $\widetilde T$ for the vector of row sums to its right within the band. The matrices $U,L$ and vector $f$ use denominator $u$. Start each row $i$ afresh from the stored input, working from $N-1$ down to $M$, and accumulate updates with denominator $u^2$.

For each $j\gt i$ in decreasing order, the contributions $`U_{ik}L_{kj}`$ with $k\gt j$ have already been removed. Round the remaining value to the nearest grid point to obtain $`U_{ij}`$. Subtract its product with row $j$ of $L$ from the columns to the left, with no rounding of the products. Each discrepancy is then the corresponding entry of $\widetilde B-UL$. The updates preserve the bandwidth. Obtain $`U_{ii}`$ in the same way and check its positivity. For $j\lt i$ divide the remainder by $`U_{ii}`$, round to obtain $`L_{ij}`$ and multiply back to measure the actual discrepancy. Let $`e_0`$ be the largest absolute row sum of these discrepancies multiplied by $u^2$.

Similarly form $f$ from $Uf=\mathbf 1-\widetilde T$, check each entry of $f$ for positivity and multiply back. Let $`e_1`$ be the largest absolute discrepancy multiplied by $u^2$. Either choice at a rounding tie is valid because the residuals of the chosen factors are measured directly.

For $H$ and $V$, use the induction inequality (2) in Appendix F. If the absolute row sum strictly below the diagonal of $L$ is at most $2/3$, retain just the diagonal position of $H$. Otherwise allow up to six positions if the sum is at most $2$, and up to $b$ positions in all remaining cases. At each retained positive offset choose the grid value nearest to the negative of the current remainder, using the unit diagonal of $L$. Recompute the remaining entries of $HL$ and sum the absolute contributions to $Hf$ term by term. Round the resulting upper bound for $`V_i`$ upwards.

Put $`v=\max(u,\max_i u V_i)`$. As $v/u\ge1$, this factor also covers the initial enclosure errors in the right-hand side. The final check is

```math
 8\bigl((e_Au+e_0)v+e_1u\bigr)\lt u^3.
```

This is the assertion involving `residual`. The restriction to every trailing system and the estimates for infinite tails follow Appendix F, Sections 2 and 3. With its own $N$, the program uses exact rational arithmetic for the first omitted term and adjacent ratio, the far diagonal bound and the first two bounds on either side of that diagonal.

## 3. Reproduction

Run these commands in `Main` with a C++17 compiler and both GMP libraries. Keep assertions enabled.

~~~sh
g++ -O3 -std=c++17 -Wall -Wextra -pedantic check_layers.cpp -lgmpxx -lgmp -o check_layers
./check_layers 1 2 10 25 44
./check_layers
~~~

The final command checks all 64 layers. The [reference output](check_layers.txt) covers $`\sum_d(N-d)=291560`$ rows. The field `residual_exp` gives a strict upper bound of $`2^{\text{residual\_exp}}`$ for the scaled residual divided by $u^3$. Its largest exponent is $-97$ and its value at $d=64$ is $-302$. Each program should be compared with its own transcript.
