# Prescribing Ratios of Solution Counts Modulo Prime Powers

*Integer matrices with equal row and column Gram matrices*

**Abstract.** For integer matrices with equal row and column Gram matrices, we classify ratios of solution counts modulo prime powers. Any finite prescription of powers of the respective primes occurs, with ratio one elsewhere, allowing the size and Gram matrices to vary. One input matrix shifts and inverts all prescribed ratios. In our example two matrices exchange outputs. One exchange splits the input into two parts. Differences four exchanges apart recover a shorter cycle and, given the column lengths, both matrices.

## 1. Counting solutions and distinguishing outputs

The rows of each matrix have length five and meet at right angles. So do the columns.

$$
A=\begin{pmatrix}3&4\\4&-3\end{pmatrix},\qquad S=5I,\qquad
B=\begin{pmatrix}-3&4\\4&3\end{pmatrix}.
$$

Which inputs give zero? On $G=(\mathbb Z/25\mathbb Z)^2$ the kernels are
$$
K_A=\langle(1,18)^\top\rangle,\qquad K_S=5G,\qquad K_B=\langle(1,7)^\top\rangle .
$$
Each kernel contains 25 inputs. Each image therefore has $625/25=25$ elements. Since all three matrices square to zero on $G$, each image equals its own kernel.

Now give the 25 outputs of $A$ to each matrix in turn.
$$
\begin{array}{lrrr}
\text{Next matrix }L&A&S&B\\ \hline
\text{Outputs of } A \text{ sent to zero by } L &25&5&1\\
\text{Distinct outputs of } LA &1&5&25\\
\text{Inputs sent to zero by } LA &625&125&25
\end{array}
$$
Indeed $K_A\cap K_S=5K_A$, and the generators of $K_A,K_B$ have determinant $-11$, a unit modulo 25. The first row counts the elements in each fiber of $L$ on the image of $A$. Dividing 25 by this count gives the second row.

Write $K_M(q)$ for the kernel of $M$ modulo $q$ and $Z_M(q)$ for its size. A map with $n$ input coordinates has $q^n/Z_M(q)$ distinct outputs. Consequently, for any common input matrix $D$ of compatible size, working modulo $q$,
$$
\frac{|\operatorname{im}(MD)|}{|\operatorname{im}(ND)|}
=\frac{Z_{ND}(q)}{Z_{MD}(q)}.
$$


**Theorem 1.** Suppose $M,N$ are integer matrices of the same shape with
$$
M^\top M=N^\top N,\qquad MM^\top=NN^\top .
$$
There are integers $c_{p,k}$ such that
$$
\boxed{\displaystyle\frac{Z_N(p^k)}{Z_M(p^k)}=p^{c_{p,k}}}\quad (p\text{ prime},\ k\ge1).
$$
Only finitely many $c_{p,k}$ are nonzero. Conversely, every finitely supported integer array occurs for symmetric nonsingular matrices, allowing size and common Gram matrices to vary.

---

## 2. One factor at one prime power

**Counting with the Smith normal form.** Invertible integer row and column operations bring $M$ to a diagonal matrix with positive entries $s_1\mid\cdots\mid s_r$ and zeros elsewhere [1, 2]. They preserve the number of solutions modulo every $q$. Put $e_i=v_p(s_i)$, the exponent of $p$ in $s_i$. The equation $s_i x_i=0$ modulo $p^k$ has $p^{\min(k,e_i)}$ solutions. Each free coordinate has $p^k$. Thus

$$
\log_p Z_M(p^k)=k(n-r)+\sum_{i=1}^r\min(k,e_i).
$$

**Why the counts eventually agree.** The first Gram equality gives the same kernel over the reals, hence the same rank. The second gives the same real column space $W$, since the kernel of $MM^\top$ equals that of $M^\top$. Put $L=W\cap\mathbb{Z}^m$ for matrices with $m$ rows. In Smith coordinates $L$ spans the first $r$ coordinate axes over $\mathbb{Z}$. For each matrix, its image lattice has index in $L$ equal to the product of its positive Smith entries.

By the first equality, $Mx\mapsto Nx$ is a well-defined isometry of $W$ taking one image lattice onto the other. Their covolumes agree, hence their indices in $L$ agree. This includes rank zero, with empty product one. Thus the sums of the exponents agree at every prime. Once $k$ reaches all the exponents, the counting formula gives equal counts. Only primes dividing the common product can contribute.

**How to change a single ratio.** At a chosen prime $p$, put $m=2p$, let $J_m$ have every entry one and take

$$
R_p=pI_m-J_m,\qquad S_p=pI_m.
$$

Since $J_m^2=2pJ_m$, both symmetric matrices square to $p^2I_m$. The map $R_p/p$ reflects in the hyperplane perpendicular to the all-ones vector. The Smith entries of $R_p$ are a special case of Zou's calculation for rational reflections [3]. We include the calculation.

The absolute determinant of $R_p$ is $p^m$. Its rank modulo $p$ is one. Each Smith entry divides $p^2$ because $p^2 R_p^{-1}$ is integral. Thus its $m$ exponents have sum $m$, exactly one zero and none above two. Compared with $S_p$, just two exponents change.

$$
(1,1)\quad\longrightarrow\quad(0,2).
$$

After multiplying both matrices by $p^{k-1}$ this becomes $(k,k)\longrightarrow(k-1,k+1)$. In the counting formula at $p^j$, the two contributions agree for $j<k$ and for $j>k$. At $j=k$ they change from $2k$ to $2k-1$. Other primes are unaffected.

Hence the pair $(p^{k-1}R_p,p^{k-1}S_p)$ gives $c_{p,k}=1$ and zeros elsewhere. Reversing the pair gives $-1$. Block diagonal sums multiply the counts, so take $|c_{p,k}|$ copies in the appropriate order for each nonzero entry. The zero array uses $M=N=I_1$. This proves Theorem 1. $\square$

**The two maps in succession.** Modulo $p^2$ each map has $p^m$ distinct outputs and sends its own outputs to zero. Giving the outputs of $R_p$ to $S_p$ yields
$$
S_pR_p x\equiv -pJ_mx\pmod{p^2}.
$$
Each coordinate equals $-p\sum_i x_i$. All $p$ multiples of $p$ occur, so exactly $p$ outputs remain distinct.

**Seven Smith forms at one size.** Orrick [4] records Hadamard matrices $H$ of order 36 with Smith entries $1$, then $\alpha$ copies of $2$, $34-2\alpha$ of $6$, $\alpha$ of $18$, and $36$, for each $\alpha=11,\ldots,17$. Both Gram matrices are $36I$. Raising $\alpha$ by one replaces two 6s by 2 and 18. At 3 the exponents change from $(1,1)$ to $(0,2)$. Thus the count modulo 3 falls by a factor of three and every other prime-power count stays fixed.

---

## 3. A common input matrix determined by the pair

Since $A^2=5S$ and $SA=5A$, applying $A$ first reverses the ratio for $A,S$ and shifts it up one power of five. The same construction works for the pairs in Section 2.

**Proposition 2.** For the pair $M,N$ constructed in Section 2, let $P$ be the product of the distinct primes used, with empty product one. There is a unique integer matrix $D$ with
$$
MD=PN,\qquad ND=PM.
$$
The scale $P$ is the least positive integer for which such a matrix exists.

*Proof.* On each block both $M^{-1}N$ and $N^{-1}M$ equal $R_p/p$, since $R_p^2=p^2I$. Thus $Q=M^{-1}N=N^{-1}M$ satisfies $Q^2=I$. Its off-diagonal entries $-1/p$ within each block force every scale to be divisible by $P$. Conversely $D=PQ$ is integral and satisfies both identities, with $D^2=P^2I$. Invertibility of $M$ gives uniqueness. $\square$

**Repeated substitution.** Put $c^{(j)}_{p,k}=\log_p(Z_{ND^j}(p^k)/Z_{MD^j}(p^k))$. For each selected prime,
$$
\boxed{\displaystyle c^{(j)}_{p,k}=
\begin{cases}
0& k\le j,\\
(-1)^j c_{p,k-j}& k>j .
\end{cases}}
$$
Indeed, the products are $P^j$ times the original pair, in reverse order for odd $j$. The exponent of $p$ in $P^j$ is $j$. For $k>j$ each solution modulo $p^{k-j}$ lifts in $p^{jn}$ ways for $n$ input coordinates. For $k\le j$ both maps vanish. At all other primes $D$ is invertible and the counts agree.

For $M=A,N=S,D=A$ the ratios are
$$
\begin{array}{c|rrrr}
j\ \backslash\ p^k &5&25&125&625\\ \hline
0&5&1&1&1\\
1&1&1/5&1&1\\
2&1&1&5&1\\
3&1&1&1&1/5
\end{array}
$$
Every fixed modulus eventually gives equal counts, by factoring it into prime powers. Each original discrepancy still occurs at a higher power.

**Which inputs matter.** The matrices $A,B$ have identical Smith entries $(1,25)$, hence equal counts at every modulus. Modulo 5 the basis $x=(2,1)^\top$, $y=(1,2)^\top$ satisfies $Ax=By=0$, $Ay=3x$ and $Bx=3y$. So $A^2$ and $BA$ have 25 and 5 zeros. After an arbitrary input map $D$ the relevant count is
$$
Z_{LD}(q)=Z_D(q)\,|\operatorname{im}(D\bmod q)\cap K_L(q)|.
$$
Each point of the intersection has $Z_D(q)$ preimages.

By Section 4, knowing all $K_L(q)$ therefore gives the Smith entries of every $LD$. Conversely, take $D=x$, a single column. Its output has gcd equal to its positive Smith entry, or zero for the empty list. Divisibility by $q$ decides membership in $K_L(q)$.

**Sums of powers.** For square $L$, suppose we also know $G=L^\top L$ and $C=L^\top L^2$. Choose an integer matrix $R$ with $GR=C$ (one choice is $R=L$). As $\ker G=\ker L$ over the reals, $G(R-L)=0$ gives $LR=L^2$, even for singular $L$. Induction gives $L^j=LR^{j-1}$, so for integer matrices $D_j$ of common compatible shape,
$$
\sum_{j=1}^m L^jD_j=LD,\qquad D=\sum_{j=1}^m R^{j-1}D_j .
$$
The same $R$ works for every $L$ with these data. The kernels determine the Smith entries of $LD$, and $D^\top G D$ determines its singular values.

---

## 4. Smith normal forms and the return modulo 25

Encode the exponents of the positive Smith entries by $E_{M,p}(z)=\sum_i z^{v_p(s_i)}$.

**Corollary 3.** Under the hypotheses of Theorem 1,
$$
\boxed{\displaystyle E_{M,p}(z)-E_{N,p}(z)=(1-z)^2\sum_{k\ge1}c_{p,k}z^{k-1}.}
$$
The differences fill $(1-z)^2\mathbb Z[z]$, or $z(1-z)^2\mathbb Z[z]$ if the ranks modulo $p$ agree. Choices at finitely many primes are independent, with zero difference elsewhere.

*Proof.* For $f_M(k)=\log_p Z_M(p^k)$, set $f_M(0)=0$. By Section 2 the increment $f_M(k+1)-f_M(k)$ counts free coordinates and exponents greater than $k$. Its drop at $k\ge1$ counts exponents equal to $k$. At zero the count is $n-f_M(1)$. Subtract using $f_N(k)-f_M(k)=c_{p,k}$. Equal ranks modulo $p$ mean $c_{p,1}=0$. Theorem 1 gives both converses. $\square$

**The two kernels modulo 25.** For $a=(1,18)^\top$, $b=(1,7)^\top$,
$$
a^\top a=b^\top b=0,\quad b^\top a=2,\qquad A=3aa^\top,\quad B=-3bb^\top.
$$
The projections $P_A=9AB=ab^\top/2$ and $P_B=9BA=P_A^\top$ are complementary. Starting at $(u_0,v_0)=(Ax,Bx)$, iterate $(u',v')=(Av,Bu)$. One exchange gives $(u_1,v_1)=14(P_Ax,P_Bx)$. Thus $9(u_1+v_1)=x$ and $9(u_1-v_1)=(P_A-P_B)x$.

At $x=a$, the first arrival $v_0=-6b$ and reply $u_1=14a$ give $d=v_0^\top u_1=7$ and
$$
A=u_1u_1^\top/d,\qquad 9B=v_0v_0^\top/d,\qquad P_A=u_1v_0^\top/d.
$$

**Periods 20 and 4.** Since $Ab=6a$ and $Ba=-6b$, one exchange sends $(\alpha a,\beta b)$ to $(6\beta a,-6\alpha b)$. Modulo 25, two exchanges multiply each output by $-36\equiv14$ and four by $14^2\equiv1-5$. For $z=u,v$,
$$
\boxed{z_n(x)-z_{n+4}(x)=5z_n(x)=S z_n(x)=z_n(Sx).}
$$
The difference applies the same $S=5I$ that shifts the discrepancy in Section 3.

For $x=a$ or $5a$ the nonzero output alternates sides. Since $14\equiv-1\bmod5$, a return requires a multiple of four exchanges. As $(1-5)^j\equiv1-5j\bmod25$, the periods are 20 and 4, respectively.

**Recovering the matrices.** For $x=a$, divide the nonzero four-step differences by five and read them modulo five. The first three, from $B,A,B$, are $p=(4,3)^\top$, $q=(4,2)^\top$ and $-p$. Thus $Ap=q$ and $Bq=-p$. The third value fixes the sign of $Bq$. Since $A^2=B^2=0$, also $Aq=Bp=0$. In this basis $p^\top p=q^\top q=0$ and $p^\top q=2$, so
$$
A=qq^\top/2,\qquad B=-pp^\top/2\pmod5 .
$$
The eight vectors $(\pm3,\pm4),(\pm4,\pm3)$ have distinct nonzero residues modulo five. All other integer vectors of length five reduce to zero. Thus the columns lift uniquely to $(3,4),(4,-3)$ for $A$ and $(-3,4),(4,3)$ for $B$.

**AI use.** Models from OpenAI, Anthropic and Google contributed to this draft; the human author chose the questions and material. Theorem 1, Proposition 2, Section 3's power-sum reduction, Corollary 3, and the modulo-25 counts, periods and matrix recovery are kernel-checked in Lean 4 against Mathlib (`WeightedAutomata/Spec.lean`: `Paper1SolutionRatioTheorem1Spec`, `Paper1CommonIntertwinerProp2Spec`, `Paper1SumsOfPowersSpec`, `Paper1SmithExponentDiffCor3Spec`, `Paper1Mod25ReturnAndRecoverySpec`).

## References

1. H. J. S. Smith, [*On systems of linear indeterminate equations and congruences*](https://doi.org/10.1098/rstl.1861.0016), Philos. Trans. R. Soc. London 151 (1861), 293–326.
2. R. P. Stanley, [*Smith normal form in combinatorics*](https://doi.org/10.1016/j.jcta.2016.06.013), J. Combin. Theory Ser. A 144 (2016), 476–495.
3. Y. M. Zou, [*Indices of coincidence isometries of the hypercubic lattice $\mathbb{Z}^n$*](https://doi.org/10.1107/S010876730603604X), Acta Crystallogr. Sect. A 62 (2006), 454–458. [Preprint](https://arxiv.org/pdf/math/0608732v1), Lemmas 2.1, 3.1 and 3.2.
4. W. P. Orrick, [*Switching operations for Hadamard matrices*](https://doi.org/10.1137/050641727), SIAM J. Discrete Math. 22 (2008), 31–50. [Preprint](https://arxiv.org/pdf/math/0507515v4), Sections 4.3 and 6.2.
