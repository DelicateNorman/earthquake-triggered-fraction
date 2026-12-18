# Can a magnitude curve reveal the triggered fraction?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions as proposers. 18 December 2026. Partial results for review.

**Experiment.** Throw away event times, parent labels and positions. Keep only the *absolute mean rate per magnitude* of the detected earthquakes. In a complete stationary catalog with independent magnitudes this would contain no information at all about the fraction due to triggering at fixed total rate. When all past shocks can hide later shocks, even the events that we miss carry information into the curve.

**Open question.** In the model below, does equality of this one curve force equality of the branching ratios $n$? All the nuisance parameters can differ. This is structural identification with exact data, not recovery with finitely many bins. We can prove uniqueness for sufficiently weak triggering against **all** competitors, a finite-candidate theorem at given productivity exponent, and several exact reductions. We have no global proof or alias.

## 1. Process and observation

Use seconds and magnitude excess $X=M-1\in[0,B]$, $B=13/2$. Fix
$$
 L,\beta,\gamma,\tau,c>0,\qquad 0<q<1,\quad
 0<n<1,\quad 0\le a\le\beta .
$$
Immigrants on the line form a stationary Poisson process of rate $\nu=L(1-n)$. Each new point independently draws
$$
 f(x)=\beta e^{-\beta x}/(1-e^{-\beta B}),\qquad
 V(x)=e^{\gamma x},\qquad R=V(B),\quad m_1=E V(X).
$$
Conditionally on $x$, a point has Poisson many children of mean $\kappa(x)=n e^{a x}/E e^{a X}$. Their independent positive delays have density
$$
 g_c(t)=q c^{-1}(1+t/c)^{-1-q}.
$$
Use independent reproduction throughout, including for missing events. The complete rate is $L$, and the triggered fraction is $n$, by summing mean generation sizes. Count a target $(t,x)$ exactly if
$$
 t-t_j\ \ge\ \tau V(X_j)e^{-\gamma x}\qquad\text{for every earlier true event }j.
$$
The data are the first intensity $\rho(x)\,dx$ of counted marks per second. There is no count variance or time series. In base-ten notation the Gutenberg–Richter and productivity slopes are $\beta/\log 10$ and $a/\log 10$, the Omori exponent is $1+q$, and a logarithmic detection threshold has $w=\log 10/\gamma$ and $\delta=w\log_{10}(\tau/1\,{\rm s})$. This is a temporal, single-region model.

\newpage

## 2. Two kinds of exclusion

For a single immigrant cluster, let $N$ count its vertices (root included), with times $s_i$ from the root. Put $V_i=V(X_i)$. At a test value $y>0$ form
$$
 I_i=[s_i,s_i+\tau y V_i),\qquad
 H(y)=E\left|\bigcup_i I_i\right|,\qquad
 A(y)=(1-n)E\sum_i {\bf1}\{s_i\notin\bigcup_{s_j<s_i} I_j\}.
$$
Here bars give length. Then for $y=e^{-\gamma x}$,
$$
 \rho(x)=L f(x)e^{-J(y)},\qquad
 J(y)=L(1-n)H(y)-\log A(y).                                      \tag{1}
$$
Indeed, for each candidate in a cluster integrate out its fresh mark, evaluating its test at $x$. Its existence and earlier history are independent of that draw: use genealogical vertex labels and reveal no descendants of the candidate. Integrating over its descendants has mass one. The within-cluster count thus uses the *ordinary* cluster at fixed $y$ in $A$, without weighting the candidate by its productivity. By Poisson insertion of the immigrant with its whole cluster, other clusters have the original independent law. Their forbidden translations have mean measure $H(y)$ by reflection and translation, giving the void factor $\exp[-\nu H(y)]$. The bounds
$$
 1-n\le A(y)\le1,\qquad \tau y\le H(y)\le\tau y m_1/(1-n)
$$
follow from the root, subadditivity and the mean mark measure of each generation. In particular no mean cluster duration is needed. Treating the complete catalog as Poisson instead gives $J=L\tau m_1 y$, correct when $n=0$.

**Continuation.** Both $H,A$ are real analytic on $0<y<\infty$. Indeed, in each finite tree rescale every delay by $\tau y$. All interval tests become independent of $y$ and lengths acquire just an overall $\tau y$. The edge density in the scaled variable $u$ becomes
$$
 q d y(1+d y u)^{-1-q},\qquad d=\tau/c .
$$
Near any $y_0>0$ the complex density is dominated by $1+O(|y-y_0|)$ times the real one there, uniformly in $u\ge0$. The tree total $N$ has an exponential moment: its offspring generating function $P(z)=E\exp(\kappa(X)(z-1))$ has $P'(1)=n<1$, so $rP(z)<z$ for some $r,z>1$ close to one; truncate by generations and iterate. The bounds by $N$ and $RN$ therefore give locally normal convergence. With $\beta,\gamma,q$ fixed the same argument gives joint real analyticity in $n,a,d$ for $0<n<1$: the product of the absolute Poisson mass ratios is at most $(1+O(\epsilon))^{2N}$ for a small complex change $\epsilon$ (sum of all degrees $N-1$). It extends through $n=0$: dominate by a sufficiently small positive reference branching ratio $n_*$, using $|n|<n_*/2$ and the Poisson exponential factors. In detail, the exponential moment argument can take $r=2,z=3$ at sufficiently small $n_*$, and the extra factors are at most $\exp(O(n_*)N)$ besides the geometric edge bounds.

In particular agreement almost everywhere on any open magnitude interval implies agreement of the analytic expressions for every real $x$. Outside $[0,B]$ this is mathematical continuation only, using the same exponential formula for $f(x)$ and the unchanged cluster law on $[0,B]$. No earthquakes outside the support are assumed.

## 3. The two ends of the curve

At small $y$, $H(y)/y\to \tau m_1/(1-n)$ by dominated convergence (each finite cluster has distinct times). Also $1-A(y)=O(y)$: condition on the marked tree and bound each pair of distinct times within $\tau R y$ using a single edge on the connecting path, whose density is bounded by $q/c$. Hence $J(y)$ is bounded above and below by positive multiples of $y$ near zero. From $x\to+\infty$ we obtain successively
$$
 \beta=\lim -\frac{\log\rho(x)}{x},\qquad
 L=\lim\frac{\rho(x)}{f(x)},\qquad
 \gamma=\lim -\frac{\log[-\log(\rho(x)/(Lf(x)))]}{x}.
$$
Thus the data determine $J$ itself. This argument gives no numerically stable continuation algorithm.

**Long windows.** Write
$$
 D=(1-n)E\max_i V_i,\qquad T=\tau D,\qquad F(y)=J(y)-LTy .
$$
For $y\to\infty$,
$$
 F(y)=\Theta(y^{1-q}).                                               \tag{2}
$$
In fact the excess of union length over the largest length is nonnegative and at most both $\sum_e t_e$ (all delays) and $N\tau R y$. It is bounded by $\sum_e\min(t_e,N\tau R y)$. Given the tree, the expectation per edge is $\int_0^{N\tau R y}(1+t/c)^{-q}dt=O((Ny)^{1-q})$. Conversely the event of exactly two vertices has positive probability, and on it a delay larger than $\tau R y$ adds at least $\tau y$ over the maximum. Its conditional probability is $(1+dRy)^{-q}$. The remaining $-\log A$ is bounded. Thus $T=\lim J(y)/(Ly)$ and $q=1-\lim\log F(y)/\log y$. In particular $F$ is nonzero, sublinear at infinity and never just linear.

**Short windows.** At fixed $n,a,q$ let $g=g_1$ and define
$$
 h=\sum_{j\ge1}n^{j-1}g^{*j},\qquad
 C=q E[\kappa(X)V(X)]+m_1 E[\kappa(X)^2]\int_0^\infty h(s)^2\,ds .
$$
Then
$$
 S=\lim_{y\downarrow0}J(y)/y = L\tau m_1+d C.                      \tag{3}
$$
Here $h(0+)=q$ by convolution and uniform convergence, $\|h\|_1=1/(1-n)$ and $\|h\|_\infty\le q/(1-n)$. Its series also converges in $L^2$ by Young's inequality, so $C$ is analytic in $n,a$ throughout the open subcritical range, by the bilinear integral of the two series.

To verify (3), work in units of $c$. For the first-order loss in $A$, sum ordered pairs with positive lag below $d y V_{\rm earlier}$. The error is $O(y^2)$, since two blockers and one target impose two independent small differences. Given the tree, select two edges giving a rank-two integer minor of these differences: the edge-to-relative-time transformation is triangular and invertible when parents precede children, and differences to a common vertex are independent linear forms. The conditional joint density bound is $q^2$ after fixing all other delays. Use $E N^3<\infty$.

Each earlier ancestor with mark $x$ has mean descendant density $\kappa(x)h(u)$ at lag $u>0$. Each most recent common ancestor of points in different child branches supplies the ordered pair density $E\kappa^2\,h(s)h(s+u)$ after averaging its mark (Poisson second factorial moment). For this second term the earlier endpoint has fresh mark independent of both times and of the other branch. Each sum over possible ancestors contributes $1/(1-n)$, canceled by the normalization of $A$. Divide the pair loss by $dy$ and let $y\downarrow0$: the two terms give precisely $C$ by right continuity and continuity of translations in $L^2$. Taking the logarithm changes no first-order term. This proves (3), including the contribution of cousins even at arbitrarily small positive lag.

## 4. Reducing the unknowns

The single-cluster maximum gives useful restrictions:
$$
 n\le m_1-D\le Rn,\qquad 1-n\le D\le R(1-n).                        \tag{4}
$$
Indeed, delete the largest of $N$ weights in $[1,R]$ and average. At fixed $a$, $D$ is **strictly decreasing** from $m_1$ to zero as $n$ increases from zero to one. To see this, generate the tree at $n_2$ and independently cut each edge with probability $1-n_1/n_2$, $0<n_1<n_2$. The expected sum of component maxima is
$$
 \left(1+\frac{n_2-n_1}{1-n_2}\right)E_{n_1}\max_i V_i .
$$
Each component root is selected before its mark is drawn, with a retained subtree of law $n_1$. Relative to the original maximum the sum gains at least one per cut. Multiplying by $1-n_2$ yields $D(n_1)-D(n_2)\ge n_2-n_1$. Analyticity of $D$ follows by the same tree bound as in section 2.

At fixed $n>0$, $D$ is also strictly decreasing in $a$. For $1<v<R$ the probability $P_v$ that the maximum is $\le v$ satisfies the contraction
$$
 P_v=E[{\bf1}_{V\le v}\exp(-\kappa(X)(1-P_v))].                     \tag{5}
$$
The derivative of the right side in $P_v$ is at most $n$. At fixed $P_v<1$ its derivative in $a$ is $-n(1-P_v)$ times the covariance of $X$ with $\mathbf{1}_{V\le v}\exp(-\kappa(X)(1-P_v))$ under the law tilted by $e^{aX}$. This covariance is strictly negative by monotonicity and the interior cutoff. Thus $P_v$ increases, proving the claim by integration.

All competitors have the same $L,\beta,\gamma,q,T,S$. Choose only $n,a$. They force
$$
 \tau=T/D,\qquad d=(S-L\tau m_1)/C,\qquad c=\tau/d,               \tag{6}
$$
with a positive numerator required. If both $\tau$ and $a$ are calibrated this already proves global uniqueness. Also $S>LT$, and the common fiber satisfies
$$
 0\le F(y)\le-\log(1-n)+L\tau R n y,\quad
 T/m_1\le\tau<S/(L m_1),\quad D>LTm_1/S .                          \tag{7}
$$
These follow from the elementary cluster bounds and (4). Fix $y>0$ with $F(y)>0$. By (7) and $D\le R(1-n)$ the fiber stays away from both $n=0$ and $n=1$. Thus $d$ is bounded above. It also stays away from zero: along a subsequence with $d\to0$ and the other reduced coordinates convergent, within-cluster masking disappears and union lengths become additive in the limit. In units of $c$, use distinct path sums almost surely, and local domination by integrable tree weights as in section 2 (delays in these units have fixed law). Hence $J(y)\to L\tau_{\rm lim}m_1 y$ at every fixed $y$, impossible by (2). The fiber is therefore compact.

**Finitely many at fixed $a$.** For each fixed $a$ the admissible set in (6) is $0<n<n_0$ where $D(n_0,a)=LTm_1/S$. If infinitely many choices matched, compactness would give an interior accumulation point. For every fixed $y$, analyticity after substitution of (6) gives agreement on this whole interval. Sending $n\downarrow0$ in (7) contradicts $F(y)>0$. This proof does not bound the number or imply that all jointly varying $(n,a)$ form a finite set.

## 5. A uniqueness theorem against unrestricted alternatives

Fix $L,\beta,\gamma,q$. Parametrize by $(T,n,a,d)$, so $\tau=T/D$. For $T,d$ in arbitrary compact subintervals of $(0,\infty)$, uniformly in $0\le a\le\beta$, there exists $\epsilon>0$ such that **each** model with $0<n<\epsilon$ has no other parameter vector producing its $\rho$. The competitor need not be weak, and its nuisance parameters need not lie in the chosen compact intervals. The threshold is not asserted uniform as $d$ tends to zero or infinity.

### The one-edge response

Use independent $U,V$, where $V$ has the ordinary weight law, $U$ the weight law under the parent tilt $e^{aX}/E e^{aX}$. Write $G(t)=1-(1+t)^{-q}$ and $\tau_0=T/m_1$. Then
$$
 \begin{aligned}
 F(y)&=n K_{a,d}(y)+O(n^2),\\
 K_{a,d}(y)
 &=E\,G(dyU)+ L\tau_0 y\,E\!\int_{(U-V)_+}^{U}(1+dyz)^{-q}\,dz .
 \end{aligned}\tag{8}
$$
For each fixed positive $y$ the expansion is analytic locally in the parameters for $d>0$. Its value estimate is uniform even down to $d=0$ for bounded $T,d$: trees with $N\ge3$ contribute $O(n^2)$ in $N$-weighted expectation. Indeed $E N=1/(1-n)$, $P(N=1)=1-n+O(n^2)$, $P(N=2)=n+O(n^2)$, and the two-point mark measure is $n$ times the tilted product up to $O(n^2)$ in total variation.

The root is counted and the child lost if its delay is below $\tau yU$, giving the first term in $K$. For the other term subtract the longer length from the union length. In units of $\tau y$, if the delay is $r$, the excess is $\int_{(U-V)_+}^U {\bf1}_{r>z}\,dz$. Its conditional expectation gives the integral in (8). This derivation subtracts the **actual** long-window coefficient, not its no-trigger limit. The term remains linear at $d=0$; for every $d>0$ the quadratic coefficient is strictly negative.

### Resolving a shape up to amplitude

We show that $K_{a,d}$ determines $a,d$ even up to multiplication by a positive constant, and that $K,\partial_a K,\partial_d K$ are linearly independent. The proof only needs equality on an open interval of positive $y$, by analyticity. For $k\ge2$ put $b_k=(q)_k/k!$ using the rising factorial and $M_k=E U^k$. The Taylor coefficients of (8) about zero satisfy
$$
 \begin{aligned}
 B_k&=\frac{(-1)^{k-1}}{b_k}[y^k]K_{a,d}\\
 &=d^k M_k\left[1+\frac{L\tau_0}{d(k+q-1)}
 \left(1-\frac{E(U-V)_+^k}{M_k}\right)\right].
 \end{aligned}\tag{9}
$$
Indeed the binomial series converges uniformly for $|dy|R<1$, and the integral of $z^{k-1}$ accounts for $1/k$. Put $\eta=(\beta-a)/\gamma$, $Z_\eta=\int_1^R v^{-1-\eta}dv$. Then
$$
 M_k=\frac{R^{k-\eta}-1}{Z_\eta(k-\eta)}
$$
with a removable limit at equality. The subtracted ratio in (9) is at most $(1-1/R)^k$ since $V\ge1$. Consequently
$$
 B_k=(dR)^k\,\frac{R^{-\eta}}{k Z_\eta}
 \left[1+\frac{\eta+L\tau_0/d}{k}+O(k^{-2})\right].                \tag{10}
$$

The $k$th root fixes $d$, and the first correction after normalizing out the leading coefficient fixes $\eta$. For the differential claim the remainder in the bracket is locally $O(k^{-2})$ also after one derivative: use the explicit moment and the bounded scores of the tilted density on a compact mark interval. Dividing a putative coefficient relation by $B_k$, the term growing as $k/d$ first removes $\partial_d$. After the constant order, the coefficient of $1/k$ removes $\partial_a$ since $\partial_a\eta=-1/\gamma$. This proves both assertions, including at the endpoints by smooth extension.

### Ruling out remote competitors

Suppose for contradiction that a sequence with $n\to0$ in the stated ranges has distinct competitors, denoted by primes. Pass to subsequences on compact sets throughout. By (3), (4) and $\tau=T/D$, $S-LT=O(n)$. For the competing model
$$
 S-LT=L\tau'(m_1-D')+d'C'\ \ge\ L(T/m_1)n'+q d' n'.
$$
So $n'=O(n)$. At a fixed positive $y$, (8) gives $F(y)\ge c_0 n$ with $c_0>0$ independent of the sequence eventually, whereas (7) gives $F(y)=O(n')$. Hence $r=n'/n$ is bounded above and away from zero and $d'$ is bounded above. Divide the equality of $F$ by $n$ and pass to limits. At the limiting common $T$ we get
$$
 K_{a,d}=r K_{a',d'} .
$$
Here and in this display parameters stand for subsequential limits. Since a linear shape cannot match, $d'>0$. Now (10) implies $a'=a$, $d'=d$, $r=1$.

At these limits there are three evaluation points in $(1/R,1)$ at which $K,\partial_a K,\partial_d K$ give an invertible three-by-three matrix. Otherwise all evaluation vectors would lie in a proper linear subspace. For the unprimed parameters as inputs, solve for $(r,a',d')$ using the three equations
$$
 r\,\frac{F(T,rn,a',d';y)}{rn}=\frac{F(T,n,a,d;y)}{n}.
$$
Both quotients extend analytically across zero by (8). The derivative in the three unknowns is the invertible matrix at the limit. The implicit function theorem with parameters forces the only nearby solution to be $(1,a,d)$, which always works. This contradicts distinctness and proves the theorem.

**Also, local identification off a discrete set along each ray.** Fix $L,\beta,\gamma,q,T,a,d$. Use the three evaluation points at $n=0$ chosen above. At fixed $T$ the determinant for $(n,a,d)\mapsto (F(y_i))_{i=1}^3$ is analytic on $0<n<1$, and equals $n^2$ times a nonzero constant to leading order at zero. Its zeros have no interior accumulation. At every other $n$ the inverse function theorem and the already identified quantities exclude a *nearby* alternative even varying all parameters. This leaves global coincidences open, including between regular points on distinct sheets.

## 6. Why two limiting slopes are insufficient

Even with $L,\beta,\gamma,q$ fixed, (6) makes it easy to force exact agreement of $S,T$ while varying $n$. Here are *separations*, not aliases. For each chosen $n,a$ set the scales by (6). Use
$$
 (1-n)m_1\le D\le m_1-n,\quad
 \frac{q^2}{1+2q}\le\int h^2\le\frac{q^2}{(1+2q)(1-n)^2}.
$$
The root gives the lower bound on $D$. For $h$, keep $g$ alone or apply Young's inequality to the series. Thus rational input in base-ten units permits bounding the derived scales without integrating the entire random tree. Set $d_-$ to the lower bound in (6) obtained with the largest $\tau$ and largest $C$, requiring a positive numerator. Then
$$
 -\log[1-nG(d_-y)]\le F(y)
 \le-\log(1-n)+LT y\,\frac{n}{1-n}.                              \tag{11}
$$
Indeed, all children with delay shorter than $\tau y$ are hidden by their own parent, counted once in this lower bound for loss since each has one parent. Thus $1-A\ge n G(dy)$. The upper bound uses $H\le\tau y m_1/(1-n)$ and $D\ge(1-n)m_1$.

For $L=10^{-3}$ per second, $b=1$, $w=1.4$, $T=2$ seconds, the three cases below use $\alpha=a/\log 10$. The last column gives an upper bound for the first $F$ and a lower bound for the second at a physical $y$, rounded out. The two $S$ values within each row coincide exactly.

$$
\begin{array}{ccc|cc|cc}
 q&S&y&(n,\alpha)_1&(n,\alpha)_2& F_1\le & F_2\ge\\ \hline
 .2&1&1/2&(.02,.1)&(.6,.1)&.02023&.05860\\
 .7&40&2/3&(.125,0)&(.75,.25)&.13373&.55064\\
 .2&10&1/4&(10^{-5},1)&(.55,.8)&.00001001&.001470
\end{array}
$$

See **verify.py** and **cases.json** for ball arithmetic checks of (11), including the zero exponential moment exponent when $\alpha=b$. The shared linear term $LTy$ is the same, so a strict gap implies different actual rates. Failure of this sufficient test is inconclusive.

## 7. An independent forward calculation

Here is a way to compute $J$ without enumerating trees. Measure time in units of $c$ and fix $b_*=dy$. For a single cluster let $p(t)$ be the probability that the union covers $t$, let $a_*(t)$ be the mean density of the nonroot starts counted in $A$ before multiplying by $1-n$, and put
$$
 z=g*p,\quad r=g+g*a_*,\quad
 M_j(t,z)=E[{\bf1}_{b_* V\le t}\,\kappa^j e^{-\kappa z}].
$$
For positive $t$,
$$
 p=1-M_0(t,z),\quad a_*=M_1(t,z)\,r,\quad
 H=c\int p,\quad A=(1-n)\left(1+\int a_*\right).                  \tag{12}
$$
The root must be clear and all child clusters must miss $t$, a Poisson void giving the first equation. For an accepted start choose its child branch by Poisson insertion. That branch supplies its own root or a later accepted start. The other branches must be clear, giving the second equation including the root's factor of $\kappa$. Integrals here are over positive time. The first equation is a contraction in $L^1$ on nonnegative integrable functions (Lipschitz constant at most $n$), as is the second with $p$ fixed. Both kernels can therefore be evaluated successively. In particular an exact alias can alternatively be tested through these integral identities.


### Eliminating the slowly decaying linear tail

Let $p_0=P(b_* V>t)$,
$$
 W=n z-p+p_0,\qquad B_1=(n-M_1(t,z))r.
$$
Both are nonnegative, by $1-e^{-u}\le u$ and $M_1\le n$. Integrating yields
$$
 U=(1-n)H/c=b_*m_1-\int W,\qquad A=1-\int B_1 .
$$
At $t>b_*R$ the root is always clear, so
$$
 W\le E[\kappa^2]z^2/2,\quad B_1\le E[\kappa^2]zr,\quad
 r\le h,\quad z\le h*p_0 .
$$
The last two comparisons follow by iterating the linear majorants in (12); in particular $\int r\le 1/(1-n)$ and $\int z\le b_*m_1/(1-n)$. On $t\ge t_*>b_*R$ set $x_*=t_*-b_*R$. Then
$$
 z(t)\le Z_*:=b_*m_1
 \left(\sum_{j=1}^{40} n^{j-1}j\,g(x_*/j)+q n^{40}/(1-n)\right).
$$
For a sum of $j$ nonnegative delays at least one is at least the sum divided by $j$; fix the other delays and sum the resulting density bounds. Beyond 40 just use $\|g\|_\infty$. The omitted integrals for $W,B_1$ are at most
$$
 E[\kappa^2] Z_*\, b_*m_1/[2(1-n)],\qquad E[\kappa^2] Z_*/(1-n),
$$
respectively. No truncation of the actual branching law has been made.

### Interval benchmark

In **renewal.py**, $c=1$, $\tau=2$, $L=1/5$, $n=2/5$, $q=3/4$, $\gamma=a=(\log 2)/B$, $\beta=2\gamma$, $y=3/4$. Thus $b_*=3/2$, $V$ has density $(8/3)v^{-3}$ on $[1,2]$, $m_1=4/3$ and $\kappa=0.3V$. This artificial bounded-range example tests the equations, not a particular fault.

Divide $[0,32]$ into 2,048 cells of width $\Delta$ and write $w_i=\int_{i\Delta}^{(i+1)\Delta}g$. At target cell $i$ each source cell $j<i$ has convolution weight between $w_{i-j}$ and $w_{i-1-j}$ because $g$ decreases. Use zero through $w_0$ times the global bounds $p\le1$, $a_*\le nq/(1-n)$ for the current cell. This encloses $z,r$ from earlier cells without solving an implicit grid equation. At fixed $z$, $p,W$ decrease weakly and $M_1$ increases weakly with $t$; at fixed $t$ the directions reverse with $z$ (for $W$ use $\partial_z W=n-M_1$). Evaluate the corresponding corners. Integrate powers of $V$ to the clipped root threshold exactly as elementary functions, using the alternating exponential partial sums through orders 17 and 18 since $0\le\kappa z\le0.6$. Propagate the enclosures of $p,a_*$; sum those of $W,B_1$ and include the tails above.

The resulting ball bounds, rounded out, give
$$
 1.6499<U<1.6887,\quad .7356<A<.7638,\quad
 .5248<\exp(-J)=A e^{-LcU}<.5492.
$$
Independently, **clusters.py** generates 1,600,000 whole trees, sorting starts and sweeping all right endpoints. It gives $U\simeq1.68027$, $A\simeq.76151$, pooled survival $.54416$. Using only earlier events themselves detected in the isolated cluster to cast shadows instead raises the within-cluster estimate to $.77778$. This last test deliberately changes the rule; it is not a formula for a network observing interacting catalogs. Sampling is a consistency check only.

\newpage

## 8. Scope and related results

**Status.** A proof must exclude all exact coincidences at different $n$, or a counterexample must establish identity as a function, for instance by (12). Neither matching (2)–(3) nor a numerical fit does this. The range $0<q<1$ is used for (2). At $n=0$ the delay law disappears. At $\tau=0$ the complete intensity is simply $Lf$ for every $n$. Neither boundary is in the question. We do not assume true earthquake marks are independent in nature, or that a detector really has a sharp threshold.

**Context checked 18 December 2026.** We found no statement or resolution of this exact inverse problem in the references below. These are related studies, not attributions of the new question.

- H. H. Prabowo and G. Petrillo, [Is Earthquake Replenishment Sufficient for Unbiased b-Value Estimation?](https://arxiv.org/pdf/2610.13380v1), especially (3)–(12) and (19)–(26). Source of the hard, complete-history rule. Their simulations have an imposed mainshock without an immigrant background and address slope estimation; we change to stationarity and ask about the triggered fraction.
- G. Petrillo and E. Lippiello, [Testing of the foreshock hypothesis within an epidemic like description of seismicity](https://doi.org/10.1093/gji/ggaa611). Short-term incompleteness and pre-seismic clustering. S. Hainzl, [ETAS-Approach Accounting for Short-Term Incompleteness of Earthquake Catalogs](https://doi.org/10.1785/0120210146), derives detection relationships and a likelihood with a blind time. A blind interval for smaller events differs from our continuous mark-ratio window.
- J. Li et al., [Revisiting Seismicity Criticality](https://arxiv.org/pdf/2404.16374v1), Key Points and abstract. Their calibration uses apparent branching ratios under changing cutoffs. Those time-based fits are not inputs here.
- L. Zhou and G. Papadogeorgou, [Bayesian inference for aggregated Hawkes processes](https://arxiv.org/pdf/2211.16552v4), Theorem 2.1. Their observation is a random vector of temporal bin counts, not its first moment or our censored mark intensity.
- L. Davis et al., [Multivariate Representations of Univariate Marked Hawkes Processes](https://arxiv.org/pdf/2407.03619v1), section 3. Identifiability of a multivariate representation with conditional intensity information is different from identifying a branch fraction from one marginal.
- P. Corrado, M. Herrmann and W. Marzocchi, [Earthquake Magnitude Correlations Expose Short-Term Catalog Incompleteness](https://doi.org/10.1785/0220240277), on apparent correlations in successive magnitudes. No pairing statistic is observed here.

**Further checks.** In **response.py** a direct integration in the one-edge delay quantile, splitting at the two changes of interval order, is compared to 54 terms of the binomial series in (9) (also valid for $k=1$). This checks the sign, parent tilt, moving overlap and removable moments of the weak-trigger calculation, not the unspecified threshold $\epsilon$. See the research log for parameters and limitations.
