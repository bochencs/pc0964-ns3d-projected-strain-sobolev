# Projected strain Sobolev inequality and the energy–enstrophy barrier

**Theorem (unforced whole space).** Let $u_0$ be real, divergence-free and Schwartz on $\mathbb R^3$, and let $\nu>0$. Consider the maximal strong solution on $[0,T)$ of

$$\partial_t u+(u\cdot\nabla)u+\nabla p=\nu\Delta u,\qquad \nabla\cdot u=0,\qquad u(0)=u_0.$$

Use Lebesgue integrals, not spatial averages. Set $K=\|u\|_2^2/2$, $E=\|\nabla u\|_2^2/2$, $D=\|\Delta u\|_2^2/2$. Then $E'\le E^3/(11664\pi^4\nu^3)$. If

$$\|u_0\|_2\|\nabla u_0\|_2\le216\sqrt2\,\pi^2\nu^2,$$

the solution is global, unique in the strong class and smooth, with $K(t)\le K(0)$. For arbitrary such data, **if** $T$ is finite, the lower rate in §3 holds. We use the classical local strong solution theorem: solenoidal $H^1$ data admit a unique solution continuous in $H^1$, smooth at positive times, with lifespan bounded below on bounded balls for fixed viscosity. Smooth data give initial regularity as well. For the restart property one can also use [1, Theorem 1.6]. No assumption on the existence of singular solutions is made.

## 1. The compressed Newton kernel

Set $(\nabla u)_{ij}=\partial_j u_i$. Use $A:B=\sum_{ij}\overline{A_{ij}}B_{ij}$, hence $|A|^2=\sum_i|A_{ii}|^2+2\sum_{i<j}|A_{ij}|^2$ for symmetric matrices. Real quadratic identities extend to complex matrices by taking real and imaginary parts separately. The inverse Fourier transform uses $e^{ix\cdot\xi}d\xi/(2\pi)^3$; Plancherel uses the same measure without the exponential.

Write $S=(\nabla u+\nabla u^T)/2$ and use the Frobenius metric on symmetric matrices. For $n=\xi/|\xi|$ let $P_n$ be orthogonal projection onto the plane of matrices $n\otimes v+v\otimes n$, $v\perp n$. Indeed, with $w=(I-n\otimes n)An$, the projection of $A$ is $n\otimes w+w\otimes n$: the residual paired with a plane element gives $2v\cdot(An-w)=0$. Thus

$$A:P_nA=2(|An|^2-(n\cdot An)^2),\qquad P_n\widehat S=\widehat S.$$

The second assertion follows from $\xi\cdot\widehat u=0$. Write $P$ for the corresponding multiplier. In the convention $\hat f(\xi)=\int e^{-ix\cdot\xi}f(x)\,dx$, the convolution kernel of $P(-\Delta)^{-1}$ is

$$G(x)=\frac1{4\pi |x|}\,\mathop{\rm avg}_{n\perp x,\ |n|=1} P_n.$$

To justify the identity, insert $e^{-\epsilon |\xi|}$ in the inverse transform. The radial Jacobian cancels $|\xi|^{-2}$; evenness removes the sine term, leaving $\epsilon/(\epsilon^2+|x|^2t^2)$ with $t=n\cdot x/|x|$, surface measure $dt\,d\phi$. For fixed nonzero $x$ this converges under angular integration to $\pi\delta_0(t)/|x|$. The integral in $t$ is at most $\pi/|x|$; dominated convergence against Schwartz tests and convergence on the multiplier side give the distributional identity, with coefficient $2\pi^2/(2\pi)^3$. No principal value or point term is omitted.

Rotate $x$ onto the third axis. Write $A_{11}=a,A_{22}=b,A_{33}=c,A_{12}=d,A_{13}=e,A_{23}=f$. For $n=(p,q,0)$ the form is $2[(d(p^2-q^2)+(b-a)pq)^2+(ep+fq)^2]$. Its average is

$$d^2+(a-b)^2/4+e^2+f^2=|A|^2/2-((a+b)^2+2c^2)/4.$$

The four unoriented nodes at multiples of $\pi/4$ integrate this exactly: the only nonconstant frequencies are $\pm2,\pm4$, whose four geometric sums vanish. Consequently the averaged operator lies between zero and $I/2$. This is a bound on the physical-space kernel, **not** a false assertion that individual projections have norm $1/2$.

In these coordinates the equatorial mean $M(x)$ acts by

$$ (a,b,c,d,e,f)\mapsto ((a-b)/4,(b-a)/4,0,d/2,e/2,f/2). $$

Its spectrum is $\{0,0,1/2,1/2,1/2,1/2\}$: the null space consists of $\operatorname{diag}(s,s,t)$. The three off-diagonal directions and $\operatorname{diag}(1,-1,0)$ span the other eigenspace. Rotation preserves this norm. Thus for $x\ne y$ the absolute mixed pairing is at most $|F(x)||F(y)|/(8\pi|x-y|)$, without assuming positivity of a mixed term.

For symmetric Schwartz tests $F$, use this operator norm first, then the scalar dual sharp Sobolev inequality with $C_T=2^{2/3}/(\sqrt3\pi^{2/3})$ [1, Lemma 2.5]:

$$\|(-\Delta)^{-1/2}PF\|_2^2=\langle F,G*F\rangle\le\tfrac12\langle |F|,(-\Delta)^{-1}|F|\rangle\le\tfrac12 C_T^2\|F\|_{6/5}^2.$$

Indeed the Newton form on $g=|F|$ is the squared dual gradient norm: by Fourier Cauchy–Schwarz, with equality approached by cutting off $\widehat g/|\xi|^2$ on expanding annuli, it equals $\sup_{\|\nabla v\|_2\le1}|\int gv|^2$. Hölder and scalar Talenti bound this by $C_T^2\|g\|_{6/5}^2$ (the dual HLS step). The normalization agrees with $U=(1+|x|^2)^{-1/2}$, for which $\int U^6=\pi^2/4$ and $\int|\nabla U|^2=3\pi^2/4$.

The first equality uses $P^*P=P$; it is a gradient energy, not the squared norm of $G*F$. Since $PS=S$, pair $|\xi|\widehat S$ with $|\xi|^{-1}P_n\widehat F$ in Plancherel. Cauchy–Schwarz bounds the pairing by $\|\nabla S\|_2 C_T\|F\|_{6/5}/\sqrt2$. Density of symmetric Schwartz tests and duality now give

$$\|S\|_6\le b_*\|\nabla S\|_2,\qquad b_*=C_T/\sqrt2,\quad b_*^6=2/(27\pi^4).$$

This applies to every symmetric $H^1$ field with $PS=S$. Fourier cutoff away from zero followed by smooth approximation and projection gives density if needed.

## 2. From strain to production

Plancherel gives $\|S\|_2^2=E$ and $\|\nabla S\|_2^2=D$ since $|\widehat S|^2=|\xi|^2|\widehat u|^2/2$. With $M=\nabla u=S+W$ and $Wv=\omega\times v/2$, trace freeness gives $\operatorname{tr}M^3=3\det M$. Its integral vanishes: the determinant is the divergence of $u_1(\nabla u_2\times\nabla u_3)$. Expansion gives $\operatorname{tr}M^3=\operatorname{tr}S^3+3\omega\cdot S\omega/4$. The curl identity $\nabla\times((u\cdot\nabla)u)=(u\cdot\nabla)\omega-(\omega\cdot\nabla)u$ and $-\Delta u=\nabla\times\omega$ therefore yield

$$N=\int ((u\cdot\nabla)u)\cdot\Delta u=\int\omega\cdot S\omega=-\tfrac43\int\operatorname{tr}S^3.$$

For homogeneous data the left integral uses the $L^6$ representative; products are continuous by $L^6,L^3,L^2$ Hölder and Sobolev interpolation, so the Schwartz calculation extends by solenoidal Fourier approximation. For eigenvalues summing to zero, $|S|^6-6(\operatorname{tr}S^3)^2=2\prod_{i<j}(\lambda_i-\lambda_j)^2$. Hence

$$|N|\le\frac4{3\sqrt6}\|S\|_2^{3/2}\|S\|_6^{3/2}\le\frac4{3\sqrt6}b_*^{3/2}E^{3/4}D^{3/4}.$$

In detail, $W^2=(\omega\otimes\omega-|\omega|^2 I)/4$ and traces with one skew factor vanish. Moving curl across the integral introduces no sign; the minus comes from $\Delta u=-\nabla\times\omega$. Transport integrates to zero by incompressibility. Hölder on $|S|^{3/2}|S|^{3/2}$ with exponents $4/3,4$ gives

$$729 N^4\le64 E^3\|S\|_6^6\le64 E^3 b_*^6 D^3,\qquad 19683\pi^4 N^4\le128 E^3D^3.$$

Thus the supremum $C_{\rm NS}$ of $|N|/(\|\nabla u\|_2\|\Delta u\|_2)^{3/2}$ for nonzero admissible velocities is at most $(2/(19683\pi^4))^{1/4}=0.031958383436\ldots$.

### Endpoint argument I: compactness and non-attainment of the upper bound

For $\alpha S(\beta x)$, $\beta>0$, compatibility is preserved by homogeneity of the symbol. The two norms scale by $|\alpha|\beta^{-3/2}$ and $|\alpha|\beta^{-1/2}$. The following compactness argument concerns a subcritical cubic functional, not attainment of the critical projected Sobolev constant.

Let $J$ be the supremum of $\int |S|^3$ over compatible fields with both $L^2$ and gradient norms one. It is positive by a nonzero solenoidal Schwartz example and amplitude/spatial rescaling. For a maximizing sequence, vanishing on all translated unit cubes is impossible: interpolation on each cube gives $\int_Q|S|^{10/3}\le C\|S\|_{L^2(Q)}^{4/3}\|S\|_{H^1(Q)}^2$ by the cube Sobolev inequality. Sum over the unit lattice and interpolate with $L^2$. Thus after translations a subsequence has a nonzero weak $H^1$ limit $V$, locally strongly in $L^2$ and a.e. by Rellich. The constraint is weakly closed. Put $a=\|V\|_2^2$, $b=\|\nabla V\|_2^2$. Hilbert norm splitting and the Brezis–Lieb lemma give

$$1\le (ab)^{3/4}+((1-a)(1-b))^{3/4}\le ((a+b)/2)^{3/2}+(1-(a+b)/2)^{3/2}.$$

Here each cubic integral is bounded by $J$ times the corresponding norm product to power $3/2$ by the same two rescalings. Since $a+b>0$, necessarily $a=b=1$. Thus $J$ is attained. Equality in the $L^2,L^6$ interpolation would require $|V|$ constant on its nonzero set. Such an $H^1$ magnitude has zero weak gradient (differentiate $|V|^2=c|V|$), impossible for a nonzero $L^2$ function on R³. Therefore $J<b_*^{3/2}$, proving strictness without estimating the gap. This is not a numerical inference.

## 3. Enstrophy, continuation and rate

Testing the unforced equation with $u$ and $-\Delta u$ gives $K'=-2\nu E$, $E'=-2\nu D+N$. Maximizing $-2\nu z^4+hz^3$ over $z=D^{1/4}\ge0$ gives $27h^4/(2048\nu^3)$ at $3h/(8\nu)$ for $h=4b_*^{3/2}E^{3/4}/(3\sqrt6)$. Hence

$$E'\le E^3/(11664\pi^4\nu^3),\qquad (B\nu^4/E-K)'\ge0,\quad B=23328\pi^4.$$

Write $H=B\nu^4/E-K$. For $E>0$, $H'=2\nu E-B\nu^4 E'/E^2\ge0$. If $K_0E_0<B\nu^4$, then $B\nu^4/E(t)\ge H(0)>0$, since $K\ge0$. Thus

$$E(t)\le E_0/(1-K_0E_0/(B\nu^4)).$$

A zero of $E$ forces a spatial constant, hence zero by square integrability, and uniqueness gives zero thereafter. Together with $K\le K_0$, the bound permits restart past any proposed finite maximal time. The product is $2\sqrt{K_0E_0}$, giving the stated threshold. Argument I replaces $b_*^{3/2}$ in $h$ by $J$, multiplying the growth coefficient by $(J/b_*^{3/2})^4<1$ and increasing the permitted $B$ by its reciprocal. This covers equality without an explicit improved number.

### Endpoint argument II: strict barrier monotonicity alone

For each nonzero strain, Hölder equality would force its magnitude $m$ to take values only in $\{0,c\}$ for some $c>0$. The Sobolev chain rule gives $(2m-c)\nabla m=0$ almost everywhere, hence $\nabla m=0$, impossible for a nonzero square-integrable magnitude. Thus $N<hD^{3/4}$ whenever $E>0$ (then $D>0$ by Plancherel). Even after maximizing, $E'<E^3/(11664\pi^4\nu^3)$, so $H'>0$. If $H(0)=0$, continuity and strict increase give $H(s)>0$ at any positive regular time before a zero. Restart the strict estimate at $s$; no division by the initial zero gap is needed. This argument requires no uniform interpolation gap.

### Conditional rate

If $T$ is finite, bounded kinetic energy and local continuation give a sequence $t_j\uparrow T$ with unbounded enstrophy tending to infinity. Integrate $(E^{-2})'\ge-2/(11664\pi^4\nu^3)$ from $t$ to $t_j$ and pass to the limit. Then $E(t)^{-2}\le2(T-t)/(11664\pi^4\nu^3)$. Since $\|\nabla u\|_2^4=4E^2$, this gives

$$\|\nabla u(t)\|_2\ge(23328\pi^4)^{1/4}\nu^{3/4}(T-t)^{-1/4}.$$

The viscosity exponent is **3/4**, not 3/2, for the unsquared norm.

## 4. Numerical checks and proof boundary

`certify_ns3d.py` evaluates the displayed positive constants with `mpmath.iv` at 75 decimal digits, checking widths below $10^{-60}$. The exact comparisons use rational powers and identities, not the printed midpoints. These are library interval enclosures, not kernel-checked decimal expansions.

Separately, a 24³ FFT on the $2\pi$ torus uses the solenoidal projector and $0<|k|\le7$ (no cubic zero-mode alias since $21<24$). Four seeded starts use damped iteration with projected divergence of $S^2$ preconditioned by $[|k|^2(|k|^2+9)]^{-1}$. Direct advection and Betchov integrals agree to normalized error below $10^{-12}$; Taylor–Green and ABC are null controls. Best sampled ratio 0.00757048, about 23.69% of the R³ bound. This is **not** an R³ lower bound. A separate whole-space check uses 128 curls of $e^{-|x|^2/2}(Mx+a+b(d\cdot x)^2)$, with analytic derivatives and 12-node tensor Gauss–Hermite quadrature in each dimension after Gaussian rescaling (polynomial degrees at most 12; exact in exact arithmetic). Best sampled ratio 0.00144538, about 4.52%. Neither search certifies optimality.

At $\nu=0.01$ the new whole-space cubic coefficient is 0.880143. Ayala–Protas [2], (46), fit $0.00372 E^{2.97\pm0.02}$ on the periodic box and report Lu–Doering's $0.000897 E^{2.99}$ after (48). At $E=100$ the former fit divided by $E^3$ is about 0.00324, roughly 1/272 of the whole-space coefficient. For the sampled periodic ratio $r$, optimizing amplitude gives $27r^4/(32\nu^3)\simeq0.00277$; this is not a fit at fixed $E$. Domain, fitted powers and objective differ; these are scale comparisons, not extremizer certificates.

Lean dictionary: `projection` expands the form in the moving frame; `circle` checks its quadrature; `cubic` is the eigenvalue inequality; `production` takes the fourth power of the interpolated estimate as input; `optimize` uses `rootD` $=D^{1/4}$, `rate` $=E'$, `piVal` $=\pi$; `barrier` uses real functions and actual derivatives, with `coeff` $=B\nu^4$; `gain` checks the rational comparison. Not formalized: the Fourier and PDE identifications, continuous circle integration, Sobolev duality, compactness, continuation, blow-up rate, or Python computations. In particular no opaque predicate named “Navier–Stokes” substitutes for those arguments.

`fromStrain` composes production, optimization and the strict-data barrier with `Real.pi`. Its `sixth` stands for $\|S\|_6^6$; the two input inequalities are the fourth power of the Betchov–Hölder bound and the sixth power of the projected Sobolev bound. These and the derivative laws are scalar hypotheses. Neither endpoint argument is formalized. See `outputs/lean_axioms.txt` for the eight dependency reports.

`verify_kernel.py` independently integrates the symbol with Gaussian damping $e^{-\delta^2|\xi|^2}$ at the third unit vector. With 320 latitude, 16 azimuthal and 288 radial nodes out to $7/\delta$, the spectral error in $4\pi G_\delta-M$ falls below 0.00061 at $\delta=0.01$. It also samples curls of $(1+|x|^2)^{-p}e_3$ and Gaussian-windowed plane waves. These floating tests probe scale and tensor action, not distributional equality or extremality.

## 5. Literature comparison — 17 December 2026

The comparison is to specific results, not a priority or best-known claim. For $E'\le A E^3/\nu^3$ the strict barrier gives $K_0E_0<(2/A)\nu^4$. A squared energy–enstrophy comparison must therefore be square-rooted before comparing norm products.

1. E. Miller, *Nonlinearity* 33 (2020), 5272–5323, [arXiv:1909.09125](https://arxiv.org/abs/1909.09125), Propositions 2.4 and 2.6: $A=1/(3456\pi^4)$ and $2/A=6912\pi^4$. The fractional Sobolev argument is stronger than simply applying scalar Talenti to the strain magnitude: replacing $b_*$ by $C_T$ in §3 multiplies our $A$ by eight, giving $1/(1458\pi^4)$. Against the fractional estimate our growth coefficient is $8/27$ as large; the squared threshold ratio is $27/8$, the norm-product ratio $\sqrt{27/8}$. This does not compare the full anisotropic data classes of that paper.
2. D. Ayala and B. Protas, *J. Fluid Mech.* (2017), [arXiv:1605.05742](https://arxiv.org/abs/1605.05742), (10), (46)–(48): periodic growth estimate $27/(8\pi^4)$ and numerical optimization. The barrier conversion gives $16\pi^4/27$ for the product of energies; see also [1, (2.40)]. Periodic estimates and fits are not whole-space bounds.
3. E. Miller and E. Sawyer, *Trans. AMS Ser. B* **10** (2023), 1449–1493, [arXiv:2111.12891](https://arxiv.org/abs/2111.12891), DOI 10.1090/btran/167. The strain constraint, orthogonal decomposition and projection are prior art (Theorems 1.1 and 1.3). The additional step here is to average the projection in the **physical Newton kernel**, calculate its norm $1/2$, and take a square root in the dual gradient estimate. Trace freeness alone gives no such calculation. Nor does an unspecified constrained Sobolev inequality imply the explicit sixth power $2/(27\pi^4)$.
4. E. Miller, [arXiv:2111.00040](https://arxiv.org/abs/2111.00040), surveys geometric constraints on possible blow-up. His [arXiv:2407.02691](https://arxiv.org/abs/2407.02691) studies strain–vorticity interactions: Theorem 1.2 treats a model, while the full-equation criteria impose additional hypotheses. Sharing an enstrophy identity does not transfer global model regularity to the full equation.
5. H. Zhang and Q. Liu, 3 December 2026, [arXiv:2612.05338](https://arxiv.org/abs/2612.05338), (2), (10)–(11), Theorem 1. Their stated closed radius is $3\sqrt3\nu/2$ in the Lei–Lin norm. Their symmetrized nonlinear multiplier is distinct from the matrix kernel in §1. See the transfer below.
6. Lei–Ren, [arXiv:2611.06869](https://arxiv.org/abs/2611.06869), concerns smooth **forcing**, not the zero-force problem here. Bastounis–Circelli–Hansen, [arXiv:2610.08144](https://arxiv.org/abs/2610.08144), discuss the risk of mismatch between a proof and its formal translation. Section 4 identifies the assumptions at that boundary. Neither paper is a premise for our estimate.

### Fourier-radius transfer

In our convention $X^{-1}(u)=(2\pi)^{-3}\int |\widehat u(\xi)|/|\xi|\,d\xi$. Insert and cancel $(\lambda^2+|\xi|^2)^{1/2}$ for $\lambda>0$. The second squared Cauchy–Schwarz factor before Fourier normalization is

$$\int_{\mathbb R^3}\frac{d\xi}{|\xi|^2(\lambda^2+|\xi|^2)}=4\pi\int_{0}^{+\infin}\frac{dr}{\lambda^2+r^2}=\frac{2\pi^2}{\lambda}.$$

Thus by Plancherel

$$X^{-1}(u)^2\le\frac{\lambda^2\|u\|_2^2+\|\nabla u\|_2^2}{4\pi\lambda}.$$

For nonzero data take $\lambda=\|\nabla u\|_2/\|u\|_2$; zero data are immediate. This gives $X^{-1}(u)^2\le\|u\|_2\|\nabla u\|_2/(2\pi)$. Consequently the stated Fourier radius yields by this transfer a sufficient product constant $2\pi(3\sqrt3/2)^2=27\pi/2\approx42.41$. This is not a converse or an ordering of the two admissible sets. Similarly $\|u\|_{\dot H^{1/2}}^2\le\|u\|_2\|\nabla u\|_2$ transfers an explicit critical radius to a product condition, not the reverse. No critical-space radius or exhaustive literature ranking is asserted.
