# Invariant distribution of the planar massless sinh–Gordon equation

## 1. Statement and strategy

Write $a=1/(2\pi)$, $\beta=2|b|$, $q=\beta^2/2$, $c=\mu/(2\beta)$, $D=\partial_t-a\Delta$. Thus $0<q<1$. Write $P_t$ for the heat semigroup of $a\Delta$ and $p_t$ for its kernel. Choose a smooth nonnegative even compactly supported spatial averaging kernel $\rho$ of integral one. Set $\rho_\epsilon(x)=\epsilon^{-2}\rho(x/\epsilon)$.

We use the distributional meaning of the equation
$$
 DU=\sqrt2\,\xi-c(N^+-N^-),\qquad
 N_t^\pm(dx)=\lim_{\epsilon\downarrow0}
 \epsilon^q\exp(\pm\beta(\rho_\epsilon*U_t)(x))\,dx.                 \tag{1}
$$
Here $\xi$ is space-time white noise with future increments independent of the past, and $U$ is a continuous tempered-distribution-valued process. The two spatial Wick exponentials in (1) are positive, locally finite measures for almost every time. Their masses on compact sets must be locally integrable in time, down to time zero for solutions started there. For the comparison proof even convergence in measure on the product of probability and bounded time intervals, in the vague topology, suffices. In particular it suffices to have convergence in probability at each fixed time under an invariant law. The drift in the integrated equation uses the time integrals of these spatial Wick exponentials. In particular any stationary evolution in which these exponentials are defined in probability on the one-time law and enter as locally integrable spatial measures is covered, by stationarity and Fubini. A signed space-time distribution supplied without the two prescribed spatial exponentials would not define the state-dependent normal ordering in (1). We assume no moment, spatial stationarity, absolute continuity, or Sobolev condition on the competing law. We use the same regularization for the Gibbs potential. Section 3 describes precisely the finite change of convention when comparing different regularizations.

**Theorem.** There is a stationary Markov solution of (1) whose marginal is the zero-Dirichlet exhaustion Gibbs law with translation-invariant counterterm. This is the only invariant probability law. More generally any solution on the positive half-line with a constant one-time distribution has this marginal.

A stationary construction on expanding tori supplies a reference process $G$. The two exponentials of $G$ will be denoted by $M^\pm$. For two evolutions driven by the same noise the positive part of their difference is subcaloric. In comparison with $G$ it is additionally killed by a positive multiple of one of $M^\pm$. Establishing this assertion requires identifying the exponentials on the possibly singular sets charged by the drift. We give the trace argument in Section 4. A uniform decay estimate for the killed heat equation in the stationary environment then rules out any other invariant distribution. We also construct an equilibrium process directly from zero-boundary domains, so no identification of the two static limits is presumed.

The non-elementary static inputs below are from O. Abdelghani, R. Bauerschmidt, T. Bodineau and B. Dagallier, [*Log-Sobolev inequality for the sinh-Gordon model*, version 2](https://arxiv.org/html/2609.28091v2), abbreviated ABBD. We specify which conclusions are used. In particular the dynamical prediction following their Conjecture 2.4 is not an input.

## 2. Uniform equilibrium estimates

All lattice sums defining spatial integrals have weight $h^2$. Take $R\ge4$, $0<h\le1/4$. Write $M_h^\pm(x)=h^{\beta^2/2}\exp(\pm\beta G(x))$ for the density at a site. The lattice Hamiltonian is
$$
 {\cal H}(G)=\tfrac a2(G,-\Delta_h G)+
 \tfrac{\mu}{\beta^2}\int h^{\beta^2/2}\cosh(\beta G).
$$
Here is the precise static input. In [ABBD v2, §2.1, (2.1)–(2.4) and Theorem 2.1](https://arxiv.org/html/2609.28091v2#S2.SS1) set $\varepsilon=h$, $L=R$ (an integer multiple of $h$), $\varphi=G$ and take their positive parameter to be $|b|$. Their $\Delta_\varepsilon$ sums the four neighbor differences with factor $h^{-2}$, with no division by four. Thus $a/2=1/(4\pi)$, $4b^2=\beta^2$ and $\mu_\varepsilon=\mu h^{2b^2}=\mu h^q$. Their probability $\nu$ is exactly the normalized density $e^{-{\cal H}}\,dG$. With $(\cdot,\cdot)_h$ the weighted spatial scalar product, write
$$
 \nabla_G=(h^{-2}\partial_{G(z)})_z,\qquad
 \|\nabla_G H\|_h^2=h^{-2}\sum_z|\partial_{G(z)}H|^2.
$$
These are their gradient and squared norm in dimension two. For $0<b^2<1/2$, $\mu>0$, all $h>0$ and $R\ge1$, their inequality for smooth positive $F$ reads
$$
 \operatorname{Ent}_\nu(F):=\nu(F\log F)-\nu(F)\log\nu(F)
 \le \frac{2}{\gamma}\nu\big(\|\nabla_G\sqrt F\|_h^2\big),
 \qquad \gamma=\gamma(|b|,\mu)>0 .
$$
For smooth bounded $H$ with bounded gradient, take $F=(1+\theta H)^2$ for small $|\theta|$. The two sides are $2\theta^2\operatorname{Var}_\nu H+o(\theta^2)$ and $(2\theta^2/\gamma)\nu(\|\nabla_G H\|_h^2)$. Hence, writing expectations under $\nu$,
$$
 \gamma\,\mathrm{Var}(H)\le {\bf E}\|\nabla_G H\|_h^2,\qquad
 \log{\bf E}e^{(G,f)_h}\le \|f\|_h^2/(2\gamma).
 \tag{2.1}
$$
Indeed for $Y=(G,f)_h$ one has $\nabla_G Y=f$. Using $F=e^{tY}$ gives $(t^{-1}\log\nu(e^{tY}))'\le\|f\|_h^2/(2\gamma)$ for $t>0$. Integrate to one from the value $\nu(Y)=0$ at zero. The finite-dimensional cosh tails justify the exponential tests and differentiation, and smooth scalar truncations with derivative bounded by one give the variance bound for $Y$. Section 6 extends the inequalities to the closed form domain and verifies the time normalization of the dynamics.

The linear bounds transfer to Dirichlet boxes. Embed the box in a larger periodic lattice, keep the same diagonal terms and set all edge couplings touching its exterior to zero. The marginal inside then has the Dirichlet law. Monomial expectations increase with ferromagnetic couplings. Indeed, their derivatives are covariances with edge monomials, up to positive constants. For independent copies $X,Y$, expand the product of the two monomial differences in $X+Y,X-Y$. All coefficients are nonnegative, as are the coefficients from expanding the two copies' edge weights in these variables. At each site the integral of $(X+Y)^j(X-Y)^k$ for the product of two even single-site weights vanishes if either power is odd by interchange and simultaneous sign change, and is otherwise nonnegative. The expansions are absolutely integrable by the cosh tails. All monomial expectations are themselves nonnegative by expansion of the edge weights in the original variables. Thus second moments and exponential moments for signed tests are bounded using the periodic estimates for $|f|$ extended by zero.

**Short scales.** Let $P_s=\exp(sa\Delta_h)$ on the torus with density $p_s^h$, and write $d$ for periodic Euclidean distance. Uniformly in $x,y$,
$$
 \int_0^2 p_s^h(x,y)\,ds
 =\log_+\frac1{h+d(x,y)}+O(1).
 \tag{2.2}
$$
Here $\log_+r=\max(\log r,0)$. On the plane, Fourier inversion uses the symbol $\lambda_h(k)=4a h^{-2}\sum_i\sin^2(hk_i/2)$ on $[-\pi/h,\pi/h]^2$ with density factor $(2\pi)^{-2}$. For $s\ge h^2$ it gives
$$
 p_s^{h,\mathrm{plane}}(0)=(4\pi as)^{-1}+O(h^2/s^2),\quad
 |p_s^{h,\mathrm{plane}}(z)-p_s^{h,\mathrm{plane}}(0)|
 \le C |z|^2/s^2.
$$
Indeed $\lambda_h\ge c_0|k|^2$, $\big|\lambda_h(k)-a|k|^2\big|\le C h^2 |k|^4$, and $1-\cos(k\cdot z)\le |k|^2|z|^2/2$. Integrating the resulting Gaussian errors including the tail beyond the square gives these estimates. The plane kernel is bounded for every integer $j>2$ by
$$
 C_j (h+\sqrt s)^{-2}\left(1+\frac{|z|}{h+\sqrt s}\right)^{-j}.
$$
For $s\ge h^2$, rescale frequency by $\sqrt s$. Derivatives of order one of the rescaled exponent are bounded by a constant times the rescaled frequency norm, those of order at least two by constants, and the exponential has Gaussian decay. Integrate by parts $j$ times in a largest coordinate of $z$ using periodicity of the integrand. For $s<h^2$ the same argument after rescaling by $h$ has a fixed frequency square with all derivatives bounded. Summing over images for $s\le2$ adds a bounded error at a nearest representative. For $s\le (h+d)^2$ the integral up to time two is bounded by this spatial decay, splitting at $h^2$ and distinguishing $d\le h$ from $d>h$. Above $(h+d)^2$ the diagonal approximation has error bounded uniformly in integral. Since $1/(2\pi a)=1$ this proves (2.2).

For $f\ge0$ set $J(s)=\log{\bf E}\exp(G,P_sf)$ on the torus. Integration by parts in the Gibbs density yields
$$
 J'(s)=-\|P_sf\|^2+
 \frac{\mu}{\beta}\,{\bf E}_{P_sf}
       (h^{\beta^2/2}\sinh(\beta G),P_sf)\ge-\|P_sf\|^2,
$$
where the subscript denotes linear tilt. Positivity follows from the monomial expansion above. By (2.1), $J(1)\le C\|f\|_{1}^{2}$ using the time-two heat kernel bound. Integration gives
$$
 \log{\bf E}\exp(G,f)
 \le C\|f\|_{1}^{2}+\tfrac12\int_0^2(f,P_sf)\,ds.
 \tag{2.3}
$$
Taking one or two point masses of weight $\beta$ and using sign symmetry gives
$$
 {\bf E}M_h^\pm(x)\le C,\qquad
 {\bf E}\big[M_h^\pm(x)M_h^\pm(y)\big]
 \le C\big((h+d(x,y))\wedge1\big)^{-\beta^2}.
 \tag{2.4}
$$
For Dirichlet boxes use a comparison torus large enough that distances in the box are Euclidean. The same estimates hold for the continuum densities $M^\pm_\epsilon$ at fixed $0<\epsilon\le1$ with $h$ replaced by $\epsilon$, for any limiting field. Indeed, test (2.3) with one or two translated mollifiers weighted by $\beta$, then pass to the limit using lower semicontinuity of the exponential expectation. The integral of $\log_+(1/d)$ against the two mollifiers is at most $\log_+(1/(\epsilon+|x-y|))+C$. This follows by scaling and local integrability for separations within four support radii and by pointwise comparison otherwise. In applying (2.2) the logarithmic lattice sums converge to this integral at fixed mollification scale. The contribution from separations at most $r$ is $O_\epsilon((r+h)^2(1+|\log(r+h)|))$ for small $r,h$. The linear second moment bound passes by the same lower semicontinuity.

**The constant mode.** On a torus write $A=R^2$ and $m=\mathbf{E} M_h^+(x)=\mathbf{E} M_h^-(x)$, independent of $x$. Differentiating $\mathcal H(G+\theta{\bf1})$ at $\theta=0$ gives $S=c\int(M_h^+-M_h^-)$, since $\Delta_h{\bf1}=0$. Differentiating again gives $\partial_{\bf1} S=c\beta\int(M_h^++M_h^-)$. Thus by integration by parts in the constant direction and $2c\beta=\mu$,
$$
 {\bf E}[(G,1)S]=A,\qquad
 {\bf E} S^2={\bf E}\partial_{\bf1} S=\mu m A.
$$
By (2.1), $\mathrm{Var}((G,1))\le A/\gamma$. Cauchy–Schwarz gives
$$
                 \gamma/\mu\le m\le C.                    \tag{2.5}
$$
This lower bound uses the periodic law only.

## 3. Construction of stationary solutions

### 3.1. Approximations and the Gaussian normalization

Use square tori or squares with zero exterior data, mesh $h\downarrow0$, side $R\uparrow+∞$, centered at the origin. The stationary finite-dimensional gradient diffusion is
$$
 dG_h=a\Delta_h G_h\,dt-c(M_h^+-M_h^-)\,dt+\sqrt2\,h^{-1}dB,\qquad
 M_h^\pm=h^q e^{\pm\beta G_h}.
$$
Here $B$ has independent standard components, $\Delta_h$ is the nearest-neighbor Laplacian with factor $h^{-2}$, and spatial sums carry weight $h^2$. The drift is minus the gradient of the lattice action in this scalar product. The smooth coefficients are locally Lipschitz, their radial drift is nonpositive, and the stopped squared-norm estimate gives nonexplosion. Integration by parts gives reversibility for the finite Gibbs density, or equivalently one may first kill the gradient diffusion on balls, use symmetry there, and then increase the balls using nonexplosion. Take the two-sided stationary realization by consistency on bounded intervals. Extend the driving Brownian increments off the chosen fundamental square by independent copies to the full lattice.

Let $X_h$ be the stationary full-lattice solution driven by these increments with drift $a\Delta_h X_h-X_h$, obtained by integrating the damped heat semigroup from the infinite past. In the interior, $v_h=G_h-X_h$ satisfies
$$
 (\partial_t-a\Delta_h)v_h=X_h-c(M_h^+-M_h^-).                 \tag{2}
$$
The auxiliary mass in $X_h$ cancels in this equation for the sum. The covariance of $X_h$ at equal times is $C_h=(1-a\Delta_h)^{-1}$ in the lattice scalar product. Its continuum counterpart is $C=(1-a\Delta)^{-1}$, with kernel
$$
 C(z)=\int_0^{+∞} e^{-t}p_t(z)\,dt.
$$
We record the estimates that fix all constants in the Wick comparison:
$$
 C_h(0)=\log(1/h)+d_{\rm lat}+o(1),\qquad
 C_h(z)\le \log^+\frac1{h+|z|}+O(1),\qquad
 C_h(z_h)\longrightarrow C(z)\quad(z_h\to z\ne0).            \tag{3}
$$

Here and below the discrete heat kernel $p^h_t$ is a density for the weighted sums. To verify (3), in Fourier variables on the square $[-\pi/h,\pi/h]^2$ the symbol of $-a\Delta_h$ is
$\lambda_h(k)=4ah^{-2}\sum_i\sin^2(hk_i/2)$.
It is comparable to $|k|^2$, with error at most $C_0 h^2|k|^4$ from $a|k|^2$. Fourier inversion and the mean value theorem give
$\sup_z|p^h_t(z)-p_t(z)|\le C_0h^2 t^{-2}$ for $t\ge h^2$, by integrating $C_0 h^2 t |k|^4 e^{-c_0 t |k|^2}$ and the Gaussian tail. Below $h^2$ use $p^h_t\le h^{-2}$. This gives the upper bound since $p_t(0)=1/(2t)$, and scaling $p^h_t(0)=h^{-2}p^1_{t/h^2}(0)$ shows existence of the finite part by integrating $p^1_s(0)-{\bf1}_{s\ge1}/(2s)$, an integrable function. For convergence off the diagonal, split the convolution of two half-time kernels according to which displacement exceeds $|z|/2$. The second moment of displacement is $4at$ and the supremum of the density is at most $C_0/(t+h^2)$. Thus $p^h_t(z)\le C_0/|z|^2$, giving domination near time zero off the diagonal. These arguments also give $C(z)=\log(1/|z|)+d_0+o(1)$ at zero, directly by substituting $|z|^2/t$ in the heat integral up to time one.

Consequently $(\rho_\epsilon*C*\rho_\epsilon)(0)=\log(1/\epsilon)+d_\rho+o(1)$ where $d_\rho=d_0+\iint\rho(x)\rho(y)\log(1/|x-y|)\,dx\,dy$. First take $d_\rho=d_{\rm lat}$, possible by dilating $\rho$. For arbitrary $\rho$ put $A=\exp(q(d_\rho-d_{\rm lat}))$. The calculation below shows that changing to this kernel multiplies each limiting exponential by $A$ relative to the calibrated one. Use the calibrated construction with coupling $A\mu$, so that (1) holds with the requested $\mu$. The same finite factor relates the Gibbs densities, since subtracting a continuous part from the covariance does not affect the difference of the two finite parts. More explicitly, on compact subsets of a fixed Dirichlet square the Gaussian Green kernel has the same logarithmic singularity plus a continuous remainder, by the harmonic extension formula. The second-moment calculation below therefore gives the same ratio there. Exhausting the square from inside recovers the total integrals of these positive measures. This agrees with the finite-convention proviso of ABBD, Appendix C after (C.2). In the rest of the proof use calibrated notation.

### 3.2. Compactness on interior cylinders

We detail the uniform estimates and the passage to the limit. Fix $s$ with $q<s<1$. For a lattice function of compact support use the Fourier norm $H_h^r$ with squared weight $(1+\lambda_h)^r$ in Plancherel's formula. On any fixed interior cylinder, with $\chi$ a smooth compactly supported spatial cutoff, Section 2 and (3) give, uniformly in the time slice,
$$
 {\bf E}\|\chi M_h^\pm\|_{H_h^{-s}}^2+
 {\bf E}\|\chi X_h\|_{H_h^{-s}}^2+
 {\bf E}\|\chi G_h\|_{H_h^{-2}}^2\le C_\chi.                \tag{4}
$$
Indeed the kernel of $(1-a\Delta_h)^{-s}$ is the integral of $p^h_t$ against $e^{-t}t^{s-1}dt/\Gamma(s)$. The two density bounds above give a bound $C_s(h+|z|)^{2s-2}$ at bounded distances, including the diagonal. Multiplication by $(h+|z|)^{-\beta^2}$ remains uniformly summable by counting annuli since $2s>\beta^2$. The Gaussian covariance is bounded in absolute value by the same power estimate up to a constant on bounded sets. For $G_h$ integrate the variance bound of Section 2 on Fourier test functions against the integrable weight $(1+\lambda_h)^{-2}$. All these estimates are uniform for translates of a given cutoff away from the boundary.

For a smooth space-time cutoff $\eta$ inside the cylinder we obtain
$$
 {\bf E}\left[
 \|\eta v_h\|_{L^2_tH_h^{2-s}}^2+
 \|\partial_t(\eta v_h)\|_{L^2_tH_h^{-s}}^2\right]\le C_\eta.   \tag{5}
$$
Here is the localization argument. On the full lattice and whole time line the Fourier multiplier $1+i\tau+\lambda_h$ controls both $1+\lambda_h$ and $|\tau|$. Multiplication by a sampled smooth cutoff has uniformly bounded operator norm on each fixed $H_h^r$. Its Fourier transform decays faster than any power of distance to the origin on the frequency torus, by repeated finite differences and summation by parts, and the ratio of the Sobolev weights at two frequencies is bounded by a fixed power of one plus their torus distance. Young's convolution inequality gives the assertion. The commutator of $\Delta_h$ with the cutoff maps $H_h^r$ to $H_h^{r-1}$ uniformly, by the discrete product formula, bounded smooth differences of the cutoff and the first-difference Fourier symbol. Use a larger cutoff identically one on a neighborhood at each step. Applying the multiplier estimate to (2) improves local space regularity in squared time integral from $r$ to $\min(r+1,2-s)$, starting at $-2$ by (4). The last step gives (5).

For clarity, extend cutoff lattice functions by inverse Fourier integration over the frequency square, setting the transform to zero outside it. This agrees at the sites, and the norms are uniformly equivalent to the indicated continuum Sobolev norms. Restriction of these extensions to compact subcylinders gives compactness in $L^2_t C_x$ for $v_h$ and in $C_t H^{-s}_{\rm loc}$. Indeed the spatial Fourier tail above frequency $K$ in $L^2_t C_x$ is bounded by a constant times $K^{s-1}$ times the first norm in (5), by Cauchy–Schwarz. Low frequencies are equicontinuous on compacts by the time derivative bound. For the second assertion, integration of the derivative of the squared $H^{1-s}$ norm and Cauchy–Schwarz give a uniform supremum in that norm, and the derivative gives a $1/2$-Hölder bound in $H^{-s}$. Local compact embedding and equicontinuity suffice. For $M_h^\pm$ we use weak compactness in $L^2_tH^{-s}$ locally. Pairing these Fourier extensions against a compactly supported smooth test or using the lattice sum gives the same limit. The discrepancy consists of aliases of the test transform from outside the frequency square, bounded in every fixed Sobolev norm by an arbitrary power of $h$ by rapid decay.

For $X_h$ the Gaussian covariance at lag $u$ has multiplier $e^{-|u|(1+\lambda_h)}/(1+\lambda_h)$. It converges on smooth tests to its continuum version by Fourier inversion. The second moment of any increment against a lattice test $f$ is at most $2|u|\|f\|_2^2$. Integrating over cutoff Fourier tests as in (4), then using Gaussian fourth moments, gives a fourth-moment increment bound $C_\chi|u|^2$ in $H^{-2}$ for the extensions. Hence the localized processes are tight in continuous time in local $H^{-3}$, by the continuity criterion and compact embedding. The driving noise integrated from time zero satisfies the same argument. It converges to integrated white noise since the covariances are Riemann sums. The limiting $X$ has the stationary Gaussian covariance just described and solves the damped linear equation driven by this noise, by testing the discrete equations.

Extract simultaneously over countably many expanding cylinders, both signs, and all variables just described. For the weak limits one can take countably many dense test coordinates together with the local norms. Include also the supremum in time of the full $H^{-2}$ norm of each cutoff Gaussian extension on the bounded time intervals. These suprema and norms are tight by the Gaussian increment bound, (4) and (5), so the representation theorem for weak convergence on Polish spaces gives a joint realization along a subsequence with almost sure convergence of the strong coordinates and bounded norms for the weak ones, which implies weak convergence. Cutoffs agree on overlaps in the distributional limit by the test comparison above. Positivity of the limiting measures follows by testing nonnegative functions. In particular their time-dependent masses on each compact set are locally square integrable by testing a larger smooth bump. Future noise increments remain independent of past fields by joint convergence on finite sets of tests and a monotone class argument. Stationarity passes to all finite sets of times for $G=X+v$. Equations (4)–(5) and the Gaussian increment bounds also imply $G\in C_t\mathcal S'$. On translates of a fixed unit cylinder the expected squared supremum of the local $H^{-3}$ norm is uniformly bounded in the limit. Summing with a summable polynomial weight over integral translates gives polynomial growth almost surely on every bounded time interval. A smooth partition of unity gives continuity on Schwartz tests, uniformly on bounded sets of tests.


### 3.3. Identification of the limiting drifts

Write $Z_h^\pm=h^q\exp(\pm\beta X_h)$. We show that its weak space-time limit is the spatial Wick exponential $Z^\pm$ of $X$ with the stated convention. Gaussian integration gives
$$
 {\bf E}Z_h^\pm(x)=d_h,\qquad
 {\bf E}Z_h^\pm(x) Z_h^\pm(y)=d_h^2 e^{\beta^2 C_h(x-y)},\qquad
 d_h=h^q e^{q C_h(0)}\longrightarrow e^{q d_{\rm lat}}.
$$
Thus (4) holds for $Z_h^\pm$ as well. For $X$, the two-cutoff covariance $\rho_\epsilon*C*\rho_{\epsilon'}$ is bounded above by
$\log^+(1/(|z|+\max(\epsilon,\epsilon')))+O(1)$.
Outside a fixed multiple of the larger scale use (3) in its continuum form. Inside that distance use the supremum bound of order $\max(\epsilon,\epsilon')^{-2}$ on the averaging density and integrate the positive part of the logarithm after rescaling. Off the diagonal the covariance tends to $C$. The Gaussian moment formula with these covariances and integrability of $|z|^{-\beta^2}$ proves the mean-square Cauchy property of the mollified chaos on each smooth compactly supported spatial test, also integrated in time in mean square. This gives $Z^\pm$ as positive measures, for instance by taking an almost surely convergent subsequence on a countable dense set of tests including dominating nonnegative bumps. The same moment computation with different kernels gives the finite multiplier stated in Section 3.1.

To see the identification in the joint limit, at fixed $\epsilon$ replace $Z_h^\pm$ by
$$
 \epsilon^q\exp\!\left(\pm\beta\sum_y h^2\rho_\epsilon(x-y)X_h(y)\right).
$$
This replacement converges on compact sets in the joint realization by the smooth-test convergence for $X_h$, uniform on translates of the fixed test. The latter uniformity follows from the same alias estimate and the local negative Sobolev bounds. The expected squared error on any smooth compact spatial test, integrated over bounded time, tends to zero in the iterated limit $h\to0$, then $\epsilon\to0$. Indeed expand the square using Gaussian integration. The original pair term converges by (3) and the uniform smallness $O(r^{2-\beta^2})$ for distances at most $r\ge h$. The mixed term has covariance converging to $C*\rho_\epsilon$ and the replacement pair term to $C*\rho_\epsilon*\rho_\epsilon$, by the same annulus bound for the logarithm. At this fixed scale convergence of these convolutions is uniform on compact sets by cutting out an arbitrarily small neighborhood of the singularity. Letting $\epsilon$ decrease, the continuum two-cutoff argument, also valid with just one factor mollified, makes all three terms converge to the same pair integral with prefactor $e^{2q d_{\rm lat}}$. This proves the error assertion and identifies all weak limits with $Z^\pm$.

At the sites $M_h^\pm=e^{\pm\beta v_h}Z_h^\pm$. For a bounded continuous truncation of the scalar exponential, for instance its minimum with $n$, the products converge on smooth space-time tests to the corresponding products with $v,Z^\pm$. In fact the truncated coefficients converge strongly in $L^2_t C_x$ on interior compact sets, using the local Fourier extensions, and the masses of $Z_h^\pm$ have bounded $L^2_t$ norm there along the realization. Fixed limit coefficients in $L^2_t C_x$ can be approximated in that norm by smooth functions. The discarded integral is bounded by a constant times the $L^2_t$ norm of the local $M_h^\pm$ mass times the square root of the time spent with $\sup |v_h|\ge(\log n)/\beta$ on that compact set. This tends to zero uniformly along the subsequence by (5). Monotone convergence on nonnegative tests yields
$$
 M^\pm_t=e^{\pm\beta v_t}Z^\pm_t\quad\text{for almost every }t.
$$
Since $v_t$ is spatially continuous at almost every time, these products are exactly the mollifier limits in (1) in measure under the product of Lebesgue measure on bounded time intervals with the probability law. By the mollified second-moment bound of Section 2 the masses on each compact have uniformly bounded second moments under this product measure. Thus on spatial tests the product convergence improves to convergence in mean absolute value integrated in time, and (1) also holds with normal ordering taken in space-time distributions. The equation for $G$ follows from (2) by testing. Stationarity also gives convergence in probability at any deterministic time to a measurable functional of that time's field. Indeed the probability of a discrepancy between any two cutoff measures on a fixed test is independent of time, hence the Cauchy property on the product space implies the same property at each fixed time. The limit defined by the time-slice law agrees almost everywhere with the space-time version.

### 3.4. Identification on Dirichlet squares

We give the approximation detail behind the use of ABBD, Corollary 2.3 and Appendix C, to fix the finite normalization at the boundary. Work first in one square $Q=(0,R)^2$ with $R$ fixed, and use $h=R/J$ for integers $J$, with the boundary sites pinned to zero. Translate to center the square as needed. Let $K_h$ be the covariance of the unperturbed lattice Dirichlet Gaussian field, so its kernel is the positive-time integral of the killed heat density. Denote the corresponding continuum Dirichlet Green kernel by $K$. We claim
$$
  0\le K_h(x,y)\le \log_+\frac1{h+|x-y|}+C_R,\qquad
  K_h(x,y)-C_h(x-y)\longrightarrow H_Q(x,y)
$$
locally uniformly for interior pairs, including the diagonal, with $H_Q$ the continuous interior extension of $K(x,y)-C(x-y)$.

Indeed the killed kernel is bounded by the plane kernel. For times at least one its uniform bound is $C_R e^{-c_R t}$ by the sine basis. In each coordinate the normalized eigenfunctions are $\sqrt{2/R}\sin(j\pi x/R)$ for $1\le j<J$, by sine orthogonality, with eigenvalues of the negative generator $4ah^{-2}\sin^2(j\pi/(2J))\ge 4a j^2/R^2$. The series also gives uniform convergence to the continuum kernel at each positive time by summability. This proves the first bound using (2.2) on the plane. At times below one, for interior pairs separated from the boundary by $d_0>0$, the difference of the killed and plane kernels is uniformly bounded. In fact the strong Markov property at first boundary contact bounds this difference by the supremum of the plane density for displacements at least $d_0$, bounded by $C/d_0^2$ as in Section 3.1. The mass correction $(1-e^{-t})p^h_t$ is bounded too. Splitting at a small fixed time and using the kernel convergence proves the claim. The same estimates hold in the continuum, giving continuity of the difference there.

Consequently the Gaussian field and its two weighted exponential integrals converge jointly, on interior tests, to the continuum Gaussian field and the two integrals with the calibrated normal ordering. Here are the details. For the fields, all joint Gaussian test covariances converge by the logarithmic bound, off-diagonal convergence and Riemann sums. The first moment of the positive or negative exponential density at a site is
$$
  h^q e^{q K_h(x,x)}
  \longrightarrow \exp\big(q(d_{\rm lat}+H_Q(x,x))\big).
$$
For the mollified continuum field the corresponding limit replaces $d_{\rm lat}$ by $d_\rho$. In the two-point formula one multiplies the first moments by $\exp(\beta^2 K_h(x,y))$ for equal signs. Its singularity is uniformly summable as in Section 3.3. To justify joint convergence in law, replace the lattice exponentials on compact interior tests by the exponentials of the lattice field averaged at a fixed positive scale $\epsilon$ smaller than the distance to the boundary divided by the support radius, with prefactor $\epsilon^q$. These replacements converge jointly with the fields. Indeed all finite collections of smoothed values converge by covariance convergence, and the smoothed fields are tight locally in continuous functions by the uniform second moments of every fixed order of their spatial derivatives, integrated over an interior neighborhood, and Sobolev embedding. The derivative bounds follow by testing the logarithmic kernel bound against derivatives of the fixed smooth kernel.

In mean square on a fixed test the iterated error of this replacement tends to zero. In the square expansion the original term has the two-point formula above. In the mixed and smoothed terms the cross covariance tends for fixed $\epsilon$ to $K$ convolved in one and in both variables respectively, by the same small-diagonal cutoff argument as in Section 3.3. The added continuous kernel $H_Q$ is bounded on the enlarged interior compact, so the same integrable power bound there applies as $\epsilon$ decreases. For $d_\rho=d_{\rm lat}$ the three limiting pair integrals agree. These arguments apply separately to either sign and hence give the asserted joint convergence by approximation.

Finally the first moments of the lattice densities are bounded everywhere by $C'_R$ by the diagonal upper bound. This gives expected mass at most $C''_R(r+h)$ in a boundary strip of width $r$. The limiting positive measures have the same $O_R(r)$ bound by exhaustion from the interior. Thus convergence extends to the total exponential integrals. If the Gaussian field is extended by zero for spatial averaging, its mollified variances also obey $\log(1/\epsilon)+O_R(1)$ as an upper bound up to the boundary, by positivity of the averaging kernel and the continuum logarithmic estimate. The same strip argument therefore applies to that convention. Weight the Gaussian laws by the exponential of $-\mu/(2\beta^2)$ times the sum of the two integrals. This is a bounded continuous weight of those integrals with strictly positive limiting expectation. Normalizing gives the claimed finite-volume Gibbs convergence. In particular the ratio for two choices of mollifier is exactly the constant in Section 3.1, independent of location and of $R$.

For increasing centered squares, take a diagonal sequence of meshes sufficiently small for approximation of the continuum laws on an increasing list of characteristic-function tests dense among compact smooth tests. The linear second moment bound of Section 2 extends the approximation to all tests. By ABBD, Corollary 2.3 and Appendix C, these laws tend to the stated zero-Dirichlet exhaustion law. The construction in Sections 3.1–3.3 therefore supplies a stationary solution with this specific marginal. Equivalently, tightness from the uniform linear estimate and the same diagonal construction give a stationary solution for any subsequential marginal limit along the squares, and Section 7 identifies all such limits. For the torus construction any convergent subsequence obtained above will do. Keep one such torus limit $G$ as reference.

## 4. Comparison without regularity assumptions on the other drift

Couple any solution $U$ with the reference $G$ using the same driving noise on the positive half-line. This is possible by disintegration over the common white noise, since the proof below only uses the marginal laws and equality of the noises. The path and measure spaces used in this disintegration are standard Borel, as is seen by coding distributions on countably many dense smooth tests and imposing continuity and local distribution bounds. Equivalently, on each bounded cylinder one can use the countable union over integer orders of continuous paths in local negative Sobolev spaces, increasing the order by compact embedding. Write
$$
 w=U-G,\qquad Dw=F,\qquad
 F_t=-c(N_t^+-N_t^--M_t^++M_t^-).                         \tag{6}
$$
This signed spatial measure has locally integrable variation in time. Its positive and negative Jordan parts are $F_t^+,F_t^-$.

On an interior time-space cylinder, localize the source by a smooth cutoff identically one on a larger neighborhood and subtract its heat potential integrated from an earlier time. The remainder is smooth in the interior by the interior regularity of the homogeneous heat equation. The potential is locally integrable, continuous in time in local $L^1$ by splitting off a short time interval and using integrability of the source mass. Thus $w$ has this same local continuity. We must specify its values on the sets charged by $M_t^\pm$.

### 4.1. A trace estimate and exclusion of atoms

We first arrange a common set of path-time pairs on which the argument will be deterministic. We then bound the heat potentials uniformly over small spatial averaging scales. This will let us define the trace directly from $w$.

**Common scales and kernels.** Work on the coupled path space, writing $\omega$ for the outcome. Use a bounded complete metric for vague convergence of positive Radon measures on the plane. Denote the four regularizations by $K_\epsilon=(M_\epsilon^+,M_\epsilon^-,N_\epsilon^+,N_\epsilon^-)$ and their limits by $K$, using the sum metric $d_4$. Each regularization is jointly Borel in $(\omega,t)$, by evaluation of the continuous distribution paths on translated tests and integration against a countable determining family. By (1) and Section 3.3 choose deterministic dyadic $\epsilon_n\downarrow0$ so that
$$
 {\bf E}\int_0^n d_4(K_{\epsilon_n},K)\,dt\le 2^{-n}.
$$
Convergence in measure suffices by boundedness of the metric. For the relaxed hypothesis of Section 8 start with its given dyadic subsequence. Tonelli on every bounded interval gives simultaneous vague convergence for almost every $(\omega,t)$. Use as versions of the four kernels the pointwise limits on the Cauchy set, and the zero tuple elsewhere. This set and the limits are Borel by completeness and separability. This procedure also works if the original drifts are given only as classes modulo null times. Fubini shows that on almost every path these replacements preserve all time integrals in (6).

The Jordan parts of (6) are measurable kernels too. For any bounded open $B$, $F_t^+(B)$ is the supremum of $F_t(\phi)$ over continuous compactly supported $0\le\phi\le1$ in $B$, by regularity and the Jordan decomposition. A countable uniformly dense family suffices since $|F_t|(\overline B)$ is finite. Use $-F_t$ for the other part, then exhaustion and the monotone class theorem for Borel sets. In particular, simultaneously on all balls with rational centers and positive rational radii, impose
$$
 h^{-1}\int_0^h F_{t-r}^\pm(B)\,dr\longrightarrow F_t^\pm(B)
 \quad(h\downarrow0,\ h<t).
$$
This holds almost everywhere by local time integrability, one-sided differentiation and Fubini. It is a measurable condition since rational $h$ suffice by continuity of the indefinite integrals. We work on paths satisfying the local mass bounds and (6) distributionally, conditions testable on countable exhaustions and dense tests. The local potential formula preceding Section 4.1 holds there at **every** interior time as an identity of spatial distributions, by continuity of its two sides in time.

**Bounds along a measurable subsequence.** Fix $q<s<1$ as in Section 3. For each integer $\ell\ge1$ let $E_\ell$ be the closed ball of radius $\ell$ about zero and choose a nonnegative smooth compact cutoff $\chi_\ell$ equal to one within distance four of it. Put
$$
 b_{\ell n}=\sum_{\sigma=\pm}\|\chi_\ell M_{\epsilon_n}^\sigma\|_{H^{-s}}^2,
 \qquad \sup_{n,t}{\bf E} b_{\ell n}\le C_\ell .
$$
Indeed Section 2 bounds the two-point density by $C((\epsilon_n+|x-y|)\wedge1)^{-\beta^2}$. The kernel for the squared norm is bounded near zero by $C_s|x-y|^{2s-2}$ as in (4), and $2s>\beta^2$. Choose finite deterministic $C_\ell$ accordingly. The dual norm is Borel since it is the supremum of $|\langle\chi_\ell M_{\epsilon_n}^\sigma,\phi\rangle|/\|\phi\|_{H^s}$ over a countable family of nonzero smooth compact tests dense in the test-function topology. This formula allows the value $+∞$. Form
$$
 b_n=\sum_{\ell\ge1}\frac{2^{-\ell}b_{\ell n}}{1+C_\ell},
 \qquad b_*=\liminf_n b_n .
$$
Fatou gives $\mathbf{E}\int_0^T b_*\,dt\le T$ for each $T$. At every good pair with $b_*<+∞$, start at $n_0=0$ and recursively take the least $n_j>n_{j-1}$ with $b_{n_j}\le b_*+1$. Infinitely many indices qualify. Each index is Borel by integer search (put $n_j=j$ on the exceptional set). Write $\lambda_j=\epsilon_{n_j}$. This single further sequence preserves the four vague limits and bounds both local reference norms on **all** the compacts at that pair. No limit involving integration in time will use this varying sequence.

For either sign let $\nu$ be any $M_{\lambda_j}^\pm$ or $M_t^\pm$ at the fixed pair, with the time subscript suppressed on regularizations. Then
$\|\chi_\ell\nu\|_{H^{-s}}\le A_\ell=(2^\ell(1+C_\ell)(1+b_*))^{1/2}$,
also for the limit, since the pairing with each smooth compact test converges and the dual bound passes to it. In particular the limiting squared norms are integrable locally in time almost surely. For $\phi\ge0$ smooth, one on the unit ball and supported in the radius-two ball, set $\phi_{r,y}(z)=\phi((z-y)/r)$. Fourier scaling gives
$$
 \|\phi_{r,y}\|_{H^s}^2
 =r^2\int(1+|k|^2/r^2)^s|\widehat\phi(k)|^2\,\frac{dk}{(2\pi)^2}
 \le r^{2-2s}\|\phi\|_{H^s}^2\quad(0<r\le1).
$$
For $y\in E_\ell$ test $\chi_\ell\nu$ against this bump. Thus
$$
 \nu(B_r(y))\le C A_\ell r^\alpha,\qquad
 \alpha=1-s>0,\quad 0<r\le1.                                \tag{7}
$$
For $\nu$ restricted to $E_\ell$ the bound holds for **every** center, since if the ball meets the compact the bump is still in the region where $\chi_\ell=1$. Testing a fixed larger bump also bounds the restricted total mass by $C_\ell' A_\ell$. Below we use $A$ for a common bound including these constants. In particular neither limiting reference measure has atoms.

**One-sided local potentials.** Fix one such pair with $t>0$. Let $x$ satisfy $F_t^+(\{x\})=0$. For any $\eta>0$, choose a rational ball $B$ containing $x$ with $F_t^+(B)<\eta/2$, by continuity of mass on shrinking balls and the rational basis. The simultaneous differentiation property gives $0<H<\min(1,t)$ such that
$$
 \int_0^h F_{t-r}^+(B)\,dr\le\eta h\quad(0<h\le H).
$$
Localize as after (6), with cutoff one on $[t-H,t]\times\overline B$ and supported away from time zero. On a neighborhood $O$ of $x$ compactly contained in $B$,
$$
 w_t=S+\sum_{j\ge0}(V_j^+-V_j^-),\qquad
 V_j^\pm=\int_{h_j/2}^{h_j}P_r({\bf1}_B F_{t-r}^\pm)\,dr,
 \qquad h_j=2^{-j}H .
$$
Here $S$ is smooth near $\overline O$. Besides the caloric remainder it contains terms with $r\ge H$ or with spatial separation bounded below, so all spatial derivatives follow by the Gaussian bounds and integrability of local mass. The $V_j^\pm$ are smooth and nonnegative. Both series converge in spatial $L^1$ by the integrated mass bound and $\int p_r=1$. At present only the positive series needs a trace estimate.

Let $C_\rho\ge1$ bound the support radius of $\rho$. For $V_j=V_j^+$ set
$$
 W_j(y)=V_j(y)\vee\sup_{0<\epsilon\le1,\ |z|\le C_\rho\epsilon}
                  (\rho_\epsilon*V_j)(y+z).
$$
This is Borel by continuity, taking a countable dense set of $(\epsilon,z/\epsilon)$. For each of the restricted measures above,
$$
 \sup W_j\le C\eta,\qquad
 \int W_j\,d\nu\le C A\eta h_j^{\alpha/2}.                    \tag{8}
$$
Indeed, uniformly in these shifts and scales, both $p_r(u)$ and $(\rho_\epsilon*p_r)(u+z)$ are bounded by $C/(r+|u|^2)$. When $|u|>4C_\rho\epsilon$ use the Gaussian bound at distance at least $|u|/2$. Otherwise the convolution is bounded by $C\min(r^{-1},\epsilon^{-2})$. The common majorant has supremum $C/r$ and
$$
 \sup_v\int\frac{\nu(dy)}{r+|y-v|^2}
 \le C A r^{-1+\alpha/2}
      \left(1+\sum_{k\ge0}2^{k(\alpha-2)}\right),\qquad 0<r\le1,
$$
by (7) on the central ball of radius $\sqrt r$ and on successive doubled balls, using total mass for radii above one. Integrate the majorant against $\mathbf{1}_B F_{t-r}^+\,dr$ on the $j$-th time interval, of mass at most $\eta h_j$. This proves (8) with the supremum **inside** the measure integral.

Fix $\eta$ so small that $e^{2\beta C\eta}2^{-\alpha/2}<1$, using the first constant of (8), independent of $B,H$ and the pair. For $T_j=\sum_{i=0}^j W_i$, $T_{-1}=0$,
$$
 \int(e^{2\beta T_j}-e^{2\beta T_{j-1}})\,d\nu
 \le 2\beta e^{2\beta C\eta(j+1)} C A\eta h_j^{\alpha/2}.
$$
Summation and monotone convergence give a common finite bound for $\int\exp(2\beta\sum_j W_j)\,d\nu$. Choose a smaller open neighborhood $O'$ of $x$ with $\overline{O'}\subset O$, and take $\ell$ large enough that $\overline O\subset E_\ell$. For small $\epsilon$, the convolution there uses only $O$, so
$w_\epsilon=\rho_\epsilon*w_t\le\sup_O|S|+\sum_j W_j$.
This follows by dropping the negative series in the spatial $L^1$ identity before smoothing. In particular $\int_{O'} e^{2\beta w_{\lambda_i}}\,dM_{\lambda_i}^+$ is bounded uniformly for all sufficiently large $i$.

**Excluding atoms.** At every scale $N_\epsilon^+=e^{\beta w_\epsilon} M_\epsilon^+$ by the common regularization. For a small open ball $B_r(x)\subset O'$, Cauchy–Schwarz and (7) yield
$$
 N_{\lambda_i}^+(B_r(x))\le C' r^{\alpha/2}.
$$
The same upper bound holds for $N_t^+$ since its mass on the open ball is at most the lower limit of these masses. Thus $F_t^+(\{x\})=0$ implies $N_t^+(\{x\})=0$. Any atom of $F_t^-$ would satisfy this premise by mutual singularity, contradicting $F_t^-\le c(N_t^++M_t^-)$ and (7). Applying the argument to $-w$ with signs exchanged excludes atoms of $F_t^+$ by $F_t^+\le c(N_t^-+M_t^+)$. The argument applies at every point of the fixed slice, since its only differentiation requirements were on the countable family of balls.

**A joint representative.** Define everywhere on the coupled path space
$$
 w^*(\omega,t,y)=
 \begin{cases}
 \displaystyle\lim_{k\to+∞}\langle w_t(\omega),\rho_{2^{-k}}(y-\cdot)\rangle,
        &\text{if the finite limit exists},\\
 0,     &\text{otherwise}.
 \end{cases}
$$
Each pairing is jointly Borel, being Borel in path and time for fixed $y$ and continuous in $y$ by test-function continuity. The real Cauchy criterion makes the displayed rule Borel in all three variables. Convergence of spatial approximate identities at Lebesgue points gives $w^*=w$ Lebesgue almost everywhere in the interior.

To verify the trace of this specific version, now choose $B,H$ near each $x$ as above with **both** signs small, possible since $|F_t|$ has no atoms. Write $W_j^\pm$ for the two majorants in (8) and $S_J=S+\sum_{j<J}(V_j^+-V_j^-)$. For either limiting reference measure $\nu$ on the compact, $\sum_j(W_j^++W_j^-)$ is finite $\nu$-almost everywhere and its tail from $J$ has integral at most $C A\eta H^{\alpha/2}2^{-J\alpha/2}$. This tail bounds both the absolute error in the unsmoothed series and
$$
 \sup_{|z|\le C_\rho\epsilon}
 |w_\epsilon(y+z)-(\rho_\epsilon*S_J)(y+z)|,\qquad y\in O',
$$
for all sufficiently small $\epsilon$, by the spatial $L^1$ identity (only local values of $S_J$ are used). The smoothed finite sum converges uniformly there to $S_J(y)$ even with the shifts. Sending $\epsilon$ to zero and then $J$ to infinity proves shifted convergence pointwise $\nu$-almost everywhere to the signed series and hence identifies the series with $w^*$. The integrated tail estimate gives, on every compact $K_0$ by finite covering,
$$
 \int_{K_0} \sup_{|z|\le C_\rho\epsilon}
 |(\rho_\epsilon*w_t)(y+z)-w_t^*(y)|\,M_t^\pm(dy)
 \longrightarrow0.                                             \tag{9}
$$
This is a full-scale limit. All local series agree almost everywhere for each reference measure by the same dyadic definition. The neighborhoods and time windows enter neither the definition of $w^*$ nor any path-time selection.

**Identifying the competing measures.** Fix a sign $\sigma\in\{+1,-1\}$ and $\phi$ continuous with compact support in $O'$. Write $\nu_i=M_{\lambda_i}^\sigma$, $\nu=M_t^\sigma$ locally. The preceding exponential estimate with the appropriate sign and the series formula give
$$
 \sup_{i\ {\rm large}}\int_{O'} e^{2\sigma\beta w_{\lambda_i}}\,d\nu_i
       +\int_{O'} e^{2\sigma\beta w_t^*}\,d\nu <+∞.
$$
For $n\ge1$ let $\Phi_n^\sigma(z)=e^{\sigma\beta z}\wedge n$, of Lipschitz constant at most $\beta n$. For fixed $J$ the tail estimate from (8), now uniform also for $\nu_i$, and uniform convergence of the smoothed $S_J$ give
$$
 \limsup_i\left|\int\phi\,[\Phi_n^\sigma(w_{\lambda_i})-\Phi_n^\sigma(S_J)]\,d\nu_i\right|
 \le C\|\phi\|_{\rm sup}\beta n A\eta H^{\alpha/2}2^{-J\alpha/2}.
$$
The same bound applies with $w_t^*,\nu$ in place of $w_{\lambda_i},\nu_i$. For the intervening continuous test, $\int\phi \Phi_n^\sigma(S_J)\,d\nu_i\to\int\phi \Phi_n^\sigma(S_J)\,d\nu$ by vague convergence. Let $J$ increase for fixed $n$. Then remove the truncation, using $0\le z-(z\wedge n)\le z^2/n$ for $z\ge0$ and the two squared-exponential bounds. Since $N_{\lambda_i}^\sigma=e^{\sigma\beta w_{\lambda_i}}\nu_i$ on $O'$ and its vague limit is already prescribed, we obtain equality against $\phi$. A finite partition of unity on each compact gives the measure identities
$$
 N_t^\pm=e^{\pm\beta w_t^*}M_t^\pm,\qquad |F_t|\ll M_t^++M_t^- .
$$
They hold simultaneously for almost every path and almost every time, with measurable right sides by the kernel construction. In particular no trace estimate for the competitor was assumed. Only its prescribed convergence and integrability in (1) were used.

### 4.2. Kato inequality and regularity of the difference

For smooth convex $\psi$ with bounded Lipschitz derivative, spatial smoothing of (6) gives
$$
 D\psi(w_\epsilon)=\psi'(w_\epsilon)(\rho_\epsilon*F)
                  -a\psi''(w_\epsilon)|\nabla w_\epsilon|^2
 \le\psi'(w_\epsilon)(\rho_\epsilon*F).
$$
Indeed at fixed scale $\partial_t w_\epsilon=a\Delta w_\epsilon+\rho_\epsilon*F$ is locally time integrable in the uniform spatial norm on compacts, so the ordinary chain rule applies. Against a nonnegative smooth interior test $\varphi$, the right side integrates to
$$
 \int dt\int F_t(dy)\int \rho_\epsilon(z)
       \varphi(t,y+z)\psi'(w_\epsilon(t,y+z))\,dz.
$$
The inner integral tends to $\varphi(t,y)\psi'(w_t^*(y))$ for $|F_t|$-almost every $y$ at almost every time, by shifted pointwise convergence in the proof of (9) and the absolute continuity just proved. Its absolute value is bounded by $\|\varphi\|_{\rm sup}\|\psi'\|_{\rm sup}$ on a fixed enlarged compact and vanishes off it. Thus the limit follows by domination by local variation integrated in time, with no integrability requirement on the slice constants in (8). On the left $\psi(w_\epsilon)\to\psi(w)$ locally in $L^1$ by Lipschitz continuity.

Take $\psi_n(r)=\int_0^r\theta(nz)\,dz$ for a smooth nondecreasing $\theta$ equal to zero on $(-∞,0]$ and one on $[1,+∞)$. Bounded convergence against the source gives $Dw_+\le\mathbf{1}_{\{w^*>0\}}F$ and likewise $D(-w)_+\le-\mathbf{1}_{\{w^*<0\}}F$. On $\{w^*>0\}$ the identified source is
$$
 -c(e^{\beta w^*}-1)M^+ + c(e^{-\beta w^*}-1)M^-
 \le -c\beta w^*M^+ .
$$
On $\{w^*<0\}$ apply the same calculation to $-w^*$ with the measures interchanged. At zero both coefficients vanish. The killing terms are locally integrable as measures since $\beta(w^*)_+ M^+\le N^+$ and $\beta(-w^*)_+ M^-\le N^-$. Thus, writing $w_+^*=(w^*)_+$,
$$
 D w_+\le -c\beta w_+^* M^+,\qquad
 D(-w)_+\le -c\beta(-w^*)_+ M^-.                            \tag{10}
$$
In particular $D|w|\le0$. All regularity used below for the difference follows after this comparison.

The nonnegative subcaloric distribution $|w|$ is locally bounded in the interior. To see this, mollify in space-time on a larger cylinder and multiply by a nonnegative compact cutoff equal to one near the cylinder of interest. Apply the heat potential formula, dropping the nonpositive source and integrating the cutoff gradient term by parts. The remaining kernels are bounded on the separated supports of the cutoff derivatives, giving an interior supremum bound by a constant times the larger local integral. Passing to the limit gives the claim. Thus (9) gives the same local bound on the traces. In particular $F$ belongs locally to $L^2_t H^{-s}$. Indeed each positive part is dominated on a compact by a constant times $M^++M^-$, and the $H^{-s}$ kernel is positive. The continuum version of (5) now gives $w\in L^2_{t,\rm loc}H^{2-s}_{\rm loc}$ and $\partial_t w\in L^2_{t,\rm loc}H^{-s}_{\rm loc}$ in the interior. There is a spatially continuous version at almost every time, agreeing with (9). The local $L^2$ energy identity gives
$$
 D(w^2)=2w F-2a|\nabla w|^2\le-2a|\nabla w|^2.                \tag{11}
$$
For example, regularize in space and pass to the limit using strong local $L^2_t H^1$ convergence and duality with $L^2_t H^{-s}$. The duality with each measure equals integration against the continuous version, by approximating in $H^{2-s}$, which embeds in continuous functions.


## 5. Growth and initial traces

We show that on any compact time interval strictly inside the evolution there are finite random $C,m$ such that
$$
                    |w(t,x)|\le C(1+|x|)^m.                         \tag{12}
$$
Only tempered continuity of the fields is used for global control. Enlarge the interval slightly within the evolution. By uniform boundedness on Schwartz space the family $w(t)$ there is bounded by a common Schwartz seminorm. In particular for tests supported on the radius-three ball about any $z$, the bound is $C(1+|z|)^m\|\varphi\|_{H^k}$ for an integer $k$, by Sobolev embedding.

Use cylinders $Q_r$ with spatial ball of radius $r$ about $z$ and time intervals enlarged from the fixed interval by $r$ times a fixed small margin, $1\le r\le2$. Put $I_r=\int_{Q_r} w^2$. For $1\le r<R\le2$, $d=R-r$, take a smooth cutoff $\chi$ equal to one on $Q_r$, supported inside $Q_{(r+R)/2}$, with derivatives of order $j$ bounded by $C_j d^{-j}$. Testing (11) with a second cutoff equal to one on this support inside $Q_R$ gives
$\int|\nabla(\chi w)|^2\le C d^{-2} I_R$.
The spatial negative norm of $\chi w$ at every time is bounded by $C d^{-k}(1+|z|)^m$ in $H^{-k}$, by testing against $\chi\varphi$. Splitting the spatial Fourier integral at $K\ge1$ gives
$$
 I_r\le C K^{-2}d^{-2}I_R+C K^{2k}d^{-2k}(1+|z|)^{2m}.
$$
Take $K=B/d$ with $B$ large enough for the coefficient of $I_R$ to be $\theta<2^{-4k-1}$. Iterate on successive radii $2-2^{-j}$, $j\ge0$. The remainders sum geometrically and $\theta^j I_2\to0$ for each fixed $z$ by local boundedness. This bounds $I_1$ polynomially, uniformly in $z$. The interior subcaloric bound of Section 4 on smaller cylinders centered at lattice translates gives (12) almost everywhere, and in the spatial almost-everywhere sense for every time by local $L^1$ continuity.

In fact any two admissible solutions $U^1,U^2$ with the same initial field and noise agree. Adjoin the reference $G$ over that noise as before. Both $w^i=U^i-G$ are locally bounded on strictly positive times with the continuous spatial representatives just obtained. Their difference $d=w^1-w^2$ solves
$$
 Dd=-c(e^{\beta w^1}-e^{\beta w^2})M^+
       +c(e^{-\beta w^1}-e^{-\beta w^2})M^-.
$$
The coefficients have the opposite sign to $d$, so the same convex smoothing argument as in (10), now using local boundedness and spatial continuity at almost every positive time, gives $D|d|\le0$ there. The signed source has locally integrable variation down to time zero by (1). Extending $d$ and its source by zero to negative times produces no initial delta term, since its distributional trace is zero. The local heat-potential argument after (6) now gives local $L^1$ continuity across zero. In particular $D|d|\le0$ extends across time zero, by multiplying positive-time tests by a cutoff rising from zero to one over $(\epsilon,2\epsilon)$, whose derivative contributes at most a constant times the supremum of the local $L^1$ norm in that interval.

The interior subcaloric bound across zero gives local boundedness there as well. On positive times (11) holds for $d$ by the same energy argument. It extends across zero using the same time cutoffs, since local boundedness and local $L^1$ convergence imply local squared-norm convergence to zero. Fatou's lemma on the nonnegative gradient term justifies the extension including local square integrability of the spatial gradient. The proof of (12) therefore gives polynomial growth on bounded time intervals across zero. A nonnegative subcaloric function of this growth vanishing on negative times vanishes everywhere. Indeed smooth on a slightly larger time interval and apply the maximum principle on expanding balls starting at a negative time. The boundary bound $C(1+R)^m$ times the probability that Brownian motion exits a ball of radius $R$ in a bounded time tends to zero by the Gaussian tail. Undo the smoothing to conclude. This proves the asserted uniqueness under synchronous coupling.

## 6. Exponential decay for one-sided killing

Let $G$ be the **periodic approximation limit** above, with either sign of its measure $M_t=M^\pm_t$. For sufficiently small $\delta>0$ put $V_t=c\beta\,\rho_\delta*M_t$. For nonnegative continuous compactly supported $f,g$ we claim
$$
 {\bf E}\int f(x)\,{\bf E}_x\!\left[
 e^{-\int_0^{t-s} V_{s+r}(B_r)\,dr}g(B_{t-s})\right]dx
 \le e^{-\kappa(t-s)}\|f\|_2\|g\|_2,\qquad s<t.
 \tag{6.1}
$$
Here $B$ is independent Brownian motion with generator $a\Delta$. We will obtain one $\kappa>0$ for both signs, all $s<t$ and $0<\delta\le\delta_0=(8C_\rho)^{-1}$. All operator arguments take place at finite $R,h$. Only the resulting scalar estimate will be passed to the plane.

**Generator and time units.** Write $\Lambda$ for the periodic lattice and $\mathbb T_R^2$ for the continuous square torus of side $R$. Use $\pi(dG,dx)=\nu(dG)\,dx$, with the probability of Section 2 and **unnormalized** area. At a site $z$ write $\partial_z=\partial_{G(z)}$. Differentiating both terms of the Hamiltonian gives
$$
 h^{-2}\partial_z{\cal H}
   =-a\Delta_hG(z)+(\mu/\beta)h^q\sinh(\beta G(z))
   =-a\Delta_hG(z)+c(M_h^+(z)-M_h^-(z)).
$$
Thus the drift in Section 3.1 is $-\nabla_G{\cal H}$. In the orthonormal lattice basis $h^{-1}{\bf1}_{\{z\}}$ the driving noise has variance $2\,dt$ per mode, i.e. coordinate covariance $2h^{-2}\delta_{zy}\,dt$. The independent position is $x+\sqrt{2a}\,B^0_t$ modulo $R$ for standard planar Brownian motion $B^0$ with coordinate variance $t$. Itô's factor $1/2$ therefore gives
$$
 {\cal L}={\cal L}_G+a\Delta_x,\qquad
 {\cal L}_G=h^{-2}\sum_{z\in\Lambda}
       \big(\partial_z^2-(\partial_z{\cal H})\partial_z\big),
 \qquad \Delta_x=\partial_{x_1}^2+\partial_{x_2}^2 .
$$
There are no mixed terms. For a smooth test $H$ periodic in $x$ with compact field support, integration by parts in the density $e^{-{\cal H}}$ and in area gives
$$
 -\langle H,{\cal L}H\rangle_\pi
 =D_0(H):=\int\left(h^{-2}\sum_z|\partial_z H|^2+a|\nabla_x H|^2\right)d\pi .
$$
The first summand is exactly $\|\nabla_G H\|_h^2$ of Section 2. Thus the ABBD constant enters the field gap as $\gamma$, without a factor of $a$, $h^2$ or $1/2$. The field drift uses the coefficient $a$ fixed by ABBD (2.1). Their auxiliary evolution (B.1) with unit Laplacian coefficient plays no role. The killing coefficient below is $c\beta=\mu/2$ from (10).

**The closed diffusion form.** Put $\mathcal D_0=\{H\in L^2(\pi):D_0(H)<+∞\}$, using weak first derivatives. This is a complete form domain in the norm squared $\|H\|_2^2+D_0(H)$. Indeed on each compact the density and its reciprocal are bounded, so limits of Cauchy sequences and their derivatives agree distributionally. Smooth tests as above are a core. First multiply by $\zeta_n(G)=\zeta(G/n)$ with a smooth cutoff one on the unit ball and zero outside the ball of radius two. The removed tails tend to zero by integrability and the extra derivative costs at most $C h^{-2}n^{-2}\|H\|_2^2$ in energy at fixed lattice. Then use ordinary Sobolev convolution in $G,x$, periodic in $x$, on a slightly larger compact. Fourier approximation in $x$ of the resulting smooth functions even gives a core of finite sums of products with smooth field cylinders, since there are finitely many field coordinates. The identical argument works for the field alone.

We check that this closure gives the process just specified. Its semigroup is a symmetric contraction on $L^2(\pi)$ by Section 3.1 and independence, strongly continuous by path continuity first on bounded continuous tests and then by density. Itô's formula integrated in time gives its generator equal to $\mathcal L$ on the smooth tests, since $\mathcal L H$ is bounded with compact field support. For uniqueness of the self-adjoint extension, let $u\in L^2(\pi)$ annihilate the range of $1-\mathcal L$ there. In divergence form $u$ solves $(1-\mathcal L)u=0$ distributionally. Local elliptic regularity gives smoothness (strict ellipticity at fixed mesh and smooth positive density). Testing with $\zeta_n^2 u$ and expanding the square gives
$$
 \|\zeta_n u\|_2^2+D_0(\zeta_n u)
   =\int |u|^2\|\nabla_G\zeta_n\|_h^2\,d\pi
   \le C h^{-2}n^{-2}\|u\|_2^2 .
$$
Thus $u=0$ and the range is dense. If $L$ is the process generator and $A_0$ the nonnegative Friedrichs operator of $D_0$, the bounded operators $(1-L)^{-1}$ and $(1+A_0)^{-1}$ agree on that range, hence everywhere. Thus $L=-A_0$. This also proves the field-only assertion on omitting $x$.

**Functional inequalities on the domain.** Write $\mathcal E_G(H)=\nu(\|\nabla_G H\|_h^2)$ on the field domain. On its core, use $F=H^2+\varepsilon$ in the entropy inequality of Section 2, then send $\varepsilon$ to zero, since $\|\nabla_G\sqrt F\|_h\le\|\nabla_G H\|_h$. For form convergence, squares converge in $L^1(\nu)$ and $r\log r\ge-1/e$ for $r\ge0$ with $0\log0=0$. Fatou along a subsequence realizing the lower limit and converging almost everywhere gives lower semicontinuity of entropy. Variance is continuous in $L^2$. Hence on the full field domain
$$
 \operatorname{Ent}_\nu(H^2)\le 2\mathcal E_G(H)/\gamma,\qquad
 \gamma\operatorname{Var}_\nu H\le\mathcal E_G(H).
$$
For $H\in\mathcal D_0$ the field sections belong to this domain for almost every $x$ by Fubini and weak differentiation (or by subsequence convergence of core approximants in the field form norm for almost every $x$). Integrating gives the conditional entropy and variance bounds with field energy at most $D_0(H)$.

For clarity, the associated hypercontractivity concerns the field variables. Let $Q_\tau$ be the field semigroup, $p=1+(p_0-1)e^{2\gamma\tau}$, $p_0>1$, and $u=Q_\tau H$ initially for $0<d\le H\le D'<+∞$. These bounds persist by the Markov property. For $\tau>0$ the spectral theorem gives differentiability in $L^2$ and membership in the operator domain. Powers of $u$ belong to the form domain by the Sobolev chain rule on $[d,D']$. Differentiating the norm and using the polarized form gives
$$
 \frac{d}{d\tau}\log\|u\|_{p}
 =\frac{p'\operatorname{Ent}_\nu(u^p)-4(p-1)\mathcal E_G(u^{p/2})}
        {p^2\nu(u^p)}\le0.
$$
Indeed $\nu(u^{p-1}\mathcal L_G u)=-4(p-1)\mathcal E_G(u^{p/2})/p^2$, and $p'=2\gamma(p-1)$. Boundedness and strong continuity give the endpoint at zero. Approximate $|H|$ by bounded truncations plus a positive constant tending to zero and use positivity and Fatou to obtain $\|Q_\tau H\|_{p}\le\|H\|_{p_0}$ for every $H\in L^{p_0}(\nu)$. By independence and spatial heat contraction this also bounds the free product semigroup from $L^2_x L^{p_0}_\nu$ to $L^2_x L^p_\nu$ (apply the field estimate pointwise, then Minkowski). Only the conditional gap is needed below. A uniform gap for the free product on all centered functions would fail on spatial modes of wavelength $R$.

**A potential at arbitrary mesh and smoothing scales.** Tile the torus by the half-open squares $C_z=z+[-h/2,h/2)^2$ modulo $R$. For either sign extend $M_h^\pm$ by the constant $M_h^\pm(z)$ on $C_z$, writing the extension as $m_h(G,u)$. Periodize $\rho_\delta$ and set
$$
 V(G,x)=c\beta\int_{\mathbb T_R^2}\rho_\delta(x-u)m_h(G,u)\,du
       =c\beta\sum_z M_h^\pm(z)\int_{C_z}\rho_\delta(x-u)\,du .
$$
The weights sum to one even if $\delta<h$. By (2.5) the mean is independent of $x$ and satisfies
$$
 m_V=\nu(V(\cdot,x))=c\beta m\ge c\beta\gamma/\mu=\gamma/2=:m_0>0.
$$
It is also uniformly bounded above. With $d$ the torus distance, $u\in C_z$, $v\in C_{z'}$, we have $d(u,v)\le d(z,z')+\sqrt2 h$. Thus (2.4) gives
$$
 \nu(m_h(\cdot,u)m_h(\cdot,v))\le C(d(u,v)\wedge1)^{-\beta^2},\qquad
 \nu(V(\cdot,x)V(\cdot,y))\le C((\delta+d(x,y))\wedge1)^{-\beta^2}.
$$
For the second bound, if $d(x,y)>4C_\rho\delta$, the two supports are separated by at least $d(x,y)/2$. Otherwise, at each $u$ in the first support the integral in $v$ costs at most $C\delta^{-2}\int_0^{6C_\rho\delta} r^{1-\beta^2}\,dr\le C'\delta^{-\beta^2}$. These small balls are Euclidean since $R\ge4$. This proof requires no relation between $h$ and $\delta$.

Use the spatial norm $\|v\|_{H_a^1}^2=\int(v^2+a|\nabla v|^2)\,dx$ and its dual. The kernel $J_R$ of $(1-a\Delta_x)^{-1}$ is positive and has integral one, by integration of the periodic heat kernel against $e^{-\tau}d\tau$. For $\tau\le1$, in the centered fundamental square the central image has density $(4\pi a\tau)^{-1}e^{-d^2/(4a\tau)}$. All other images together contribute at most $C\tau^{-1}\sum_{k\in\mathbb Z^2\setminus\{0\}}e^{-c_1 R^2|k|^2/\tau}\le C'$ for a fixed $c_1>0$. For $\tau\ge1$ use contraction from time one. Integrating gives $J_R\le C(1+\log_+(1/d))$ off the diagonal. Consequently
$$
 \sup_x\int J_R(x,y)\,\nu(V(\cdot,x)V(\cdot,y))\,dy
 \le C\left(1+\int_0^1 r^{1-\beta^2}(1+|\log r|)\,dr\right)=:C_0^2<+∞ .
$$
For $d\ge1$ we used integral one, so no volume factor occurs. Symmetry and $2|v(x)v(y)|\le v(x)^2+v(y)^2$ give, for deterministic $v\in L^2(dx)$,
$$
 {\bf E}\|Vv\|_{H_a^{-1}}^2
 =\iint J_R(x,y)\,\nu(V(\cdot,x)V(\cdot,y))v(x)v(y)\,dx\,dy
 \le C_0^2\|v\|_2^2.                                      \tag{6.2}
$$
The same absolute bound justifies Fubini. At fixed field the potential is bounded in space. The equality uses the inverse of the Riesz map $1-a\Delta_x$ for the stated $H_a^1$ norm.

**Closed killing form and its lower bound.** Define
$$
 W(H)=\int V|H|^2\,d\pi,\qquad
 \mathcal D=\mathcal D_0\cap L^2(V\,d\pi),\qquad
 \mathfrak q(H)=D_0(H)+W(H).
$$
This form is closed since a Cauchy sequence in the sum norm has consistent limits in the two spaces by almost everywhere subsequence convergence and $V\,d\pi\ll\pi$. The smooth core above remains a core. Field cutoffs now also remove a vanishing tail of $V|H|^2$, and on each enlarged compact $V$ is bounded, so the same smoothing works. In particular the form is densely defined.

For real $H\in\mathcal D$ write $v(x)=\nu(H(\cdot,x))$, $r=\|v\|_2$, $u^2=\|H-v\|_{L^2(\pi)}^2$, $D_0=D_0(H)$ and $W=W(H)$. Then
$$
 \|H\|_{L^2(\pi)}^2=r^2+u^2,\qquad
 \gamma u^2\le D_0,\qquad
 {\bf E}\|H-v\|_{H_a^1}^2\le u^2+D_0 .
$$
The last inequality holds because weak spatial gradients commute with averaging and the complementary orthogonal projection is contractive. Pair $Vv$ with $H-(H-v)$ and use weighted Cauchy–Schwarz on the first term and spatial duality, (6.2) and Cauchy–Schwarz in the field on the second. This gives
$$
 m_V r^2=\int VvH\,d\pi-\int Vv(H-v)\,d\pi
 \le \sqrt{m_V}\,r\sqrt W+C_0 r\sqrt{D_0+u^2}.
$$
Dividing by $m_V r$ when $r>0$ and squaring gives $r^2\le 2W/m_V+2C_0^2(D_0+u^2)/m_V^2$, also true at $r=0$. Adding the bound on $u^2$ proves
$$
 \mathfrak q(H)\ge\kappa\|H\|_{L^2(\pi)}^2,\qquad
 \kappa=\left(\gamma^{-1}+2/m_0+
             2C_0^2(1+\gamma^{-1})/m_0^2\right)^{-1}>0 .
$$
Real and imaginary parts give the complex version. The constants depend only on the fixed model and kernel. In the uncalibrated convention of Section 3.1, the lattice coupling is $A\mu$ and the limiting measure in (1) is $A$ times the calibrated measure. Thus the lattice killing multiplier is $A\mu/2$ and the mean bound is still half the corresponding gap $\gamma(|b|,A\mu)$. This conversion is independent of all three scales.

**Feynman–Kac for the unbounded potential.** Let $A_V$ be the nonnegative self-adjoint operator of $\mathfrak q$. Put $V_M=V\wedge M$ for positive integers $M$. The forms $\mathfrak q_M=D_0+\int V_M|\cdot|^2\,d\pi$ on $\mathcal D_0$ have operators $A_{V_M}=A_0+V_M$ by bounded perturbation. Write $Z_r=(G_r,B_r)$ for the independent product diffusion on the two finite-volume factors. For bounded Borel $H$ and $T>0$,
$$
 (e^{-T A_{V_M}}H)(G,x)
 ={\bf E}_{G,x}\left[\exp\left(-\int_0^T V_M(Z_r)\,dr\right)H(Z_T)\right]
 \quad\text{for }\pi\text{-almost every }(G,x).
$$
Indeed expand the exponential over ordered times $0=r_0<r_1<\cdots<r_j<T$. For $j\ge1$ the Markov property gives the integrand
$(-1)^j\big(\prod_{i=1}^j e^{-(r_i-r_{i-1})A_0}V_M\big)e^{-(T-r_j)A_0}H$ with increasing indices from left to right. The term of order zero is $e^{-TA_0}H$.
The integrated operator norms are bounded by $(MT)^j/j!$. This is the convergent iterated Duhamel series for the bounded perturbation, as follows by integrating the derivative of $e^{-rA_0}e^{-(T-r)A_{V_M}}$ on the common operator domain and iterating.

For precision, $\sup_M\mathfrak q_M$ has finite domain exactly $\mathcal D$ and value $\mathfrak q$ there by monotone convergence. To see strong resolvent convergence, for $f_0\in L^2(\pi)$ let $u_M=(1+A_{V_M})^{-1}f_0$ minimize
$$
 I_M(v)=\|v-f_0\|_2^2+\mathfrak q_M(v),
$$
and let $u=(1+A_V)^{-1}f_0$ minimize the analogous $I$. The minima increase and are at most $I(u)$. The $u_M$ are bounded in the free form norm by comparison with zero. For a weak cluster point $v$ in that norm, weak lower semicontinuity at every fixed truncation $K$ gives $I_K(v)\le\lim_M I_M(u_M)$, by using $M\ge K$ along the subsequence. Taking the supremum gives $I(v)\le\lim_M I_M(u_M)\le I(u)$. Thus $v=u$ and the minima converge to $I(u)$. Moreover
$$
 \|u-u_M\|_2^2\le I_M(u)-I_M(u_M)\longrightarrow0
$$
by the minimizing equation. Uniform polynomial approximation on $[0,1]$ of $z\mapsto\exp[-T(z^{-1}-1)]$, extended by zero at zero, now gives strong semigroup convergence by functional calculus on these contractive resolvents.

On paths, the integrals of $V_M$ increase to that of $V$, finite at fixed mesh by nonexplosion, continuity and local boundedness. For bounded $H$ dominated convergence gives the expectation with $V$, also in $L^2(\pi)$ since $\pi$ is finite. It therefore represents $e^{-T A_V}$. For general $L^2$ data the representation extends by truncation since the absolute expectation is bounded by $e^{-T A_0}|H|$, an $L^2$ contraction in norm. The same domination gives the field hypercontractive estimate in the mixed norms above for the killed semigroup. We use coercivity only for the full potential, so no lower bound uniform in $M$ is required.

**The torus estimate.** The spectral theorem gives $\|e^{-T A_V}\|_{2\to2}\le e^{-\kappa T}$. Lift spatial tests $f_R,g_R$ on the torus to functions constant in $G$ without changing their norms. For $T=t-s$, pairing them through the semigroup and using stationarity of the field gives
$$
 \int_{\mathbb T_R^2}f_R(x)\,{\bf E}{\bf E}_x
 \left[e^{-\int_0^T V(G_{s+r},B_r)\,dr}g_R(B_T)\right]dx
 \le e^{-\kappa T}\|f_R\|_2\|g_R\|_2 .
$$
The inner expectation averages only the independent Brownian path. This estimate holds for every $R\ge4$, $0<h\le1/4$ with $R/h$ integral and $0<\delta\le\delta_0$.

**Passage to the plane.** Fix $s<t$ and $\delta$ in this range. Use the same subsequence $(R_j,h_j)$ with $R_j\to+∞$, $h_j\to0$ that produced $G$ in Section 3. For the chosen sign write, in the centered fundamental squares,
$$
 \Xi_j(d\tau,dy)=d\tau\sum_z h_j^2 M_{h_j}^\pm(\tau,z)\,\delta_z(dy),
 \qquad \Xi(d\tau,dy)=d\tau\,M_\tau^\pm(dy) .
$$
On the joint realization there is almost sure vague convergence on compact space-time tests. Indeed Sections 3.2–3.3 give convergence on smooth tests by the weak coordinates and the lattice test comparison. Use a countable dense family and nonnegative smooth bumps majorizing each member of a compact exhaustion. Positivity bounds the masses there along the sequence and uniform approximation then gives convergence on **all** continuous compactly supported tests on one event. The limit has zero mass on every fixed time slice because of its time density.

For large $j$ periodize $f,g$ from their compact supports in the centered square. Their torus norms are exactly the plane norms, $\|g_{R_j}\|_{\rm sup}=\|g\|_{\rm sup}$, and the starting integral is over $\operatorname{supp} f$. Use an independent standard Brownian motion and project the same lifted path $b_r=x+\sqrt{2a}\,B^0_r$ modulo each $R_j$. For fixed $x$ and a continuous path on $[0,T]$, its range enlarged by $C_\rho\delta+2$ is compact and eventually inside the square. Thus $g_{R_j}(B_T)=g(b_T)$ eventually and all kernel contributions along the path can be read in the plane. Extend the path constantly beyond its endpoints and set
$$
 k_b(\tau,y)=\rho_\delta(b_{\tau-s}-y).
$$
On $[s,t]$ this is continuous with support in a fixed spatial compact $K_b$, which we take large enough to contain also all contributing cells and their centers. Replacing the integral of the kernel on each cell by its value at the center times $h_j^2$ gives
$$
 \left|\int_0^T V(G_{h_j,s+r},B_r)\,dr
    -c\beta\int_{[s,t]\times\mathbb R^2} k_b\,d\Xi_j\right|
 \le C c\beta h_j\|\nabla\rho_\delta\|_{\rm sup}
           \Xi_j([s,t]\times K_b)\longrightarrow0 .
$$
Here $G_{h_j,s+r}$ denotes the lattice field at time $s+r$. The mass is bounded by the compact exhaustion on the convergence event. This is where $\delta$ is held fixed. The derivative bound enters only this vanishing error.

To remove the time indicators, sandwich $\mathbf{1}_{[s,t]}$ between continuous compactly supported cutoffs differing only in arbitrarily thin endpoint strips. After multiplying by $k_b\ge0$ the two integrals converge by vague convergence. Their limiting difference tends to zero by local finiteness and zero endpoint mass. Thus the integrated potential tends to $c\beta\int_0^T(\rho_\delta*M_{s+r})(b_r)\,dr$, finite by local time integrability. The realization can be tensored with the independent Brownian law. Dominated convergence with bound $|f(x)|\|g\|_{\rm sup}$ in the starting point, field and Brownian variables proves (6.1). The same $\kappa$ works at every fixed $\delta$ since neither its formula nor the right side before passage depends on $\delta,R_j,h_j$.

Finally the measure $dx\,{\bf P}_x(db)$ on Brownian paths over $[0,T]$ is invariant under reversal by symmetry of each heat density in its finite-dimensional distributions. Conditional on the field, reversing paths interchanges $f,g$ and changes $V_{s+r}$ to $V_{t-r}$. This proves the backward version used in Section 7 without a time-reversal hypothesis on the limiting field.

## 7. Convergence and identification of the invariant law

Fix $s>0$ and put $u=w_+$ or $u=(-w)_+$, with the corresponding choice $M=M^+$ or $M^-$. Write $u_\delta=\rho_\delta*u$. By (10) and Section 4,
$$
 D u_\delta\le -V u_\delta+E_\delta,\quad
 V=c\beta\,\rho_\delta*M,\quad
 E_\delta=c\beta\big[(\rho_\delta*M)u_\delta-\rho_\delta*(uM)\big].
$$
For each compact cylinder inside the time domain,
$\int |E_\delta|\,dx\,dt\to0$ there almost surely. Indeed the integral is bounded by $c\beta$ times the integral against $M_t(dy)\,dt$ on a slightly larger cylinder of the spatial oscillation of $u_t$ within $2C_\rho\delta$ of $y$. This tends to zero by almost-every-time continuity and the common local bound. This estimate concerns a convolution of a measure, distinct from the Wick regularization of the original field.

For deterministic continuous nonnegative compactly supported $f$, define
$$
 Y_\delta(g)=\int f(x)\,{\bf E}_x\!\left[
          e^{-\int_0^{t-s}V_{t-r}(B_r)\,dr} g(B_{t-s})\right]dx,
$$
where expectation inside the integral is only over Brownian motion. We claim for any fixed $t>s$ and any sequence $\delta\downarrow0$,
$$
                    \int f u_t\le \liminf_{\delta\downarrow0}Y_\delta(u_s).   \tag{13}
$$
Apply backward Brownian comparison in a ball of radius $R$ containing the support of $f$, stopping at its boundary. On the event of no exit the initial term is at most $Y_\delta(u_\delta(s))$ by nonnegativity. The source error after integration over starting points is at most $\|f\|_{\rm sup}\int_s^t\int_{|x|\le R}|E_\delta|$, by heat-kernel symmetry and the fact that killing only decreases mass. The exit term is at most a polynomial in $R$ from (12), uniform for small $\delta$, times $\|f\|_1$ times the maximal exit probability from the support. To justify comparison for the distributional time inequality, first convolve it in time by a nonnegative smooth approximate identity on a slightly larger interval. For fixed $\delta,R$, $u_\delta$ is continuous in time uniformly on the ball by local $L^1$ continuity, and $V,E_\delta$ are time integrable in the uniform spatial norm. Thus the smoothed product differs from the product of the smoothings by an error tending to zero in this same integrated norm. Ordinary stopped Itô calculus for the smoothed inequality, followed by dominated convergence for the bounded exponential factors, gives the stated comparison. The difference between $Y_\delta(u_\delta(s))$ and $Y_\delta(u_s)$ tends to zero, bounded in absolute value by $\int P_{t-s}f\,|u_\delta(s)-u_s|$ using (12) and local convergence. Send $\delta$ to zero and then $R$ to infinity at fixed $t$. The Gaussian exit bound gives (13).

No independence of the initial discrepancy from the future reference process is needed. Fix integer $m$ and the event $A_m$ that $u_s(x)\le m(1+|x|)^m$ almost everywhere. These events increase to probability one by (12). For $T=t-s\ge1$ put $g_T=m(1+|x|)^m\chi(x/T)$, where $0\le\chi\le1$ is continuous, equals one on the unit ball and vanishes outside the radius-two ball. On $A_m$, positivity gives
$$
 Y_\delta(u_s)\le Y_\delta(g_T)
       +m\int_{|x|>T}(P_T f)(x)(1+|x|)^m\,dx.
$$
The last term tends to zero by the explicit Gaussian density, since $f$ has fixed compact support. By (13), Fatou's lemma and (6.1),
$$
 {\bf E}\!\left[{\bf1}_{A_m}\int f u_{s+T}\right]
 \le e^{-\kappa T}\|f\|_2\|g_T\|_2+o(1)\longrightarrow0
$$
for each fixed $m$, since $\|g_T\|_2=O_m(T^{m+1})$. Letting $m$ increase shows that the spatial test integral converges to zero in probability. Applying this to both signs with $f$ the absolute value of a smooth test shows $(U_t-G_t,\varphi)\to0$ in probability for every compact smooth $\varphi$. If $U$ has constant one-time distribution, comparison of characteristic functions gives equality of that distribution with the reference law. Compact smooth tests determine probability laws on tempered distributions. Applying this conclusion to the zero-boundary solution from Section 3 identifies the law as the required Gibbs measure.

## 8. The transition probabilities

Call an initial field admissible if it admits a solution of (1) on the half-line. We show that these fields form a Borel set, that their solution laws give a single transition semigroup, and that the Gibbs law is concentrated there. This does not require existence for every tempered distribution, including those for which the Wick drift may be undefined.

First, in (1) it suffices to ask for convergence in measure along **some** subsequence of the dyadic scales, simultaneously on all bounded time intervals. In fact, throughout Section 4 the competitor only needed a sequence with almost everywhere convergence, which one can extract from this subsequence since the reference has full convergence in measure. The conclusion gives $U=G+w$ with $w$ spatially continuous at almost every positive time and $N^\pm=e^{\pm\beta w}M^\pm$ there. For any sequence of positive scales tending to zero, select a further subsequence giving almost everywhere vague convergence of both reference exponentials. Uniform convergence on spatial compacts of the mollifications of $w$ at those times gives the same vague convergence to $N^\pm$ for the competitor, by multiplication. This proves full convergence in measure. The relaxed criterion will simplify conditioning.

Encode a solution by $U$, the noise integrated from zero, and the time-indexed pair of positive Radon measures $N=(N^+,N^-)$ modulo equality at almost every time. Continuous tempered paths have a standard Borel coding. For example use their Hermite coefficients as continuous scalar functions. The condition of a common polynomial bound in the coefficient index on each time interval $[0,j]$ with $j$ a positive integer is Borel and characterizes such paths by the Schwartz sequence representation and uniform boundedness. Conversely the bound and coordinate continuity give continuity on bounded sets of Schwartz tests by summing the rapidly decreasing tails. The measure pair takes values in the Polish space of pairs of positive locally finite measures with the vague topology. Use for its paths the space of measurable functions into that space modulo almost everywhere equality, with local convergence in measure. This is Polish with the metric given by the sum over $j\ge1$ of $2^{-j}$ times the time average over $[0,j]$ of a bounded complete metric for the pairs. Completeness follows by extracting a subsequence with summable distances on bounded intervals and taking its almost everywhere limit. Step functions using rational endpoints and a countable dense set of values suffice for separability.

The pairs $(x,\mathcal P)$ of deterministic initial fields and joint solution laws are a Borel set. Indeed use the following countable conditions.

* Impose the initial value and the integrated white noise law, and independence of future noise increments from the joint past at rational times, by countable generating classes. These conditions imply independence at every deterministic time by approximation from above and continuity of integrated noise. The past of $N$ is encoded by restriction to time intervals.
* Require almost sure finiteness of the integrals of the local masses on each bounded cylinder in a countable exhaustion, and test the distributional equation almost surely on a countable dense family of smooth tests in each such cylinder. The integrals are Borel by truncation of continuous measure evaluations against compactly supported bumps, approximation of continuous space-time tests by finite sums of products and passage to limits. Initial values use continuity.
* Require the lower limit over dyadic scales of the expected bounded path metric between the pair of regularized densities and $N$ to be zero. Regularization at a fixed scale is Borel, as follows by testing against compact smooth functions and using continuity in space and time. This condition is exactly the relaxed criterion above.

For any $x$ the graph has at most one law. Couple two candidate laws over their common noise. By Section 5 the fields agree, and uniqueness of limits in measure identifies their two measures. By the Borel injective image theorem applied to projection onto $x$, the domain $\mathcal A$ is Borel and the solution law $\mathcal P_x$ is Borel on it.

For any solution, condition the shifted future, including the future noise increments, on the past at deterministic time $s\ge0$. The conditional laws satisfy the first two groups of conditions with initial field $U_s$, by disintegration and independence of increments, using the countable tests. For the last group choose a dyadic subsequence with summable expected shifted path distances before conditioning. Their conditional expectations are summable almost surely. Hence $U_s\in\mathcal A$ almost surely and the conditional law is $\mathcal P_{U_s}$. In particular the transition probabilities $\mathcal T_t(x,\cdot)=\mathcal P_x(U_t\in\cdot)$ on $\mathcal A$ satisfy the semigroup law at all deterministic times. Conversely any mixture with initial law on $\mathcal A$ is a solution, by the defining properties and bounded convergence of the expected path metrics as the scale decreases. Applying the conditional statement at zero to the stationary Gibbs solution proves invariance. An invariant probability for the semigroup gives a solution with constant marginal and hence by Section 7 must be the Gibbs law.
