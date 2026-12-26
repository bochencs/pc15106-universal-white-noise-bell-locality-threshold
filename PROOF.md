# The universal Bell-locality threshold under white noise has order \((\log d)^2/d^2\)

Solution to OpenPhysics Commons problem PC-15106 (PC-015106). All logarithms are natural. The experiment is a single-copy bipartite Bell test with finitely many settings and finitely many outcomes. All runs count. The noise is global white noise \(I_{d^2}/d^2\).

Let \(p_{\mathcal M}(d)\) be the largest \(p\) such that
\[
        p\rho+(1-p)I_{d^2}/d^2                                        \tag{1}
\]
is local for every density matrix \(\rho\) on \(\mathbb C^d\otimes\mathbb C^d\), for all finite experiments from the measurement class \(\mathcal M\). Use POVM for all finite measurements, PVM for projective measurements, and binary for two-outcome projective measurements. The thresholds are well defined by closedness of each finite local polytope, intersection over experiments and convexity with the white-noise state.

**Theorem.** For absolute constants \(c,C>0\) and all sufficiently large \(d\),
\[
 c\frac{(\log d)^2}{d^2}
 \le p_{\rm POVM}(d)\le p_{\rm PVM}(d)\le p_{\rm binary}(d)
 \le C\frac{(\log d)^2}{d^2}.                                        \tag{2}
\]
The upper bound uses a maximally entangled state of Schmidt rank \(\lceil 10^{12}\log d\rceil\) embedded in the larger space. Each yes projector has rank one. The constants are chosen for simple inequalities.

[Almeida, Pironio, Barrett, Tóth and Acín, equations (12), (19), (20) and Table I](https://arxiv.org/pdf/quant-ph/0703018) give a universal PVM lower bound of order \((\log d)/d^2\) and an upper bound of order \(1/d\). Their projective model for the maximally entangled state of full Schmidt rank has a larger visibility of order \((\log d)/d\). The corresponding distinction also appears in the [review of Brunner et al., pp. 22–24](https://arxiv.org/pdf/1303.2849). Here the rank used in the upper bound grows much more slowly than the ambient dimension.

The arguments for the two bounds are independent apart from one elementary Gaussian estimate. For the upper bound we condition the distribution of the *settings* on one joint outcome under a hypothetical local model. This produces product measures with limited average relative entropy. For the lower bound we construct normalized local responses with exactly prescribed second moments under a weighted Gaussian measure. The construction treats the large Schmidt amplitudes separately. This keeps both single-party marginals under control, including for nearly product sources.

## 1. A Gaussian estimate

Write \(\Gamma_n\) for the standard circular complex Gaussian on \(\mathbb C^n\), with density \(\pi^{-n}e^{-\|z\|^2}\). Each real coordinate has variance \(1/2\). For probability measures \(\mu\ll\gamma\) use \(D_{\rm KL}(\mu\Vert\gamma)=\int \log(d\mu/d\gamma)\,d\mu\).

For bounded real \(C^1\) functions \(F\) with Lipschitz constant \(L_0\) in Euclidean norm, we will use
\[
\begin{split}
 \Pr_{\Gamma_n}(F-\mathbb E F\ge z)&\le \exp(-z^2/(4L_0^2)),\qquad z>0,\\
 |\mathbb E_\mu F-\mathbb E_{\Gamma_n} F|
 &\le 2L_0\sqrt{D_{\rm KL}(\mu\Vert\Gamma_n)}.                         \tag{3}
\end{split}
\]
A constant function satisfies the corresponding bounds directly. Here is a proof. For independent \(G,G'\sim\Gamma_n\) put \(Z_t=G\cos t+G'\sin t\). Its derivative \(Z'_t\) is independent of \(Z_t\) with the same standard law. Jensen's inequality with an independent copy, followed by Jensen over \(0\le t\le\pi/2\), yields for real \(b\)
\[
 \mathbb E e^{b(F(G)-\mathbb E F)}
 \le \mathbb E e^{b(F(G)-F(G'))}
 \le \frac2\pi\int_0^{\pi/2}\mathbb E
      e^{-b(\pi/2)\nabla F(Z_t)\cdot Z'_t}\,dt
 \le e^{b^2 L_0^2}.
\]
The real dot product is used in the exponent. The Gaussian integral gives the smaller exponent \(b^2\pi^2 L_0^2/16\). Exponential Markov and optimization give the first assertion. For the second use
\[
     \int H\,d\mu\le D_{\rm KL}(\mu\Vert\gamma)+\log\int e^H\,d\gamma, \tag{4}
\]
obtained by applying Jensen to \(e^H/(d\mu/d\gamma)\) under \(\mu\). Apply (4) to both signs of \(b(F-\mathbb E_{\Gamma_n}F)\) and optimize.

## 2. Upper bound by binary projectors

Fix \(r=\lceil10^{12}\log d\rceil\) and \(p=100r^2/d^2\). Take \(d\) sufficiently large that \(2\le r\le d\) and \(p\le1/2\). Embed the pure state of vector \(r^{-1/2}\sum_{k=1}^r |kk\rangle\) in the ambient space and use it in (1). On unit vectors \(x,y\in\mathbb C^r\) choose yes projectors \(P_{\bar x}\) and \(P_y\) supported on the first \(r\) levels, where \(P_z=zz^*\). The joint yes probability equals
\[
 K(x,y)=\frac{1-p}{d^2}+\frac{p}{r}|\langle x,y\rangle|^2.             \tag{5}
\]

### 2.1 A product mixture with a small entropy budget

Assume every finite list of these projectors gives a local table. Partition the unit sphere in \(\mathbb C^r\) into finitely many measurable cells of diameter at most \(1/n\), choosing one representative per cell. Such partitions follow from a finite net. Replacing each input by its cell representative gives \(K_n\to K\) uniformly. Deterministic local tables on the representatives express
\[
 K_n(x,y)=\sum_\lambda w_\lambda A_\lambda(x) B_\lambda(y)
\]
with finitely many terms, nonnegative \(w_\lambda\) summing to one, and zero-one cell functions \(A_\lambda,B_\lambda\). This requires only the joint yes event. The decompositions may vary arbitrarily with \(n\).

Let \(\sigma\) denote uniform probability on the sphere. Write \(\alpha_\lambda=\int A_\lambda\,d\sigma,\ \beta_\lambda=\int B_\lambda\,d\sigma\), and \(Z_n=\int K_n\,d(\sigma\times\sigma)=\sum_\lambda w_\lambda\alpha_\lambda\beta_\lambda\). The probability density \(K_n/Z_n\) relative to \(\sigma\times\sigma\) is a mixture of independent pairs with densities \(A_\lambda/\alpha_\lambda\) and \(B_\lambda/\beta_\lambda\). Its weights are \(w_\lambda\alpha_\lambda\beta_\lambda/Z_n\), omitting zero terms.

Within each component independently multiply the two unit vectors by independent radii distributed as the norm of a standard \(\Gamma_r\) vector. Denote the resulting random vectors by \(X,Y\), and write \(D_X,D_Y\) for the two relative entropies with respect to \(\Gamma_r\) within that component. The radii preserve the relative entropies, so \(D_X=\log(1/\alpha_\lambda)\) and \(D_Y=\log(1/\beta_\lambda)\). With expectation over the new mixture weights, Jensen gives
\[
 \mathbb E_\lambda(D_X+D_Y)
 \le \log\mathbb E_\lambda\frac{1}{\alpha_\lambda\beta_\lambda}
 \le \log(1/Z_n)\le 3\log d=:H.                                    \tag{6}
\]
Indeed \(Z_n\ge(1-p)/d^2\ge1/(2d^2)\). All subsequent estimates apply to these finite mixtures. In particular, no measurable model for an uncountable collection of settings is assumed.

### 2.2 A lower bound for the Laplace transform under any such mixture

Put
\[
      W=\frac{\langle X,Y\rangle}{\sqrt r},\qquad \psi(w)=e^{-16|w|^2}.
\]
We prove
\[
 \mathbb E\psi(W)\ge \frac1{17}\exp\left(-\frac{16}{17}\mathbb E|W|^2\right)
      -16\sqrt{H/r}-16\left(\frac1{\sqrt r}+\frac{4H}r\right).         \tag{7}
\]
Here \(\mathbb E\) includes both the mixture and the two vectors.

Fix a mixture component. Let \(M=\mathbb E[YY^*\mid\lambda]\), and let \(P\) be its spectral projection on eigenvalues greater than \(4\). Write \(Q=I-P\). Apply (4) with the test \(\|P Y\|^2/2\). Under \(\Gamma_r\) the exponential moment is \(2^{\operatorname{rank}P}\). Thus
\[
 D_Y\ge \tfrac12\operatorname{tr}(PM)-(\log 2)\operatorname{rank}P
       \ge\tfrac14\operatorname{tr}(PM).
\]
In particular \(\mathbb E\|P Y\|^2\le4H\) after averaging the mixture. Write
\[
    S=\frac{\langle P X,P Y\rangle}{\sqrt r},\qquad
    \tau=\frac{\|QY\|^2}{r}.
\]
Independence within each component gives \(\mathbb E|S|^2\le\mathbb E|W|^2\), because \(PMP\le M\). The untouched Gaussian radius of \(Y\) has squared mean radius \(r\), and its squared radius has variance \(r\). Consequently
\[
       \mathbb E|\tau-1|\le r^{-1/2}+4H/r.                           \tag{8}
\]

Condition on \(PX\) inside the component. Compare the actual law of \(QX\) with a fresh standard Gaussian on the complementary subspace. For a proposed value \(z\) there, use the test function
\[
      F(z)=\mathbb E_{Y\mid\lambda}
        \psi\left(S+\frac{\langle z,QY\rangle}{\sqrt r}\right),
\]
where \(PX\) is fixed and \(S\) depends only on it and \(Y\). Since \(\psi\) has Lipschitz constant at most \(4\), Cauchy–Schwarz and \(QMQ\le4Q\) give a Lipschitz constant at most \(8/\sqrt r\) for \(F\). The function is \(C^1\) by differentiation under the integral, using the finite first moment of \(\|Y\|\). The average entropy of \(QX\) conditional on \(PX\), relative to the complementary Gaussian, is at most \(D_X\). This is the chain rule obtained by factoring the joint density into marginal and conditional densities, since the reference Gaussian is a product on the orthogonal subspaces. Formula (3), followed by Jensen, bounds the change in the full expectation by \(16\sqrt{H/r}\).

After this replacement, conditional on \(PX,Y,\lambda\), the scalar inner product is a circular Gaussian of mean \(S\) and variance \(\tau\). Completing the square in the complex Gaussian integral gives
\[
     \frac{1}{1+16\tau}\exp\left(-\frac{16|S|^2}{1+16\tau}\right)
\]
for the conditional expectation of \(\psi\), including \(\tau=0\) by continuity. Its derivative with respect to \(\tau\) has absolute value at most \(16\), since \(|v-1|e^{-v}\le1\) for \(v\ge0\). Replace \(\tau\) by one using (8). Jensen for the exponential in \(|S|^2\) and \(\mathbb E|S|^2\le\mathbb E|W|^2\) now prove (7).

### 2.3 The quantum table violates the bound

Under \(K_n/Z_n\) the law of the angular pair converges in total variation to the density \(K/\int K\). The independent radii have fixed finite second moments. Both quantities in (7) therefore converge to their values under this limiting angular law. For the unweighted sphere pair let \(T=r|\langle x,y\rangle|^2\). Its density is
\[
      \frac{r-1}{r}(1-t/r)^{r-2},\quad 0<t<r.
\]
This follows by writing the coordinates of a uniform ray as normalized independent complex Gaussians, whose squared moduli before normalization are independent exponentials. The density is at most one, with mean one and second moment \(2r/(r+1)\).

The limiting angular density relative to the unweighted law is
\[
     1-\kappa+\kappa T,\qquad
     \kappa=\frac{p d^2}{p d^2+(1-p)r^2}\ge\frac{100}{101}.
\]
In particular the limiting \(\mathbb E|W|^2=\mathbb E T\le2\), where these expectations use the weighted law. Put \(W_0=\sqrt r\langle x,y\rangle\) before the radii. Direct integration against the density bound gives
\[
       \mathbb E\psi(W_0)\le\frac1{1600}+\frac1{256}.
\]
The ratio of each Gaussian radius to \(\sqrt r\) has second moment one, and its mean squared distance to one is at most \(1/r\), using \(|\sqrt v-1|\le|v-1|\). The product of the two independent ratios differs from one by at most \(2/\sqrt r\) in \(L^2\), by writing the product minus one as a sum of two terms. Hence the limiting expectation satisfies
\[
   \mathbb E\psi(W)\le\frac1{1600}+\frac1{256}+\frac{8\sqrt2}{\sqrt r}
                  <\frac1{200} .                                   \tag{9}
\]
For \(d\) sufficiently large, \(r\ge10^{12}\) and \(H/r\le3\cdot10^{-12}\). The lower bound (7) exceeds \(1/136-1/10000>1/200\), using \(e^2<8\). This contradicts (9).

Thus at least one finite experiment fails locality. A separating hyperplane of its finite deterministic polytope is a Bell inequality. No trials were removed from that experiment. The density \(K_n/Z_n\) was a mathematical consequence of assuming local joint probabilities for all the settings. This proves the upper bound in (2).

## 3. Lower bound for all finite POVMs

It suffices to handle pure sources, by convexity of the local set. Use Schmidt bases and write the state vector as \(\sum_{j=1}^d D_{jj}|jj\rangle\), where \(D\) is nonnegative diagonal and \(\operatorname{tr}D^2=1\). The estimates are uniform in \(D\), including zero entries. Spectrally refine any local POVM into rank-one effects. We first construct a response rule for a generic list
\[
        \gamma_i P_{x_i},\quad \|x_i\|=1,\quad
        \gamma_i>0,\quad \sum_i\gamma_i P_{x_i}=I,\quad
        \sum_i\gamma_i=d .
\]
Different settings can have entirely different lists. All are handled with the same hidden-variable measure.

### 3.1 An auxiliary Gaussian moment construction

Put \(L=(\log d)/100\), and take \(d\) sufficiently large that \(L\ge4\). Let \(Q\) be the centered complex Gaussian measure with covariance \(I/L\) and variable \(g\in\mathbb C^d\). Let \(H\) consist of coordinates with \(\lambda_j=D_{jj}^2>1/L\) and let \(J\) be the complement. Thus \(|H|\le L\). Define a diagonal covariance \(\Sigma\) by
\[
  \Sigma_{jj}=
  \begin{cases}
    (2L^2\lambda_j)^{-1},& j\in H,\\
    1/L,& j\in J.
  \end{cases}
\]
For a positive definite covariance \(V\), write \(\mathcal N_{\mathbb C}(z,V)\) for the circular Gaussian of mean \(z\) and covariance \(V\), with centered density \(e^{-g^*V^{-1}g}/(\pi^d\det V)\) in dimension \(d\).

Let \(R(g)\) be the density of \(\mathcal N_{\mathbb C}(0,(1+1/L)\Sigma_H)\) relative to \(Q_H\), evaluated at \(g_H\). For empty \(H\), take \(R=1\). Set
\[
 B(g)=R(g)+d^{-1/2},\qquad
 M=\int B(g)gg^*\,dQ(g)
   =\operatorname{diag}\big((1+1/L)\Sigma_H,\ I_J/L\big)
       +d^{-1/2}I/L .
\]
Here the block notation orders the coordinates by \(H,J\). We have
\[
       M\le3I/L,\qquad D M D\le3I/L^2,\qquad
       L^2\operatorname{tr}(D M D M)\le9.                             \tag{10}
\]
The middle bound follows coordinatewise, using \(L/\sqrt d\le1\). The last follows from \(M\le3I/L\) and \(\operatorname{tr}D^2=1\).

**Moment lemma.** For each rank-one POVM as above there are measurable probabilities \(a_i(g)\ge0\), summing to one for every \(g\), with
\[
     \int B(g)a_i(g) gg^*\,dQ(g)
     =\frac{\gamma_i}{d}\left(M+\frac{P_{x_i}-I/d}{32}\right).         \tag{11}
\]
Both \(B\) and \(M\) depend only on the dimension and the Schmidt amplitudes. The responses can depend on the whole local POVM.

**Proof.** For each unit \(x\), define a density \(U_x(g)\) relative to \(Q\) so that its mean is \(x\) and its covariance is \(\Sigma\). Thus
\[
     \int U_x(g)gg^*\,dQ(g)=P_x+\Sigma .                             \tag{12}
\]
Use independent laws on \(H,J\). On \(H\) take the density ratio \(U_x^H\) of \(\mathcal N_{\mathbb C}(x_H,\Sigma_H)\) to \(Q_H\). On \(J\) set \(G=\sqrt L g_J\), which is standard under \(Q\). If \(x_J=0\) use its unchanged law. Otherwise write \(u=x_J/\|x_J\|\), \(z=\langle u,G\rangle\) and \(b=\sqrt L\|x_J\|\). Keep the orthogonal coordinates unchanged and independent. Replace the scalar density of \(z\) by
\[
 \phi(z-b),\qquad
 \phi(w)=\frac{3}{4\pi}(1-|w|^2/4)_+^2.
\]
Radial integration gives \(\int\phi=1\), \(\int w\phi=0\), and \(\int |w|^2\phi=1\) with respect to planar Lebesgue measure. The scalar density ratio is
\[
    V_b(z)=\tfrac34 e^{|z|^2}(1-|z-b|^2/4)_+^2 .
\]
Let \(U_x^J\) be this ratio, or one in the unchanged case, and put \(U_x=U_x^H U_x^J\). Independence and the stated moments prove (12).

We need estimates on these densities. When \(0\le b\le\sqrt L\), \(V_b\) is supported in \(|z|\le\sqrt L+2\le2\sqrt L\). It is \(C^1\), at most \(e^{4L}\), with gradient bounded by \(e^{6L}\), by differentiating the two factors. For diagonal covariances \(0<V<T\), completing the square gives
\[
 \sup_g\frac{d\mathcal N_{\mathbb C}(x,V)}
              {d\mathcal N_{\mathbb C}(0,T)}(g)
       =\frac{\det T}{\det V}\exp\big(x^*(T-V)^{-1}x\big).
\]
On \(H\), \(\Sigma_H\le I_H/(2L)\), and \(\prod_{j\in H}(2L\lambda_j)\le e^{2L}\) since \(\sum_j\lambda_j=1\). It follows that \(U_x^H\le e^{4L}\) and \(U_x\le e^{8L}\) everywhere.

Call an index \(i\) regular if \(x_{i,H}^*\Sigma_H^{-1}x_{i,H}\le1/L\). For these indices, the same ratio formula with \(T=(1+1/L)\Sigma_H\) gives
\[
     U_{x_i}^H/R\le(1+1/L)^{|H|} e^{L x_{i,H}^*\Sigma_H^{-1}x_{i,H}}
                      \le e^2.
\]
They also satisfy \(\|x_{i,J}\|^2\ge1/2\). For the remaining indices the total POVM weight obeys
\[
    \sum_{\rm remaining}\gamma_i
       \le L\operatorname{tr}\Sigma_H^{-1}
       =2L^3\sum_{j\in H}\lambda_j\le2L^3,
\]
using the POVM identity on \(H\). Consequently their contribution to \(\sum_i\gamma_i U_{x_i}\) is at most \(2L^3 e^{8L}\le\sqrt d\) for large \(d\).

On the \(J\) coordinates consider the random function
\[
      F(G)=\sum_{\rm regular}\gamma_i V_{b_i}(\langle u_i,G\rangle),
       \qquad u_i=x_{i,J}/\|x_{i,J}\|,\quad b_i=\sqrt L\|x_{i,J}\|.
\]
Its expectation under the standard Gaussian is at most \(d\). The POVM identity implies \(\sum_{\rm regular}\gamma_i P_{u_i}\le2I_J\). Thus for every increment \(v\)
\[
      \sum_{\rm regular}\gamma_i|\langle u_i,v\rangle|
           \le\sqrt{2d}\,\|v\|,
\]
by Cauchy–Schwarz. The Lipschitz constant of \(F\) is at most \(e^{6L}\sqrt{2d}\). By (3),
\[
     Q(F>2d)\le\exp(-d/(8e^{12L}))\le d^{-24}                        \tag{13}
\]
for all sufficiently large \(d\). This estimate is independent of the number of POVM outcomes. On \(F\le2d\) we have
\[
      \sum_i\gamma_i U_{x_i}\le2e^2 d R+\sqrt d\le16d B .
\]
The temporary responses
\[
      b_i'(g)=\frac{\gamma_i U_{x_i}(g)\mathbf1_{F\le2d}}{32d B(g)}
\]
therefore sum to at most \(1/2\). Supply the unused probability according to the weights \(\gamma_i/d\), obtaining
\[
      a_i'(g)=b_i'(g)+\frac{\gamma_i}{d}\left(1-\sum_j b_j'(g)\right)
                           \ge\frac{\gamma_i}{2d}.
\]

The last step corrects the truncation error exactly. Write
\[
   E_i=\int_{\{F>2d\}} U_{x_i}(g)gg^*\,dQ(g),\qquad
   \bar E=\frac1d\sum_j\gamma_j E_j .
\]
For every unit \(v\), Cauchy–Schwarz, (13) and the Gaussian fourth moment \(\mathbb E_Q|\langle v,g\rangle|^4=2/L^2\) give
\[
      \|E_i\|_{\rm op}\le\sqrt2 e^{8L} d^{-12}/L\le d^{-11}/L.
\]
By (12) and the POVM identity, the moment of \(a_i'\) is the right side of (11) minus \(\gamma_i(E_i-\bar E)/(32d)\). Indeed the common \(\Sigma\) cancels in subtracting the average over outcomes.

For a Hermitian matrix \(A\) put, with \(\omega=g/\|g\|\),
\[
 h_A(g)=L\big[(d+1)\omega^* A\omega-\operatorname{tr}A\big],
 \qquad h_A(0)=0 .
\]
Then \(\int h_A(g)gg^*\,dQ(g)=A\). To verify this, the Gaussian fourth moments and independence of direction and radius give
\[
      \mathbb E[(\omega^*A\omega)\omega\omega^*]
                   =\frac{A+(\operatorname{tr}A)I}{d(d+1)}.
\]
Indeed for standard complex Gaussians the expectation of \((g^*Ag)gg^*\) is \(A+(\operatorname{tr}A)I\) by independence and the scalar second and fourth moments, while \(\mathbb E\|g\|^4=d(d+1)\). The radial second moment under \(Q\) is \(d/L\), which yields the claimed inverse.

Now take
\[
     a_i(g)=a_i'(g)+\frac{\gamma_i}{32d B(g)}\,h_{E_i-\bar E}(g).
\]
The added terms sum to zero by linearity. Their absolute values are at most \(\gamma_i/(2d)\) for large \(d\), since \(B\ge d^{-1/2}\) and \(|h_A|\le L(2d+1)\|A\|_{\rm op}\). Hence the responses are nonnegative, still sum to one, and have exactly the moments (11). This proves the lemma. \(\square\)

### 3.2 The shared distribution and the two marginals

For Alice's effects \(\gamma_i P_{\bar x_i}\), apply the lemma to the list \(\gamma_i P_{x_i}\), which is again a POVM. For Bob's effects \(\delta_j P_{y_j}\), use the list as given. Set
\[
 K_{ij}=|\langle x_i,D y_j\rangle|^2,\quad
 r_i=x_i^*D^2 x_i,\quad s_j=y_j^*D^2 y_j,\quad
 \widetilde K_{ij}=K_{ij}-r_i/d-s_j/d+1/d^2.
\]
The pure-state Born probability is \(\gamma_i\delta_j K_{ij}\).

Use the following positive finite measure on a pair \(g,h\), determined solely by the source and \(d\):
\[
     d\nu=L^2 |g^*D h|^2 B(g)B(h)\,dQ(g)\,dQ(h).
\]
Its mass is \(Z=L^2\operatorname{tr}(D M D M)\le9\) by (10). On this measure use Alice's probabilities \(a_i(g)\) and Bob's probabilities \(a_j^{\rm B}(h)\) from (11). Define
\[
   f_i=\frac{L^2}{32}\operatorname{tr}[(P_{x_i}-I/d)D M D],\qquad
   g_j'=\frac{L^2}{32}\operatorname{tr}[(P_{y_j}-I/d)D M D].
\]
Both have magnitude at most \(3/32\) by (10), since each is a scaled difference of two expectations of the same positive matrix. Their weighted sums with \(\gamma_i,\delta_j\) vanish. By taking the two moments in (11) and expanding the trace,
\[
    \int a_i(g)a_j^{\rm B}(h)\,d\nu
     =\frac{\gamma_i\delta_j}{d^2}
       \left[Z+f_i+g_j'+\frac{L^2}{32^2}\widetilde K_{ij}\right].       \tag{14}
\]
In particular the entire dependence on both settings is given by the centered Born kernel.

Put \(\theta=1/32\) and \(p=\theta L^2/(32^2 d^2)\). Give this branch measure \(\theta\,d\nu\), of total mass \(\theta Z<1\). Subtracting its probabilities from the target in (1) leaves exactly
\[
   \frac{\gamma_i\delta_j}{d^2}\left[w+\ell_i+m_j\right],\qquad
   w=1-\theta Z,\quad
   \ell_i=pd(r_i-1/d)-\theta f_i,\quad
   m_j=pd(s_j-1/d)-\theta g_j'.                                     \tag{15}
\]
Here \(\sum_i\gamma_i\ell_i=\sum_j\delta_j m_j=0\), by the POVM identities and \(\operatorname{tr}D^2=1\). Moreover \(w\ge23/32\) and \(|\ell_i|,|m_j|\le pd+3\theta/32<w/2\) for large \(d\). Thus (15) is a sum of two product branches, each of mass \(w/2\). In the first, Alice uses probabilities \((\gamma_i/d)(1+2\ell_i/w)\), and Bob uses \(\delta_j/d\). In the second, Alice uses \(\gamma_i/d\), and Bob uses \((\delta_j/d)(1+2m_j/w)\). They are legitimate probability distributions depending on local settings only.

The resulting model uses one common setting-independent probability measure. It reproduces all joint probabilities, including the two marginals. Grouping the rank-one spectral labels recovers arbitrary POVMs. For a mixed source one first shares a label for a finite pure-state decomposition. The white-noise component is unchanged by this mixing. Smaller \(p\) follow by mixing with the product white-noise state. Since \(L=(\log d)/100\), this proves the lower bound in (2), and hence the theorem. \(\square\)



## References

- M. L. Almeida, S. Pironio, J. Barrett, G. Tóth, and A. Acín, *Noise robustness of the nonlocality of entangled quantum states*, Phys. Rev. Lett. **99**, 040403 (2007), [arXiv:quant-ph/0703018](https://arxiv.org/abs/quant-ph/0703018).
- N. Brunner, D. Cavalcanti, S. Pironio, V. Scarani, and S. Wehner, *Bell nonlocality*, Rev. Mod. Phys. **86**, 419 (2014), [arXiv:1303.2849](https://arxiv.org/abs/1303.2849).
- A. Dutta, J. Kim, and J. Lee, *Violation of Bell inequalities with high-dimensional entangled states under white noise*, [arXiv:2012.15475](https://arxiv.org/abs/2012.15475) (2020).
- V. Barizien, N. Brunner, L. Donnadieu, and P. Sekatski, *Multicopy nonlocality of distillable entangled states*, [arXiv:2612.24527](https://arxiv.org/abs/2612.24527) (2026).
