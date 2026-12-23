# A weighted Laguerre bound for the hard-sphere collision form

This appendix derives the collision estimates and the matrix elements used in [the main proof](paper.md). The constants use the [PC-90621 normalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227).

Pass from $f$ to $h=f/\sqrt M$ in $L^2(M\,dv)$. Write $D$ for the image of $-L$, denoted by $C$ in the main proof. In the shear sector the following bounds hold as quadratic forms, with parity under $v\mapsto-v$ and $\nu_0=4\sqrt{2\pi}$.

$$
\boxed{D_{\rm even}\ge \tfrac45 \nu_0 I,\qquad
D_{\rm odd}\big|_{\psi_0^\perp}\ge \tfrac8{15}\nu_0 I.}
\tag{G1}
$$

Here $\psi_0$ in the new coordinates is $(v_x+i v_y)/\sqrt2$. The key is to write the relative speed as an integral of differences of Gaussian kernels. Each subtracted kernel gives an entrywise nonnegative collision matrix in a common basis. Its infinite weighted row sums can be computed without truncation.

## 1. Gaussian kernels

Let $v,v_*$ be independent standard three-dimensional normals, $r=|v-v_*|$, and choose $v',v_*'$ by preserving the centre of mass and replacing the direction of $v-v_*$ by an independent uniform direction. Write $\delta h=h(v)+h(v_*)-h(v')-h(v_*')$. The hard-sphere form and a family of bounded forms are

$$
\langle h,Dh\rangle=\frac{2\pi}{4}\mathbb E\,r|\delta h|^2,\qquad
\langle h,D_s h\rangle=\frac{2\pi}{4}\mathbb E\,e^{-sr^2}|\delta h|^2.
$$

Indeed the reflection of a fixed incoming direction by a sphere normal $\omega$ with weight $|\widehat{v-v_*}\cdot\omega|\,d\omega$ has uniform outgoing direction with total mass $2\pi$. The outgoing polar cosine is $1-2(\widehat{v-v_*}\cdot\omega)^2$. Symmetrizing the linearized collision integral over the particles and the incoming and outgoing pairs gives the factor $1/4$. Thus

$$
D=\frac{1}{2\sqrt\pi}\int_0^\infty(D_0-D_s)\frac{ds}{s^{3/2}}
\tag{G2}
$$

as forms by the scalar integral for $r$. The symbol $s$ here is a Laplace variable local to this appendix.

Fix angular degree $\ell\ge1$ and a solid harmonic $H_\ell$ of azimuth one, normalized in $L^2(M)$. Use the orthonormal Burnett polynomials

$$
p_i(v)=H_\ell(v)L_i^{\ell+1/2}(|v|^2/2)/w_i,\qquad
w_i^2=(\ell+3/2)_i/i!,\qquad i\ge0 .
$$

Here $(x)_i$ is the rising factorial, $x^{\underline i}$ the falling factorial, and $L_i^\alpha(0)=(\alpha+1)_i/i!$. Orthogonality follows by radial integration. Parity is $(-1)^\ell$. These polynomials over all $\ell$ span the shear polynomials by harmonic decomposition. Each $p_i$ belongs to the homogeneous Gaussian chaos of degree $2i+\ell$, since it is orthogonal to every polynomial of lower degree.

Set

$$
t=(1+4s)^{-1},\quad a=(1+t)/2,\quad u=1-a,\quad
\rho=u/a,\quad A=(1+\rho)/2,\quad B=(1-\rho)/2.
$$

Weighting by $e^{-sr^2}$ gives mass $t^{3/2}$. After normalization, $(v+v_*)/\sqrt2$ and $(v-v_*)/\sqrt2$ are independent centred normals with covariances $I$ and $tI$. Each single velocity divided by $\sqrt a$ is standard normal. The cross-covariance of the two scaled incoming velocities is $\rho I$. Realize the new direction by applying a Haar rotation $R$ to the relative velocity. Conditional on $R$, the cross-covariance of a scaled outgoing velocity with a scaled incoming velocity is $AI+BR$ for the first particles and $AI-BR$ for opposite labels. Both signs yield the same spherical average on a single vector.

The normalized form on functions of the scaled velocities has eigenvalues $2\pi d_i(\rho)$, where $N=2i+\ell$ and

$$
d_i(\rho)=1+\rho^N-2h_i(\rho),\qquad
h_i(\rho)=\sum_{p=0}^i
\frac{4^p i^{\underline p}(i+\ell+1/2)^{\underline p}}{(2p+1)!}
A^{N-2p} B^{2p}.
\tag{G3}
$$

To see this, expand the square. Dividing by $2\pi$ gives the identity plus the incoming partner correlation minus twice the incoming to outgoing correlation. For standard normals $X,Y$ jointly Gaussian with $\mathbb E YX^\top=C$, conditional expectation of a polynomial in $Y$ given $X$ preserves each chaos and replaces $v$ by $Cv$ in the highest homogeneous part. Indeed the conditional mean is $CX$, so lower degrees are preserved in both directions and the remaining noise terms have lower degree. This applies before averaging over $R$. For the outgoing term, average the leading polynomial $|v|^{2i}H_\ell(v)$ at $Av+B|v|n$, with $n$ uniform on the sphere. The spherical mean of a polynomial $P$ at $x+bn$ is

$$
\sum_{p\ge0}\frac{b^{2p}}{(2p+1)!}\Delta^p P(x),
$$

by Taylor expansion and the uniform projection of $n$ on $[-1,1]$. Applying $\Delta$ to $|v|^{2i}H_\ell$ multiplies by $4i(i+\ell+1/2)$ and lowers $i$ by one. This proves (G3) and also shows that angular degrees decouple. In particular $d_i(\rho)\ge0$ by positivity of the original square.

By the Laguerre scaling identity, obtained by comparing coefficients in the Laguerre generating function,

$$
p_i(\sqrt a\,v)=\sum_{j=0}^i T_{ji}p_j(v),\qquad
T_{ji}=\frac{w_i}{w_j}\binom ij u^{i-j}a^{j+\ell/2}.
$$

Consequently in the original basis

$$
D_s=2\pi t^{3/2}T^\top\operatorname{diag}(d_j(\rho))T.
\tag{G4}
$$

All entries are nonnegative, and $D_0$ is diagonal.

## 2. Summing entire rows

Use $w_i$ as a positive Schur weight. The identity
$\sum_{k\ge j}\binom kj w_k^2 u^{k-j}=w_j^2 a^{-j-\ell-3/2}$ follows by differentiating the binomial series. Thus for $J$ binomial with parameters $i,a$,

$$
\frac{(D_s w)_i}{2\pi w_i}
=(t/a)^{3/2}\mathbb E\,d_J(\rho)
=(1-\rho)^{3/2}\big[1+\rho^m-2F(\rho)\big],
\qquad m=i+\ell,\qquad F(\rho)=\mathbb E\,h_J(\rho).
\tag{G5}
$$

Indeed $u+a\rho^2=\rho$. To describe $F$, choose the zonal harmonic $Z_\ell$ with $Z_\ell(e_z)=1$ about the unit north pole $e_z$. This is allowed because (G3) is independent of the chosen harmonic. For $x=Ae_z+Bn$ one has $u+a|x|^2=x_z$. Hence

$$
F(\rho)=\mathbb E_n\,x_z^i Z_\ell(x).
\tag{G6}
$$

This is a polynomial of degree at most $m$. Let $f_p$ denote its coefficient of $\rho^p$. For any finitely supported vector $b$, entrywise nonnegativity in (G4) implies

$$
\langle b,D_s b\rangle\le\sum_i |b_i|^2 (D_s w)_i/w_i
$$

by $2|b_i b_k|\le |b_i|^2 w_k/w_i+|b_k|^2 w_i/w_k$. The weight need not be square summable. Subtracting from $D_0$ and integrating (G2) now gives a lower bound $\sum_i G_{i\ell}|b_i|^2$ for the hard-sphere form in degree $\ell$, with

$$
\frac{G_{i\ell}}{\nu_0}
=1-2 f_0-\frac{1}{4m^2-1}
+2\sum_{p=1}^m\frac{f_p}{4p^2-1}.
\tag{G7}
$$

In fact $\rho=2s/(1+2s)$, and after division by $\nu_0$ the integration measure including the $2\pi$ factor is $\tfrac14\rho^{-3/2}(1-\rho)^{-1/2}\,d\rho$. The integral of $1-(1-\rho)^{3/2}$ against this measure equals one, by integration by parts. The integral of $\rho^p(1-\rho)^{3/2}$ for $p\ge1$ equals $1/(4p^2-1)$. The cancellation at zero makes the row estimate integrable.

## 3. A comparison by sampling pairs

We prove

$$
F(0)\le\frac{1}{m+1},\qquad
F(\rho)\ge F(0)\sum_{j=0}^m\rho^j,\quad 0\le\rho<1.
\tag{G8}
$$

Apply the spherical mean formula to (G6). In the resulting expansion the terms can be written

$$
F(\rho)=\sum_{p=0}^{\lfloor m/2\rfloor}
q_p\,\frac{\binom m{2p}}{2p+1} A^{m-2p} B^{2p},\qquad
q_p=\frac{\sum_{j=0}^p\binom pj 2^j
i^{\underline{2p-j}}\ell^{\underline j}}{m^{\underline{2p}}}.
$$

Terms with more derivatives than the degree are zero. Indeed each Laplacian either acts twice on $x_z^i$ or differentiates each factor once with multiplier two. The term acting twice on the harmonic vanishes, and $\partial_z^j Z_\ell(e_z)=\ell^{\underline j}$ by homogeneity.

Shuffle $i$ white and $\ell$ black labelled balls uniformly and group the first $2p$ draws in consecutive pairs. Then $q_p$ is the probability that none of those pairs is all black. The summation index $j$ counts the mixed pairs. In particular $1=q_0\ge q_1\ge\cdots\ge0$. If all $q_p$ were one, the sum would be

$$
F_*(\rho)=\mathbb E_n\,x_z^m
=\frac{1+\rho+\cdots+\rho^m}{m+1}.
$$

The ratio $F/F_*$ is a weighted mean of $q_p$. Relative to the weights at zero, the weights are multiplied by $(1+\rho)^m[(1-\rho)/(1+\rho)]^{2p}$, also decreasing in $p$. Two decreasing sequences have nonnegative covariance under any probability law, by summing products of pairwise differences. Therefore $F/F_*\ge F(0)/F_*(0)$, which proves (G8).

Use the pointwise lower bound in (G8) inside the integral for the last sum in (G7), where the integrand involves $F(\rho)-F(0)$. Since $\sum_{p=1}^m(4p^2-1)^{-1}=m/(2m+1)$, we obtain

$$
\frac{G_{i\ell}}{\nu_0}
\ge 1-\frac{2(m+1)}{2m+1}F(0)-\frac1{4m^2-1}
\ge 1-\frac2{2m+1}-\frac1{4m^2-1}.
\tag{G9}
$$

This increases from $8/15$ at $m=2$ to $80/99$ at $m=5$. The only mode with $m=1$ is the excluded momentum. Four even modes remain below $m=5$. For $\ell=2$ use $Z_2(x)=(3x_z^2-|x|^2)/2$, with $|x|^2=(1+\rho)x_z-\rho$ and $x_z$ uniform on $[\rho,1]$. For $\ell=4,i=0$, $F=A^4$ by harmonicity. Substitution into (G7) gives

| $\ell$ | $i$ | $2F(\rho)$ | $G_{i\ell}/\nu_0$ |
|---|---|---|---|
| 2 | 0 | $(1+2\rho+\rho^2)/2$ | $4/5$ |
| 2 | 1 | $(5+7\rho+7\rho^2+5\rho^3)/12$ | $4/5$ |
| 2 | 2 | $(21+26\rho+26\rho^2+26\rho^3+21\rho^4)/60$ | $52/63$ |
| 4 | 0 | $(1+\rho)^4/8$ | $344/315$ |

This proves (G1) on polynomials. For completeness, $\langle h,Dh\rangle\le4\int\nu |h|^2 M\,dv$ by the four-term square bound and collision symmetries. The natural form domain is $L^2((1+|v|)M\,dv)$ since $\nu$ is comparable to $1+|v|$ and the gain perturbation is bounded. Polynomials are dense there. Indeed any orthogonal complement vector defines a finite measure with this weight whose Laplace transform is entire by Gaussian decay, with all derivatives zero at the origin. Fourier uniqueness makes it zero. Angular and parity projections preserve polynomials and this weighted norm bound. Subtracting the momentum component is continuous in the weighted space. Thus the inequalities extend to the stated sectors.

## 4. Exact matrix elements

For use in [collision.py](collision.py), set $N_n=2n+\ell$ and

$$
b_{np}=\binom{N_n}{2p}
-\frac{4^p n^{\underline p}(n+\ell+1/2)^{\underline p}}{(2p+1)!},
\qquad 0\le p\le\lfloor N_n/2\rfloor .
$$

The second term is zero for $p>n$. Using $a A=1/2$ and $a B=t/2$ in (G3) yields
$a^{N_n} d_n=2^{1-N_n}\sum_p b_{np} t^{2p}$, since the first two terms give $a^{N_n}+u^{N_n}$. In particular $b_{n0}=0$. For fixed $i,j$, (G4) now involves only terms in $t^{3/2+2p}(1-t)^d$ with $d=i+j-2n$.

In the difference integral (G2), a term $2\pi t^{3/2+q}$ contributes $8\sqrt\pi\,(2)_q/(3/2)_q$, by integration by parts and the beta integral with $4s=(1-t)/t$. A further factor $(1-t)^d$ gives the $d$-fold difference, so the contribution becomes
$8\sqrt\pi\,(2)_q(-1/2)_d/(3/2)_{q+d}$. This follows by induction, subtracting the same expression at $q+1$ from the one at $q$. Consequently

$$
\boxed{
\frac{\langle p_i,D p_j\rangle}{\sqrt\pi\,w_i w_j}
=\frac{16}{2^{i+j+\ell}}
\sum_{n=0}^{\min(i,j)}
\frac{\binom in\binom jn}{w_n^2}
\sum_{p=1}^{\lfloor N_n/2\rfloor}
b_{np}\,\frac{(2p+1)!\,(-1/2)_{i+j-2n}}
{(3/2)_{i+j-2n+2p}}.}
\tag{G10}
$$

For instance the right side is $32/5$ at $(\ell,i,j)=(2,0,0)$ and $-16/35$ at $(2,0,1)$. The entire momentum row vanishes.
