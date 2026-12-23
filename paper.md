# A real shear branch through wavenumber seven

## 1. Statement and normalization

We use the normalization of [PC-90621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90621), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227). The Maxwellian $M$ is standard normal on three-dimensional velocity space. The collision kernel is $|(v-v_*)\cdot\omega|$ with $\omega$ integrated over the whole sphere. The collision frequency at zero is $\nu_0=4\sqrt{2\pi}$. Write $C=-L$ for the nonnegative linearized hard-sphere operator. Work in the Gaussian space with measure $M(v)\,dv$, unitarily equivalent to the original space by multiplying by $\sqrt M$.

**Theorem.** On $0\le k\le7$ the shear sector of $-C-ikv_z$ has a continuous real eigenvalue $\lambda(k)$ with $\lambda(0)=0$ and $-4<\lambda(k)\le0$. In particular $k_c\ge7$.

The lower-bound milestone is $5.5$. The argument below addresses the lower side only. [Submission 5392](https://github.com/OpenRSI-Foundation/physics-commons/issues/5392) addresses the upper side. We use no numerical input from its proof. We extend the scalar reduction of the proposal by retaining the streaming term in a variational bound, with two polynomial test functions at a single point $(s,k)=(4,7)$.

## 2. A scalar test with continuation

In the azimuthal sector of order one put $\psi=(v_x+i v_y)/\sqrt2$, $Q=1-|\psi\rangle\langle\psi|$, $\varphi=v_z\psi$. Both vectors are normalized. Split the range of $Q$ by full velocity parity into the even and odd spaces. Write $C_e,C_o$ for the two restrictions and $X=Qv_zQ$, which interchanges parities. The [gap proof](gap.md) gives
$$
 C_e\ge(4/5)\nu_0>8,\qquad C_o\ge(8/15)\nu_0>5.
$$

Put $0\le s\le4$. On the two form spaces use $E=C_e-s$, $O=C_o-s$. We explain the domain convention for the inverses. By the [classical cutoff decomposition](https://arxiv.org/abs/2609.09548), the linearized hard-sphere operator in the positive sign convention is the collision frequency $\nu$ minus a bounded integral operator. Here $\nu$ is comparable with $1+|v|$. Thus the form norms of $E,O$ are equivalent to the norm in $L^2(\nu M)$ on their respective subspaces, by the gaps. The multiplication form for $v_z$ is bounded between these weighted spaces by Cauchy–Schwarz. Consequently $T=O^{-1/2} X E^{-1/2}$ from even to odd is bounded, using forms. The real part of $C-s+ikX$ on the complement is coercive. Its weak inverse exists by the coercive form theorem. Alternatively the two scaled diagonal blocks are identities and elimination gives $1+k^2T^*T$ on the even part.

We seek an eigenfunction $\psi+h$ with $h\perp\psi$. Its complementary equation gives $h=-ik(C-s+ikX)^{-1}\varphi$, using $C$ restricted to the complement. The equation along $\psi$ is precisely
$$
 s=k^2 m(s,k),\qquad
 m(s,k)=\langle\varphi,(E+k^2 X O^{-1} X)^{-1}\varphi\rangle>0 . \tag{1}
$$
In this formula the inverse denotes $E^{-1/2}(1+k^2T^*T)^{-1}E^{-1/2}$. Any weak eigenfunction so obtained belongs to the operator domain. Indeed moving the bounded integral part to the right of the full equation shows that $(\nu-s+ikv_z)(\psi+h)$ belongs to $L^2(M)$. Since $\nu\ge\nu_0>4$, the function belongs to the domain of multiplication by $\nu$.

For fixed $s$, $k^2 m(s,k)$ is nondecreasing in $k\ge0$, by the spectral theorem applied to $k^2/(1+k^2 x)$ for $x\ge0$. The coercive inverses vary continuously with $s,k$ and are differentiable in $s$, by the inverse identity between the fixed form spaces and their duals. Writing $u=(E+k^2X O^{-1}X)^{-1}\varphi$, we obtain
$$
 \partial_s m=\|u\|^2-k^2\|O^{-1}Xu\|^2
 \le \frac{m}{(4/5)\nu_0-s}.
$$
Indeed $m\ge\langle u,Eu\rangle$. Therefore $s/m(s,k)$ increases strictly on $[0,4]$ since $(4/5)\nu_0>8$. It starts at zero. It now suffices to show
$$
 49m(4,7)<4 . \tag{2}
$$
This puts the endpoint $s=4$ strictly above the required value of $s/m$ for every $k\le7$. The intermediate value theorem and strict increase give one root in $[0,4)$ for each such $k$. Joint continuity and compactness imply continuity of the root, proving the claimed branch, including its initial value.

## 3. A finite certificate with an infinite-dimensional remainder

Set $s=4$, $k=7$. For any odd polynomial $y$ in the complement,
$$
 m\le \langle\varphi+k X y,E^{-1}(\varphi+k X y)\rangle+\langle y,O y\rangle .
$$
Indeed in the supremum of $2\operatorname{Re}\langle\varphi,u\rangle-\langle u,Eu\rangle-k^2\langle Xu,O^{-1}Xu\rangle$ over even $u$, bound the last term by $2k\operatorname{Re}\langle Xu,y\rangle+\langle y,O y\rangle$ by completing the square. For any even polynomial $x$ put
$$
 r_e=\varphi+k Xy-Ex,\qquad r_o=-k Xx-Oy .
$$
Expanding the first quadratic form around $x$ and using $E^{-1}\le1/4$ yields
$$
 m\le\operatorname{Re}\big(\langle x,\varphi\rangle
 +\langle x,r_e\rangle-\langle y,r_o\rangle\big)+\|r_e\|^2/4 . \tag{3}
$$
There is no discarded odd residual norm. Only its inner product with $y$ occurs. The even norm must include the entire radial tail.

### Rational coordinates

Use ordinary Legendre polynomials $P_l$ and generalized Laguerre polynomials. Define $d_l=l\binom{2l}l/2^l$, the leading coefficient of $P_l'$. Our orthogonal basis is
$$
 b_{li}=\psi\,|v|^{l-1}\frac{P_l'(v_z/|v|)}{d_l}
 L_i^{l+1/2}(|v|^2/2),\qquad l\ge1,\quad i\ge0.
$$
Here $b_{10}=\psi$ is removed and $b_{20}=\varphi$. With $w_i^2=(l+3/2)_i/i!$ in degree $l$, the squared norm is
$$
 N_{li}=\frac{(2l+1)!!\,l(l+1)}{2(2l+1)d_l^2}\, w_i^2 .
$$
This follows by integrating the squared associated Legendre function, whose angular average before the factor $1/2$ is $l(l+1)/(2l+1)$, and then using the Gaussian radial moments and Laguerre orthogonality. By the three-term angular recurrence and the Laguerre parameter shift, with $c_l=(l^2-1)/(4l^2-1)$,
$$
 v_z b_{lj}=b_{l+1,j}-b_{l+1,j-1}
 +2c_l\big((j+l+1/2)b_{l-1,j}-(j+1)b_{l-1,j+1}\big).
$$
Omit terms of negative radial index or zero angular degree and remove the momentum coordinate after multiplication. For an input coefficient $a_j$ the contribution to the coefficient of $b_{li}$ in $C$ applied to the input is $\sqrt\pi\,w_j^2\,\mathrm{coll}(l,i,j)a_j$, by conversion from the normalized basis in [the appendix](gap.md).

The [witness](witness.txt) gives triples $l,i,A$ with coefficient $A/10^{16}$ for $x$ if $l$ is even and $y$ otherwise. Unlisted coefficients vanish. Total degree $l+2i$ is at most 15. The coefficients were found by approximately minimizing the right side of (3) and are verified without any optimality assumption.

### Bounding the omitted rows

The checker evaluates the even residual explicitly through $i=43$, $l\le16$, and only needs the odd rows occurring in $y$. For $i\ge I=44$ only the collision matrix of $x$ contributes. For each fixed even $l$ and every contributing $j$,
$$
 |\mathrm{coll}(l,i,j)|\le 2\sum_{n=0}^j
 \binom in\binom jn\,\frac{2^{2n-i-j}}{w_n^2}.
$$
To see this use the Gaussian integral in [the appendix](gap.md) before expanding in powers. The diagonal subtraction vanishes when $i\ne j$. In (G3)–(G4), $0\le a^{2n+l}d_n\le a^{2n+l}+u^{2n+l}\le1$ by $h_n\ge0$ and $a+u=1$. Here $u=(1-t)/2$. The measure including $t^{3/2}$ after division by $\sqrt\pi$ and substitution of the Laplace variable $\sigma=(1-t)/(4t)$ in (G2) is $2t(1-t)^{-3/2}\,dt$. Taking out the factor two and the powers of two from $u$ leaves the following integral for $m=i+j-2n\ge2$
$$
 \int_0^1 t(1-t)^{m-3/2}\,dt=\frac{1}{(m-1/2)(m+1/2)}\le1.
$$
Let $B_i$ sum these bounds times $\sqrt\pi\, w_j^2 |a_j|$ over the row of input coefficients, whose largest radial index is $J$. Then $B_{i+1}/B_i\le(i+1)/(2(i+1-J))$ when nonzero. The ratio of the squared norm bounds $N_{li} B_i^2$ is therefore at most
$$
 \frac{w_{I+1}^2}{w_I^2}\left(\frac{I+1}{2(I+1-J)}\right)^2<1.
$$
Both factors decrease or stay constant. The sum of the resulting geometric series bounds the missing contribution in this angular degree.

### Exact evaluation

[The verifier](verify.py) uses integers and rational numbers throughout. The two endpoints $1.7724538509055$ and $1.7724538509056$ enclose $\sqrt\pi$ by the alternating series for Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$. Each finite residual coefficient is affine in this constant, so the two endpoints suffice for the linear terms and the squared maxima. The geometric bound uses the upper endpoint. The [output](check_output.txt) gives
$$
 49m(4,7)\le 3.987434 < 3.99 < 4.
$$
This proves (2). The bound does not determine how the real branch ends or establish the larger lower-bound target of ten.
