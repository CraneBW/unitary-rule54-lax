# Exact local identities, gauges and spectral curves of deformed Rule 54

## Results and scope

For **every invertible complex face** $F=\begin{pmatrix}a&b\\c&d\end{pmatrix}$ we give a regular six-spin $L$, a local time intertwiner $A$ and an eight-spin exchange $R(v,u)$ with two independent spectral arguments. On every positive even ring, $[t(u),\mathbb U]=[t(u),t(v)]=0$. The ordinary exchange satisfies Yang–Baxter for three independent curve points. The tangent is the published six-spin density entry by entry. On the regular charts $\det A(0)=(ad-bc)^{-32}$ and $R(0,0)=I_{256}$. Sections 9–11 cover every $U(2)$ and every nonsingular column-stochastic face. On $\det F=0$ a separately normalized four-entry tangent gives a polynomial Lax row, an exchange of determinant one and both all-length conservation laws. Unequal exact ranks on the last-control sectors rule out any generically invertible time intertwiner of the requested local form there. The site-gauge classification, density reconstruction, explicit $Q_{10},Q_{14}$, and independent rational and finite-chain checks appear in §§1–8.

For **all real rotations $0<s<1$** the chosen curve is a conic with a rational parameter, and the transfer generates infinitely many independent local charges. The generic elliptic construction depends spectrally on $ad$ and $bc$; the Floquet projective similarity class instead has three independent moduli. Section 7 gives the factored discriminant, branch points and modular invariant. The stated transfer has minimum auxiliary dimension 16. The local tensor admits an explicit three-spin IRF gate synthesis; two proper-interval layers are excluded on nonmonomial invertible faces. The fixed-point reconstruction recovers the authors’ separate elliptic curve and records the existence of inequivalent spectral normalizations. Section 11 distinguishes the conserved boost tower of the constructed exchange from an unrestricted pointwise reading of the source conjecture.

The six-spin density and fixed elliptic Lax weights below are exact transcriptions of Chiara Paletta and Tomaž Prosen's supplemental *BulkIntegrability.nb*. The half-step equation, continuous rotation weights, new elliptic intertwiners, gauge classification and verification procedures are given separately below. Primary sources are the [paper](https://arxiv.org/abs/2603.25424v3) and the [authors' CC BY 4.0 supplement](https://zenodo.org/records/19170399). The notebook MD5 is `40027501f1c854bb5502b64879865bd0`.

## 1. Gates, periodic order and the genuine moduli

Write $a,b,c,d=\alpha,\beta,\gamma,\delta$, $F=f_{00}$, $\Delta=ad-bc$, $P=|0\rangle\langle0|$. Bits are ordered most significant first. Matrix columns label inputs. With both neighbors zero a central zero evolves to $a|0\rangle+c|1\rangle$. The other three faces are $X$, so
$$
 U=I\otimes X\otimes I+P\otimes(F-X)\otimes P.
$$
$U_j$ means this gate on **sites $j,j+1,j+2$**. Odd targets update before even targets. The two-site ring uses the same neighbor as both controls. Group sites $(1,2),(3,4),\ldots$ into cells of dimension four.

There is a transpose discrepancy in the primary TeX. The two ket examples immediately after the displayed deformation matrix put $\beta$ on $|000\rangle\to|010\rangle$ and $\gamma$ on the reverse transition. Here the columns of the displayed matrix specify these amplitudes, respectively $\gamma,\beta$. At the paper's point these are $1/8,1/2$. This convention gives the source's column-stochastic conditions, the exact fixed-point tangent, and the zero six-spin commutator audited below.

**On-site basis changes.** Suppose the same change of basis at each occurrence of a physical site takes every gate to the stated four-face family, with the same distinguished corner. For $F\ne X$, the left and right control Schmidt spaces are each $\operatorname{span}(I,P)$. The other two-leg coefficients are independent, including when $F-X$ is proportional to $X$, because the other control distinguishes $I$ from $P$. Conjugacy therefore takes $P$ to $P$ or $I-P$. The latter moves the distinguished corner. Evaluating the four diagonal control blocks forces the background to coincide on both supports, then forces the two distinguished corners to agree. Every site is a control somewhere, so its change of basis is diagonal. Its ratio of diagonal entries is one if it conjugates $X$ to $X$. If a common gate multiplier is allowed, this ratio is $+1$ or $-1$, and the negative choice sends $(a,b,c,d)$ to $(-a,b,c,-d)$ after restoration of the background. Scalars on individual sites act trivially. At $F=X$ the entire gate acts on the target alone. Its stabilizer consists of the invertible matrices commuting with $X$; if a gate sign is allowed, it also includes the invertible matrices anticommuting with $X$, which exchange the two $X$ eigenlines. Conjugacy of an *isolated* target by an invertible $pI+qX$ also rotates the control projectors on the overlapping gates. Multiplying only $F$ by an arbitrary scalar alters the invariants below.

**A local diagonal circuit.** For a cyclic bit word $x$, define
$$
 C(x)=\sum_i [x_ix_{i+1}+2(1-x_{i-1})x_i(1-x_{i+1})],\qquad D_z|x\rangle=z^{C(x)}|x\rangle.
$$
This diagonal similarity is a product of one-, two- and three-site diagonal factors. In a half-step distribute both incident bond terms to each passive site. A passive one with active neighbors $l,r$ contributes $l+r+2(1-l)(1-r)$, invariant under the forced simultaneous flip of both neighbors. The remaining active-site isolated-one term changes by $2(x'_i-x_i)$ precisely at free targets with both neighbors zero. Thus conjugating either half-step by $D_z$ sends
$$
             (a,b,c,d)\longmapsto(a,b/z^2,cz^2,d),\qquad z\ne0.
$$
The calculation counts both incident edges of the two-site ring.

**A fourth-root phase of the full period.** Put $O=\sum_j o_j, E=\sum_j e_j, H=\sum_j o_je_j$ for paired odd and even occupations, and set $W=O-E-2H$. Let $\eta^4=1$, $S_\eta|x\rangle=\eta^{W(x)}|x\rangle$. Under $F\mapsto(\eta a,b,c,d/\eta)$, each local amplitude picks up $\eta^{1-x_i-x'_i}$ when the target goes from $x_i$ to $x'_i$, including forced flips. For the full period a given input and output fix the intermediate word. The exponent after removing the common $\eta^N$ is $-(|x|+|x'|)$. If $e_j=1$, the odd bit flips, and if $o'_j=1$, the even bit flips. Modulo two this gives $e_j(o_j+o'_j)=e_j$, $o'_j(e_j+e'_j)=o'_j$. Summing gives $H'-H=E+O'\pmod2$, hence $W'-W=-(|x|+|x'|)\pmod4$. Therefore the transformed period is $\eta^N S_\eta\mathbb U S_\eta^{-1}$. All these similarities are local diagonal circuits.

**Completeness on the generic stratum.** If two families are projectively similar on all even rings, the normalized trace moments $m_{N,p}=\mathrm{tr}(\mathbb U_N^p)/\mathrm{tr}(\mathbb U_N)^p$ agree. Write $k=bc, X_0=k/a^4, H_0=d/a^3, Z_0=1/a^4$. Multiplication of the length-two and length-four gates gives
$$
 m_{2,2}=1+4X_0,\quad m_{2,4}=1+8X_0+8H_0X_0+4X_0^2,\quad
 m_{4,3}=1+6X_0^2+12X_0 Z_0+3H_0^4.
$$
On $ak\ne0$ these successively determine $X_0,H_0,Z_0$. Thus the invariant parameters are $a^4,bc,d/a^3$. Conversely equal invariants imply $a'=\eta a, d'=d/\eta, b'c'=bc$. A square root of $b/b'$ supplies the preceding circuit. The generic classification even allows arbitrary competing similarities and arbitrary chain-dependent scalar factors. In particular, multiplying the distinguished face alone by a scalar preserves the generic projective class exactly for the two signs; the negative sign is realized by $\eta=-1$ and $z^2=-1$. For a generic $U(2)$ face the diagonal circuit preserving unitarity has $|z|=1$, leaving three real similarity moduli before discrete identifications. On the real rotations $s\mapsto -s$ flips the signs of $b,c$ and $s\mapsto1/s$ flips the signs of $a,d$; the interval $0<s<1$ removes these repetitions. Exact similarity at every even length additionally requires $\eta^2=1$ by $\mathrm{tr}(\mathbb U_2)=a^2$. The formulas for similarities still work on the coordinate hyperplanes. The next calculation treats all invertible faces with $a=0$.

Two discrete operations transport commuting families. If $S_1$ translates by one spin, translating exchanges the two layers. Transposition reverses the order of their product, and each individual layer transposes by transposing its face. Therefore $\mathbb U(F^T)=S_1\mathbb U(F)^T S_1^{-1}$, including for singular $F$. In particular the two Floquet matrices are similar over $\mathbb C$, where every square matrix is similar to its transpose. For $\Delta\ne0$ the same layer calculation gives $\mathbb U(F^{-1})=S_1\mathbb U(F)^{-1}S_1^{-1}$. Thus one-spin translation carries conserved rows to the inverse-face model. Inversion reverses time and generally changes the projective spectral invariants.

**The exceptional invertible faces with $a=0$.** Here $k=bc\ne0$. The two-site characteristic polynomial for an arbitrary face is
$$ \lambda^4-a^2\lambda^3-2k\lambda^2-d^2\lambda+(ad-k)^2 . $$
Its cubic coefficient detects $a=0$. Its quadratic and linear coefficients distinguish $k=0$ and $d=0$. For two projectively similar faces on this stratum let $\mu_N$ be the scalar multiplying the old period at length $N$. Then $k'=\mu_2^2 k$ and $d'^2=\mu_2^3d^2$. Write $T_j=\operatorname{tr}(\mathbb U_4^j)$. Exact multiplication yields
$$ (T_2,T_3,T_4,T_5)=\big(4(k+1)^2,\ 3d^4,\ 4(k^2+1)^2,\ 10kd^4(k+2)\big). $$
For $d\ne0$, $T_2=0$ isolates $k=-1$. Otherwise $T_5/(T_2T_3)$ fixes $(k+1)^2$, and $T_4/T_2^2$ fixes $(k^2+1)^2$. A second possible value $k'=-2-k\ne k$ would require $(k+1)^2=-2$. Equality of $T_2$ gives $\mu_4^2=1$. Comparison of $T_3$ with the two-site polynomial then forces $(k'/k)^6=1$. The polynomials $(k+1)^2+2$ and $(k+2)^6-k^6$ are coprime. Thus $k'=k$, forcing $d'^4=d^4$.

For $d=0$ every spin flips in each period. Over two periods its two neighbors are simultaneously zero once if they agree on the initial word, and never otherwise. Returning to the same word also returns $C$ to its original value, so the counts of free creations and annihilations coincide. The diagonal of $\mathbb U_N^2$ on $x$ is $k^{r(x)}$, where $2r(x)=\sum_i[x_{i-1}=x_{i+1}]$. At $N=6$ the exponents $1,2,3$ have multiplicities $36,24,4$. For $k\ne\pm1$ these distinguish the three eigenvalues, and the ratio of the second to the first fixes $k$. For $k=1,-1$ their respective numbers of distinct eigenvalues are one and two. Thus $k'=k$ also on the entire flip sector. Conversely $k,d^4$ determine the projective orbit by the two explicit circuits above. For exact similarity with $d\ne0$, the two-site polynomial restricts $d'$ to $\pm d$, and the circuits realize both signs.

### Triangular faces and the diagonal rescaling law

Suppose $bc=0$. Every transition involving the nonzero off-diagonal entry changes $C$ strictly in the same direction by the half-layer gauge identity. The matrix of the period is block triangular in the ordering by $C$. On its diagonal blocks it equals the period with $b=c=0$. The latter is a weighted permutation. Each deterministic RCA54 orbit of length $l$ contributes $\lambda^l-a^A d^D$ to the product for its characteristic polynomial, with $A,D$ the total counts of free zero and free one targets during that orbit. This describes the characteristic polynomial at every length, including singular faces.

Let $P_h(x),V_h(x)$ count passive and active ones at the beginning of a half-step $h$, let $B(x)$ count occupied nearest-neighbor bonds, and let $I_h(x)$ count isolated passive ones. Define $\Phi_h=B+P_h-V_h+4I_h$. For a half-step $x\to y$, write $A_h,D_h$ for its two free counts and $F_h=N/2-A_h-D_h$ for the forced flips. The number of active ones before plus after the update is $F_h+2D_h$. Also $B(x)+B(y)=2P_h(x)$, since the two neighbors of every passive one flip, and $I_{h+1}(y)=D_h$. Substituting these counts and $C=B+2(D_h+I_h)$ gives
$$ N/2-A_h+9D_h-2C=\Phi_{h+1}(y)-\Phi_h(x). $$
Write $\Phi$ for the initial parity. Summation over a period gives the local diagonal dressing
$$ \mathbb U(a/t,0,0,dt^9)=t^{4C-N}t^\Phi\mathbb U(a,0,0,d)t^{-\Phi} ,\qquad t\ne0. $$
In this expression $C,\Phi$ are diagonal operators. The factor $t^{4C-N}$ depends on the soliton sector. Multiplying along a closed orbit yields $4lC=Nl-A+9D$. Thus different $C$-blocks have disjoint spectra if $a,d$ are multiplicatively independent. Indeed a common eigenvalue forces equality of both $A/l$ and $D/l$ by taking common powers. With disjoint spectra the Sylvester map between any two different blocks is invertible. Successively eliminating the strictly triangular blocks gives an ordinary similarity between the triangular period and its diagonal part at each length. This similarity need not be a finite-depth circuit.

All invertible triangular faces have $ad\ne0$. Their projective spectra fix exactly $a^4$ and $h=d/a^3$. To see necessity, the orbit counts in **triangular_gauge.json** give $m_{2,3}=1+3h^2$, $m_{4,2}=1+4/a^8$, and $m_{6,3}=1+3h^6+6/a^{12}$. These recover $h^2$ and $a^4=a^{12}/a^8$. Use the fourth-root circuit to align $a$. The term $40a^{25}d^5$ in $\operatorname{tr}(\mathbb U_{10}^{10})$ is its only term of odd degree in $d$, so equality fixes the sign of $d$ once $a$ is aligned. Conversely the characteristic polynomials depend only on the diagonal face and the fourth-root circuit supplies the projective scalars. On diagonal faces this gives the complete similarity classification, including diagonal $U(2)$. The same classification holds up to unrestricted finite-ring similarity for multiplicatively independent $a,d$. At resonances, comparing a genuinely triangular face with its diagonal part can additionally require Jordan data. The finite-depth scaling and transposition already relate any two genuinely triangular faces with the same aligned diagonal, including either orientation.


There is an exact per-length criterion also at a resonance. On a ring of length $N$ let $P_N(z)$ be the least common multiple of the binomials $z^{|O|}-a^{A_O}d^{D_O}$ over the deterministic orbits $O$. For $ad\ne0$ this polynomial is squarefree and is the minimal polynomial of the diagonal period. The triangular period is similar to its diagonal part exactly when $P_N(\mathbb U_N)=0$: both have the same characteristic polynomial and the condition is equivalent to semisimplicity. For example, at $N=2$ the non-vacuum three-cycle has characteristic polynomial $z^3-d^2$ and the vacuum has eigenvalue $a^2$. On $d=\pm a^3$ the coupling from a cycle eigenvector at $a^2$ into the vacuum is $b(a^3+d)/a^4$ in the upper-triangular convention. For $b\ne0$, $d=a^3$ gives a Jordan block, while $d=-a^3$ is semisimple at this length. Section 1's projective moduli and local physical gauges are exact; a finite list classifying all unrestricted Jordan resonances simultaneously in $N$ is a separate question.

**A conserved spectral transfer on all invertible diagonal faces.** Fix $t^8=ad$ and $\alpha=at$. Let $T_\alpha(w)$ be the native determinant-one transfer of §4 at $F=\operatorname{diag}(\alpha,\alpha^{-1})$. Then
$$ T_{a,d}(w)=t^\Phi T_\alpha(w)t^{-\Phi} $$
commutes with $\mathbb U(a,0,0,d)$ at every even length. This is a finite-depth diagonal conjugation of an explicit transfer with rational uniformizer. Its logarithmic tangent is the conjugate of the determinant-one $Q_6$. Section 11 gives the diagonal-boundary row whose local tangent equals the chosen four-parameter density at $(a,0,0,d)$.

It suffices by the dressing identity to prove $[C,T_\alpha(w)]=0$. For $N=2,4,6,8,10,12,14$, enumerate deterministic cycles as above. Each cycle lies in a definite alternating wall-current sector $J$. Its eigenvalues obey $\lambda^l=\alpha^{A-D}$. In each of those seven lengths the pair $(J,(A-D)/l)$ uniquely determines $C$, as checked by **diagonal_grade_separation**. The respective numbers of distinct pairs are $2,5,8,13,18,25,32$. Since $T_\alpha$ commutes with both the period and the wall current by the local identities of §§3–4 and 8, it preserves every $C$ block over $\mathbb Q(\alpha,w)$ on these lengths.

Here is the finite-to-infinite step. A letter specifies the output and input physical cells. Write $M_W$ for the product of the single-row matrices over a word $W$. The two-letter words span the entire $16\times16$ auxiliary matrix algebra, since at $w=0$ they are distinct matrix units. The difference between output and input $C$ is a sum of nearest-cell bond values, because $C$ has range three spins. Let $d(W)$ sum those bond values internally in an open word. In a five-letter word keep the two endpoints and expand the three-letter interior matrix in two-letter matrices. This gives $M_W=\sum_i c_i M_{W_i}$ with four-letter $W_i$ having the same endpoints. For every two-letter context $Z$ the cyclic charges of $WZ,W_iZ$ equal $d(W),d(W_i)$ plus the same context contribution. The length-seven and length-six commutators already vanish. Subtract their matrix elements using the expansion. The result is $\operatorname{tr}(M_Z[d(W)M_W-\sum_i c_i d(W_i)M_{W_i}])=0$ for all such $Z$. The trace pairing is nondegenerate, proving equality inside the brackets. Both open identities hold with any surrounding context. Replacing five successive letters by four therefore reduces the commutator of every longer cyclic word to the verified lengths. Clearing denominators extends the resulting identity throughout the regular chart. **triangular.diagonal_transfer** implements the dressed transfer, also for diagonal unitary matrices of arbitrary determinant phase.

## 2. The six-spin density and the first three charges

**Reconstruction from commutators.** Use all 1024 six-spin matrix units whose two endpoint bits agree between input and output. For a unit $e_j$ let $T_N e_j$ be the sum of its two-site translates. Form
$$ M_{(N,r,c),j}=\langle r|[\mathbb U_N,T_N e_j]|c\rangle,\qquad N=6,8. $$
Fix the 958 rows $I$ and columns $J$ of **q6_pivots.json**. Choose the remaining 66 density coordinates to fix the normalization, with 48 zeros and the 18 tabulated nonzero coordinates taken from the authors' density. Then
$$ h_J=-M_{I,J}^{-1}M_{I,J^c}h_{J^c}. $$
This gives a Cramer formula over $\mathbb Q(a,b,c,d)$. At the paper's face the determinant of its polynomial minor is $742\pmod{1009}$, so the generic inverse exists. The independent continuity certificate below proves the simplified 188-entry answer lies in the full periodic kernel and the fixed coordinates agree. Uniqueness in this normalized chart identifies it with the Cramer formula. **density_reconstruction.py** also solves the linear systems directly over the rationals. The modular calculation is used solely to establish the nonzero minor.

For compactness we give large matrices as sparse tables. If $(i,j,k)$ occurs in `certificates/q3.json`, set $h_{ij}=p_k(a,b,c,d)$ with $p_k$ the specified rational formula and take zero elsewhere. Indices start at zero. This defines all 4096 entries using 56 distinct nonzero expressions and 188 positions. For example,
$$
 h_{00}=-16(ad+2bc)(\Delta+1)/\Delta .
$$
The other two tables `htilde.json` and `hhtilde.json` give $T,\widehat T$ in the same encoding with free density parameters fixed to zero after the notebook's substitutions. All three matrices are diagonal in their first and last qubit. In particular two densities overlapping in only one endpoint commute. Write $h_j,T_j,\widehat T_j$ for translations by glued cells. Summing the following densities over all cell translations gives their periodic charges.
$$
 q_6=h_1,\qquad q_{10}=T_1-[h_1,h_2+h_3],
$$
$$
 q_{14}=[h_5+h_4+\tfrac12 h_3,[h_1+h_2,h_3]]
 -[h_5,T_3+T_4]+\tfrac12[h_3+h_4,T_5]+\widehat T_1 .
$$
Here the subscripts on $q$ count original spins. The implementation provides full $Q_6,Q_{10}$ and sparse-column action of $Q_{14}$. For a closed tensor with Taylor coefficients $L_j$, write $F_r=[w^r]S^{-2}t(w)$. At every finite length the explicit coefficient formula is
$$
 {\cal I}_n=n!\sum_{k=1}^{n}\frac{(-1)^{k+1}}{k}
 \sum_{\substack{r_1+\cdots+r_k=n\\r_i\ge1}} F_{r_1}\cdots F_{r_k}.
$$
The finite row contraction defining each $F_r$ places local derivatives whose total order is $r$, so these formulas need no commutation assumption between different derivatives. The implementations **lax_jet**, **transfer_series** and **logarithmic_charge** evaluate them to arbitrary requested finite order on the rotation slice. Away from periodic wrapping, the logarithm keeps connected sets of inserted triples because separated components commute and their disconnected products cancel in the logarithm. At order $n$ a connected union of at most $n$ overlapping triples has at most $2n+1$ glued cells. This gives range at most $4n+2$ original spins. Section 8 proves independence at every order when its outermost transition is nonzero and derives the boost associated with the exchange.

The finite-size logarithmic expansion defines the charges even when the unwrapped density would repeat a site. The displayed formulas for unwrapped densities use distinct sites over their full range.

An independent polynomial continuity certificate works for $q=(\Delta^3/16)h$. Conjugate $q$ by the odd half-step and conjugate in the opposite sense by the even half-step. In each case there are three overlapping gates on seven sites. An external gate touching a control commutes with the diagonal endpoint. Replace each inverse by $\Delta U^{-1}$ to clear denominators, and shift the two cones onto eight sites. If $K$ is their signed difference, its coefficientwise value is
$$
                      K=J\otimes I_4-I_4\otimes J .
$$
For a constructive definition let $p$ be the normalized partial trace of the **last** glued cell. Set $J=pK+I_4\otimes p^2K+I_{16}\otimes p^3K$. Direct polynomial multiplication gives 1002 nonzero entries of $K$, 156 of $J$, and zero in every position of the displayed difference. The implementation in `conservation.py` constructs both cones from the face and the six-spin table. Translation on the ring telescopes. The all-length train argument below also treats short periodic rows. For the range-six density itself $N\ge6$. Multiplying $[Q_6,\mathbb U]$ by $\Delta^3/16$ gives a polynomial identity, extending the rescaled charge to singular faces, including stochastic $b+c=1$.

## 3. A half-step identity and the periodic train

For brevity $L_i=L_{[i,i+5]}$, $B_i=B_{[i,i+4]}$. All local matrices in this section are checked. The defining half-step equation on seven spins is
$$
                         B_3 L_1 U_5 = U_1 L_2 B_1.                 \tag{H}
$$
Set $A_1=B_2 B_1$. Applying (H) twice gives
$$
 B_4 B_3 L_1 U_5 U_6
 =B_4 U_1 L_2 B_1 U_6
 =U_1 B_4 L_2 U_6 B_1
 =U_1 U_2 L_3 B_2 B_1 .                                         \tag{A}
$$
The middle swaps have disjoint supports. This is the paper's checked ALU equation (59). The five-spin $B$ factorizes the six-spin **intertwiner**.

At the regular point $L(0)=I$ and $B_1(0)=U_1^{-1}U_3^{-1}$. A three-spin $U$ has determinant $-\Delta$, so $\det B(0)=\Delta^{-8}$ and $\det A(0)=(\det B(0))^4=\Delta^{-32}$. Invertibility on an open set suffices for all identities of rational functions.

To uncheck $L$, write its output as three base-four digits $(i,j,k)$ and rotate these to $(j,k,i)$. The auxiliary space consists of two glued cells. Trace the product along a periodic row. At $L(0)=I$, the transfer is $S^2$, the right shift by two glued cells. A single derivative inserts $h$ into the three cells in the corresponding path. Summing insertions gives $t(0)^{-1}t'(0)=\sum_jh_j$ whenever there are at least three cells.

The unchecked four-spin tensor $D$ is the swap of its two output cells after $U_1 U_2$. For input auxiliary $(a_0,b_0)$ and input physical cell $(c_0,d_0)$, first update $c_0\to c'_0$ with neighbors $b_0,d_0$, then $b_0\to b'_0$ with neighbors $a_0,c'_0$. The output physical cell is $(a_0,b'_0)$ and the outgoing auxiliary is $(c'_0,d_0)$. Closing the auxiliary index makes the physical output exactly the updated previous cell, with the unique intermediate odd-target update. Thus $t_D=S\mathbb U$, also for one or two glued cells.

For two rows take physical input/output matrix elements at one site and sum the intermediate physical index. Let $M_i,M'_i$ be the resulting products in the two orders. Unchecking (A) gives $r M_i=M'_i r$ on the combined auxiliary space, with $r$ the corresponding permutation times (A). Induction gives $rM_m\cdots M_1=M'_m\cdots M'_1r$ for arbitrary $m$. Auxiliary trace after multiplication by $r^{-1}$ gives equality of the two physical row products. Since $t$ commutes with $S$ by homogeneity,
$$
                            [t,\mathbb U]=0 \qquad (N=2m,\ m\ge1).
$$
There is also a half-period conservation law. Unchecking the three-spin $U$ as a vertex with auxiliary dimension two and physical dimension four emits $(e_{j-1},o'_j)$ and stores $e_j$. Its traced row is the right shift by **one spin** after the odd-target layer. The local (H) is its mixed RLL with $L$, with $B$ the invertible intertwiner. Hence $t$ also commutes with this half-period operator, whose square is $S\mathbb U$.

The same induction applies to two spectral rows once an invertible local RLL intertwiner is given. Equality extends from generic regular parameters to every point where both sides have a finite value by clearing denominators. In particular every coefficient of the formal logarithm of $S^{-2}t$ commutes with $\mathbb U$. This last implication uses only single-row conservation.

The conserved transfer also preserves the soliton current $\mathcal J=4\sum_j e_j(o_j-o_{j+1})$, with $(o_j,e_j)$ the two bits in a cell. In an unchecked local transition denote the old and new virtual states by $p,q\in\{0,\ldots,15\}$, the input cell by $(o,e)$ and the output by $(r,t)$. Set
$$ g=(0,0,0,-1,0,0,1,0,0,0,0,-1,-1,-1,0,-1). $$
On every one of the 248 allowed positions, $r=\lfloor p/8\rfloor,\ e=q\bmod2$ and
$$ g(q)-g(p)=t(r-\lfloor q/8\rfloor)-o(e-(p\bmod2)). $$
On a periodic path the right hand side sums to one quarter of the output-minus-input current. The left hand side sums to zero. This proves $[t,\mathcal J]=0$ for any weights with this support, including the determinant-one, determinant-minus-one and elliptic families. **current_grading** checks each local position directly.

**Minimum auxiliary dimension for this normalization.** At four glued cells $S^2$ swaps the left and right two-cell spaces, each of dimension sixteen. Its operator Schmidt rank is $16^2$, as follows by expanding the swap in matrix units. Across this bipartition a periodic matrix product operator with auxiliary dimension $D$ cuts two virtual bonds and has rank at most $D^2$. Thus $D\ge16$, saturated by our tensor. The bound also applies to limits of such operators since the rank bound is defined by vanishing minors. This addresses the stated transfer, including its regular shift. Further possibilities include internal face factorizations or a different transfer normalization.

## 4. Closed rotation tensors and their rational spectral curve

Let $a=d=(1-s^2)/(1+s^2)$ and $c=-b=2s/(1+s^2)$. The following finite formula, including its sparse indices, defines the matrices over $\mathbb Q(s,w)$. The table **rotation_family.json** contains triples $(p_\nu,k_\nu,m_\nu)$ and two lists of records $(i,j,I,J)$. With ascending polynomial coefficients set
$$
 c_\nu(s)=\frac{\sum_{h\ge0}p_{\nu,h}s^h}{m_\nu(1+s^2)^{k_\nu}},\qquad
 M_{ij}(s,w)=\frac{\sum_{h=0}^{|I|-1}c_{I_h}(s)w^h}
                  {\sum_{h=0}^{|J|-1}c_{J_h}(s)w^h}.
$$
Use the 248 records of $L$ for the $64\times64$ Lax operator, and the 80 records of $B$ for the $32\times32$ half-step intertwiner. Entries outside the tables are zero. This is a finite rational expression in both parameters. It needs neither equation solving nor series estimation when evaluated.

**Verification of the defining identity.** Bring each matrix to a common polynomial denominator over $\mathbb Q[s,w]$ by least common multiple, and multiply the physical gate by $1+s^2$. Each side of (H) has one factor of each of these denominators. Embed a position $(i,j)$ of an $h$-spin matrix between $l,r$ spectator bits as the positions
$$
 ((2^h k+i)2^r+t,\ (2^h k+j)2^r+t),
 \quad 0\le k<2^l,\quad 0\le t<2^r .
$$
Multiply the embedded polynomial matrices on both sides and subtract equal monomials. **verify_half_step** in **rotation_lax.py** performs this calculation over the rational polynomial ring. The resulting coefficient dictionary is empty for each of the $128^2$ entries. This proof uses the final coefficients themselves. Interpolation used to discover them imposes no hypothesis on the proof. Taking constant and linear coefficient ratios at $w=0$ gives, entry by entry over $\mathbb Q(s)$,
$$
 L(0)=I,\quad \partial_wL(0)=h,\quad B(0)=U_1^{-1}U_3^{-1}.
$$
Thus §3 proves ALU, generic invertibility and exact Floquet conservation on the rotation family. This also holds for complex $s$ on the affine denominator chart. The series in §6 fixes different higher-order normalization freedoms. Matching the first derivative specifies the common $Q_6$.

**Spectral geometry.** In this solution adopt the following original spectral coordinate $u$ with unit tangent at the origin. Put $A_c=32(3+a^2)$, $B_c=4096a^2$. Then
$$
 u=\frac{w}{1+A_cw+B_cw^2},\quad
 y=\frac{1-B_cw^2}{1+A_cw+B_cw^2},\quad
 y^2=G_s(u)=(1-A_cu)^2-4B_cu^2.
$$
The inverse on the regular branch is $w=2u/(1-A_cu+y)$. Substitution proves both identities. After clearing denominators the first reduces to $(1+t)^2-4t=(1-t)^2$ with $t=B_cw^2$. One entry displaying the normalization is
$$ B_{00}=\frac{a^2(1+64w)^2}{1+A_c w+B_cw^2}. $$
The polynomial discriminant for the quadratic in $u$ is $16B_c=65536a^2$. For $0<s<1$ the two branch values are $1/(A_c\pm2\sqrt{B_c})$, distinct, and the smooth projective model is $\mathbb P^1$. Its elliptic $j$-invariant is undefined. The two sheets over zero are $w=0,\infty$. For example $L_{16,28}$ is zero at the first and one at the second because its numerator has zero constant coefficient and the same leading coefficient and degree as its denominator. This shows that the two-sheeted function field is actually used with this coordinate. The explicit variable $w$ removes the square roots from every entry. We assert these properties of this normalized solution. Unrestricted changes of spectral coordinate or of the conserved family need not preserve a particular double-cover presentation.

As $s\to0$, $F=I$ is undeformed RCA54 and $G_0=1-256u$ has its second branch point at infinity. As $s\to1$, $F=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ and $G_1=(1-96u)^2$ splits, with $u=w/(1+96w)$ on the regular component. As $s\to\infty$, $F\to-I$. The constant face $F=X$ gives the unconditional spin flip. The normalized length-four moment differs from that of RCA54 by
$$
 \frac{\operatorname{tr}\mathbb U_4(s)^2}{(\operatorname{tr}\mathbb U_4(s))^2}-5
 =\frac{32s^2(1+s^4)}{(1-s^2)^4}>0\qquad(0<s<1).
$$
Here the numerator on the left denotes the trace of the squared matrix. The unconditional flip has zero trace while $\operatorname{tr}\mathbb U_4=a^4$. These supply direct obstructions to projective similarity.

The off-diagonal phase gauge of §1 acts on every conserved row by an explicit finite-depth conjugation. Together with the diagonal-entry transport in §8 it covers the entire special unitary group. General $U(2)$ matrices have an additional determinant phase. Sections 9–11 realize that phase in the four-parameter local construction.

### The two full complex hypersurfaces of determinant one and minus one

For $ad-bc=1$, **det_plus_one.json** gives all 248 entries of $L$ and 80 entries of $B$ in terms of 2878 coefficient polynomials containing 36423 nonzero monomials in total. For this solution $A_c=32(3+ad)$, $B_c=4096ad$, and the same uniformization in §4 applies. For example
$$ B_{00}=\frac{d^2(1+64w)^2}{1+32(3+ad)w+4096ad\,w^2}. $$
This is a degree-two spectral cover with discriminant $65536ad$ and genus zero for $ad\ne0$, including the linear-polynomial case with a branch at infinity. For $ad=0$ it splits with a rational regular component. All weights are rational in $w$. The formula is a native six-spin solution on *every* special unitary face, where $d=\bar a,\ c=-\bar b$. The independent phase choices for $a$ and $b$ are allowed.

To check the coefficients, pull them back to $c=(ad-1)/b$, clear denominators separately in $L,B,U$, and multiply (H) over $\mathbb Q[a,b,d,w]$. The resulting common denominators of $L$ and $B$ have multidegrees respectively $(15,11,15,30)$ and $(13,12,13,26)$. All $128^2$ entries of the difference vanish. Separate checks identify the regular values and the six-spin tangent. Polynomial identities on this dense chart extend to the irreducible determinant-one hypersurface. Each coefficient is recorded in the original four entries with nonnegative powers, so the formulas also evaluate at $b=0$ on their spectral charts. This proves all-even-length Floquet conservation and generic invertibility of $A$ by §3.

There is a second positive-dimensional solution extending far beyond real rotations. Impose only $ad-bc=-1$. **det_minus_one.json** defines a checked Lax tensor and half-step tensor rational in $w$ with 248 and 80 positions. Its 1104 coefficients are given as finite polynomials in $a,b,c,d$ with rational coefficients. For a coefficient record $([i,j,k,l,n],m)$ sum $n a^i b^j c^k d^l/m$ over the recorded monomials, then use the numerator and denominator coefficient lists in ascending powers of $w$, as in §4. The formula applies to every point of the hypersurface. In particular it covers every $U(2)$ face of determinant $-1$ and gives a native six-spin tensor there.

To prove the identity, pull back to the dense chart $b\ne0$, substitute $c=(1+ad)/b$, and clear the common denominator of each of $L,B,U$. The common denominators of $L,B$ in $\mathbb Q[a,b,d,w]$ have coordinate degrees $(17,11,17,17)$ and $(15,12,15,16)$ in that order. Multiplication of the three sparse polynomial factors on either side of (H) gives equality in every row. The regular and tangent checks in the same field give $B(0)=U_1^{-1}U_3^{-1}$ and $L'(0)=h$. Before returning from the chart, the coefficients of every $b^{-k}$ were divided exactly by $(1+ad)^k$ and rewritten in terms of $c^k$. Thus all coefficients in the final table are polynomial functions on the hypersurface. Each individual spectral denominator has constant term one. Clearing these denominators in (H) and regularity therefore extends all identities also to $b=0$ since $ad-bc+1$ is irreducible. The transfer is conserved at all even lengths. The spectral parameter already uniformizes the rational family, with genus zero for its nonconstant function field. No elliptic $j$ is attached to this parameter line.

As an independent reduction, **reflection_family.json** gives 972 coefficient formulas over $\mathbb Q(s,w)$ for the entire real orthogonal reflection family $F=\left(\begin{smallmatrix}a&c\\c&-a\end{smallmatrix}\right)$, where $a=(1-s^2)/(1+s^2)$, $c=2s/(1+s^2)$. The seven-spin relation and the regular matrices are checked afresh with these weights. For general complex $\Delta=-1$, Cayley–Hamilton gives $F^{-1}=F-(a+d)I$, giving the corresponding physical inverse $U^{-1}=U-(a+d)P\otimes I\otimes P$.

A second obstruction addresses one common factorization ansatz for the rotation Lax operator. Fix interior output/input words $0011,1100$. Take the alternating sum of the four entries of its tangent $h$ over the two common endpoint bits. The table gives $-64a^4$. A term missing either endpoint contributes zero. This excludes a product of proper subinterval tensors each regular to the identity. It also excludes **any two layers** of disjoint proper-interval tensors with arbitrary invertible regular values. In fact, if $L=AB$ and $A_0B_0=I$, then $L'_0=A'_0 A_0^{-1}+B_0^{-1}B'_0$. The logarithmic derivative of each disjoint layer is a sum of insertions on its individual intervals. More generally, in a single sweep let the left and right ends of the constituent intervals both increase weakly. The regular prefix product before an insertion is supported on the intersection of the previous and remaining unions, because it also equals the inverse suffix. This intersection lies in the insertion interval. Conjugating away the regular prefix and suffix therefore makes every factor regular to identity on its own interval. The endpoint test excludes this whole class of face factorizations. The reversed endpoint difference equals $-64d^4/D^3$. Thus the same exclusions hold for every invertible nonmonomial face. The next construction gives exact multilayer factorizations with cancelling nonidentity gates.

### Exact synthesis by short face gates

For a six-spin checked tensor fixing both endpoint bits, let $M_{lr}$ be its four $16\times16$ interior blocks. The native Lax tensor, and every physical tensor constructed here, satisfies the endpoint determinant identity
$$
                 \det M_{00}\det M_{11}=\det M_{01}\det M_{10}.             \tag{F}
$$
This is the determinant condition for a product of proper-interval gates which keep the two global endpoints passive. A gate missing one endpoint contributes equal determinants to the two blocks differing only at that endpoint, so such products satisfy (F).

**Derivation from the local equation.** Use six copies of the 128 seven-spin words: initial, final, and the two intermediate spaces of each path in (H). Connect the input and output words of each allowed entry of each of its six factors. The two orderings from input to output are $(U_5,L_1,B_3)$ and $(B_1,L_2,U_1)$. The correspondence graph has 27 components. Each factor acts invertibly between the successive subspaces of a given component, since it is invertible on the whole space. Its restricted determinant is, up to a fixed permutation sign, the product of its individual supported block determinants over the external spectator words. The separate bipartite input/output support graphs have 23, 17 and 7 blocks for $L,B,U$.

Take the determinant of (H) on each component and raise it to the signed integer listed in **irf_factorization.json**, indexed by the smallest initial seven-bit word. **verify_endpoint_balance** constructs the graph from the 248, 80 and 10 local positions and sums the exponents of every block determinant. All $B,U$ exponents vanish. Every $L$ block in sector $(l,r)$ has exponent $(-1)^{l+r}$. At regularity the left-hand ratio in (F) is one, fixing the remaining constant sign. This proves (F) over the entire native deformation field. The 27-by-47 integer certificate is also independently checked by the Lean kernel.

The same identity holds after the physical transports. The single-row circuit exponent in (D) is the value of $w(x_1,x_2)+w(x_2,x_3)$ on the three output cells minus its value on the input cells. It is a diagonal conjugation on each endpoint block. The remaining virtual factors act on four spins and preserve the global endpoint on their support. Transposition, reflection, inversion and regular limits preserve (F). The triangular and monomial boundary rows also follow by specialization or directly by their formulas. For $L_s=I+u\sigma$ every endpoint block has determinant one.

**Four proper-interval factors.** Put $A_l=M_{l0}$, $B_r=M_{00}^{-1}M_{0r}$ and $Z=A_1^{-1}M_{11}B_1^{-1}$. Equation (F) gives $\det Z=1$. Over the algebraic closure, write $Z=[P,Q]=PQP^{-1}Q^{-1}$. For completeness, triangularize $Z$ and call its diagonal entries $t_i$. Partition these entries into minimal product-one subsets. On each subset cyclically choose $x_{i+1}=t_i x_i$; minimality makes the values distinct, and the free initial scale separates different subsets. For $X=\operatorname{diag}(x_i)$, the triangular matrices $X$ and $XZ$ have the same distinct eigenvalues. Choose $Q$ with $XZ=QXQ^{-1}$ and take $P=X^{-1}$ in this basis. Undo the triangularizing similarity. Then the four endpoint-conditioned factors
$$
 M_{lr}=(A_l P^l)\ Q^r\ P^{-l}\ (Q^{-r} B_r)
$$
reconstruct the checked tensor. Each factor acts on either the first five or the last five spins. This four-factor construction holds over the algebraic closure of the function field, and pointwise at nonsingular spectral values. In the following elimination the Gaussian pivots near the regular point are units.

**Three-spin IRF gates.** There is a constructive version which avoids diagonalizing $Z$. Use row additions to reduce $Z$ to a determinant-one diagonal matrix. For distinct $i,j,k$, a transvection $I+xE_{ij}$ is $[I+xE_{ik},I+E_{kj}]$. A diagonal scaling by $t,t^{-1}$ in coordinates $i,j$ is $[D_i(t),P_{ij}]$, where $D_i$ scales coordinate $i$ and $P_{ij}$ interchanges the two coordinates. Performing the first operation of either commutator only at $l=1$ and the second only at $r=1$ implements the required two-endpoint control. The exterior factors $A_l,B_r$ need one endpoint control. This produces a chronological list of single-endpoint-controlled elementary operations on four interior bits by rational arithmetic.

Interior bit flips and controlled NOT gates take any pair of interior binary words to zero and a single changed bit. It remains to perform a one-bit shear, scale or flip controlled on the other three data bits and one endpoint. With control predicates $s$ (the conjunction of the remaining predicates) and $t$ (a chosen interior bit test), pick $W^2=V$. Apply $W$ under $t$, toggle the tested bit under $s$, apply $W^{-1}$ under $t$, undo the toggle, and apply $W$ under $s$. The net power is $t-(t\mathbin\oplus s)+s=2st$. Recursion removes controls while keeping both endpoint bits passive. Fractional powers of a shear $I+cE$ are $I+qcE$, of a one-coordinate scaling they use $t^q$, and of the flip they are $(I+X)/2+(-1)^q(I-X)/2$. The exponents are dyadic; thus a finite algebraic extension suffices. Interior adjacent swaps, each comprising three controlled NOTs, bring a target next to its last remaining control. Each final operation is an ordinary three-spin IRF gate with a spectator neighbor. This gives an explicit, generally long factorization for every regular physical face and for the rank-one row. The auxiliary dimension lower bound of §3 still applies to the regular transfer.

**endpoint_operations** implements the rational block elimination, and **short_face_gates** yields the chronological three-spin gates. At $s=1/2,w=1/96$ direct multiplication of all 899 intermediate endpoint operations gives all four original blocks. Their straightforward nearest-neighbor expansion emits 333811 gates before any circuit simplification. Complex phase gates in the short-gate compiler are tested in the exact field $\mathbb Q[z]/(z^8+1)\simeq\mathbb Q(\zeta_{16})$ on every input and output word. The construction is an existence and synthesis result; optimizing the number of gates or their depth is a further problem.

### A factorized solution on the continuous monomial face

There is a complete RLL and ALU solution with unrestricted spectral parameters when $a=d=0$, $k=bc\ne0$. This includes the rotation endpoint $s=1$ and unitary off-diagonal faces of arbitrary determinant phase. Define $D_{ij}(u)=I+16(1-k)u Z_i Z_j$. With the same one-based positions as before set
$$ L_1(u)=D_{35}(u)D_{46}(u),\qquad
 B_1(u)=U_1^{-1}U_3^{-1} D_{35}(u),\qquad A_1(u)=B_2(u)B_1(u). $$
The derivative of $L$ is $16(1-k)(Z_3 Z_5+Z_4 Z_6)$, exactly the specialized six-spin table. To prove (H), every gate changes its target bit to its complement with a nonzero weight. The two monomial products have the same path weight at $u=0$, by cancellation with the inverse gates. Write $D(x,y)=1+16(1-k)u(-1)^{x+y}$. On input $x_1,\ldots,x_7$ the additional factors on the left are
$$ D(x_5,x_7)D(x_3,x_5)D(x_4,1-x_6). $$
On the right they are $D(x_3,x_5)D(1-x_4,x_6)D(x_5,x_7)$, identical term by term. Thus the all-length train applies over $\mathbb Q(b,c,u)$. The spectral coordinate is rational.

For any diagonal checked $L$ write $E_1(u)=L_3(u)L_1(u)$. Then $R_1(v,u)=E_1(v)E_1(u)^{-1}$ solves (R), since all factors are diagonal and the two sides contain identical translated factors. It is invertible generically and $R(u,u)=I$. The identity $R(x,y)R(y,z)=R(x,z)$ on each pair of auxiliary words makes the two products in the checked braid relation equal after commuting the diagonal factors and applying this identity on each pair separately. Swapping the outgoing auxiliary spaces gives ordinary Yang–Baxter. Thus $[t(u),t(v)]=[t(u),\mathbb U]=0$ for every even $N$ throughout this two-parameter complex face. The original rotation tensor of §4 is also diagonal as a matrix over $\mathbb Q(w)$ at $s=1$, so the same $R$ construction works directly for that boundary normalization. The closed formulas and the full symbolic local checks are in **flip_face.py** and **test_spectral.py**.

On this face $S^{-2}t(u)=\prod_{i=1}^N D_{i,i+2}(u)$ with periodic subscripts. A four-dimensional auxiliary space stores the preceding glued cell to construct this shift-divided transfer. The $n$-th logarithmic derivative is $(-1)^{n-1}(n-1)![16(1-k)]^n\sum_i (Z_i Z_{i+2})^n$. Consequently odd orders are proportional to the first charge, and even orders are scalar. At $k=1$ the normalized row is the identity. This describes the degeneration of the hierarchy on the monomial face.

## 5. The fixed elliptic curve

At $(a,b,c,d)=(1/7,1/2,1/8,3/11)$ the table **fixed_lax.json** gives the published six-spin matrix in the form $(P+Qy)/D$. **fixed_b.json** and **fixed_a.json** give exact intertwiners in the same field. Their normalizations are $B_{00}=(d/\Delta)^2$ and $A_{00}=(d/\Delta)^4$. One can instead use $B_2 B_1$ for $A$ with its induced spectral scalar. The displayed curve is
$$
\begin{aligned}
 G(u)={}&24863077991521-8107211732869788u+462984126112595472u^2\\
       &+78560208386732800728u^3+9525124583929567100196u^4 .
\end{aligned}
$$
In particular $G=W^2-2128701678157824u^2(2739u-29)^2$, with $W=4986289-812950446u+159671231430u^2$. The regular branch passes through $(0,4986289)$. Several individual denominators vanish there. Expanding the square root and cancelling the common order before division gives $L(0)=I$, $L'(0)=h$ and $B(0)=U_1^{-1}U_3^{-1}$. This fixes the bit order, output permutation, derivative scale, and choice of branch against the published fixed point.

Write a quartic in descending order as $A u^4+B u^3+C u^2+D u+E$. Set
$$
 I=12AE-3BD+C^2,\quad
 J=72ACE+9BCD-27AD^2-27B^2E-2C^3 .
$$
Its discriminant is $(4I^3-J^2)/27$. Here it is
$$
2^{44}3^8 7^{18}11^{18}29^{12}37^2\,
332329237\,39130016293\,1147473323^2 .
$$
The smooth double cover thus has four simple branch points, genus one, and
$$
j=\frac{256I^3}{\operatorname{disc}(G)}
=\frac{2670043056017637981710141620604688230603426002617593398599428593}
       {737690140547185707504940054813541424529159692323976910995456}.
$$
For a root $r$, write $h=u-r$, $D_r=G'(r)$ and $C_r=G''(r)/2$. Then
$$
 X=\frac{D_r}{4h}+\frac{C_r}{12},\qquad
 Y=\frac{D_r y}{4h^2},\qquad
 Y^2=4X^3-(I/12)X-J/432.
$$
Expanding $G(r+h)$ gives this identity directly. Taking $X=\wp(z;I/12,J/432)$, $Y=\wp'(z;I/12,J/432)$ and inverting the displayed substitutions gives the complex uniformization. No rational parameter exists for this smooth genus-one curve. This calculation concerns the published fixed-point tensor, whose coefficient functions include a nonzero $Q$.

For the local proof, clear common denominators separately for $L,A,B$. Multiply pairs representing $P+Qy$ by
$$ (p,q)(r,t)=(pr+Gqt,\;pt+qr). $$
In **local.py**, multiplication and the embedding of §4 return zero at all $128^2$ positions of (H) and at all $256^2$ positions of (A) for the normalized separate $A$ table. As an independent invertibility witness, at $(p,u,y)=(1009,7,373)$ the determinants of $L,B,A$ in $\mathbb F_p$ are respectively $302,784,355$. Every cleared denominator used at the witness is invertible. A nonzero residue of a defined determinant precludes the zero rational function.

## 6. Native formal conservation with four independent face variables

Set $L_0=I$, $L_1=h$, $2L_2=h^2+T$, and $6L_3=h^3+hT+2Th-2\widehat T$. Subscripts in this paragraph are Taylor indices. The same (H) admits an explicit third-order lift over $\mathbb Q(a,b,c,d)$. For $n=1,2,3$ define
$$ S_n=\sum_{j=1}^{n}\left[U_1(L_j)_2(B_{n-j})_1-(B_{n-j})_3(L_j)_1 U_5\right]. $$
The translation indices outside parentheses refer to sites. Let $p$ denote the normalized partial trace over the first two sites, and define
$$
 Y=p(U_3 S_n),\qquad T_0(K)=\big[U\,p(K)\,U^{-1}\big]\otimes I_4,\qquad
 B_n=U_1^{-1}(Y+T_0Y+T_0^2Y)U_3^{-1}.
$$
The last product is on five sites. The formula results from writing $B_n=U_1^{-1}K U_3^{-1}$ in the linearized equation, then tracing its first two sites. Sufficiency is checked independently by substitution back into the **untraced** equation
$$                  (B_n)_3 U_5-U_1(B_n)_1-S_n=0. $$
**half_step_jet(3)** checks this over the four-variable polynomial ring with scalar denominators for every matrix. All entries vanish at each of the three orders. The resulting $B_1,B_2,B_3$ have respectively 77, 80 and 80 nonzero entries. The train argument holds over the truncated ring modulo $u^4$, since $A_0$ is a unit. It proves conservation of each coefficient to third order.

Put $H=Q_6$ and $\Omega_n=n![u^n]\log(S^{-2}t)$. Expand the spatially ordered product after cutting at a gap between insertions. Farther than two cells apart, local factors commute. The quadratic Baker–Campbell–Hausdorff term gives $\Omega_2=Q_{10}$. The cubic term gives
$$ \Omega_3=-2Q_{14}-\tfrac12[H,Q_{10}]. $$
To see the latter equality, set $C_i=\sum_{j<i}[h_i,h_j]$, summing only the two overlapping earlier cells. The nested part of $Q_{14}$ is $-\sum_i[\frac12h_i+h_{i+1}+h_{i+2},C_i]$. The third derivative of $\log L_i$ is $-2\widehat T_i-\frac12[h_i,T_i]$. The mixed $T,h$ terms from distinct factors in $\Omega_3$ are $\frac32\sum_{i>j}([T_i,h_j]+[h_i,T_j])$. Subtracting their contributions to $-2Q_{14}$ leaves $-\frac12[H,\sum T_i]$, including the onsite term. For an ordered distinct triple $x,y,z$ of $h$ factors from later to earlier, the cubic log term is $[x,[y,z]]-[z,[x,y]]$. After subtracting the nested contribution $2[x,[y,z]]$, Jacobi gives $-\frac12([x,[y,z]]+[y,[x,z]]+[z,[x,y]])$. For a repeated factor the two-site terms contribute $-\frac12[x+y,[x,y]]$ to the same difference. Summing gives $-\frac12[H,\sum C_i]$. On a ring of at least seven glued cells, any triple of insertion sites has a cyclic gap of at least three, so one can cut outside the connected product across that gap. Equivalently, if $F_j=[u^j]S^{-2}t$, then
$$ Q_{14}=-3F_3+F_1F_2+2F_2F_1-F_1^3. $$
The fixed-point 14-spin sparse-column check compares these two independent constructions. Since $H,Q_{10},\Omega_3$ each commute with the period, this identifies the conserved source-normalized $Q_{14}$.

The four-parameter recursion establishes the first three orders. Extending the prescribed sequence of densities to arbitrary order requires additional identities.

### Native higher formal charges in all four deformation variables

Use the three-independent-variable chart $F_0=(1,b,c,p)$ and the diagonal-entry rescaling of §8 with $t=a$, $p=ad$. This map restores the original face $(a,b,c,d)$ together with its prescribed six-spin tangent. In the seven-spin half-step equation use the 328 support coordinates of $(L,B)$. Keep the 27 normalization coordinates affine in $u$ and let $J$ be the 301-row Jacobian at the origin restricted to the remaining coordinates. For $n\ge2$ let $v_n$ be zero on the normalization coordinates; on the other coordinates set
$$
 v_n=-J^{-1}\left(\sum_{i=1}^{n-1}\mathcal H(B_i,L_{n-i})\right)_{\rm selected},
$$
where $\mathcal H$ is left side minus right side in (H), including the physical gate. This is an explicit rational formula for each Taylor coefficient. Keep a common scalar denominator in $\mathbb Q[b,c,p]$ per order and let the 328-vector consist of its polynomial numerators. The inverse is computed once by sparse Gaussian elimination. At **every** order through 12, multiply the result back into **all 876** possible endpoint equations of (H), including the 575 positions outside the solve. All residual coefficients vanish as polynomials in three independent variables. The test also includes the unprojected orders zero and one. The degree-12 vector has 292 nonzero coordinates; its common-denominator degree is 72 and its largest numerator has degree 96. The diagonal-entry lift is homogeneous path by path, hence the identities hold in $\mathbb Q(a,b,c,d)[u]/(u^{13})$. This verifies all orders claimed here without applying a recurrence extrapolation beyond the checked interval.

In the same truncated ring the auxiliary train is invertible at the origin, so for every positive even length the coefficients of $S^{-2}t(u)$ and its formal logarithm commute with the Floquet period. In particular, writing $F_j=[u^j](S^{-2}t(u)-I)$, the explicitly conserved logarithmic operator at order $k\le12$ is
$$
 k!\sum_{r=1}^k\frac{(-1)^{r-1}}r
 \sum_{i_1+\cdots+i_r=k,\ i_j\ge1} F_{i_1}\cdots F_{i_r}.
$$
Blocking two cells puts the regular local product $L_3(u)L_1(u)$ on one nearest-neighbour bond with tangent $h_1+h_2$. The connected-cluster and endpoint argument of §8 applies up to the retained order: on a sufficiently large ring the maximal range is $4k+2$ spins for $a\ne0$. Thus the formal lift gives conserved logarithmic charges through range 50 throughout the generic four-parameter model. The original third-order source normalization and the higher normalized chart have the same $Q_6$ tangent. Different Taylor normalizations can change lower-range pieces of later charges. Sections 9–11 construct a nonperturbative row for the general face and prove mutual exchange for its full tower.

## 7. Rational deformations with elliptic solutions

The construction in **reconstruct.py** takes independent rational values of $(a,b,c,d)$. Its output is certified separately for each input. It succeeds, in particular, on each row in this table, where $b,c$ are column-stochastic probabilities in the last two rows.

| Face $(a,b,c,d)$ | Curve certificate | $j$ |
|---|---|---|
| $(2,3,4,7)$ | **complex_chart_2_3_4_7.json** | $11801895321571776/39618912025$ |
| $(1/7,1/2,1/8,3/11)$ | **fixed_alternative.json** | $509175757370258456937193397288006526206711454019377784000266889/129860604231250896920095112917641585707064607524327084960000$ |
| $(2/3,1/4,1/3,3/4)$ | **stochastic_b1_4_c1_3.json** | $7412967933682827464932/5205721634571969$ |
| $(4/5,1/2,1/5,1/2)$ | **stochastic_b1_2_c1_5.json** | $153445757217913591204/13203102721610025$ |

Each certificate gives the whole quartic $G$, its discriminant, the regular point, all $L,B$ entries, and the closed $A=B_2 B_1$ by §3. The verifier proves (H) in the quadratic field, checks the two regular matrices and the $Q_6$ tangent. Therefore each row establishes Floquet commutativity at continuous spectral parameter on every even ring. The period on the stochastic slice is column stochastic since each constituent face is column stochastic.

In the interior of the stochastic square the projective invariants fix both probabilities individually. Positivity fixes the fourth root of $a^4$, giving $\gamma=1-a$ and then $\beta=1-d$. As $\beta,\gamma\to0$, the face tends to $I$ and $\Delta=1-\beta-\gamma\to1$. The explicit $h$ and the brickwork period converge entrywise to their undeformed values. At $(\beta,\gamma)=(1,1)$ the face is $X$ and the determinant-minus-one construction applies. On the singular line $\beta+\gamma=1$ the polynomially rescaled $Q_6$ from §2 remains defined.

Here is the precise construction. At $(I,B_0)$ linearize (H) on the 248 and 80 supported entries. Freeze the 301 independent row and column indices in **elliptic_pivots.json**. Prescribe the tangent by §6 and zero higher coefficients in the 27 complementary coordinates. The square linear system uses the same inverse at every order, with source given by the known convolution of smaller orders. At the regular nondegenerate sample points the scalar $b_*(u)=B_{00}(u)$ satisfies
$$ p_0(u)+p_1(u)b_*(u)+p_2(u)b_*(u)^2=0,\qquad
        \deg(p_0,p_1,p_2)\le(3,2,1). $$
A simultaneous rational reconstruction expresses the other entries as $(P+Q b_*)/D$ by using a fixed linear combination to find $D$ and solving a shared Toeplitz system for each $Q$. Set $y=\lambda(2p_2 b_*+p_1)$ and $G=\lambda^2(p_1^2-4p_2p_0)$, choosing $\lambda$ to clear denominators and set $y(0)>0$. The final proof is independent of the ansatz, its degrees, and the selected Taylor equations. The verifier multiplies the resulting exact functions in the original, full equation (H). The constructor reports failures of this chart. The per-face reconstruction is verified on the tabulated fibres. Sections 9–11 give uniform four-parameter weights through an elliptic core and two local transports. The independently affine-normalized raw Taylor chart of §6 is certified through degree twelve.

There is a mathematical reason to specify a normalization when quoting a spectral curve. At the paper's very same face and the same $Q_6$ tangent the curve in this section has a different $j$ from the published solution of §5. Both curves are minimal function fields for the respective matrix entries. For the published matrix the two quadratic polynomials $L_{0,0}$ and $L_{0,2}$ have linearly independent coefficients of $u,u^2$, so their linear combination recovers $u$ up to scale and an additive constant. Then $L_{16,4}$ recovers $y$. In the alternative matrix $L_{63,63}=1+(243006/2233)u$ and $L_{0,0}$ has a nonzero $y$ coefficient. The two resulting elliptic function fields are nonisomorphic over $\mathbb C$ by their distinct $j$-invariants. In particular, regularity, the six-spin tangent and ALU alone allow inequivalent elliptic spectral geometries.

The generic quartic can also be recovered from a finite jet. Over $K=\mathbb Q(a,b,c,d)$, carry out the 301 selected Taylor equations through order seven by Cramer's rule. Write $b=\sum_{i=0}^7 b_i u^i$ for the resulting $B_{00}$, and $g_i=[u^i]b^2$, taking negative subscripts to give zero. Row $i=0,\ldots,7$ of the next linear system is
$$ (\delta_{i0},\delta_{i1},\delta_{i2},\delta_{i3},b_i,b_{i-1},b_{i-2},g_i)\,v=-g_{i-1}. $$
Set $p_0=\sum_{j=0}^3v_j u^j,\ p_1=\sum_{j=0}^2v_{4+j}u^j,\ p_2=v_7+u$. Then $G=(p_1^2-4p_0p_2)/(p_1^2-4p_0p_2)(0)$. Both matrix inverses exist generically since they exist at $(2,3,4,7)$. The same specialization has nonzero leading quartic coefficient and discriminant, so this candidate has genus one generically, with discriminant, $j$, and uniformization given by §5. **candidate_curve** evaluates it without reconstructing the higher weights. The independent coefficientwise verification in §9 identifies this quartic with the spectral curve of the general core.

### Elliptic weights on two continuous deformation lines

Let $q$ be an indeterminate. The first line has face $(1,1,-q,q)$; the second has column-stochastic face $(1-q,1/4,q,3/4)$. In **balanced_phase_elliptic.json.gz** and **stochastic_quarter.json.gz**, each triple $[i,j,n]$ in a factor denotes $nq^iu^j$. Each product record $[c,d,[(k,e),\ldots]]$ denotes $(c/d)\prod f_k^e$. With these polynomials $P_r$, a weight record $[i,j,r,s]$ means
$$
 L_{ij}=(P_r+yP_s)/P_D,\quad B_{ij}=(P_r+yP_s)/P_D
$$
in the respective tables, with the index $D$ specified in the file. The omitted coordinates are zero. Both tables have 248 six-spin entries and 80 five-spin entries. The two separate polynomials $G_N,G_D$ encode $y^2=G_N/G_D$, with $y(0)=1$. This gives finite closed expressions on each affine chart. Equation (A) uses $A=B_2 B_1$ as before.

For the phase line the largest deformation degree among the cleared local polynomials is 38 and the curve numerator and denominator have degrees at most six. In (H) each term uses one $B$, one $L$, at most one $G$ after radical reduction, and a physical face of degree one. The deformation degree after multiplying by $G_D$ is at most $2\cdot38+6+1=83$. On the stochastic line the corresponding bound is $2\cdot78+12+1=169$. At respectively 84 and 170 integer values of $q$, **phase_elliptic.py** verifies the identity over the complete spectral polynomial ring, retaining both radical coefficients. It also checks $L(0)=I$, $B(0)=U_1^{-1}U_3^{-1}$ and $L'(0)=h$. For the last equality the regular derivative of the radical is $G'(0)/2$. Multiplying by the common deformation denominator of the entries of $h$ gives a degree less than the corresponding bound. The inverse of the physical face in $B(0)$ has denominator $\Delta$ and numerator degree at most one. Two such inverses also fit the bounds. Hence these are identities over $\mathbb Q(q,u)[y]/(y^2-G)$, and the local train proves Floquet conservation at every even length.

On the phase line the discriminant is
$$
 \frac{2^{80}q^6(2q-1)^4(4q^2+1)^2}{(4q-1)^{10}},
 \qquad
 j=\frac{(256q^6-64q^5+80q^4-48q^3+24q^2-8q+1)^3}
 {q^6(2q-1)^4(4q-1)^2(4q^2+1)^2}.
$$
On the stochastic line the discriminant is
$$
 \frac{9\cdot2^{64}q^6(q-1)^2(4q-1)^4(4q+1)^4(16q^2-16q-3)^4}
 {(16q^2-12q-3)^{10}}.
$$
The exact stochastic $j$ and both binary-quartic invariants are in the certificate. Each smooth fibre has genus one, with the uniformization of §5. Singular fibres and zeros of chart denominators require a separate limit. In particular $q=3/4$ on the stochastic line has singular time evolution. For the phase line put $q=\det(F)/2$. A unitary $F$ with all entries of modulus $1/\sqrt 2$ has $ad=q$ and $bc=-q$. Choosing $t=a$ and $z^2=1/b$ in §8 transports the regular transfer and its Floquet conservation to every such face on the regular charts. The balanced unitary family has a freely varying determinant. Its complete two-spectral-argument RLL and Yang–Baxter proof is in §8.

### The two-deformation quartic, its branch points and its modular parameter

Use $(1,1,-x,p)$ on the generic two-deformation core, so $x=-bc$, $p=ad$, and $D=x+p=\det(F)$. In **complex_core_quartic.json**, $p$ is named `y`; we reserve $y$ here for the spectral square root. Sparse elimination of the 301-row Jacobian and the eight scalar equations above gives all five normalized $G_k$ in $\mathbb Q(x,p)$, with $G_0=1$. **core_curve.py** verifies the coefficients with both variables independent. Repeating the scalar elimination over the native three-variable field $\mathbb Q(b,c,p)$ reproduces each of those five coefficients after $x=-bc$. The scalar quadratic relation also vanishes through order twelve, five orders beyond the interpolation equations. Restoring $a$ uses the diagonal-entry rescaling. With $T=D^2+D-2p$ the factorization of the quartic discriminant is
$$
 \operatorname{disc}_u G =
 2^{72}\frac{p^2 x^6 (D-1)^4 T^4 ((D+1)^2-4p)^2}{(D^2-p)^{10}}.
$$
A rational Legendre parameter for its modular invariant is
$$
 \lambda=\frac{p(D-1)^2}{T^2},\qquad
 j=256\frac{(1-\lambda+\lambda^2)^3}{\lambda^2(1-\lambda)^2}.
$$
Indeed $T^2-p(D-1)^2=(D^2-p)((D+1)^2-4p)$; substitution in the quartic $I,J$ expressions verifies the formula. The smooth generic fibre has genus one. The $j$ formula determines the complex isomorphism class and allows a quadratic twist over the coefficient field.

More explicitly take $A^2=p$. The normalized quartic splits as $H_A(u)H_{-A}(u)$ with $H_A=1+b_Au+c_Au^2$. The certificate gives both coefficients, and
$$
 b_A=\frac{32(A^2-D)(AD-3A-D^2-D)}{D(A-D)},\qquad
 b_A^2-4c_A=\frac{4096 x((D+1)^2-4p)}{(A-D)^2}.
$$
These two shorter expressions also define $c_A$. The four branch points are obtained from the quadratic formula over the splitting field contained in $\mathbb Q(x,p)(\sqrt p,\sqrt{x((D+1)^2-4p)})$. For a column-stochastic face $(D+1)^2-4p=(b-c)^2$. All of this describes the quartic selected by the regular jet. Section 9 identifies this polynomial as the exact spectral curve of the two-deformation core.

**Physical fibres.** For a unitary face write $D=e^{i\varphi}$ and $r=|a|^2$. Unitarity gives $p=Dr$, $x=D(1-r)$. For $0<r<1$ one has $E=D(D-r)\ne0$, $T=D(D+1-2r)\ne0$, and
$$ (D+1)^2-4p=4D\bigl(\cos^2(\varphi/2)-r\bigr). $$
The denominator divisor $D^2p-D^2+Dp-p^2=D^2(rD-1+r-r^2)$ also stays nonzero there, since $(1-r+r^2)/r>1$. For $D=1$ the selected row uses the rational determinant-one conic. For $D\ne1$ the selected elliptic-core cover is smooth of genus one except at $r=\cos^2(\varphi/2)$, where both quadratic factors $H_{\pm A}$ are squares and the regular sheet is rational. The $r=0,1$ endpoint charts are rational. In particular a unitary face of determinant minus one and intermediate mixing admits both the smooth elliptic solution of §9 and the separately constructed rational solution of §8.

For the open stochastic square $0<b,c<1$, $D\ne0$, the chosen curve has genus one exactly when $b\ne c$. Indeed $T=-b(1-b)-c(1-c)<0$ and the splitting factor is $(b-c)^2$. The possible denominator divisor $D^2p-D^2+Dp-p^2$ has discriminant $D^2(D-1)(D+3)<0$ as a quadratic in real $p$. If $E=0$, the inverse chart of §11 has $D'=1/D$, $p'=1$, $E'=(1-p)/D^2\ne0$. Here $D<0$ and $(b-c)^2=(1-D)(1+3D)$ gives $D\ge-1/3$, hence $T'=(1-D)(1+2D)/D^2\ne0$. Its remaining branch factor is $(b-c)^2/D^2$. Thus the off-diagonal fibres on this exceptional coordinate locus are also elliptic. Along the stochastic diagonal the regular sheet of the squared quartic is rational. On the four edges the triangular or monomial charts are rational, and the singular line has the separate polynomial row of §11. Genus here refers to the specified Lax curve; the same physical time evolution can carry other spectral normalizations.

## 8. Exact RLL and Yang–Baxter tests

**Two free spectral arguments on the shortest rings for all rotations.** On rings with $N=2,4,6$, mutual transfer commutation follows for the entire determinant-one and determinant-minus-one hypersurfaces, and on each elliptic fibre of §§5 and 7. This proof uses (H) and the current grading. Form $Z=H_{\mathrm{half}}+7S+23J_{\mathrm{wall}}$, where $H_{\mathrm{half}}$ is the one-spin shift after the odd layer, $S$ is the two-spin translation, and $J_{\mathrm{wall}}=-\mathcal J/2$ counts alternating domain walls. Every spectral row commutes with all three terms. At the determinant-one witness $s=2$, the resultants of $\det(x-Z)$ and its derivative are respectively $1106,1763,2395$ modulo 2521. For determinant minus one the witness $(2,3,5,7)$ gives $148,987,1630$. The individual elliptic results, including the published face, are in **short_ring_cyclicity.json**. These nonzero residues imply a simple spectrum over the algebraic closure of the corresponding generic field. Every operator commuting with $Z$ is diagonal in its eigenbasis. Thus all the spectral rows commute pairwise, and clearing their denominators gives the claim on the regular charts. This is a three-variable commutation proof on those three lengths, distinct from the all-length local RLL results below.

Write $L_i(v)$ for the six-spin block starting at site $i$, and $R_i(v,u)$ for the eight-spin checked block. The ten-spin equation is
$$
 R_3(v,u)L_1(v)L_5(u)=L_1(u)L_5(v)R_1(v,u).                     \tag{R}
$$
On the axes define $E(w)=L_3(w)L_1(w)$ acting on eight sites. With the regular normalization,
$$ R(w,0)=E(w),\quad R(0,w)=E(w)^{-1},\quad R(w,w)=I. $$
For the first equation both sides of (R) reduce to $L_5(w)L_3(w)L_1(w)$. Reversing the interchange gives the second. These are invertible generically by $L(0)=I$.

For the published elliptic weights take $u=1/6,v=2/5$ on the positive branches. Put $C=278095397989022068849$, $D=155588688827444172433081$. Then $y_u=\sqrt C/6$ and $y_v=\sqrt D/25$. The 3422 nonzero entries of **fixed_r_pair.json** are explicit in the basis $1,\sqrt C,\sqrt D,\sqrt{CD}$. Clear rational denominators and expand (R) using integer coefficients in this basis. **fixed_pair.py** verifies all $1024^2$ entries. The specialization $\sqrt C\mapsto4482,\sqrt D\mapsto922\pmod{30011}$ yields determinant 9484. This proves invertibility for that spectral pair and hence commutativity on every even ring at the pair.

Each of the five elliptic curves in §§5 and 7 also has a certified rational **triple**, given in **elliptic_triples.json**. Intersect the curve with the quadratic osculating its regular point to obtain $P$, take its hyperelliptic conjugate $P'$, and repeat the osculation at $P$ to obtain the third point $Q$. They have distinct curve coordinates. For example the first stochastic face gives $P=(705/1366,844354688625/466489)$. All 15 pairwise intertwiners were solved over $\mathbb Q$ on the stated Cramer chart, checked on all $1024^2$ local entries, and found invertible modulo $1000003$. There are also invertible exact pairs at $(w_u,w_v)=(1/96,1/160)$ for the faces $(2,3,13/3,7)$ and $(2,3,5,7)$, with determinant residues $528615$ and $844790$ in the normalization of **solve_rational**. The train proof applies at each pair for all even lengths.

A second construction gives a full **spectral line** of exact intertwiners on the rotation family at $s=1/2$. Hold $w_v=1/160$ fixed. **rotation_r_line.json.gz** gives $R(w_v,w_u)$ as 3422 integer polynomials of degree at most 48 in the freely varying $w_u$, with a common scalar removed. At $w_u=w_v$ the value is a nonzero scalar identity, proving generic invertibility. To check (R), clear the common denominator of $L(w_u)$. Its numerators have degree at most 30. The residual has degree at most 78. **verify_line** evaluates it in exact integer arithmetic at 79 distinct integers $0,\ldots,78$. Every matrix entry vanishes at every point. The univariate root bound proves (R) identically and the transfer-trace proof gives $[t(w_v),t(w_u)]=0$ on all even rings along this line. The integer tests here constitute a coefficient identity proof because of the independent degree bound.

For rational spectral pairs **r_matrix.py** also solves a triangular sequence of exact linear systems. The 1007 pivot blocks in **r_pivots.json** fix 3421 coordinates relative to $R_{49,35}=1$. Cramer's rule represents each coordinate by a rational expression in the entries of $L(u),L(v)$. The routine verifies the entire original equation after solving. It succeeds at $(w_u,w_v)=(1/96,1/160)$ for $s=1/2,1/3,2/3$, with a nonzero determinant modulo 10007 in each case. A checked R is converted to an ordinary R by swapping its two output auxiliary spaces. At $s=1/2$, $(x,y,z)=(1/96,1/160,1/256)$, exact integer row products give
$$ R_{12}(x,y)R_{13}(x,z)R_{23}(y,z)
   =R_{23}(y,z)R_{13}(x,z)R_{12}(x,y) $$
at all $4096^2$ entries. The following interpolation certificates promote precise subsets of these checks to function-field identities.

### Two freely varying spectral parameters at $s=1/2$

Let $C(x,y)$ denote the normalized sparse coordinate vector given by the 1007 Cramer blocks at $w_u=x,\ w_v=y$. In **rotation_r_surface.json** each scalar polynomial is recorded by ascending pairs [numerator, denominator]. Let $X=\{1,\ldots,49\}$, $Y=\{301,\ldots,343\}$ and $\ell^S_i$ denote the Lagrange cardinal polynomial on the indicated node set. Let $d_y$ be the recorded line polynomial for $y\in Y$ and let $e$ be the recorded column polynomial. The closed two-variable answer is
$$
 R(z,w)=\sum_{x\in X,\ y\in Y}
     \ell^X_x(w)\ell^Y_y(z)\,
     \frac{e(y)d_y(x)}{d_y(1)}C(x,y).
$$
The Cramer matrices in this definition have **constant rational** entries. Its evaluation uses finite rational arithmetic. The compact certificate avoids an expanded list of millions of coefficients. This polynomial has bidegree at most $(48,42)$ in $(w,z)$ by construction. The numerators of the local $L$ have independent degree bound 30 in their argument after clearing its denominators. Thus **every** entry of (R) has bidegree at most $(78,72)$. At the $79\times73$ grid $\{1,\ldots,79\}\times\{301,\ldots,373\}$ the complete residual vanishes at all 5767 nodes, each testing the full $1024\times1024$ equation. In detail, **verify_surface** evaluates the displayed interpolation using integer Lagrange extrapolation in one coordinate at a time and contracts each resulting matrix with independently constructed exact local weights. The root bound, first in one variable and then the other, proves (R) over $\mathbb Q(w,z)$. At $(w,z)=(1,301)$ the determinant of this normalization is $817998\bmod 1000003$. Hence §3 proves $[t(w),t(z)]=0$ for every even length at $s=1/2$, as a two-variable identity.

### Three exact intertwiners for every rotation angle

Fix any ordered pair $(w_u,w_v)$ of the three points $(1/96,1/160,1/256)$ in the listed order. The corresponding **rotation_r_s_*.json** gives the scalar polynomial $d$. With $S=\{2,\dots,190\}$, the closed matrix is
$$ R_s(w_v,w_u)=\sum_{i\in S}\ell^S_i(s)\,d(i)C_i(w_u,w_v), $$
where $C_i$ is the Cramer solution with the rotation set to $s=i$. Thus its degree in $s$ is at most 188. Each of the two specialized local Lax numerators has degree 62 in $s$. **r_deformation.verify** checks all $1024^2$ entries at 313 consecutive integer values of $s$, against the residual degree bound $188+62+62=312$. The three matrices have determinants respectively $529432$, $57199$, $355492$ modulo $1000003$ at $s=2$. Each therefore has generic full rank. For every angle where the transfers are defined, the three rows commute pairwise on every even ring by the train identity and continuation.

### The two independent spectral arguments on the whole rotation family

We now give a function-field proof of (R) over $\mathbb Q(s,w,z)$. The same argument gives (R) on the product of each one of the five elliptic curves with itself. It uses the six-spin density only once, in a first-order auxiliary equation.

**The infinitesimal equation.** Use $L=L(w)$, $E_1=L_3L_1$ and $D=L_5L_3L_1$. Introduce an independent square-zero variable $\epsilon$. Substituting $L(\epsilon)=I+\epsilon h$, $R(w,\epsilon)=E+\epsilon X$ into (R) gives the eight-spin linear problem on ten spins
$$ X_3L_1-L_5X_1=h_1D-Dh_5. \tag{S} $$
The constant term agrees identically. At $w=0$, $E=I$, so the resulting intertwiner is a unit over the generic dual-number field. The all-length train in §3 implies $[t(w),Q_6]=0$ on each unwrapped ring. For this step no two-spectral-parameter RLL relation is assumed.

**Exact arithmetic for (S).** First rescale $L$ to have $L_{63,63}=1$. Use the 3422 coordinates from **r_pivots.json**, normalized by $X_{51,51}=0$. The 3002 square subsystems of size at most three in **rotation_tangent_r.json** give a Cramer vector $C(s,w)$ for this inhomogeneous system at the specified interpolation nodes. All remaining coordinates are zero. On $s_i=2,\ldots,100$ and $w_j=301,\ldots,343$ let $e$ be the recorded deformation normalization and $d_i$ the spectral normalization for line $s_i$. Define the pair $(P,\lambda)$ as the rectangular Lagrange polynomial with values
$$ (P,\lambda)(s_i,w_j)=\frac{e(s_i)d_i(w_j)}{d_i(301)}\,(C(s_i,w_j),1). $$
Thus both components have bidegree at most $(98,42)$ and $\lambda(2,301)\ne0$. With the original normalization $X=L_{63,63}^2 P/\lambda$. To check (S), let $l$ be the table of common polynomial numerators of $L$ and $h=H/d_h$. On multiplying out, the exact polynomial identity is
$$ d_h l_{63,63}^2(P_3 l_1-l_5 P_1)=\lambda(H_1 l_5l_3l_1-l_5l_3l_1 H_5). $$
The local table has bidegree at most $(66,30)$ and the numerators and common denominator of $h$ have degree at most eight in $s$. This gives the independent residual bound $(304,132)$. The full ten-spin residual vanishes on the $305\times133$ grid $s=2,\ldots,306$, $w=301,\ldots,433$. These 40565 evaluations prove the polynomial identity by the rectangular root bound. **tangent_r.py** generates the grid from the scalar normalizations. Its integer checker contracts every potentially nonzero coordinate, using the sparse tensor support to identify identically zero coordinates.

For an elliptic fibre use $u$ of weight one and $y$ of weight two. The same Cramer chart is evaluated in $\mathbb Q[y]/(y^2-G(u))$, independently at each integer $u$. Interpolate both rational coefficients of every coordinate of the normalized pair after multiplication by the recorded $d(u)$. The base nodes are $1,\ldots,109$ on the published curve and $1,\ldots,45$ on the four other curves. The coefficient degrees are at most 108 and 44 respectively. Thus the entire quadratic entry has weighted degree at most 110 or 46. The cleared local tensors have weighted degrees 86 and 29. Reduction by the quartic respects this weighting. The homogeneous residual has weighted degree at most 368 or 133. **elliptic_tangent.py** verifies its two coefficients at all 369 or 134 integer nodes respectively. Both coefficients therefore vanish identically. The scalar normalizations are nonzero at the first base nodes. All formula and cycle witnesses for these fibres are in **elliptic_tangent_r.json**.

**A single periodic ring forces local RLL.** On the ring of 18 spins let $Z=Q_6+7H_{\rm half}$. Every spectral row commutes with $Z$, two-spin translation $S$, and the wall current $J$. Decompose by $J$ and the nine Fourier eigenvalues of $S$. Over the parameter function field every one of the resulting 81 sectors has a cyclic $Z$. Here are the details of the nonvanishing certificate.

For each rotation orbit of a binary word, use the Fourier vector $\sum_{j=0}^8\zeta^{-kj} S^j|x\rangle$ if its orbit length $l$ satisfies $9\mid kl$. Contributions from $S^r|y\rangle$ to the block column for $|x\rangle$ thus have coefficient $\zeta^{kr}$. Specialize the rotation to $s=2$ and reduce modulo the prime $p=1000081$, sending $\zeta$ to the specified primitive ninth root. For each block of dimension $m$ use the explicitly seeded integer vectors $v,w$ of **cyclic18.py**. Compute the $2m-1$ moments $b_i=w^T Z^i v$. The Hankel matrix $(b_{i+j})_{0\le i,j<m}$ is nonsingular in every sector. This tests all 262144 dimensions, with largest block 10816. The same prime and all sectors are checked separately at the published face, the complex example and both stochastic examples. The two elliptic normalizations at the published face share the same period and $Q_6$.

For clarity, write $C(x)=\sum_{i=0}^{2m-2}b_i x^{2m-2-i}$. A vector in the Hankel kernel is a polynomial $q$ of degree less than $m$ with $\deg(qC\bmod x^{2m-1})<m-1$. The Euclidean algorithm for $(x^{2m-1},C)$ first passes below degree $m$ at a remainder of degree exactly $m-1$. Its recorded leading coefficient is nonzero. Indeed in the remainder sequence the coefficient of $C$ has degree $2m-1$ minus the preceding remainder degree, by the Euclidean recurrence. Let $(r,t)$ denote a hypothetical kernel pair and $(r_i,t_i)$ this first lower remainder and its coefficient of $C$. The determinant $r_i t-t_i r$ is divisible by $x^{2m-1}$ and has smaller degree, so it vanishes. Consecutive extended-remainder pairs are a polynomial basis of the module generated by $(x^{2m-1},0),(C,1)$, since their Euclidean row transformations are unimodular. Thus $(r,t)$ is a polynomial multiple of $(r_i,t_i)$. A nonzero multiple would have remainder degree at least $m-1$, a contradiction. The minor factors as observability times reachability, so $v,Zv,\ldots,Z^{m-1}v$ span the sector. Reduction certifies a nonzero characteristic-zero minor. The exact sector dimensions, seeds, and remainder coefficients are in **period18.json**. One cyclic vector implies that every operator commuting with $Z$ is a polynomial in $Z$, since its value on the cyclic vector determines it. Therefore all spectral rows commute at this length, as a function-field identity in their independent arguments.

Regard the two orders of the fused rows as translation-invariant matrix product states, with the physical letter specifying a physical output and input and virtual dimension 256. At the joint regular point each stack is a four-cell shift register. The four-letter matrices therefore form the full matrix-unit basis there, and their coefficient determinant stays nonzero generically. The preceding 18-spin result is equality of the two periodic states on nine glued cells. The fundamental theorem for normal matrix product states applies since $9=2\cdot4+1$. It supplies a single invertible auxiliary change of basis and a scalar $\xi$ with $\xi^9=1$. At one glued cell the two rows already commute by the short-ring argument. The traces of their vacuum letters agree and are nonzero at regularity, so $\xi=1$. This proves existence of an exact local interchange. One may apply the theorem on the dense open set of complex points and descend the identity using the rational formula below. [Molnár, Garre-Rubio, Pérez-García, Schuch and Cirac, Corollary 7](https://pure.mpg.de/rest/items/item_3010516_1/component/file_3011987/content)

**Closed form.** Write $M_{u,v}^{o,i}=\sum_k {\cal L}^{o,k}(u)\otimes{\cal L}^{k,i}(v)$ for the ordered fused letters and $\Omega=e_3\otimes e_3$ (index 51). Construct $W(u,v)$ by applying four letters to $\Omega$, fixing their four outgoing physical cells to $(0,3,0,3)$ and taking all four incoming cells as the 256 columns. This is a finite contraction of the tabulated weights. At the joint regular point $W=I$. The four-letter word with output/input pairs $(2,0),(1,3),(2,0),(1,3)$ has image exactly $\mathbb C\Omega$ generically in either order. Following the allowed tensor transitions from all 256 possible starting states leaves just the outgoing auxiliary pair $(3,3)$, as **forced_vacuum** verifies. Regularity supplies a nonzero entry of this word. Every local interchange must consequently preserve that line. Moving it through the four boundary letters now identifies its checked, vacuum-normalized form uniquely:
$$ \boxed{\displaystyle\check R(v,u)=W(u,v)\,W(v,u)^{-1}.} $$
Both determinants equal one at the joint regular point. All entries are given by 256-dimensional determinants in the indicated curve function fields. The generic interchange just proved satisfies (R); identifying it with this formula proves the complete symbolic local identity. Clearing denominators extends all transfer equalities to every regular specialization, also where this auxiliary chart has a pole. This argument supplies both independent spectral variables on the rotation family and on each of the five elliptic curves. **boundary.py** implements the contractions. The independent direct 5767-node plane proof and the three-point checks above use different representations of the same interchange.

### Yang–Baxter from local uniqueness

For a fused stack of two or three unchecked $L$ rows, fix the incoming and outgoing physical word of length respectively four or six glued cells. At $w=0$ a single unchecked regular tensor emits the oldest of two stored cell values and appends the incoming physical value. Stacking $k$ such rows acts as a shift register of $2k$ cells. After $2k$ steps each pair of physical words therefore selects exactly one auxiliary matrix unit. The resulting words span the full matrix algebra. Spanning persists generically because one maximal coefficient determinant is already nonzero at this specialization. For the three **fixed** spectral values with $s$ varying, specialize to $s=1$, where each of the three checked $L$ tensors has 64 nonzero diagonal entries and no other entries. The same word selects the same matrix unit times a nonzero scalar. This proves spanning for this second function field too.

**An independent two-length criterion.** In the two-row case, commuting transfers at precisely $N=16,18$, as matrices over the parameter function field, would suffice to prove local RLL. Indeed let $M_a,N_a$ be the two ordered fused tensors with a physical input-output symbol $a$. Their length-four words $M_P,N_P$ are each bases of the $256\times256$ matrix algebra by the shift-register argument. Define the linear isomorphism $\phi(M_P)=N_P$. Commutation at eight cells gives equality of the trace pairing on the two bases. At nine cells it gives $\operatorname{tr}(M_Q M_a M_P)=\operatorname{tr}(N_Q N_a N_P)$. Nondegeneracy of the trace pairing now gives $\phi(M_a X)=N_a\phi(X)$ for every $X$. Applying this four times and using the basis shows $\phi(YX)=\phi(Y)\phi(X)$ for all $X,Y$, and surjectivity gives $\phi(I)=I$. With matrix units $E_{ij}$, form $r$ with column $i$ equal to $\phi(E_{i1})e_1$. It specializes to the identity at the regular point and satisfies $rX=\phi(X)r$, first for matrix units and then by linearity. Taking $X=I$ in the left-action identity gives $\phi(M_a)=N_a$. This yields RLL. Conversely RLL gives both finite commutations by the train identity. The preceding single-length proof also gives the periodic identities at both of these lengths.

The two ordered products of the three ordinary $R$ operators in Yang–Baxter both intertwine the same fused three-row local products by three applications of ordinary RLL. For invertible products their quotient commutes with all the physical words, and hence with all auxiliary matrix units. Such an operator is scalar. Taking determinants shows the scalar has $4096$-th power one, since reversing the three factors preserves the product of their determinants. Over the rational function fields used here it is constant.

For each rational elliptic triple one can check Yang–Baxter with a single cyclic vector. On each pair, the checked and ordinary exchanges both take $e_3\otimes e_3$ to a nonzero multiple of itself. The two triple products therefore agree on $\omega=e_3^{\otimes3}$. Their quotient commutes with the fused physical words by the three RLL relations. Fix the six outgoing physical cells to $(0,3,0,3,0,3)$, apply the fused words to $\omega$, and let all six incoming cells vary. The resulting 4096 columns span the entire auxiliary space. In order of the published curve, its alternative, the $(2,3,4,7)$ example, and the stochastic examples with $b=1/4$ and $b=1/2$, their determinant residues are $37066,593510,799506,924038,80568$ modulo $1000003$. Hence the quotient is the identity. **cyclic_words.py** verifies these nonvanishing witnesses. Independent direct integer multiplications also verified every one of the $4096^2$ Yang–Baxter positions at all five triples.

For two freely varying spectral arguments a scalar normalization of $R$ removes any common vanishing or pole along the diagonal. At a generic equal pair the checked solution is scalar identity because identity solves (R), and the two-row spanning argument holds on that diagonal by specializing both arguments to zero. Setting the first two arguments equal in Yang–Baxter now gives equality by permuting two identical auxiliary representations, so the scalar is one. This proves the **complete three-spectral-parameter Yang–Baxter identity at $s=1/2$**. For the fixed triple with variable $s$, there is also the direct exact $4096^2$ check at $s=1/2$. Each interpolated pair can be normalized there by removing any scalar zero or pole. The Cramer pivot system has full normalized rank at that point and the nonzero solution is invertible, so the specialized matrices agree with the directly checked ones up to scalars. The inverse intertwiner supplies the reversed order of a certified pair. The scalar in Yang–Baxter is again one, proving the identity for the **entire rotation family at that triple**. These arguments are identities on rational function fields and use no estimate of a spectral gap.


**Yang–Baxter on the full certified families.** The ordinary interchange swaps the output auxiliary spaces of the checked one. Both sides of the three-row Yang–Baxter equation intertwine the same words by three applications of RLL. Six physical cells span every three-row auxiliary matrix unit at the common regular point, so the ratio of the two products is scalar generically. Both ordinary pair interchanges fix $e_3\otimes e_3$ in the boundary normalization. Both products therefore fix $e_3^{\otimes3}$, and the scalar is one. This proves Yang–Baxter for three independent curve arguments and, on the rotation chart, independent $s$.

**Unbounded local charges.** In the double-glued description each site is a supercell of 16 states. On the spectral axis $R(w,0)$ is a scalar multiple of $L_3(w)L_1(w)$ by (R) and local uniqueness. Normalize the scalar to give equality. Unchecking the product buffers two physical cells in one supercell, so its ordinary nearest-neighbor row is the original transfer with physical cells blocked in pairs. An overall scalar in the auxiliary normalization adds only a multiple of the identity to a logarithmic coefficient. Its nearest-neighbor tangent is $\eta=h_{123}+h_{234}$ in single-cell notation.

The $k$-th logarithmic derivative has maximum supercell range $k+1$. On an interval with a gap outside it, regularity makes the local expansion the ordered product of checked factors. To attain range $k+1$ at order $k$, all $k$ consecutive bonds must occur once. The Baker–Campbell–Hausdorff formula makes the connected part a Lie polynomial in these $k$ nearest-neighbor tangents. Factors on nonadjacent bonds commute. Every surviving multilinear bracket splits its path into two adjacent intervals, so induction and Jacobi reduce it up to sign to $[\eta_1,[\eta_2,\ldots,[\eta_{k-1},\eta_k]\ldots]]$. The ascending word in this commutator has coefficient one. In the ordered product its coefficient in the logarithm, for descending spatial order, is $(-1)^{k-1}/k$, since the ascending word requires $k$ single insertions in the logarithm series. For ascending order it is $\sum_{j=1}^k(-1)^{j-1}\binom{k-1}{j-1}/j=1/k$. Multiplication by $k!$ yields absolute coefficient $(k-1)!$.

Let $H_{xy}=\langle x|\eta|y\rangle$ on the second supercell, $K=H_{1,6}$. Extending the bracket one bond to the right with the intervening output/input pair $(9,6)$ replaces a matrix $K$ by
$$ \mathcal D(K)=\sum_j(K_{9j}H_{j6}-H_{9j}K_{j6}). $$
The four-parameter density table gives $K_{8,0}=-64a^4$ and $\mathcal D(K)=(-64a^4)K$ entry by entry. Thus the transition with first pair $(1,6)$, $k-1$ interior pairs $(9,6)$ and last pair $(8,0)$ in the length-$k$ bond bracket has value $(-64a^4)^k$. Both ends change, so shorter densities and different translations contribute zero on a sufficiently long ring. The resulting logarithmic charges are linearly independent in the thermodynamic local algebra whenever $a\ne0$, in particular at every $0<s<1$. The reflected density satisfies the same contraction identity with eigenvalue $-64d^4/D^3$, as checked with **highest_range_witness** on the reversed six-spin matrix. Reversing a maximum-range path bracket changes at most its sign: successively commute nonadjacent bond factors and use Jacobi. Thus all nonmonomial invertible faces have infinitely many linearly independent connected charges. **charge_range.json** records both endpoint contractions.

For the boost, use the ordinary double-glued $R$ and let $L_{aj}(v,\theta)=R_{aj}(v,\theta)$, $\eta_{12}(\theta)=\partial_1\check R_{12}(x,\theta)|_{x=\theta}$. The boundary normalization gives $\check R(\theta,\theta)=I$. Differentiate Yang–Baxter with the two quantum parameters equal. Swapping the two quantum outputs before differentiating gives the local identity
$$
 [\eta_{12},L_{a2}L_{a1}]
 = (\partial_\theta L_{a2})L_{a1}-L_{a2}(\partial_\theta L_{a1}).
$$
In a monodromy multiply the bond equation at $j,j+1$ by $j$ and sum. The insertion at an interior site $k$ appears with weights $k-1$ and $-k$, giving $-\partial_\theta L_{ak}$. This is a local-density identity on the infinite chain. At any fixed order a density fits in a finite interval with the seam outside it; its translation sum gives the periodic charge. Thus $\partial_\theta+[\sum_j j\eta_{j,j+1},\,\cdot\,]$ annihilates the transfer at fixed $v$, modulo the boundary term in the infinite-chain boost. Expanding its logarithm in $v-\theta$ gives $\Theta_{m+1}=\partial_\theta\Theta_m+[\sum_j j\eta_{j,j+1},\Theta_m]$ with factorial normalization. Scalar choices for $R$ change the identity contribution. At $\theta=0$ the resulting charges belong to the transfer hierarchy above, so (A) proves their Floquet conservation. This establishes the boost tower for the continuation defined by the certified $R$. Section 11 gives the four-parameter extension and tests the unrestricted pointwise interpretation of the conditional statement. [Paletta–Prosen, §3.3.1](https://arxiv.org/abs/2603.25424v3)

There is a direct relation between the remaining unitary and complex cases. A polynomial in the four complex matrix entries vanishing on $U(2)$ vanishes identically. Indeed, for a real basis $H_1,\ldots,H_4$ of Hermitian matrices the map $z\mapsto\exp(i\sum_j z_jH_j)$ has invertible complex derivative at zero. Restriction to the real $z$ gives unitaries, and iterative one-variable analytic continuation gives vanishing on the full complex neighborhood. Consequently an identity for a single rational formula in the four entries on all of $U(2)$ would extend to the generic complex face upon clearing denominators. The determinant-one or fixed-determinant formulas above use strictly fewer independent deformation coordinates.

### A continuous lift of local intertwiners and the entire special unitary group

The following covariance changes a genuine similarity modulus. Starting from any of the certified rotation or elliptic solutions, replace the face by $(ta,b,c,d/t)$, $t\ne0$. The resulting native six-spin row still has the prescribed density and satisfies both intertwining identities. Define the open-interval integer
$$
 V_n(x)=\sum_{j=1}^n(-1)^j\bigl(-x_j+2j x_jx_{j+1}\bigr),\qquad x_{n+1}=0 .
$$
Multiply each checked $L_{ij}$ by $t^{V_6(i)-V_6(j)}$ and each coefficient $X_{ij}$ of (S) by $t^{V_8(i)-V_8(j)}$. For $B$ use the 80 integer degrees in **deformation_lift.json**. The spectral curve and uniformizer are those of the starting row.

Here is a direct check uniform in $t$ and the initial weights. Assign the two diagonal exceptional gate entries weights $+1,-1$ and all other entries weight zero. At each of the 876 possible input-output positions of (H), every path on both sides has exactly the same total exponent. Thus (H) is multiplied entrywise by a monomial. At the regular point the inverse gate has the opposite two degrees. The 52 supported positions of $U_1^{-1}U_3^{-1}$ have precisely the tabulated $B$ degrees. The lifted $B(0)$ therefore has the required new regular value. On all 248 support positions of $L$ embedded at starts $1,3,5$, and all 3422 allowed $X$ positions embedded at starts $1,3$, the exponent is $V_{10}(i)-V_{10}(j)$ on the full ten-spin space. Consequently (S) is conjugated on that space. The four-variable density itself obeys $(a\partial_a-d\partial_d)h_{ij}=(V_6(i)-V_6(j))h_{ij}$ exactly. Its rational denominator is invariant under the change, so its Laurent weight gives the prescribed tangent after lifting. **check_lift** verifies the paths, embeddings and all rational density identities. The sector witnesses still specialize at $t=1$. Hence the argument of §8, with the independent variable $t$ adjoined, proves full RLL, the boundary formula and Yang–Baxter. The same table of degrees also follows directly from the homogeneous numerators and denominators of every native weight on both $\Delta=\pm1$ hypersurfaces.

For the second, independent change use the diagonal circuit $D_z$ of §1. Its conjugation gives the explicitly commuting periodic rows
$$
 T_{t,z}(s,w)=D_z\,T_{t,1}(s,w)\,D_z^{-1},\qquad
 F_{t,z}=\begin{pmatrix}ta&b/z^2\\cz^2&d/t\end{pmatrix}.
$$
Here $T_{t,1}$ is the native six-spin row just constructed and $F$ can be any starting certified face. Conjugating a row by a finite-range diagonal circuit preserves locality of every charge and all mutual commutators. The tangent for $z\ne1$ is the conjugate of the lifted charge. The analytic continuation of the separately tabulated determinant hypersurface row can have a different tangent under this second change.

In particular every $F\in SU(2)$ has such a hierarchy. For $a'c'\ne0$ set $A=|a'|$, $C=|c'|$, $s=C/(1+A)$, $t=a'/A$, $z^2=c'/C$. Then $(A,-C,C,A)$ is the starting real rotation and $F_{t,z}=F$. At $c'=0$ take $s=0$, $t=a'$, $z=1$. At $a'=0$ take $s=1$, $t=1$, $z^2=c'$. The same construction covers a dense chart of complex determinant one by taking $A^2=a'd'$, $C^2=-b'c'$ with $A^2+C^2=1$. For the diagonal determinant-one face, the original native weights equal the lifted weights: at the identity this is entrywise equality in $\mathbb Q(w)$, and the entries on the diagonal orbit are homogeneous. Thus the dressed transfers for every complex invertible diagonal face in §1 also commute for independent spectral arguments. For the elliptic examples both transformations apply at fixed $ad,bc$; among the column-stochastic faces this includes interchange of $b,c$ and $a,d$.

A second rational core covers determinant minus one. Set $F(x)=(2,3,x,(3x-1)/2)$. **det_minus_core.json** is verified coefficient by coefficient by substituting this map into the full determinant-minus-one local tables. In equation (S), interpolate the same normalized 3422 coordinates together with their scalar; use degrees $(34,33)$ in $(x,w)$, with initial nodes $x=5,\dots,39$, $w=301,\dots,334$. **det_minus_tangent_r.json** gives the line normalizations. The cleared $L$ has bidegree $(21,21)$ and the slope has degree at most four in $x$. The residual bound is $(101,96)$. Its two-dimensional integer grid has $102\cdot97=9894$ nodes and every local residual vanishes. At $x=5$, the face $(2,3,5,7)$ gives a nonzero Hankel witness in all 81 current and momentum sectors at spin length 18 with the same prime and Fourier basis above. Thus the finite-length normal tensor argument gives a generically invertible native $R$ on the whole core and Yang–Baxter for three independent spectral parameters.

On its generic complex determinant-minus-one orbit a desired face $(a',b',c',d')$ is obtained with $x=b'c'/3$, $t=a'/2$, $z^2=3/b'$. In particular these formulas cover all nondiagonal, nonmonomial unitary faces of determinant minus one. Diagonal and monomial endpoints were treated separately. Taking the two determinant cores together gives an explicitly commuting transfer family for every unitary face with determinant $+1$ or $-1$, including real reflections. The generic cases with the second dressing use the conjugated six-spin charge. The original native determinant tables with the prescribed tangent satisfy ALU throughout both hypersurfaces; full native RLL is established on the two cores and their diagonal-entry lifts.

For the balanced phase line the same finite-length argument proves the full elliptic exchange with $q$ independent. Use **phase_tangent_r.json.gz** and (S). Normalize the 3422 coordinates by the last diagonal entry of $L$, solve the displayed block pivot equations at the $59\times46$ base rectangle, and interpolate both rational coefficients and their common scalar. The chart uses $q=5,\ldots,63$ and $u=301,\ldots,346$. The polynomial degrees of this construction are at most $(58,45)$. The local weights after clearing have degrees $(38,32)$, and the cleared slope has deformation degree three. A residual uses at most four factors containing $y$, hence reduction introduces at most $G^2$. Clearing $G_D^2$ adds at most $(12,8)$ in the two variables. The result has bidegree bounded by $(58+3\cdot38+3+12,45+3\cdot32+8)=(187,149)$. Over **all $188\cdot150=28200$ nodes**, both coefficients of every ten-spin residual vanish. At a node $G=n/d$ in lowest terms the integer coefficient checker uses $Y=dy$ and $Y^2=dn$; this works also when the quadratic algebra splits. The homogeneous scalar is nonzero at the base origin. At $q=5$ the 18-spin current and momentum blocks have 81 separate cyclic witnesses. The length-$2,4,6$ simple-spectrum resultants at the same face are $2291,2159,2045$ modulo 2521. The four-letter boundary determinant and the three-row unit argument then give the exact RLL and Yang–Baxter identities on this continuous elliptic family. The two deformation transports carry the conserved hierarchy to the balanced-amplitude unitary faces described in §7.

There are consequently two deformation coordinates for transporting a hierarchy on the generic complex chart: $p=ad$ and $k=bc$. The three projective Floquet similarity moduli of §1 are distinct invariants. The transport in $t$ changes those moduli. A two-parameter core can be taken to be $(A,-C,C,A)$ with $A^2=p$, $C^2=-k$ and arbitrary $A,C$. Alternatively choose the roots $b_0,c_0$ of $x^2-(1+k-p)x+k=0$ and set $a_0=1-c_0$, $d_0=1-b_0$. This complexified column-stochastic core has $a_0d_0=p$, $b_0c_0=k$. Sections 9–11 construct the requisite two-dimensional core and give a local, tangent-preserving transport.

## 9. The elliptic core over two independent deformation variables

Let $x=-bc$, $p=ad$, $D=x+p$ and $E=D^2-p$. Start with $F_0=(1,1,-x,p)$. For polynomial arithmetic set $v=u/(DE)$ and $Y(0)=1$. The inverse substitution is $p=D^2-E$, $x=D-D^2+E$, $u=DEv$, so $D,E,v$ are independent. Under this substitution the normalized quartic of §7 is a polynomial $g\in\mathbb Q[D,E,v]$.

**Closed weights.** The 525 explicitly listed sparse polynomials $P_i(D,E,v)$ in **complex_core_elliptic.json.gz** define both matrices. For each record $(m,n,i,j,k)$ set
$$ L_{mn}\text{ or }B_{mn}=(P_i+Y P_j)/P_k,\qquad Y^2=g. $$
There are 248 positions for $L$ and 80 for $B$. All other entries are zero. This formula gives a nonperturbative row on the two-dimensional deformation space. The procedure used to find it interpolated 80 half-step coefficients and five Lax entries in the scalar $B_{00}$ and then solved linear systems of dimension at most four for the remaining Lax entries. The proof uses the resulting table directly.

**Verification.** In each of the 876 possible seven-spin endpoints of (H), clear the denominators of the participating half-step coefficients and Lax coefficients separately. For two numerators $A+YB,C+YH$ accumulate the two coefficients $AC+gBH$ and $AH+BC$, with the physical gate entry and its sign. Both accumulated polynomials vanish at every endpoint in $\mathbb Q[D,E,v]$. At $v=0$ all denominators are nonzero elements of $\mathbb Q(D,E)$. Direct evaluation gives $B(0)=U_1^{-1}U_3^{-1}$ and $L(0)=I$. Use $Y_v(0)=g_v(0)/2$ and $u_v=DE$ to obtain $L_u(0)=h(1,1,-x,p)$ in every position. **complex_core.verify_core_half** and **verify_core_regularity** implement these polynomial comparisons. Thus the quartic, discriminant, branch splitting, genus, modular invariant and uniformization in §§5 and 7 belong to an actual Lax operator on this core.

### Primitive momentum suffices to recover a local exchange

We record a local argument which dispenses with a generic three-variable Sutherland kernel. It also gives an independent proof on the balanced line and proves the full exchange on the stochastic line of §7 and for the native determinant-one row of §4.

On nine cells put $S$ equal to one cell translation and let $H$ be the shifted odd half-period of §3. The regular single rows commute with $H,S,J$. At $(1,1,-5,17)$ the restriction of $H$ to **each of the 54 current and momentum blocks with $3\nmid k$** is cyclic. Their dimensions sum to 174720. **primitive_period.json** specifies the 54 nonzero moment minors and **cyclic18.verify** recomputes every one by the exact procedure of §8. The operator in this certificate is $H$ alone. Consequently, over the generic field, any two rows commute on the sum of these blocks. This gives
$$ S^3 K=K,\qquad K=t(u)t(v)-t(v)t(u). $$
The same certificate contains separate specializations on determinant one, the stochastic line, the balanced line and the authors' face. Only one specialization is required for each irreducible deformation field. The affine diagonal-entry lift has the same witness at lift parameter one.

**Five-cell lemma.** Suppose $C$ on nine cells of dimension four is a sum of operators supported on cyclic intervals of five cells. If $S^3 C=C$, then $C=0$. Take the tensor Pauli basis of the two qubits at each cell, with the 16 labels in $\mathbb F_2^4$, normalized by the Hilbert–Schmidt trace divided by $4^9$. A coefficient of left multiplication by $S^3$ is zero unless the two Pauli strings have the same sum of labels on each of the three cycles of $S^3$. When nonzero it has magnitude $4^3/4^9$. Indeed the trace along each cycle is the trace of its Pauli product, which is zero unless the Pauli label is zero and otherwise has magnitude four. With the three sums fixed, a chosen five-cell interval has at most $16^{5-3}$ strings: it meets all three cycles, and one label on each cycle is forced. All nine intervals together give at most $9\cdot16^2=2304$ strings. A maximum coefficient magnitude $m$ of $C$ would therefore satisfy $4096m\le2304m$, proving the lemma. This uses exact integer counts. It applies coefficientwise after embedding the deformation field into the complex numbers or specializing on a dense open set.

**Removing a local residual.** Let $M,N$ be the two orders of the stacked ordinary single-row tensors. Their joint regular tensor is a four-cell shift register on a virtual space of dimension 256. Work in the completed local ring in the two independent spectral arguments. Suppose a virtual gauge with constant term $I$ intertwines the two letter tensors through total degree $k-1$. At a monomial of degree $k$ the difference of their periodic states has one insertion of the residual letter and eight regular letters. After removing the common four-cell shift this is the sum of the nine translates of a five-cell density $d$. To see the range, regard the four stored input cells and the new physical cell as the five inputs of the residual checked tensor. The other eight letters just copy the register and close the shift. A virtual gauge leaves the periodic trace invariant. Hence the five-cell sum satisfies the preceding lemma and vanishes.

A five-cell density with zero translation sum on nine cells is a divergence $C_0\otimes I-I\otimes C_0$ of a four-cell density. Expand $d$ in Pauli strings and remove identity cells from both ends of each nonidentity string. All occurrences of a given trimmed string differ only by its position inside the window. On the nine-cell ring its external gap is at least five edges and every internal gap is at most four; distinct trimmed strings give disjoint translation orbits. The coefficient sum on each orbit is zero, so successive differences of adjacent positions generate precisely that kernel. The identity coefficient also vanishes. Conjugation of a regular letter on its virtual legs adds this difference with either sign by choosing the sign of $C_0$. It cancels the local residual at that monomial. Induction constructs an invertible formal interchange to all orders. The argument starts at degree zero with the identity.

The four-letter word and boundary matrices of §8 identify the normalized formal interchange with $W(u,v)W(v,u)^{-1}$. Both boundary matrices specialize to $I_{256}$. Equality in the regular local expansion implies equality in the function field of the product of the two selected curve components. This proves the exact two-argument RLL for the core and its diagonal-entry lift. For Yang–Baxter, the six-letter matrices of a triple stack span all matrix units at joint regularity and hence generically. The two products of ordinary exchanges differ by a scalar, whose 4096th power is one by determinants. Evaluation at the joint regular point, where all ordinary exchanges are permutations, fixes that scalar to one.

## 10. Four physical parameters with the original local tangent

Here are explicit local formulas for the second deformation transport in §8. They preserve the six-spin Lax size and give both checked intertwiners at the new face. Write a cell as $x=(o,e)$, or as its binary integer $2o+e$. For the next cell $y=(p,f)$ set
$$ w(x,y)=oe+ep+2(1-o)e(1-p)+2(1-e)p(1-f). $$
Then $C=\sum_j w(x_j,x_{j+1})$. If two cells have the same first bit and also the same second bit whenever the first is one, they are interchangeable in the second argument of $w$. Dually, the first argument needs only its last bit and, when that bit is one, its first bit.

Choose a starting face $(a_0,b_0,c_0,d_0)$ carrying the verified local tensors. First use §8 with scale $t$, giving $(t a_0,b_0,c_0,d_0/t)$. Denote the resulting checked Lax tensor by $L$. Write its ordinary letter as $M^{o,i}_{b,a}=L_{16o+b,4a+i}$ where $a,b$ are two-cell virtual states and $o,i$ are whole physical cells. Write $a=(p,i)$ when defining the following virtual basis $S_L$. For an even $i$ use the coordinate column $e_a$. For an odd $i$ use the column
$$
 (S_L)_{b,a}=\mathbf 1_{\sigma(b)=\sigma(a)} L_{b,4p+i},\qquad
 \sigma(a)=(a_1,\;a_2\text{ if }a_1=1\text{ else }0,\;a_4).
$$
Here $a_1,\ldots,a_4$ are the four virtual bits. $S_L(0)=I$. In this basis $\bar M=S_L^{-1} M S_L$ has the following four implications on every transition:
$$ o_1=a_1,\quad o_1=1\Rightarrow o_2=a_2,\qquad
   i_2=b_4,\quad i_2=1\Rightarrow i_1=b_3. \tag{B} $$
The original support and the virtual block partition give the first three. For the last one, fix the odd incoming letter $i$ and project a column of $M^{o,i}$ onto one $\sigma$ block. It belongs to the span of the chosen columns indexed by $(p,i)$ in that block. Indeed, on the pivot rows $4p+i$ their minor is one at the origin. Appending each other row and each test column gives minors of sizes at most three. After deletion of zero permutation terms there are 49 distinct nonempty determinants. Both quadratic-field coefficients vanish identically in every case. All the terms in each determinant have the same diagonal-lift degree. The 49 identities also hold over the independent variables of the rational determinant-minus-one core. **hard_support.py** checks the minors and their homogeneity. This explains why the circuit can be represented without increasing the auxiliary dimension.

For a spectral row put $\ell_L(a)=a_{\rm first}$, $r_L(a)=a_{\rm last}$ and $\phi_L(a)=w(a_{\rm first},a_{\rm last})$. Dress its ordinary letter entry by
$$
 \bar M^{o,i}_{b,a}\;z^{w(o,\ell_L(b))-w(r_L(a),i)+\phi_L(b)-\phi_L(a)}. \tag{D}
$$
Around a closed row (B) identifies the two outer weights with successive physical bond weights. Thus (D) represents $D_z T D_z^{-1}$ exactly. The virtual potential makes the checked tensor equal $I$ at $u=0$. Every exponent on its support is even. One way to check parity uses the current grades $g(a)$ of §8: $g(a)+[a_{\rm last}=3]+\phi_L(a)$ is even for all 16 states, and every allowed entry of $S_L$ preserves $g$. Applying the local current balance gives the asserted parity. **verify_even_exponents** checks both finite statements and all allowed bit transitions.

For the elementary time row put $K=U_1 U_2$ on two cells. Its ordinary transfer is $S\mathbb U$. In fact its incoming virtual cell is $(l,r)$ and its incoming physical cell $(p,q)$. First update $p\mapsto p'$ with controls $r,q$ and then $r\mapsto r'$ with controls $l,p'$. Its outgoing physical and virtual cells are $(l,r')$ and $(p',q)$. Closing this register applies the odd layer and then the even layer, shifting the output by one cell. Use
$$
 \ell_K(l,r)=(l,r\mathbin\oplus l),\quad
 r_K(l,r)=(l\mathbin\oplus r,r),\quad
 (\phi_K(0),\ldots,\phi_K(3))=(0,0,1,-1).
$$
Formula (D) for this row, with $S_K=I$, gives exactly $K$ for $(ta_0,b_0/z^2,c_0z^2,d_0/t)$. Each free change of target bit contributes twice its change of occupation to the exponent; each forced flip contributes zero. All 25 paths are checked by **verify_time_weights** and independently by the Lean kernel.

**Interchanges after dressing.** For a stack with top row $h$ and bottom row $b$ define the diagonal exponent on its virtual states
$$ \Phi_{h,b}(j,k)=\phi_h(j)+\phi_b(k)+w(r_h(j),\ell_b(k)). $$
In the product of the two factors (D) the two occurrences of the intermediate physical cell give exactly the difference of the last term of $\Phi$ at the new and old virtual states, by the endpoint implications. The only external factors are $w(o,\ell_h(j_{\rm new}))$ and $-w(r_b(k_{\rm old}),i)$.

Any existing exchange $X$ between two stacks in their endpoint bases preserves the left boundary class of the top virtual state and the right boundary class of the bottom virtual state. For the first assertion all letters with outgoing physical class $c$ annihilate the complementary input virtual classes. Their joint kernel on class $c$ is zero since the full checked local stack is invertible. Intertwining the letters gives invariance of each class. For the right boundary, the images of letters with incoming class $c$ span its output class, again by invertibility. This proves the second assertion. The external dressing factors therefore agree on the two sides of a local exchange. Multiply its entries by $z^{\Phi_{\rm target}-\Phi_{\rm source}}$. This gives the exact exchange in the two dressed endpoint bases, without a new kernel solve.

**Matching the density.** The four-variable native $Q_6$ transforms covariantly under the circuit. There is a short independent certificate. Embed the six-spin density between two spectator bits, form the difference between $h(a,b/z^2,cz^2,d)$ and the conjugate of $h(a,b,c,d)$ on the eight bits, and multiply by $z^{12}D^3/16$. Only the eight indicated bits enter the change of $C$ because both end bits of $h$ are fixed. The resulting 192 nonzero Laurent-cleared entries are exactly $J_0\otimes I_4-I_4\otimes J_0$ for a six-spin current with 24 nonzero entries. Successive normalized partial traces construct $J_0$ as in §2. **verify_charge_dressing** compares the polynomials in all five variables.

Let $h_*$ be the desired density at the new face, and $h_0$ the derivative of (D). Their translation sums agree. Consequently $\delta=h_*-h_0$ is a divergence on three cells, by the trimmed-string argument above (five or more cells suffice). With $\tau$ the normalized trace over the rightmost cell, put
$$ C_*=\tau(\delta)+I_4\otimes\tau^2(\delta),\qquad G_L(u)=I_{16}+u C_*. $$
Then $\delta=C_*\otimes I_4-I_4\otimes C_*$. The local virtual conjugation by $G_L$ aligns the derivative entry by entry. Since $\delta$ is diagonal on both endpoint bits, its divergence identity forces $C_*$ to commute with the first and last virtual bit projectors. The final tensors therefore retain diagonal endpoints. For the time row use $G_K=I_4$.

In particular, for each ordering $(h,b)$ write
$$ P_{h,b}=(S_h\otimes S_b)\,\mathrm{diag}(z^{-\Phi_{h,b}})\,(G_h\otimes G_b). $$
The closed checked **$A$** is $P_{K,L}^{-1}(B_2 B_1)P_{L,K}$, and the closed checked **$R(v,u)$** is $P_{u,v}^{-1}[W(u,v)W(v,u)^{-1}]P_{v,u}$. The checked $L$ is (D) with the final virtual conjugation. These products take place on 64, 256 and 64 states, respectively. The two orders of each stack have the same sum of potential exponents: both endpoint maps of the time row permute the four cells, and for a spectral row each endpoint takes every cell value equally often. Their determinants are consequently unaffected by the dressing. In particular $\det A(0)=D^{-32}$ and $R(0,0)=I_{256}$. Replacing $z$ by $-z$ leaves both local row tensors unchanged. The normalized intertwiner is unique up to a scalar by local regularity; its determinant fixes that scalar up to a constant root of unity, and its regular value fixes it to one. For the time exchange the regular value is $K_1^{-1}K_3^{-1}$, as also follows from the uniqueness calculation in §11 and the determinant. Thus the formulas descend to the field with $z^2=b_0/b$, including for parameters without a specified square root. The checked train and the triple-stack argument now prove both commutativities on all even rings and Yang–Baxter for three independent curve points.

## 11. Coverage, limiting fibres and the boost statement

For $a b c d\ne0$ use $(1,1,-x,p)$, $t=a$, $z^2=1/b$. In $(D,E)$ the only irreducible factors of any reduced local denominator at $v=0$ are $D$, $D-1$, $p$, $-x$, and $J=D^2p-D^2+Dp-p^2$. Also require $E\ne0$ to use $u=DEv$. **verify_chart_domains** factors the denominators themselves.

* On $D=1$ use the rational determinant-one table of §4, whose denominators at the regular point reduce to one on $ad-bc=1$. The 54-block determinant-one witness of §9 proves RLL for this entire native table.
* If $D\ne0,\pm1$, $xp\ne0$ and $EJ=0$, use the inverse-face chart. Under inversion $p'=p/D^2$, $D'=1/D$. The numerator of $E'$ is $1-p$ and that of $J'$ is $p-D^2+Dp-p^2$. The latter differs from $J$ by $-p(D^2-1)$. At $p=D^2$ it is $D^3(1-D)$, and at $p=1$ the original $J=D-1$. These identities ensure the second chart is regular. On $D=-1$ the three outstanding values $p=1,i,-i$ use the rational row of §8 at $q=bc/3$, with $t=a/2$ and $z^2=3/b$. Its regular denominators are all one.
* For $x=0$ or $p=0$, **boundary_x0.json.gz** and **boundary_p0.json.gz** give the rational branch explicitly in $D,v$. Specialize $E$ respectively to $D^2-D$ or $D^2$. At a vanishing denominator, take the first nonzero transverse Taylor coefficient, calculating $Y$ by $Y^2=g$ with its regular sign. Every preceding numerator coefficient vanishes. **verify_boundary** compares all limits with the certificate, including $L(0)$, $L'(0)$ and $B(0)$. In each reduced table the only factor of any denominator at $v=0$ is $D$. The regular boundary ratio $W$ therefore specializes too. For $p=0$, $a=0$, $d\ne0$ first invert; for $b=0$, $c\ne0$ first transpose. For a monomial invertible face use the factored row of §4 directly.
* On $D\ne1$ and $b=c=0$, start with the triangular $x=0$ row with $b_0=1$, set $t=a$ and take $z\to\infty$ in (D). Only grade-zero entries survive. **verify_diagonal_support** proves that every coefficient of every positive $z$ grade vanishes over $\mathbb Q(D,v)$ separately in each power of the independent diagonal lift $t$. It uses $S_t=T S T^{-1}$ with $T_{jj}=t^{V_6(0,j)}$ in the notation of §8. The tangent correction has a finite limit by the same support identity.

Here is the local interchange on the diagonal boundary. First take the raw $A$ or $R$ to the endpoint bases. Keep the entries for which the source and target potentials $\Phi$ agree, then apply the tangent-correcting virtual conjugations. To prove the limit, suppose the highest power of $z$ is positive. Its coefficient is a nonzero intertwiner for the limiting rows. At the joint regular point the $R$ equation reduces to $R_3=R_1$, with only scalar solutions. The regular time equation $A_3 K_5=K_1 A_1$ likewise has just the line of $K_1^{-1}K_3^{-1}$. In fact write $A_1=K_1^{-1}K_3^{-1}C_1$. Then $C_{234}K_{34}=K_{34}C_{123}$ in cell indices. The absence of cell 1 on the left forces $C=I\otimes C'$. Repeating for cell 2 gives $C'=I\otimes V$ and $V_4K_{34}=K_{34}V_3$. Since $K$ preserves the leftmost and rightmost bits, $V$ is diagonal in both bits. From any old left cell every right output cell is accessible for an invertible $F$, by the two-gate path rule in §10. Thus $V$ is scalar. Expanding a nonzero intertwiner along a generic line through the regular point shows that its first nonzero coefficient is a scalar multiple of an invertible one. Hence it is invertible over the spectral field. A matrix supported only on a nonzero shift of virtual potential cannot be invertible when source and target sums of potentials agree, by the determinant expansion. This excludes a positive highest power. The grade-zero local identities and regular invertibility now follow by specialization.

For transposition and inversion let $J_n$ reverse the order of the $n$ spins. Apply $M\mapsto J_n M^T J_n$ or $M\mapsto J_n M^{-1}J_n$ simultaneously to $L,A,R$ and the time block. Reversal of order in the matrix product and spatial reversal give precisely the original checked equations for the transposed or inverse face. In the inverse chart use the spectral argument $-Du$. The four-variable identities for the translation sums are $Q_6(F)=J_N Q_6(F^T)^T J_N$ and $Q_6(F)=D J_N Q_6(F^{-1})J_N$. **verify_reflection_gauges** checks both local differences as divergences. The same partial-trace prescription $I+uC_*$ aligns the local density. These transformations also preserve the time determinant normalization and regular $R$.

This covers **every $F\in GL_2(\mathbb C)$** on a regular spectral chart around zero, including every $U(2)$ and every column-stochastic face with $b+c\ne1$. The formulas are rational functions on their stated curve components; clearing denominators extends the identities wherever their entries are defined. For the stochastic line $b+c=1$ the physical face has rank one. At an interior point of that line $h_{00}=-16(ad+2bc)(D+1)/D$ has a pole. The original finite-tangent, inverse-gate normalization is singular there. The polynomially renormalized six-spin continuity identity of §2 still specializes. The conic of the rotation, the elliptic cores, and rational boundary charts exhibit distinct normalizations. A vanishing quartic discriminant means the normalization has genus zero: after removing square factors the remaining double cover has at most two branch points. A square splits into its two rational sheets. The formula for $j$ is for the smooth genus-one fibres.

### Rank-one time evolution and its polynomial Lax row

When $D=0$ set $\sigma_{24,6}=-d$, $\sigma_{24,22}=b$, $\sigma_{26,6}=c$, $\sigma_{26,22}=-a$, with all other entries zero. The displayed $2\times2$ block is $-\operatorname{adj}(F)$. The four positions have disjoint input and output sets, so $\sigma^2=0$. Exact substitution of $F=(p,r)^T(q,s)$ in the primitive polynomial density gives
$$
 \left.\frac{D^3 h}{16}\right|_{D=0}=4d^3\sigma .
$$
The **rank-one row** is $L_s(z)=I_{64}+z\sigma$. It has a rational spectral line and is invertible with inverse $I-z\sigma$. For every even length its periodic rows commute with the possibly noninvertible physical period and with one another. This applies at every point of the stochastic line $b+c=1$, including both endpoints. At the zero face its tangent is zero.

To prove Floquet conservation, in the two-deformation elliptic core keep $E$ independent and set $v=D^2 w$. The old spectral argument becomes $u=D^3 E w$. A monomial $D^i E^j v^k$ has $D$-degree $i+2k$. Expand the square root of the pulled-back quartic with constant coefficient one. For each of the 248 entries take $m$ to be the lowest nonzero $D$-degree of its denominator. The numerator coefficients below $m$ vanish, and the coefficient at $m$ equals the denominator coefficient there times the corresponding entry of
$$ I_{64}-64E^4w\,\sigma(1,1,-E,-E). $$
The denominator orders $0,1,2$ occur 152, 81 and 15 times. **verify_singular_limit** checks each coefficient in $\mathbb Q[E,w]$. The homogeneous diagonal-entry lift carries the four off-diagonal entries with exponents $-4,-3,-3,-2$. At the new face this acts on $4d^3\sigma$ with the same exponents. For the second physical dressing, $I+z\sigma$ already obeys the hard endpoint implications (B). The four exponents of (D), in the order $24,6;24,22;26,6;26,22$, are $0,-2,2,0$. It therefore gives exactly the off-diagonal change of face in $\sigma$. Applying the train before specialization and taking the regular limit proves the two periodic identities first on the dense rank-one set $adbc\ne0$. They are polynomial identities on each ring in both spectral arguments and the entries of $F$. The outer-product parametrization extends them to the entire rank-one cone. On $d\ne0$ one can cancel $4d^3$ by a spectral rescaling, yielding the stated normalized row. On that dense set the higher connected charges are independent: apply the reflected outermost-transition test of §8 to $\sigma$. Its contraction eigenvalue is $-d$. The same explicit coefficient formula defines every finite order at the remaining boundary points.

There is a short independent polynomial exchange certificate on all singular faces. With the same four-letter boundary word as in §8 put $P_{uv}=W(u,v)-I_{256}$. Direct multiplication over $\mathbb Z[p,q,r,s,u,v]$ gives $P_{uv}^3=0$. Hence
$$
 R_s(v,u)=(I+P_{uv})(I-P_{vu}+P_{vu}^2),\qquad \det R_s=1 .
$$
**verify_singular_exchanges** checks the checked RLL relation on all ten-spin positions and the braid on all twelve-spin positions with three independent spectral variables by polynomial multiplication. The determinant follows because an identity plus a nilpotent matrix is unipotent.

**The absence of an invertible mixed intertwiner is forced.** This applies to every singular face and to any regular, endpoint-diagonal Lax tensor, at every point where it is invertible. Let $k=\operatorname{rank}F<2$ and let $r_q$ be the rank of the two-cell time tensor $K$ with last bit fixed to $q$. At $q=1$ the first target update is forced and invertible. Of the four control blocks of the second update three are invertible and one has rank $k$, hence $r_1=6+k$. At $q=0$ the first update has two free blocks and two forced blocks, so $r_0\le4+2k<r_1$. The time tensor preserves this last bit.

On the four-cell ALU equation restrict the input to last bit one. If $A$ and $L$ were both invertible, the left side $A_{234}L_{123}K_{34}$ would have rank $16r_1$. On the right $A_{123}$ is invertible on the restricted space, as is $L_{234}$ by endpoint diagonality. The rank of $K_{12} L_{234} A_{123}$ is therefore $8(r_0+r_1)$. Equality would force $r_0=r_1$. No endpoint condition on $A$ itself is needed. Thus an invertible mixed ALU solution of the requested shape exists precisely for invertible physical faces, while the commuting polynomial transfer and its invertible exchange extend to the singular cone.

**Exact cross-check away from the gauges used to find the tables.** At $(2,4,-5/4,17/2)$ use $x=5,p=17$, $t=2$, $z=1/2$. Osculating the regular point of the quartic gives $u=-5137/500216$, $Y=11350037504/3909625729$. Osculating again at that point gives a second rational point with a different abscissa. All $256^2$ entries of ALU and all $1024^2$ entries of RLL agree there; the R determinant residue modulo $1000003$ is $249659$. On six and eight spins the direct row equals the physical circuit conjugate and commutes with the explicit period. The special symmetric stochastic face $b=c=2/3$ has $E=0$; its inverse chart gives $Y^2=(1+64u/3)^2$ and a direct local ALU test. These are additional checks of the local transport, independent of the proofs in deformation variables.

**Which boost is fixed?** The regular exchange specifies an analytic double-glued continuation $\eta(\theta)$ and the boost recurrence of §8. Its recursively generated charges are conserved for every invertible face. The density at the origin is exactly the authors' $h$. The coefficient formula of §2 gives every order on each chart, with unwrapped range at most $4n+2$. The two endpoint contractions in §8 certify infinitely many independent connected charges whenever $(a,d)\ne(0,0)$. On the monomial fibres every diagonal observable invariant under bitwise complement is conserved. In particular $\sum_j Z_j Z_{j+\ell}$ for distinct positive separations $\ell$ are independent local charges on sufficiently large rings and commute with the factorized transfer, including at the unconditional flip. The displayed $Q_{10},Q_{14}$ of the supplement keep their explicit four-variable conservation identities. Changing the spectral coordinates or a higher local normalization can change which linear combination is called the next charge.

### Identifying the named charges inside a commuting hierarchy

There is an explicit normalization in which the first three connected coefficients are precisely $Q_6,Q_{10},-2Q_{14}$. This holds over the full four-variable function field and on the whole open real-rotation interval. In particular the three published charges commute pairwise for every invertible face, by specializing their rational formulas. The following argument specifies all adjustments to the chosen Lax row.

On the space of 1024 endpoint-diagonal six-spin densities, the periodic Floquet commutator on lengths six and eight has kernel of dimension **66** over the generic field. The 958-minor of §2 gives the upper bound. The kernel contains the 63 independent divergences $C\otimes I_4-I_4\otimes C$ of four-spin matrices diagonal at both endpoints. Indeed this latter space has dimension 64 and the only zero divergences come from scalars. It also contains a scalar density, the alternating wall current and $h$. The scalar and the wall current are independent on the three-cell ring. For the third direction use the local functional
$$
 \Lambda_{p,q}(M)=\sum_{l,r=0}^1(-1)^{l+r}M_{32l+2p+r,\,32l+2q+r}.
$$
Every proper-interval density is killed when its support omits either endpoint. Direct substitution in the four-variable density gives $\Lambda_{3,12}(h)=-64a^4$ and $\Lambda_{12,3}(h)=-64d^4/D^3$. Both functionals also kill the scalar and the wall density used below. This proves the dimension claim. Independently, the commutator with $Q_6$ alone on these two rings has a 958-minor with residue 576 modulo 1009 at the authors' point, and thus the same generic six-spin kernel. On the rotation curve a Floquet 958-minor has residue 674 at $s=1/2$. Both additional lists of rows and columns are in **source_hierarchy.json**.

Let $L$ be the closed regular row with its first derivative aligned as above. It conserves the diagonal wall current $J$ by §3 and physical dressing. If the incoming physical cell is $(o,e)$ and the last bit of the incoming virtual state is $e_-$, put $j=(o\mathbin\oplus e)-(e_-\mathbin\oplus o)$ on the checked input. The diagonal matrix $E(q)$ has entries $q^j$. Endpoint diagonality identifies $e_-$ with the preceding physical input's last bit. Thus replacing $L$ by $LE(q)$ multiplies its periodic row on the right by $q^J$.

For $m=2,3$ in succession, let $d_m$ be the difference of the source Taylor coefficient of §6 and the current coefficient of the row, with all lower coefficients already equal. The difference of the two normalized periodic transfer coefficients of degree $m$ is exactly the sum of translates of $d_m$, since only one insertion differs. Both rows commute through degree $m$ with the period, also on six and eight spins. Therefore uniquely up to an additive scalar in $C_m$,
$$
 d_m=\alpha_m I+\beta_m\,\operatorname{diag}(j)+\gamma_m h+
                    C_m\otimes I_4-I_4\otimes C_m .
$$
Take $\gamma_m=\Lambda_{3,12}(d_m)/(-64a^4)$ on $a\ne0$. Remove this term and evaluate the three-cell translation sum on the vacuum and a nonzero-current word for $\alpha_m,\beta_m$. The two normalized partial traces of §10 give $C_m$ from the remaining divergence. Its endpoint diagonality follows from that divergence, so all later rows retain their endpoint property. These formulas have no pole on the open real-rotation interval. The reversed functional gives a second coordinate when $d\ne0$.

In each step set $G_m=I_{16}+u^m C_m$. Replace the checked local tensor by
$$
 (I_4\otimes G_m^{-1})(1+\alpha_m u^m)\,
 L(u+\gamma_m u^m)\,E(1+\beta_m u^m)\,(G_m\otimes I_4).
$$
The regular shift register adds precisely $d_m$ to coefficient $m$, preserving all lower coefficients. On $n$ glued cells the change is a coordinate substitution, multiplication by $(1+\alpha_m u^m)^n(1+\beta_m u^m)^J$, and a virtual conjugation whose factors cancel in the trace. Every such row commutes with the original hierarchy, with other transformed rows and with the Floquet period. Its first three local coefficients equal the supplement's fixed densities pointwise. Section 6 now gives $\Omega_2=Q_{10}$ and $\Omega_3=-2Q_{14}$ since $[Q_6,Q_{10}]=0$. Pairwise commutation of the published operators, and their individual Floquet conservation, specialize to every invertible face. These assertions use unwrapped charges where the support fits, and the finite-row coefficient convention on short rings. The transformation may be viewed locally on the pullback of the original spectral curve by the indicated coordinate substitutions.

**source_normalization** and **source_normalized_lax** implement these exact transformations. For example at $s=1/2$, the quadratic values $(\alpha_2,\beta_2,\gamma_2)$ are $(2121216/625,-371456/125,1088/25)$. This normalization therefore changes the wall charge as well as the scalar and spectral coordinate. The certificate gives both triples for all three requested rational rotations, the published elliptic tensor and the generic elliptic core at $(1,1,-5,17)$. The tests check all entries of each quadratic and cubic divergence and independently contract an entire transformed periodic row.

**Pointwise freedom in the boost.** There is a logical distinction in the wording of the conjecture in §3.3.1 of the source. If its two commutations are required **only at the regular point** and the continuation inside $\partial_\theta$ is otherwise arbitrary, the stated implication is false. Start with the continuation just proved and add $\theta^3 v/6$ to the nearest-neighbor supercell density, with translation sum $V=\sum_j |1\rangle\langle1|_j$. In the recursively generated $\Theta_{m+2}$ the highest derivative of the Hamiltonian is $\partial_\theta^m\Theta_2$ with coefficient one; differentiating the preceding recurrence proves this by induction. The modification leaves $\Theta_2,\Theta_3,\Theta_4$ at zero unchanged and adds $V$ to $\Theta_5(0)$. On the all-zero input the matrix element of $[V,\mathbb U]$ with a single occupied even target in the output is $c a^{N-1}$. It is nonzero, including at the published face. Thus even the specified first three conserved charges at one point leave higher derivatives free. The affirmative theorem here fixes the continuation by a regular Yang–Baxter solution. A condition imposed on a whole independently prescribed analytic continuation is a different hypothesis from the two pointwise tests.

## 12. Reproduction

From the project root run the commands below. All equality checks use rational, polynomial, number-field or finite-field arithmetic. The modular determinant witnesses are used only in their nonvanishing direction. The primary reference tree is read-only.
~~~sh
.venv/bin/python -m pytest -v
cd lean
export PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"
lake build && lake env lean Audit.lean
~~~

The [certificate index](../certificates/index.json) records statement scope, exact witnesses, and SHA-256 hashes of the formula tables. From the source checkout, a direct evaluation is

~~~sh
PYTHONPATH=src .venv/bin/python -c 'from sympy import Rational; from rule54 import rotation, determinant_tensors; L, B = determinant_tensors(rotation(Rational(1,3)), Rational(1,96)); print(L.shape, B.shape)'
~~~

For a general physical face the public entry points are **complex_lax**, **complex_a**, **complex_r** (arguments ordered $v,u$), and **physical_curve_value**. This evaluation uses an exact rational point of the generic elliptic curve.

~~~python
from sympy import Rational as Q
from rule54 import complex_lax, complex_a, complex_r, physical_curve_value, singular_lax

face = (2, 4, Q(-5, 4), Q(17, 2))
u, y = Q(-5137, 500216), Q(11350037504, 3909625729)
assert y**2 == physical_curve_value(face, u)
L, A = complex_lax(face, u, y), complex_a(face, u, y)
R = complex_r(face, 0, u, 1, y)
assert (L.shape, A.shape, R.shape) == ((64, 64), (64, 64), (256, 256))
L_rank_one = singular_lax((Q(1, 3), Q(1, 3), Q(2, 3), Q(2, 3)), u)
~~~

The longest bivariate certificate uses several GiB of temporary storage. It compiles the included GMP integer contraction loop when a C++ compiler and GMP are available and also has an exact Python/FLINT path.

The rational finite-ring tests cover lengths 6, 8 and 10, independently contracting the transfer row and building the brickwork period. The length-14 test applies the unwrapped charge to a sparse column. The standalone Lean development formalizes the word induction, trace closure given an invertible local intertwiner, integer auxiliary trace cyclicity, local gauge identities, conic and elliptic invariant checks, and all 64 columns of the fixed-point length-six commutator in the kernel. Its audit lists every exported theorem, including recovery of the generic gauge invariants, the rectangular interpolation lemma in Newton form, the diagonal dressing exponent, the monomial braid relation, the cyclic commutant and boundary-ratio lemmas, the charge-range induction, and the matrix-unit centralizer lemma used in Yang–Baxter. The audit includes all seven-spin exponent paths for the deformation lift and the translation law for weighted bonds, together with the Legendre complement and discriminant identities and the stochastic branch identity, and the endpoint dressing and five-cell locality estimates. A separate exact six-spin kernel evaluation gives the occupation counterexample numerator $77\cdot88^5$ after scaling the period by $616^6$. The singular-sector rank obstruction and the additional stochastic discriminant factors are also kernel checked. The graded determinant incidence and the controlled-gate exponent rule are kernel checked as well. The audit covers 52 exported theorems. The large local coefficient identities are checked by the Python/FLINT proof procedures above.
