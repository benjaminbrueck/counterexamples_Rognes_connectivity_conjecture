# Completeness of the cell enumeration

Written to be checked without reading the code.
Setting: $K=\mathbb Q(\sqrt D)$ of class number 1, $\mathcal O$, $\Gamma=\mathrm{GL}_N(\mathcal O)$, $A[x]=x^*Ax$.
A cell is a set $M$ of lines with $\sigma(M)=\{A>0:\ \mathrm{Min}(A)=M,\ \min A=1\}\ne\emptyset$, $M$ spanning $K^N$
(DGGHSY arXiv:1307.1165v2 §2.2). $\dim\sigma(M)=N^2-\operatorname{rk}q(M)$, cell dimension $n=\operatorname{rk}q(M)-1$.

**C1 (bases).** Choose a basis $B=(b_1,\dots,b_N)\subset M$ of maximal $|\det|$. Put $g=(b_1|\dots|b_N)$, $L=g^{-1}\mathcal O^N\supseteq\mathcal O^N$, $A'=g^*Ag$ (so $A'_{ii}=1$).
(a) Hadamard gives $\det A'\le1$. Hermite for the $\mathbb Z$-lattice $\mathcal O^N$ (rank $2N$, Gram determinant $(\det A)^2(|D|/4)^N$) gives
$\det A\ge\gamma_{2N}^{-N}(4/|D|)^{N/2}$. So $[L:\mathcal O^N]=\det A'/\det A\le\Delta_N=\gamma_{2N}^N(|D|/4)^{N/2}$; $\Delta_4=|D|^2$, $\Delta_3=\tfrac8{\sqrt3}(|D|/4)^{3/2}$, $\Delta_2=|D|/2$, $\Delta_1=1$.
The same bound $\Delta_k$ holds for $L\cap K^I$, $|I|=k$ (restrict $A'$ to $I$).
(b) By Cramer, the $B$-coordinates of $v\in M$ are $c_i=\det(B,b_i\to v)/\det B$. Maximality gives $|c_i|\le1$.
(c) Class number 1: the $\Gamma$-classes of $B$ correspond to the lattices $L$ up to monomial unit matrices. We enumerate all upper triangular HNFs within the flag bounds and identify them up to monomials exactly, via orbits of the finite sets $L/\mathcal O^N$.

**C2 (candidates).** $S_B=\{w\in\mathcal O^N\setminus B:\ |c_i(w)|\le1\ \forall i\}$ is finite and found by Fincke–Pohst. Every cell with max-vol basis $B$ satisfies $B\subseteq M\subseteq B\cup S_B$.

**C3 (faces).** $P_B=\{A:\ A[b_i]=1,\ A[w]\ge1\ \forall w\ne0\}$ is a polytope: $A'$ is psd with diagonal 1, hence bounded. Its faces' relative interiors are exactly the $\sigma(M)$ with $M\supseteq B$; the tight set of a face is the Min of its relative-interior points.
- Traversal: we go down the face lattice by facet chains, and only through faces with tight set in $S_B$ (every face containing such a face also has tight set in $S_B$). A facet of a face $F$ with tight set $T$ is $F\cap\{A[w_j]=1\}$ with $j\in S_B\setminus T$.
- Each step is decided in a relaxation $Q\supseteq P_B$: finitely many lattice constraints $S\supseteq S_B$, plus the valid box constraints $\mathrm{part}(uA'_{ij})\le1$ (never tight at positive definite $A$).
- Rejection: an exact Motzkin certificate in $Q$ shows that the face is empty, of lower dimension, lies in the box boundary, or has a non-$S_B$ constraint tight. Since $Q\supseteq P_B$, this is a rejection in $P_B$ too.
- Acceptance: an exact rational point $A^*$ that strictly satisfies all other constraints, then **certified** by computing $\mathrm{Min}(A^*)$ exactly. If $\mathrm{Min}(A^*)=B\cup T'$ then $A^*\in\sigma(B\cup T')$. Otherwise the vectors with $A^*[w]\le1$ lie outside $S$; they are added to $S$ and the step is repeated.
- Hence every listed face is a true cell, and every true cell with max-vol basis $B$ is listed, provided the loop terminates (it did in all runs).

**C4 (window, symmetry).**
- Window: a face of dimension $\ge d_{\min}$ is reached through faces of larger dimension only, so stopping at $d_{\min}$ loses nothing. Certification is per step and is unaffected.
- Symmetry: $\mathrm{Stab}(B)=\{h^{-1}\mu h:\ \mu$ monomial unit matrix, $\mu L=L\}$, where $h=g^{-1}$, acts on $P_B$ by face-lattice automorphisms and preserves $S_B$.
- We keep one representative per $\mathrm{Stab}(B)$-orbit of faces (exact canonical key), and per representative $F$ one candidate $j$ per $\mathrm{Stab}(F)$-orbit. By induction on codimension, every face is equivalent to a facet $F\cap H_j$ of a representative $F$ with $j$ an orbit representative.
- $Q$ need not be invariant, because each step is decided in $P_B$. Complex conjugation is not used, since it is not in $\Gamma$.

**C5 (pruning).** If $(L,B)$ carries a positive definite $A'$ with diagonal 1 and $\min_L A'\ge1$, then its restriction does so for $(L\cap K^I,(e_i)_{i\in I})$ for every $I$. So if the relaxation $Q$ of a prefix $L\cap K^k$ (with $2\le k<N$) is proven empty or lies in the box boundary, that HNF branch is cut. The same test skips full configurations.

**C5' (sub-configuration filter).** Every feasible rank-$(N-1)$ lattice satisfying the flag bounds has its HNF among the non-pruned prefixes. So if, for some $I$ with $|I|=N-1$, the lattice $L\cap K^I$ is not monomially equivalent to a non-pruned prefix (compared by exact canonical keys), then $L$ is infeasible and is skipped.

**C6 (last-column reduction).** Fix a prefix $L'=L\cap K^{N-1}=h'\mathcal O^{N-1}$ and an ideal $a$ with last coordinate ideal $a^{-1}\mathcal O$.
- The lattices $L$ with this data correspond bijectively to $y\in(\mathcal O/a)^{N-1}$: the last HNF column is $(h'y+e_N)/a$.
- A monomial $\mathrm{diag}(\mu,u)$ with $\mu L'=L'$ maps such an $L$ to another one, acting by $y\mapsto My \bmod a$ with $M=h'^{-1}u^{-1}\mu h'$.
- So one $y$ per orbit still reaches every monomial class, hence every $\Gamma$-class of basis configurations.
- Tested: identical class counts with and without the reduction (rank 2: $D=-7,-8,-11$; rank 3: $D=-7,-3,-4$; rank 4: $D=-4$ (250 classes), $D=-3$ (30 classes)). With the reduction, G2 and G3 ($D=-4$) are reproduced exactly.

**C7 (low-dim skip).** Since $P_B\subseteq Q$ for every relaxation $Q$, if $\dim Q<d_{\min}$ then $P_B$ has no face of dimension $\ge d_{\min}$, and the class is skipped. This is a pure speed-up; the output is unchanged (checked on G3, $D=-4$).

**Decisions stay exact.** If the float LP point does not survive the exact check, the fallback solves the float-active constraints exactly and projects the point exactly onto them. If neither an exact point nor an exact Motzkin certificate results, the class is recorded as *undecided*; it is never silently decided.

**Cross-checks (computational).**
- Every spanning facet of every listed cone is a listed cell.
- $d\circ d=0$ holds exactly.
- The mass formula holds for complete complexes.
- The results agree with DGGHSY Tables 1–3, 11, 12.

Hermite constants $\gamma_4^4=4$, $\gamma_6^6=64/3$, $\gamma_8=2$ are recalled from memory [please verify].

The capping `CERT_CAP`/`CERT_CUT` of the cut loop adds only a subset of the cutting planes per round (always at least one new one); a face is accepted only after a complete enumeration of the short vectors shows that no cutting plane is left.
