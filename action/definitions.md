# Six grouped local densities

The frame is oriented by $dx^0\wedge\cdots\wedge dx^{10}$, with inverse metric \(g^{ab}=\mathrm{diag}(-1,1,\ldots,1)\). Full lower Riemann components are supplied. A form is stored by increasing tuples, so its coefficient on a unit ordered blade equals its covariant component. A derivative word is an outer-to-inner tuple, with no symmetrization. The undifferentiated four-form is $G=G_{()}$; $G_{(a,m)}=\nabla_a\nabla_m G$. Every formula returns the coefficient of the oriented volume in the common four-graviton units.

## Geometry

Take the blade decomposition $R_{abcd}=\sum_i (A_i)_{ab}(B_i)_{cd}$, where the $A_i$ are ascending unit two-form blades and the $B_i$ have coefficients $R_{ab,cd}$ for the specified left pair. Matrix traces of forms use their first index raised. Define

\[
\begin{aligned}
T(A,B,C,D)&=8[\operatorname{tr}(ABCD)+\operatorname{tr}(ACBD)+\operatorname{tr}(ACDB)]\\
&\quad-2[\operatorname{tr}(AB)\operatorname{tr}(CD)+\operatorname{tr}(AC)\operatorname{tr}(BD)+\operatorname{tr}(AD)\operatorname{tr}(BC)].
\end{aligned}
\]

The four geometry records, with all coefficients, are

\[
\begin{aligned}
\mathrm{geometry\_000}&=\frac1{96}\sum_{i,j,k,l} T(A_i,A_j,A_k,A_l) T(B_i,B_j,B_k,B_l),\\
\mathrm{geometry\_001}&=\frac{16}{24}\sum_{i,j,k,l}\langle A_i\wedge A_j\wedge A_k\wedge A_l, B_i\wedge B_j\wedge B_k\wedge B_l\rangle,\\
\mathrm{geometry\_002}&=-4\sum_{i,j,k,l}\operatorname{tr}(A_i A_j A_k A_l)[C\wedge B_i\wedge B_j\wedge B_k\wedge B_l]_{\rm vol},\\
\mathrm{geometry\_003}&=\sum_{i,j,k,l}\operatorname{tr}(A_i A_j)\operatorname{tr}(A_k A_l)[C\wedge B_i\wedge B_j\wedge B_k\wedge B_l]_{\rm vol}.
\end{aligned}
\]

Thus the first two records are $t_8t_8R^4/96$ and $L_4/24$, where $L_4=\delta^{a_1\ldots a_8}_{b_1\ldots b_8}R^{b_1b_2}{}_{a_1a_2}\cdots R^{b_7b_8}{}_{a_7a_8}/16$. The last two records together are $-4[C\wedge(\operatorname{tr}\mathcal R^4-(\operatorname{tr}\mathcal R^2)^2/4)]_{\rm vol}$, with curvature two-form $\mathcal R^a{}_b=\sum_i (A_i)^a{}_b B_i$.

## Flux quartics

The form pairing \,\(\langle A,B\rangle\) sums over increasing blades using a metric sign at each index. For rank-two tensors it sums over all ordered tuples, raising both indices. Let

\[
\begin{aligned}
S(A,B)_{bd}&=\langle\iota_b A,\iota_d B\rangle+\langle\iota_d A,\iota_b B\rangle-g_{bd}\langle A,B\rangle,\\
D(A,J)_d&=\langle\iota_d A,J\rangle,\\
N(A,B,C,D)&=\langle S(A,B),S(C,D)\rangle-\frac19\langle S(A,B),g\rangle\langle S(C,D),g\rangle-2\langle A\wedge B,C\wedge D\rangle.
\end{aligned}
\]

The Hodge star is defined by $A\wedge *B=\langle A,B\rangle\,\mathrm{vol}$.

\[
\begin{aligned}
\mathrm{quartic\_000} &=4R^{abcd}\sum_m\big[ S(G,dx^m\wedge *(G_{(a,m)}\wedge G_{(c)}))_{bd}\\
&\qquad+S(G,dx^m\wedge *(G_{(a)}\wedge G_{(c,m)}))_{bd}\big]\\
&\quad+\frac{16}{3}R^{abcd}D(G_{(b)},*(G_{(a)}\wedge G_{(c)}))_d .
\end{aligned}
\]

All (a,b,c,d,m) are summed. The derivatives indexed by (a,b,c,m) have lower indices; the displayed curvature is raised in all four slots.

For the last record, choose an assignment of the ordered derivative list ((a,a,b,b)) to four arguments. The target for each of the first two derivatives is independently argument 0 or 2, and for each of the last two it is argument 0 or 3. Append derivatives to each selected argument in list order. Let the resulting four ordered words be (w_0,w_1,w_2,w_3). Then

\[
\mathrm{quartic\_001}=-\frac18\sum_{a,b}g^{aa}g^{bb}\sum_{16\,\mathrm{assignments}}N(G_{w_0},G_{w_1},G_{w_2},G_{w_3}).
\]

Missing derivative words or form components have value zero. The accompanying JSON records the rational weights; `grouped.py` implements the expressions using Python's standard library and exact integer or rational arithmetic.
