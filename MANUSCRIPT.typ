#set document(title:"A unique aperture switch in Maxwell disk backflow", author:"Ronak Patel")
#let blue = rgb("#183553")
#let accent = rgb("#006f70")
#let small(content) = text(font:"Liberation Sans", size:8.2pt, fill:blue, content)
#set page(paper:"a4",margin:(x:23mm,top:22mm,bottom:21mm),
  header: [
    #small[*AVON LABS*   /   WAVE OPTICS #h(1fr) PREPRINT   ·   v1.0.0   ·   2026-12-13]
    #v(-4pt)
    #line(length:100%,stroke:0.65pt+accent)
  ],
  footer: [
    #line(length:100%,stroke:0.45pt+blue.lighten(53%))
    #v(-3pt)
    #small[Ronak Patel    /    Maxwell disk backflow #h(1fr) #context counter(page).display("1 / 1",both:true)]
  ])
#set text(font:"Libertinus Serif",size:12.6pt,fill:rgb("#122536"),lang:"en")
#set par(justify:true,leading:0.72em,spacing:1.10em)
#show heading: set text(font:"Liberation Sans",fill:blue)
#show heading.where(level:1): set text(size:19.7pt,weight:"bold",tracking:-0.035em)
#show heading.where(level:2): set text(size:15pt,tracking:-0.025em)
#show heading.where(level:3): set text(size:11.2pt,fill:accent)
#show strong: set text(fill:accent)
#show math.equation.where(block:true):set block(above:0.83em,below:0.83em)
#show raw.where(block:true):set block(fill:rgb("#edf5f5"),inset:8pt,width:100%)
#show table: set text(size:10.5pt)
#set table(stroke:(x,y)=>if y==0 {(bottom:0.8pt+accent)} else {(bottom:0.4pt+rgb("#d2e1e4"))},fill:(x,y)=>if y==0 {rgb("#eaf4f4")},inset:6pt)
= A unique aperture switch in Maxwell disk backflow
#strong[Ronak Patel] · Avon Labs



#strong[Abstract.] A disk of radius half a wavelength can carry negative net axial power even when every incident plane wave travels forward. As the numerical aperture increases from 0.8 to 1, we prove that the optimal angular order changes exactly once. At the switch, about 1.5162% of the total power flows backward through the disk. Changing its radius in either direction increases the optimum locally. We locate the switch by exact arithmetic and prove that it persists along an analytic curve of nearby radii.

== 1. The aperture theorem
Write $A$ for numerical aperture, $d = sqrt(1 - A^2)$, $x = \( pi a \/ lambda \)^2$ for disk radius $a$ and wavelength $lambda$, and $x_0 = pi^2 \/ 4$. Let $B \( d \, x \)$ be the maximum of the negated signed disk flux divided by total axial power over the forward vacuum fields of §2. In helicity $h = plus.minus 1$, sector $m$ uses the angular factor $exp \( i h m phi.alt \)$.

#strong[Theorem 1.] At $x = x_0$ there is exactly one switch for $0.8 lt.eq A lt.eq 1$. Its aperture satisfies 
#block(width:100%,fill:rgb("#e9f5f4"),inset:8pt)[$ 0.962590285321666655 < A_(*) < 0.962590285321666656 . $]
 Below $A_(*)$ only $m = - 3$ wins. Above it only $m = - 2$ wins. At equality both and only these sectors win. For $d_(*) = sqrt(1 - A_(*)^2)$, $ 0.015161752618986793 < B \( d_(*) \, x_0 \) < 0.015161752618986794 . $ Each winning radial eigenvalue is simple in each helicity. The complex maximizing space has dimension two away from the tie and four there, before normalization.

#strong[Theorem 2.] For every $x$ sufficiently near $x_0$, the same classification holds with a real analytic switching aperture $A_(*) \( x \)$ and $0.410 < A'_(*) \( x_0 \) < 0.421$. At fixed $d_(*)$ the function $B \( d_(*) \, x \)$ has a strict local minimum at $x_0$, with unequal one-sided derivatives of opposite sign.

The distinction is physical. A larger aperture enlarges the set of available fields. A larger disk adds a ring whose signed power can have either sign. At the switch the two optimal orders give opposite signs on that ring. Section 5 quantifies the effect.

#strong[How the proof works.] An aperture comparison at a single radius can exploit nesting, even though the flux operator has both signs. This gives strict inequalities over whole intervals without tracking an eigenfunction. Only a narrow strip around the switch requires differentiation. Six eigenvalue enclosures there determine the crossing direction and both one-sided radius derivatives.

#pagebreak()
== 2. From a Maxwell field to nested operators
Let $t = cos theta$, $q = sqrt(1 - t^2)$, $xi = \( q cos phi.alt \, q sin phi.alt \, t \)$, $k = 2 pi \/ lambda$ and $Z$ be vacuum impedance. Use time dependence $exp \( - i omega tau \)$ and the usual unit spherical frame. With $e_h = \( e_theta + i h e_phi.alt \) \/ sqrt(2)$, take $ E_h \( y \) = frac(1, 2 pi) integral_d^1 integral_0^(2 pi) F_h \( t \, phi.alt \) e_h e^(i k xi dot.op y) thin d phi.alt thin d t \, #h(2em) H_h = - i h E_h \/ Z . $ Sum over $h$. These are source-free fields since $xi times e_h = - i h e_h$. Set $sum_h integral \| F_h \|^2 thin d t thin d phi.alt = 1$. For $S = upright("Re") \( E times overline(H) \) \/ 2$ define $ P = 1 \/ \( 2 Z k^2 \) \, #h(2em) B \( d \, x \) = sup_F (- P^(- 1) integral_(rho lt.eq a) S_z thin d A_(upright(p l a n e))) $ in the plane $z = 0$. The transverse wavevector Jacobian is $k^2 t$. For $d > 0$, planar Plancherel gives total axial power $P$ since projection onto the axis supplies the cancelling factor $t$. At $d = 0$ we use the continuous extension of the power form in the pupil norm \[2\]. Only propagating waves enter.

=== Angular decomposition
Here we recall the reduction in \[1,2\]. The mixed helicity terms in the real flux cancel. In the laboratory circular direction $\( hat(x) + i s hat(y) \) \/ sqrt(2)$, $s = plus.minus 1$, the polarization coefficient is $\( t + h s \) e^(- i s phi.alt) \/ 2$ and its intensity enters $2 Z S_z$ with sign $h s$. Expand $F_h$ in $e^(i h m phi.alt) \/ sqrt(2 pi)$. Integration of the plane wave in $phi.alt$ gives Bessel order $\| h m - s \|$ up to a unit phase. Azimuthal integration over the disk separates the orders.

Put $sigma = - h s$, $n_sigma = \| m + sigma \|$, $w_sigma = \( 1 - sigma t \) \/ 2$. On $L^2 \( \[ d \, 1 \] \, d t \)$ the radial quadratic form, using $u = rho \/ a$, is $ chevron.l g \, K_m g chevron.r = 4 x sum_(sigma = plus.minus 1) sigma integral_0^1 abs(integral_d^1 g \( t \) w_sigma \( t \) J_(n_sigma) \( 2 sqrt(x) thin u q \) thin d t)^2 u thin d u . $ The field map into a bounded disk has a square-integrable kernel. Hence the full flux operator is compact and the decomposition extends by density. Write $b_m \( d \, x \)$ for the supremum on unit radial vectors. Then $B = sup_m b_m$. Extending by zero from a smaller pupil interval embeds its form in the larger one. Thus each $b_m$ and every positive variational eigenvalue is nonincreasing in $d$.

#pagebreak()
== 3. Excluding every other switch
Throughout this section $x = x_0$. The proof uses a finite cover outside a central strip and a derivative bound inside it. Sections 6--7 justify the numerical tests. Define $ d_0 = 0.27096114593120612 \, #h(2em) I = \[ d_0 - 10^(- 11) \, d_0 + 10^(- 11) \] . $

#strong[Angular tail.] The Poisson integral \[6\] gives $\| J_n \( z \) \| lt.eq \( \| z \| \/ 2 \)^n \/ n !$ for real $z$. Discard the negative term, apply Cauchy--Schwarz and use $integral_0^1 w_(+)^2 d t = 1 \/ 12$. For $X = 5 \/ 2$ and $n = \| m + 1 \| gt.eq 5$ this gives $ b_m lt.eq frac(10 X^n, 24 \( n + 1 \) \( n ! \)^2) < 0.0005 . $ The bound decreases and works for all $0 < x lt.eq X$. The nine remaining orders are $- 5$ through $3$.

#strong[Two covers.] Each row $\( l \, r \, w \, z \)$ in cover.json divides the first, second and fourth integers by $10^17$ to give the endpoints and threshold below. The tests are $ b_w \( r \, x_0 \) > z > 0.0008 \, #h(2em) b_j \( l \, x_0 \) < z quad \( j upright(" a rival") \) . $ Monotonicity gives strict separation on the entire closed interval. Ten wide rows cover $\[ 0 \, 0.6 \]$, comparing one of $- 2 \, - 3$ with the seven other orders. For example the first row uses $\[ 0 \, 0.09 \]$, $w = - 2$ and $z = 0.03688349082766610$. The wide rows need only establish that at least one of the two contenders beats every outsider.

The 293 finer rows compare the contenders directly. They tile the two intervals from 0 to the left end of $I$ and from the right end of $I$ to 0.6. The respective winners are $- 2$ and $- 3$. Both programs check coverage, ordering of the winners by side and all strict inequalities. A second-eigenvalue test at $d = 0$ bounds the second variational value of each contender by $0.0008$ everywhere by compression. Thus every winning radial direction is simple.

#strong[The remaining interval.] Write $D = b_(- 2) - b_(- 3)$. Sections 4--5 prove $D_d < - 0.0195$ on $I$ and $0 < D \( d_0 \, x_0 \) < 3 dot.op 10^(- 21)$. Hence there is just one zero and $ d_0 < d_(*) < d_0 + 2 dot.op 10^(- 19) . $ Squaring gives the stated aperture enclosure. The bound $\| partial_d b_(- 2) \| < 0.1$ and the central value in §4 give the flux enclosure. Orthogonality in §2 now gives all the maximizing fields and their multiplicities.

#pagebreak()
#set text(size:12.2pt)
== 4. The shape of the transition
Use $h_0 = 10^(- 13)$. In the following table an integer $v$ means the rigorous open interval $\( \( v - 1 \) 10^(- 22) \, \( v + 2 \) 10^(- 22) \)$ for the indicated eigenvalue.

#figure(
  align(center)[#table(
    columns: 3,
    align: (left,right,right,),
    table.header([Evaluation point], [$m = - 2$], [$m = - 3$],),
    table.hline(),
    [$\( d_0 \, x_0 \)$], [151617526189867930302], [151617526189867930282],
    [$\( d_0 + h_0 \, x_0 \)$], [151617526189769274176], [151617526189788855022],
    [$\( d_0 \, x_0 + h_0 \)$], [151617526189848344036], [151617526189877287710],
  )]
  , kind: table
  )

=== Controlling differentiation
Transfer to the unit interval by $t = d + \( 1 - d \) y$ with the unitary square-root Jacobian. The kernel becomes $4 x \( 1 - d \)$ times the signed sum of products of $U = w_sigma J_(n_sigma) \( 2 sqrt(x) thin u q \)$ integrated against $u thin d u$. Near the center it is real analytic in $d \, x$ in operator norm. Indeed $q = sqrt(1 - y) sqrt(\( 1 - d \) \( 1 + t \))$ and the second factor admits a common analytic neighborhood. The Bessel series converges uniformly there.

On $0.26 lt.eq d lt.eq 0.28$, $2 lt.eq x lt.eq 2.5$, we have $\| q_d \| = t q \/ \( \( 1 - d \) \( 1 + t \) \) < 1$ and $\| q_(d d) \| = q \/ \( \( 1 - d \)^2 \( 1 + t \)^2 \) < 2$ by continuity at $y = 1$. In fact $\| q_d \| lt.eq 1 \/ 1.44$. The Bessel argument has first partials below 2.3 in magnitude and second partials below 7. The Fourier integral \[6\] bounds $J_n$ and its first two derivatives by one. Thus $\| U \| lt.eq 1$, $\| U_i \| lt.eq 3$, $\| U_(i j) \| lt.eq 16$ for either variable. The product rule bounds each first operator partial by 100 and each second by 1000, using the supremum kernel norm on a unit square.

For detail, the two signs with weight $u$ have combined absolute mass one. The product of the two $U$ factors has derivative bounds 6 and $2 dot.op 16 + 2 dot.op 3^2 = 50$. The prefactor and its first and second partials are bounded by 10, 10 and 4. This gives $10 + 60$ and $4 + 120 + 500$ as sufficient bounds.

On $I times \[ x_0 \, x_0 + h_0 \]$ the operator changes by less than $0.0001$ from the center. Each leading value starts above 0.015 and its second is below 0.0008. The gap therefore exceeds 0.013. A simple eigenvalue is analytic locally by the resolvent contour projection. Differentiating a real normalized eigenvector orthogonally to itself bounds its derivative by $100 \/ 0.013$ via the reduced resolvent. Differentiating the Rayleigh derivative then gives $ \| partial_(i j) b_m \| lt.eq 1000 + 2 dot.op 100^2 \/ 0.013 < 2 dot.op 10^6 . $ Subtract the first row from each stepped row and divide by $h_0$. Relative to differences of the displayed integers scaled by $10^(- 9)$, the error for partials anywhere on $I$ at $x_0$ is below $3 dot.op 10^(- 9) + 2 dot.op 10^6 \( 10^(- 11) + h_0 \)$ by the mean value theorem.

#pagebreak()
#set text(size:12.15pt)
== 5. A cusp and its optical meaning
The resulting bounds hold throughout $I$ at $x = x_0$.

#figure(
  align(center)[#table(
    columns: 3,
    align: (left,right,right,),
    table.header([Sector], [$partial_d b_m$], [$partial_x b_m$],),
    table.hline(),
    [$- 2$], [$\( - 0.0987 \, - 0.0986 \)$], [$\( - 0.0197 \, - 0.0195 \)$],
    [$- 3$], [$\( - 0.0791 \, - 0.0790 \)$], [$\( 0.0093 \, 0.0094 \)$],
  )]
  , kind: table
  )

The first row of the value table gives $17 dot.op 10^(- 22) < D \( d_0 \, x_0 \) < 23 dot.op 10^(- 22)$. The derivative intervals prove the decrease required in §3. In particular $D_d \, D_x < 0$ at the tie. The analytic implicit function theorem gives a curve $d_(*) \( x \)$ with $d'_(*) = - D_x \/ D_d < 0$. More precisely, $ A'_(*) \( x_0 \) = d_(*) / A_(*) D_x / D_d \, #h(2em) 0.2709 / 0.9626 dot.op 288 / 197 < A'_(*) \( x_0 \) < 0.2710 / 0.9625 dot.op 291 / 195 . $

For nearby radii this local curve still accounts for every switch on the full aperture interval. The tail bound remains valid. Each finite comparison in §3 is strict and survives by continuity, including the second-eigenvalue bounds. On the compact strip the two leading branches stay simple and $D_d$ stays negative by continuity. This proves the persistence assertion without specifying a radius of continuation.

#block(fill:rgb("#f0f5f6"),width:100%,height:144pt,inset:10pt)[
  #let ochre=rgb("#a74717")
  #let pen(x,y,u,v,c,w)=place(top+left,line(start:(x*1pt,y*1pt),end:(u*1pt,v*1pt),stroke:(paint:c,thickness:w,cap:"round")))
  #let lbl(x,y,t,c:blue)=place(top+left,dx:x*1pt,dy:y*1pt,text(font:"Liberation Sans",size:9pt,fill:c,t))
  #for (o,title,x,y) in ((0,"Lower cosine d",39,31),(221,"Scaled squared radius x",39,-19)) {
    lbl(o+4,0,[#strong(title)])
    pen(o+5,66,o+203,66,rgb("#acbcc3"),0.6pt)
    pen(o+104,17,o+104,113,rgb("#acbcc3"),0.6pt)
    pen(o+19,66-x,o+104,66,accent,2.6pt)
    pen(o+104,66,o+189,66+x,accent,0.85pt)
    pen(o+19,66-y,o+104,66,ochre,0.85pt)
    pen(o+104,66,o+189,66+y,ochre,2.6pt)
    lbl(o+6,14,[m = −2],c:accent)
    lbl(o+88,112,[tie])
  }
  #lbl(160,73,[m = −3],c:ochre)
  #lbl(392,32,[m = −3],c:ochre)
  #pen(215,0,215,124,rgb("#c8d9df"),0.6pt)
]

#strong[Figure 1.] Tangents to the two optimal sector values at the tie. Thick segments show the upper envelope to first order. The horizontal scales differ between panels.

#strong[A ring test.] At fixed $d_(*)$, for increasing $x$ the envelope goes from $- 2$ to $- 3$. Its left slope is negative and its right slope positive. Since $x$ increases with $a$, the half-wave radius is a strict local minimum. For a fixed optimal pupil the radial derivative of its quotient equals $- a \/ P$ times the azimuthal integral of $S_z$ on the rim. By the Rayleigh derivative this has the sign of the corresponding $x$ slope for a pure order. The rim therefore carries positive mean axial flux in order $- 2$ and negative mean flux in order $- 3$. Among maximizing mixtures exactly one power fraction in order $- 2$ gives zero rim mean, namely $partial_x b_(- 3) \/ \( partial_x b_(- 3) - partial_x b_(- 2) \)$, by angular orthogonality. The table bounds this fraction strictly between 0.320 and 0.326.

#pagebreak()
#set text(size:12.05pt)
== 6. Exact spectral comparisons
#strong[Series and errors.] Write $n = n_sigma$, $psi_i = w_sigma q^(n + 2 i)$ and $p = n + i + j + 1$. Expanding the two Bessel functions \[6\] and integrating $u$ gives, within each sign, the coefficient of $psi_i ⊗ psi_j$ $ C_(i j) = frac(2 sigma \( - 1 \)^(i + j) x^p, p thin i ! j ! \( n + i \) ! \( n + j \) !) . $ There are no mixed blocks. Keep $i \, j < N$. For $a_i = X^i \/ \( i ! \)^2$, each magnitude is bounded by $7 a_i a_j$ since $2 X^(n + 1) \/ \( \( n + 1 \) \( n ! \)^2 \) < 7$ for $0 lt.eq n lt.eq 6$. Geometric tails give $sum a_i < 6$, $sum i a_i < 10$. The derivative sum in $x$ is below $10^5$ by multiplying the majorant by $p \/ X$ and summing both signs. Since every feature has norm at most one, both omitted indices together cost at most $168 sum_(i gt.eq N) a_i$ in operator norm.

For $x_0$ the programs use $pi = 16 arctan \( 1 \/ 5 \) - 4 arctan \( 1 \/ 239 \)$ and $pi = 4 \( arctan \( 1 \/ 2 \) + arctan \( 1 \/ 3 \) \)$, respectively, by tangent addition. Alternating bounds place both arguments $x_0$ and $x_0 + h_0$ within $10^(- 38)$ of the rational inputs. The first floors coefficients on mesh $10^(- 40)$ and uses $N = 14 \, 19$ with total errors $10^(- 14) \, 10^(- 24)$. The second rounds to nearest on mesh $10^(- 44)$ and uses $N = 13 \, 15 \, 20$ with errors $10^(- 12) \, 10^(- 15) \, 10^(- 25)$. These include the series tail, argument error and at most $2 N^2$ coefficient errors. All inequalities use the adverse shift of the comparison level by the corresponding error.

=== First test · symmetric forms
Let $G$ be the Gram matrix of the features. Products integrate as $\( 1 - sigma t \) \( 1 - tau t \) \( 1 - t^2 \)^j \/ 4$ for integer $j$. In feature coordinates the shifted form is $z G - G C G$ for shifted level $z$. Its negative index counts eigenvalues above $z$ because the complement contributes only zeros to the finite operator. The features are independent. After removing a common power of $q$, the two signs give $\( 1 - t \) U \( t^2 \) + \( 1 + t \) V \( t^2 \)$. Vanishing even and odd parts force both polynomials to vanish.

For a target $z_0$ and error $e$, one negative direction at $z = z_0 + e$ proves the true top value exceeds $z_0$. No negative direction at $z = z_0 - e$ proves the strict upper bound since the error is strictly below $e$. At most one negative direction at $0.0008 - e$ proves the second-value bound.

The first program scales the form by $L = 10^155$. It floors $L G$ entrywise before forming the products and floors the scaled result. With at most 38 features, $\| G_(i j) \| lt.eq 1 \, med \| C_(i j) \| < 200$ and #box[$0 < z < 1$], the row error is bounded by $38 \( 2 + 3 dot.op 200 dot.op 38^2 \) < 10^10$. Adding or subtracting $10^10$ on the diagonal bounds the form in the required direction.

In the first test each symmetric elimination subtracts a rank-one update with entries floored. Adding or subtracting the current dimension on the remaining diagonal bounds the row error. Each pivot contributes its sign to the inertia of the current matrix by congruence. Replacing its Schur complement with a lower bound can only increase the negative index, and an upper bound can only decrease it. Thus even with negative pivots the resulting counts bound the index in the required direction. All pivots are nonzero. A zero upper count or positive lower count suffices.

#pagebreak()
== 7. Independent determinant test and evidence
#strong[Second test.] The other program expands in $q^p t^j$, $p = \| m + 1 \| med mod med 2$, with extra zero coefficients allowed. Write $B_0$ for the resulting coefficient matrix and $H$ for the Gram matrix from integrating $t^(i + j) \( 1 - t^2 \)^p$. At $d = 0$ exact fraction-free elimination on $z H - H B_0 H$ counts signs of ratios of consecutive leading minors. This establishes the second-value bound for all nine orders. Compression transfers it to each smaller domain. At the stepped $x$ the change for the two contenders is at most $100 h_0$. The comparison thresholds exceed 0.00081 after shifting, safely above the second finite eigenvalue including truncation.

The sign of $det \( z I - B_0 H \)$ thus distinguishes zero from one eigenvalue above $z$, since $B_0 H$ is similar to a real symmetric matrix. Scale this matrix difference by $10^95$. Rounding the scaled moments and flooring the product costs at most $10^21$ per entry by the checked absolute row sums of $B_0$ below $10^20$. Complete pivoting chooses the largest computed magnitude $P > 2 R$ for current entry error $R$. Its sign is fixed. A multiplier changes by at most $4 R \/ P$ and has true magnitude at most 3. Hence the next error is bounded by $R + 4 R + 3 R + 1 lt.eq 10 R + 1$, including flooring. Pivot signs and permutation parity give the certified sign.

Indeed, for an entry $v$ in the pivot column and pivot $p$, perturbing both by at most $R$ changes $v \/ p$ by at most $2 R \/ \( P - R \)$ since $\| v \| lt.eq P$. Multiply this difference by a computed row entry of magnitude at most $P$, and charge its perturbation against the true multiplier. This gives the two product errors above.

=== Reproduction and limits
Run the following beside cover.json and compare the output byte for byte with REPLAY.txt.

```
python3 -I -S -O -B replay.py
```

The two Python 3.10+ standard-library programs share the proposed cover and the six target enclosures. Each reconstructs the operator and proves its own comparisons. Each rejects twelve mutations. The numerical inequalities are machine checked. The field reduction, spectral arguments and derivative estimates are written proofs. No proof assistant is required.

#pagebreak()
#set text(size:12.15pt)
== 8. Context and references
#strong[What was known.] Patel \[1\] classified two radius transitions with aperture held at 0.8. At the half-wave radius the winner was $- 3$. Patel \[2\] proved that $- 2$ wins at full aperture, deduced an intermediate tie and left its location and the number of switches open. We use their normalization and Bessel reduction with attribution. The present argument recomputes the spectral comparisons independently of either endpoint certificate.

Teuwen and Urbach \[3\] obtained a compact-operator formulation for electric energy in bounded regions, including disks. Guo et al.~\[4\] studied local axial flow in focused vector vortex beams as aperture and charges vary. Saari and Besieris \[5\] analyzed energy backflow in unidirectional fields. Here the observable is the signed net power through a specified free-space disk, optimized over both polarizations and all forward pupils.

A bounded search of arXiv, Crossref, OpenAlex and the Avon Labs catalog located no earlier proof of this aperture classification or its radius cusp. Priority remains provisional. The result concerns a half-wave disk and a local continuation, with no claim of a global radius minimum, a complete two-parameter diagram, or a detector response.

#set text(size:11.6pt)
#set par(leading:0.58em,spacing:0.82em)
=== References
\[1\] R. Patel. #emph[Sharp Maxwell Disk Backflow Bounds at NA 0.8]. Avon Labs (2026). DOI 10.5281/zenodo.25143776.

\[2\] R. Patel. #emph[Sharp Maxwell disk backflow at full aperture]. Avon Labs (2026). DOI 10.5281/zenodo.25145612, especially §§3 and 7.

\[3\] J. Teuwen and P. Urbach. #emph[On Maximum Focused Electric Energy in Bounded Regions] (2018). arXiv 1801.02450.

\[4\] Guo et al.~#emph[Mechanisms and topological properties of the optical backflow in tightly focused cylindrical vector vortex beams]. Frontiers in Physics (2026). DOI 10.3389/fphy.2026.2015542.

\[5\] P. Saari and I. M. Besieris. #emph[Energy Backflow in Unidirectional Monochromatic and Space--Time Waves]. Photonics 11, 1129 (2024). DOI 10.3390/photonics11121129.

\[6\] NIST Digital Library of Mathematical Functions. Bessel functions, §§10.2 and 10.9. Series, Fourier and Poisson integrals.

#strong[AI assistance.] AI assisted with literature screening, problem selection, derivation, implementation, verification, writing and typesetting. A separate AI system independently reviewed the proof and computations. This preprint has not undergone journal peer review.
