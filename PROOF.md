# One-constraint enclosure on the stepped prism

Use the frozen quarter prism Ω and the x,y exchange invariant subspace V of real H¹(Ω). All integrals use the quarter, including both halves of a diagonal cell. Γ denotes exposed faces other than the axes. Put

    A(u,v) = ∫(D1 ∇u·∇v + a uv) + γ∫Γ uv
    B(u,v) = ∫(D2 ∇u·∇v + b uv) + γ∫Γ uv
    b_k(u,v) = k A(u,v) − (Fv,B⁻¹Su).

Square brackets denote diagonal forms. The material table gives a≥.03, b≥.01, D1≥1.5, D2≥.3. The trace theorem on this connected Lipschitz prism and bounded coefficients give bounded forms. The displayed lower bounds give coercivity with H¹ constants .03 and .01. Lax–Milgram gives the inverses V′→V. The equations are kAu=Fy, By=Su. For k≠0 the weak pairs correspond exactly to eigenvectors of K=A⁻¹FB⁻¹S with y=B⁻¹Su. By Rellich K is compact on invariant L². Testing the scalar solves with the negative part gives positivity. Indeed the left pairing equals minus the energy of that part, while the right pairing is nonnegative.

The fuel set T consists of zones 1–3. Use the single functional m(u)=∫T u. Its squared L² norm is |T|=17700·340 cm³. Write W=ker m and k₀=1021/1000. We prove

    b_k(u,u) ≥ (k−k₀) A[u]     for u∈W.

The proof uses only one constraint. Exploratory two-constraint calculations are outside this certificate.

## Finite index implication

Use τ=5/2, C=(F/τ+τS)/2, E=(F/τ−τS)/2. Symmetry of B⁻¹ gives
(Fu,B⁻¹Su)=‖Cu‖²_B′−‖Eu‖²_B′. Completing squares gives b_k₀(u,u) as the infimum in w∈V of the supremum in Z∈V of

    k₀A[u]+B[w]−2(Cu,w)+2(Eu,Z)−B[Z].

Restrict just Z to the invariant continuous trilinears on aligned boxes. This lowers the supremum. Let hᵢ be side lengths, Vc their product, v₀ and vᵢ± cell and face averages, Δᵢv=vᵢ+−vᵢ−, Jᵢv=vᵢ++vᵢ−−2v₀. On the unit interval take shifted Legendre polynomials P₀=1, P₁=2s−1, P₂=6s²−6s+1. Integration by parts in direction i against these gives derivative moments Δᵢv, Jᵢv, Δᵢv−6 mean(P₁v), in reference coordinates. Orthogonal projection gives the lower bound

    ∫cell |∂ᵢv|² ≥ Vc/hᵢ² ((Δᵢv)² + 3(Jᵢv)² + 5(Δᵢv−6M)²).

Here M=mean(P₁v) in that direction. Integration by parts extends by trace continuity and density. By Neumann cosine expansion the variance integral is ≤ Σᵢ hᵢ²/9.869 ∫cell |∂ᵢv|² since π²>9.869. In fuel take (d,e,η)=(.0034,0,.001), in reflector (.06,.0149,.04). Check (k₀a+d)(b+e)≥C² in every zone. For fluctuations about means the u,w reaction terms thus cost at most d u′²+e w′², and 2Eu′Z′≥−ηu′²−(E²/η)Z′². All mixed mean–fluctuation integrals vanish.

For the actual lower form use the following strengthened comparison.
The constant contributions are

    Vc(k₀a u₀² + b w₀² − 2C u₀ w₀ + 2E u₀ Z₀)
    + γ Σ exposed faces area (k₀ uface² + wface²).

The boundary term follows by Jensen. Include the exact negative trilinear energy, also on the boundary. Share means of each interior face and use conforming nodes for Z. The implementation uses one representative i≥j, with multiplicity two if i>j. On i=j the x-low and y-low face variables are distinct. One is free where symmetry would identify them. Every invariant H¹ pair has admissible means in this enlarged space by setting them equal. No extra equality is needed to deduce a bound for that subset. For Z all transposed nodes coincide. In particular a diagonal box contributes its entire volume exactly once.

## Stronger local element used for the scalar certificate

Retain Mᵢ(v)=mean(P₁(sᵢ)v) for both v=u,w in all three directions. Write
Πv=v₀+3ΣᵢMᵢ(v)P₁(sᵢ). This is the local L² projection. Only the residual v−Πv is now charged for fluctuations. In the reaction and coupling terms add back the exact projected linear contributions

    3 Vc Σᵢ [k₀a Mᵢ(u)²+b Mᵢ(w)²−2C Mᵢ(u)Mᵢ(w)+2E Mᵢ(u)Mᵢ(Z)].

Keep −Bcell[Z] exactly and subtract (E²/η)∫(Z−ΠZ)². For each direction Mᵢ(Z) is the high-minus-low nodal sum divided by 24. For either positive field, the residual variance is at most that of v−Σᵢ(Δᵢv/2)P₁(sᵢ) because projection minimizes error. Anisotropic Poincaré applied to this comparison function charges only ∂ᵢv−Δᵢv/hᵢ. The mean derivative is Δᵢv/hᵢ. Thus for (D,L)=(k₀D1,d+η) or (D2,e) the positive part after charging the variance is bounded below by the sum of

    Vc { D/hᵢ² (Δᵢv)² + (D/hᵢ²−L/9.869)[3(Jᵢv)²+5(Δᵢv−6Mᵢ(v))²] }.

Indeed the remaining derivative has the same P₁,P₂ moments as before. This proves the improvement in H¹. Writing wᵤ,w_w for the two adjusted coefficients in parentheses, each pair of moments has positive pivot block per unit volume

    [180 wᵤ+3k₀a    −3C      ]
    [−3C            180 w_w+3b].

Both diagonals and the determinant are checked exactly in the rational matrix builders. The coupling column of the linear term for u is −30 wᵤ Δᵢu +3E Mᵢ(Z), for w it is −30 w_w Δᵢw. Local condensation subtracts the contraction with the inverse block. Its positive pivots do not change the negative index.

Add 2λ m(u)/400000, integrated by the fuel cell means. Restore the positive moment blocks conceptually before splitting off Z. In the exact matrix the negative Z energy and the additional negative variance give a strictly negative block on the N_Z independent nodes. Completing squares splits off N_Z negative directions and leaves the maximum in Z. The border is unchanged. Choose m(u)/400000 as a coordinate s (the functional is nonzero on fuel means). All terms containing s except 2λs can be absorbed into λ by a linear shear, leaving a hyperbolic plane and the form restricted to s=0. Thus an upper bound N_Z+1 on the negative index forces this restriction to be nonnegative. For true means satisfying m=0 this proves the required lower bound at k₀ after taking the supremum and infimum in the order above. Adding (k−k₀)A gives the general statement.



## Integer lower forms

Use n=3 subdivisions per 10 cm horizontally and 4 per 20 cm vertically, k₀=1.021. The computational border is m/400000, an invertible rescaling. A 23-variable volume block and each exposed-face block are separately formed in fractions. Multiply by 2³⁶, floor and subtract 23 on every diagonal, dominating the error by its maximum absolute row sum. Reflection, duplication and assembly are congruences and sums preserving this lower order. In A a spare zero coordinate for the second multiplier is carried last. Ignore its diagonal in the result and take the principal submatrix on the actual coordinates. Equivalently every intermediate true multiplier diagonal receives the same or greater compensation with the spare coordinate present. No pivot uses that spare coordinate.

Verifier A uses binary64 as integer storage. For a pivot d and p trailing entries, compute aⱼ/d, multiply by aₖ, round to nearest integer, subtract and deduct p additional units on each affected diagonal. The panel size is 64. Each pivot updates the rest of the panel immediately. Outside the panel the off-diagonal updates are deferred and the diagonal compensations are booked first. These subtractions commute because none of those entries supplies a pivot column until the panel has finished. The result is a sequence of scalar lower Schur steps.

The binary64 assumptions are ordinary round-to-nearest IEEE arithmetic, no fast math or contraction. Assembly and panel input integer magnitudes are below 2⁵², checked on construction and after each front. For each trailing j the running sum of |fl(fl(aⱼ/d) aⱼ)|+2 across a panel is checked below 2⁵⁰. Inputs to the division are integral, with nonzero pivot and no exponent-range issue. With unit roundoff 2⁻⁵³ and at most 64 terms the exact sum of aⱼ²/|d| is below 1.001·2⁵⁰ (even 200 factors of 1±2⁻⁵³ suffice). Cauchy bounds the absolute quotient sum for any pair by the same number. Thus each division–multiplication incurs error at most 1.001·2⁵⁰·((1+2⁻⁵³)²−1)<0.26, and integer rounding adds at most 0.5. Inductively, starting with magnitudes below 2⁵², all intermediate integer subtractions are exact below 2⁵³, since even adding the whole panel budget and 64 times the maximum front size 8216 stays below that limit. Pivot-column magnitudes are checked again. The replay checks every trailing lower-triangle entry below 2⁵² at each panel boundary, so the same induction starts at the next panel.

The symmetric error of an update has row sums ≤p in absolute value before compensation. Thus the computed trailing matrix is lower in quadratic-form order than the true Schur complement at that step, for either pivot sign. Congruence removes a pivot, adding its sign count to the remaining index. A lower form has at least as many negatives. Induction therefore gives an upper bound on the exact index. The final mass pivot is positive. The final mass coordinate contributes no negative direction.


Verifier B instead constructs 29 coordinates per volume, then eliminates six moments one at a time in exact fractions. It uses the same floor-minus-23 rule at scale 2⁴¹, without a spare, and reverses the traversal and changes local pivot order. It updates one triangle of a symmetric block. For a pivot d, let r=floor(2⁵⁶ aⱼ/d), by signed division with a remainder correction. The stored quotient is floor(r aₖ/2⁵⁶) by arithmetic right shift in C++20. Since |aₖ|<2⁵⁶, the absolute entry error is strictly less than 2. Hence deducting 2p on the diagonal suffices. The panel width is 48. Products use signed 128-bit integers, |r|<2⁶² is checked before narrowing, and the shifted results have magnitude at most 2⁶². All signed additions and subtractions in the optimized integer programs are compiled with overflow trapping. Both implementations free child fronts immediately, retain packed triangles, and discard eliminated columns. No external spill is needed.

Both accepted counts are 89,013 for each law, on 770,205 active coordinates including the border. There are 89,012 trilinear nodes. The count is an upper bound for the unrounded form. The splitting gives the reverse bound. There is no assumption concerning the second eigenvalue.

## Restricted scalar equation

Choose trials x,p,y,q in V, with m(x),m(p)>0. Write

    r = cAx−Fy,   s = cAp−Sq,   t = By−Sx,   v = Bq−Fp,
    M = A(x,p),   H = cM − (Fy,p) + B(y,q) − (Sx,q).

Use the same letters for residuals and upper bounds on their dual norms when the meaning is clear. Substitution gives b_c(x,p)−H=−⟨v,B⁻¹t⟩ of modulus at most tv. Set g=c−k₀ and δ=k−c. For D=g+δ>0, Lax–Milgram on W gives a unique e∈W with b_k(x+e,W)=0. Subtraction bounds the change in e from k′ to k in A norm by |k−k′| ‖x+e(k′)‖_A/D. Thus J(k)=b_k(x+e,p) is continuous. Its zero gives a nonzero solution (moment m(x)) since V=W+span(p). Conversely any real eigenvalue above k₀ has a real eigenvector, taking a real or imaginary part as necessary. Its moment cannot vanish by coercivity. Normalize the moment to m(x) and use uniqueness of e to obtain J=0.

For u∈V the squared restricted A dual norm of A(u,·) is at most A[u]−.03 m(u)²/|T|. Indeed in the .03 reaction part on fuel subtract the mean of u, preserving the pairing with W, then apply Cauchy. Zonewise F²≤2.76² ab and S²≤4ab, with equality for the S bound in zone 4.

For each residual αLU−C₀V take a piecewise polynomial vector Q with shared coordinate normal traces, zero normal on the axes and Q·n=−αγU on Γ. Then Q belongs to H(div) by summing cellwise integration by parts. Interior traces cancel on every face including jumps and rod tips. Edges and vertices carry no extra term. The squared dual norm is bounded by

    Σcells ∫ ( |αDg∇U−Q|²/Dg + |αa_g U−C₀V−div Q|²/a_g )

by weighted Cauchy–Schwarz and the nonnegative Robin energy, with a_g=a,b respectively and α=c,1. No second derivatives of the solution are assumed.

## Sharpening the thermal residual estimate

Write r_g,r_d for square roots of gradient and divergence contributions of the fast right residual, and use analogous t,s,v subscripts. For z=B⁻¹(Fw) and J=2.76‖√a w‖₂, the equation gives

    ‖√D2 ∇z‖² + ‖√b z‖² ≤ J ‖√b z‖.

Thus the two norms are bounded respectively by J/2 and J. For z=B⁻¹(Sw) use 2 instead of 2.76. Inserting in the thermal residual and grouping the fast gradient and reaction contributions by Cauchy gives valid smaller bounds

    R² = r_g² + (r_d + 2.76(t_g/2+t_d))²
    P² = s_g² + (s_d + 2(v_g/2+v_d))².

Still use the full t and v in the product tv. 

## Signed correction, using the same single constraint

This additional test uses the same fields, k₀, centre and coercivity bound. It can reduce the width without a finer mesh. Let ℛ=b_c(x,·) and ℙ=b_c(·,p), restricted to W. Use σ=+1 or −1. Compute an upper bound Nσ on ‖ℛ+σℙ‖ and set

    Lσ²=A[x]+A[p]+2σM−.03(m(x)+σm(p))²/(17700·340).

For the signed fast gradient residual take the norm of the sum of the gradient defects with sign σ, denoted fσ. For the thermal gradient take the norm of the right defect plus σ(4/27) times the left defect, denoted tσ. Both use the same diffusion weighting as before. On fuel S=(4/27)F. Off fuel F=0. Thus the thermal part applied to a test w is the sum of two terms. The first is the combined thermal functional applied to B⁻¹(Fw). The second is σ times the left thermal functional applied to B⁻¹(1_{Ω∖T}Sw). This follows by adding and subtracting the fuel part of the second inverse. The two sources involve disjoint portions of the fast reaction norm. Apply the preceding gradient estimate to each and Cauchy in these two portions. A valid choice is

    Uσ=2.76(tσ/2+t_d+(4/27)v_d),  V*=2(v_g/2+v_d),
    Nσ²=fσ²+(r_d+s_d+√(Uσ²+V*²))².

Let ℛₖ,ℙₖ be the corresponding functionals at k. Then ‖ℛₖ+σℙₖ‖≤Nσ+|δ|Lσ. The correction e satisfies ℛₖ(e)=−b_k(e,e)≤−D‖e‖²_A. Hence

    ℙₖ(e) ≥ −(N₊+|δ|L₊)²/(4D)
    ℙₖ(e) ≤  (N₋+|δ|L₋)²/(4D).

For the first inequality write ℙₖ(e)=(ℙₖ+ℛₖ)(e)−ℛₖ(e) and minimize a quadratic. For the second write ℙₖ(e)=(ℙₖ−ℛₖ)(e)+ℛₖ(e) and maximize. At δ=σdσ check

    0<dσ<g,  4(g+σdσ)(dσ M+σH−tv)−(Nσ+dσ Lσ)²>0.

These give the required signs. For σ=+1 the polynomial in d has linear coefficient 4(Mg+H−tv)−2N₊L₊ and quadratic coefficient 4M−L₊². Both are positive in each run, so no larger real root is possible. This argument allows unequal distances to the two endpoints.


The computed endpoint tests replace M and σH−tv by lower bounds, Nσ and Lσ by upper bounds. The gap and ticks are exact. Positive gaps and nonnegative norms make all substitutions safe. Both tests are strict. Continuity now gives a positive root between the endpoints. No root count inside is required.

The root is positive, so the spectral radius is positive. Krein–Rutman for a compact positive operator on the L² Banach lattice gives a nonnegative eigenvector at the real radius. Consequently the radius lies inside the interval. Even extension across axes and the exchange symmetry give a full-core weak solution by averaging test functions over the eight symmetries. Conversely the full operator is also compact positive and has positive radius by extension. Averaging its nonnegative Perron vector gives a nonzero invariant vector at that radius. This proves equality and excludes any larger full-core eigenvalue even in modulus beyond the upper endpoint. No simplicity or spectral-gap assumption enters.


## Strict ordering without mesh separation

On the invariant L² space let h≥0 be a nonzero eigenvector of the compact positive adjoint K* = S B⁻¹ F A⁻¹ at the same positive radius k. This exists by Krein–Rutman. Then p=A⁻¹h and q=B⁻¹Fp satisfy k A p=S q and B q=F p. At γ′>γ take the nonnegative Perron pair x′, y′, with k′ A′ x′=F y′ and B′ y′=S x′. Here and below a prime changes only the boundary law. Invariant equations extend to arbitrary quarter tests by averaging. Testing each pair with its counterpart gives

    k A(x′,p) = (S x′,q) = B′(y′,q)
              = (F p,y′) + (γ′−γ) ∫Γ y′q
              = k′ A(x′,p) + (γ′−γ) ∫Γ (k′x′p+y′q).

All four functions are nonnegative by the weak maximum principle. Each fast field is nonzero. Weak Harnack for nonnegative supersolutions of uniformly elliptic divergence-form equations with bounded nonnegative zero-order coefficient gives strict interior positivity almost everywhere, propagating from a ball of positive integral by a chain of interior balls on the connected domain. Both thermal sources are then nonzero (F is positive on fuel), giving the same conclusion for q and y′. In particular A(x′,p)=(h,x′)>0. Nonnegativity passes to traces by truncation.

For strict boundary positivity it suffices to work on a smaller open disk strictly inside the bottom face, in homogeneous reflector. There all equations have constant principal and reaction coefficients and flat homogeneous Robin data with constant coefficients. Local elliptic boundary regularity gives H² on smaller half-balls from L² right sides. Iteration on the coupled system gives smoothness up to the open disk. Equivalently first take tangential difference quotients with cutoffs, using the Robin energy, then recover normal second derivatives from each equation, iterating on smaller disks. The pointwise strong minimum principle gives positivity in the interior there. At any boundary zero the Hopf boundary point lemma applied on an interior tangent ball gives strictly negative outward derivative, contradicting the homogeneous Robin condition at zero. Thus both terms in the integral are strictly positive on a patch of positive surface measure. This reasoning requires no edge regularity. Consequently

    k(γ)−k(γ′) = (γ′−γ) ∫Γ (k′x′p+y′q) / Aγ(x′,p) > 0.

This proves k(0.4692)>k(1/2), without certifying a numerical lower bound on the shift.

## Exact 3D flux and integration

For each of (x,p,y,q), use continuous tensor Q₂ interpolation of shared values with denominator 2³⁶, including diagonal symmetry checks. Let Pⱼ be shifted Legendre polynomials with Pⱼ(1)=1. Transform each direction at the left, midpoint and right nodes by the matrix with rows (1,4,1), (−3,0,3), (2,−4,2), divided by 6. The modal denominator is W₀=216·2³⁶. Write α=c for x,p and 1 for y,q, and the respective sources as Fy, Sq, Sx, Fp. All operations below are on full boxes. Each interior face has a single coordinate-oriented normal-component polynomial of transverse degrees ≤2 with denominator W₀. Its proposal averages the two raw coordinate derivatives times αDg and adds a graph-potential difference to the mean coefficient. The graph solve is untrusted. A stores this polynomial once, verifies both nodal-interpolant traces and checks both endpoints of the reconstructed normal polynomial. B evaluates it in local outward order from each side and compares every resulting coordinate-normal integer. In coordinate orientation, add to the mean the term hᵢ(φlow−φhigh) times 1 horizontally or 1/4 vertically. Potential ticks are 2⁻⁴⁴. Round the sum once to the nearest 1/W₀ with ties away from zero. Reversing the cell order and the direction signs preserves this integer. Both implementations compare the two polynomial field traces exactly. Axis traces vanish. On exposed faces the component is −sign·αγU with sign the outward normal coordinate. Here U is the trial field. Exterior multiplication uses the exact decimal inputs.

For each triple of modes ν take the source defect Zν=(αa_g U−C₀V)ν. Subtract (Hᵢ−Lᵢ)/hᵢ for every direction with νᵢ=0, using the other two indices on the high and low traces. Call the remainder Rν. For ν≠0 distribute Rν among directions with νᵢ>0 in proportion to weights (4,4,1), obtaining contributions Tᵢν to physical ∂ᵢQᵢ. For each fixed transverse pair, suppress it in the notation and form

    q₂=hᵢ Tᵢ₁/6,  q₃=hᵢ Tᵢ₂/10,
    q₀=(Hᵢ+Lᵢ)/2−q₂,  q₁=(Hᵢ−Lᵢ)/2−q₃.

These four modal coefficients define the component of degree (3,2,2) in directional order. Its endpoint values are exactly Lᵢ,Hᵢ. Since P₁′=2, P₂′=6P₁ and P₃′=2+10P₂, differentiation divides by hᵢ and gives the prescribed terms. Summation cancels every nonconstant defect. R₀ is retained. The piecewise vector therefore has distributional divergence in L² as proved above.

For the integer bookkeeping let G=W₀·10¹⁴ and Z₀=20n·30·360 where h=(10,10,20)/n. Face denominators divide G, Rν has denominator 20G, and the four gradient defect coefficients have denominator G Z₀. The possible nonzero weight sums are 1,4,5,8,9, all dividing 360. The degree 2,3 defects have signs opposite q₂,q₃, which is immaterial when squaring a component or the corresponding signed combination. On each cell integrate by modal weights 1/∏(2νᵢ+1) times volume, or the analogous area rule. The energy and coupling products are accumulated exactly. For each residual numerator take its absolute value, divide by the indicated power of two and round **up** to an integer before squaring. Restore the corresponding scale in the rational sum. The shifts are 48 for R₀, 66 for individual and signed fast gradient defects and 71 for the combination 27 times the right thermal gradient defect plus σ4 times the left. Divide the latter norm by 27. Signed 128-bit accumulators are split by thread, zone, term and modal weight. The build traps signed overflow. Python arbitrary integers and fractions combine the sums. In the logs, row types 0 and 1 are fuel masses and undifferentiated products, 2 and 3 first directional modes, 4 and 5 Robin traces, 6 divergence, 7 gradient, 8 second directional modes (even weight key means axial), 9 and 10 the plus and minus combinations. All residual bounds include all cells. The dual estimates need no smoothness across tips, corners or other material interfaces.


## Numerical interface to Lean

A uses upper square roots (integer square root on a 10⁻⁴⁰ grid plus one unit). B encloses the same exact weighted integers with 256-bit Arb and demands unambiguous rounding. For each law and mesh both supply one line of bounds.tsv. The first six entries give gamma times 10⁴, n, k₀ times 1000, and c, lower, upper in 10⁻¹⁰ ticks. The remaining seven are M down, then σH−tv down, Nσ up and Lσ up for minus and then plus, in 10⁻¹⁶ units. A bisects and B solves the quadratic. Both verify the adjacent failing tick. Lean checks strict margins, positivity of the upper-ray coefficients and shrink from these data.

The Lean proofs are integer algebra on cleared numerators, local coefficient tests and abstract implications. In expansion take the scaled slope and offset four times their physical values, both factors equal, and the extra offset zero. In signedCorrection take R as the right action on e and action as −σ times the left action. The theorem restrictedSchur models the decomposition and uniqueness through supplied hypotheses. The analytic passage to real spaces, IVT, the spectral theorems, PDE regularity, the inertia comparison and external numerical computations remain outside the kernel. The named integerInertia and cellSums hypotheses in externalBridge identify the external obligations. The PDE enclosure is computer-assisted.
