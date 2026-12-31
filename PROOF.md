# One-constraint enclosure and quantitative Robin shift on the stepped prism

Use the frozen quarter prism Ω and the x,y exchange invariant subspace V of real H¹(Ω). All integrals use the quarter, including both halves of a diagonal cell. Γ denotes exposed faces other than the axes. Put

    Aγ(u,v) = ∫(D1 ∇u·∇v + a uv) + γ∫Γ uv
    Bγ(u,v) = ∫(D2 ∇u·∇v + b uv) + γ∫Γ uv
    b_{k,γ}(u,v) = k Aγ(u,v) − (Fv,Bγ⁻¹Su),

omitting the subscript γ when a single Robin law is fixed. Square brackets denote diagonal forms, and A₀[u]=∫(D1|∇u|²+a u²) denotes the volume-only fast-group energy (without the fast-group Robin boundary term). The material table gives a≥.03, b≥.01, D1≥1.5, D2≥.3. The trace theorem on this connected Lipschitz prism and bounded coefficients give bounded forms. The displayed lower bounds give coercivity with H¹ constants .03 and .01. Lax–Milgram gives the inverses V′→V. The equations are kAu=Fy, By=Su. For k≠0 the weak pairs correspond exactly to eigenvectors of K=A⁻¹FB⁻¹S with y=B⁻¹Su. By Rellich K is compact on invariant L². Testing the scalar solves with the negative part gives positivity. Indeed the left pairing equals minus the energy of that part, while the right pairing is nonnegative.

The fuel set T consists of zones 1–3. Use the single functional m(u)=∫T u. Its squared L² norm is |T|=17700·340 cm³. Write W=ker m and k₀=1021/1000. We prove the strengthened reserved-boundary-energy coercivity bound

    b_{k,γ}(u,u) ≥ (k−k₀) Aγ[u] + k₀ γ ‖Tr u‖²_{L²(Γ)}     for u∈W.

In particular, dropping the nonnegative boundary term recovers b_{k,γ}(u,u) ≥ (k−k₀) Aγ[u] for the four eigenvalue enclosures, while retaining k₀ γ ‖Tr u‖²_{L²(Γ)} yields direct boundary-trace error bounds for the quantitative Robin shift theorem without mesh refinement. The proof uses only one constraint. Exploratory two-constraint calculations are outside this certificate.

## Finite index implication with reserved fast-group boundary energy

Use τ=5/2, C=(F/τ+τS)/2, E=(F/τ−τS)/2. Symmetry of Bγ⁻¹ gives
(Fu,Bγ⁻¹Su)=‖Cu‖²_{Bγ′}−‖Eu‖²_{Bγ′}. Split Aγ[u]=A₀[u]+γ‖Tr u‖²_{L²(Γ)}. Because the fast-group Robin term k₀γ‖Tr u‖²_{L²(Γ)} is independent of w and Z, completing squares gives b_{k₀,γ}(u,u) − k₀γ‖Tr u‖²_{L²(Γ)} as the infimum in w∈V of the supremum in Z∈V of

    k₀A₀[u]+Bγ[w]−2(Cu,w)+2(Eu,Z)−Bγ[Z].

Restrict just Z to the invariant continuous trilinears on aligned boxes. This lowers the supremum. Let hᵢ be side lengths, Vc their product, v₀ and vᵢ± cell and face averages, Δᵢv=vᵢ+−vᵢ−, Jᵢv=vᵢ++vᵢ−−2v₀. On the unit interval take shifted Legendre polynomials P₀=1, P₁=2s−1, P₂=6s²−6s+1. Integration by parts in direction i against these gives derivative moments Δᵢv, Jᵢv, Δᵢv−6 mean(P₁v), in reference coordinates. Orthogonal projection gives the lower bound

    ∫cell |∂ᵢv|² ≥ Vc/hᵢ² ((Δᵢv)² + 3(Jᵢv)² + 5(Δᵢv−6M)²).

Here M=mean(P₁v) in that direction. Integration by parts extends by trace continuity and density. By Neumann cosine expansion the variance integral is ≤ Σᵢ hᵢ²/9.869 ∫cell |∂ᵢv|² since π²>9.869. In fuel take (d,e,η)=(.0034,0,.001), in reflector (.06,.0149,.04). Check (k₀a+d)(b+e)≥C² in every zone. For fluctuations about means the u,w reaction terms thus cost at most d u′²+e w′², and 2Eu′Z′≥−ηu′²−(E²/η)Z′². All mixed mean–fluctuation integrals vanish.

For the actual reserved-energy lower form use the following strengthened comparison. The constant contributions are

    Vc(k₀a u₀² + b w₀² − 2C u₀ w₀ + 2E u₀ Z₀)
    + γ Σ exposed faces area wface².

Notice that only the fast-group Robin face term k₀γ area uface² is omitted from the auxiliary certificate; the thermal Robin term γ area wface² (by Jensen) and the exact negative trilinear boundary energy −γ∫_face Z² remain unchanged. The fast-group face means on exposed faces remain coupled through the interior gradient terms. Share means of each interior face and use conforming nodes for Z. The implementation uses one representative i≥j, with multiplicity two if i>j. On i=j the x-low and y-low face variables are distinct. One is free where symmetry would identify them. Every invariant H¹ pair has admissible means in this enlarged space by setting them equal. No extra equality is needed to deduce a bound for that subset. For Z all transposed nodes coincide. In particular a diagonal box contributes its entire volume exactly once.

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

Add 2λ m(u)/400000, integrated by the fuel cell means. Restore the positive moment blocks conceptually before splitting off Z. In the exact matrix the negative Z energy and the additional negative variance give a strictly negative block on the N_Z independent nodes. Completing squares splits off N_Z negative directions and leaves the maximum in Z. The border is unchanged. Choose m(u)/400000 as a coordinate s (the functional is nonzero on fuel means). All terms containing s except 2λs can be absorbed into λ by a linear shear, leaving a hyperbolic plane and the form restricted to s=0. Thus an upper bound N_Z+1 on the negative index forces this restriction to be nonnegative. For true means satisfying m=0 this proves b_{k₀,γ}(u,u) − k₀γ‖Tr u‖²_{L²(Γ)} ≥ 0 after taking the supremum and infimum in the order above. Restoring k₀γ‖Tr u‖²_{L²(Γ)} and adding (k−k₀)Aγ[u] gives the strengthened coercivity bound

    b_{k,γ}(u,u) ≥ (k−k₀)Aγ[u] + k₀γ‖Tr u‖²_{L²(Γ)}     for all u∈W.

## Integer lower forms

Use n=3 subdivisions per 10 cm horizontally and 4 per 20 cm vertically, k₀=1.021. The computational border is m/400000, an invertible rescaling. A 23-variable volume block and each exposed-face block (with fast-group Robin omitted) are separately formed in fractions. Multiply by 2³⁶, floor and subtract 23 on every diagonal, dominating the error by its maximum absolute row sum. Reflection, duplication and assembly are congruences and sums preserving this lower order. In A a spare zero coordinate for the second multiplier is carried last. Ignore its diagonal in the result and take the principal submatrix on the actual coordinates. Equivalently every intermediate true multiplier diagonal receives the same or greater compensation with the spare coordinate present. No pivot uses that spare coordinate.

Verifier A uses binary64 as integer storage. For a pivot d and p trailing entries, compute aⱼ/d, multiply by aₖ, round to nearest integer, subtract and deduct p additional units on each affected diagonal. The panel size is 64. Each pivot updates the rest of the panel immediately. Outside the panel the off-diagonal updates are deferred and the diagonal compensations are booked first. These subtractions commute because none of those entries supplies a pivot column until the panel has finished. The result is a sequence of scalar lower Schur steps.

The binary64 assumptions are ordinary round-to-nearest IEEE arithmetic, no fast math or contraction. Assembly and panel input integer magnitudes are below 2⁵², checked on construction and after each front. For each trailing j the running sum of |fl(fl(aⱼ/d) aⱼ)|+2 across a panel is checked below 2⁵⁰. Inputs to the division are integral, with nonzero pivot and no exponent-range issue. With unit roundoff 2⁻⁵³ and at most 64 terms the exact sum of aⱼ²/|d| is below 1.001·2⁵⁰ (even 200 factors of 1±2⁻⁵³ suffice). Cauchy bounds the absolute quotient sum for any pair by the same number. Thus each division–multiplication incurs error at most 1.001·2⁵⁰·((1+2⁻⁵³)²−1)<0.26, and integer rounding adds at most 0.5. Inductively, starting with magnitudes below 2⁵², all intermediate integer subtractions are exact below 2⁵³, since even adding the whole panel budget and 64 times the maximum front size 8216 stays below that limit. Pivot-column magnitudes are checked again. The replay checks every trailing lower-triangle entry below 2⁵² at each panel boundary, so the same induction starts at the next panel.

The symmetric error of an update has row sums ≤p in absolute value before compensation. Thus the computed trailing matrix is lower in quadratic-form order than the true Schur complement at that step, for either pivot sign. Congruence removes a pivot, adding its sign count to the remaining index. A lower form has at least as many negatives. Induction therefore gives an upper bound on the exact index. The final mass pivot is positive. The final mass coordinate contributes no negative direction.

Verifier B instead constructs 29 coordinates per volume, omits the fast-group Robin entry on exposed faces, and eliminates six moments one at a time in exact fractions. It uses the same floor-minus-23 rule at scale 2⁴¹, without a spare, and reverses the traversal and changes local pivot order. It updates one triangle of a symmetric block. For a pivot d, let r=floor(2⁵⁶ aⱼ/d), by signed division with a remainder correction. The stored quotient is floor(r aₖ/2⁵⁶) by arithmetic right shift in C++20. Since |aₖ|<2⁵⁶, the absolute entry error is strictly less than 2. Hence deducting 2p on the diagonal suffices. The panel width is 48. Products use signed 128-bit integers, |r|<2⁶² is checked before narrowing, and the shifted results have magnitude at most 2⁶². All signed additions and subtractions in the optimized integer programs are compiled with overflow trapping. Both implementations free child fronts immediately, retain packed triangles, and discard eliminated columns. No external spill is needed.

Both accepted counts for the reserved-boundary-energy form are 89,013 for each law, on 770,205 active coordinates including the border, with strictly positive final border pivots (A: 4186884278 at 0.4692 and 4186018000 at 1/2; B: 147636636947 at 0.4692 and 147610415738 at 1/2). There are 89,012 trilinear nodes. The count is an upper bound for the unrounded form. The splitting gives the reverse bound. There is no assumption concerning the second eigenvalue.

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

## Quantitative Robin shift without mesh separation

Set γ=0.4692=1173/2500 and γ′=1/2, so γ′−γ=77/2500>0. On the invariant L² space let h≥0 be a nonzero eigenvector of the compact positive adjoint Kγ* = S Bγ⁻¹ F Aγ⁻¹ at the positive radius k=k(γ). This exists by Krein–Rutman. Then p*=Aγ⁻¹h and q*=Bγ⁻¹Fp* satisfy k Aγ p*=S q* and Bγ q*=F p*, hence b_{k,γ}(w,p*)=0 for all w∈V. At γ′ take a nonnegative nonzero Perron pair (x′*,y′*) at k′=k(γ′), solving k′ Aγ′ x′*=F y′* and Bγ′ y′*=S x′*, hence b_{k′,γ′}(x′*,w)=0 for all w∈V. Invariant equations extend to arbitrary quarter tests by averaging. Testing each pair with its counterpart gives

    k Aγ(x′*,p*) = (S x′*,q*) = Bγ′(y′*,q*)
                 = (F p*,y′*) + (γ′−γ) ∫Γ y′* q*
                 = k′ Aγ(x′*,p*) + (γ′−γ) ∫Γ (k′ x′* p* + y′* q*).

All four functions are nonnegative by the weak maximum principle. Each fast field is nonzero. Weak Harnack for nonnegative supersolutions of uniformly elliptic divergence-form equations with bounded nonnegative zero-order coefficient gives strict interior positivity almost everywhere, propagating from a ball of positive integral by a chain of interior balls on the connected domain. Both thermal sources are then nonzero (F is positive on fuel), giving the same conclusion for q* and y′*. In particular m(x′*)>0, m(p*)>0, and Aγ(x′*,p*)=(h,x′*)>0. Nonnegativity passes to traces by truncation, so ∫Γ y′* q* ≥ 0. Consequently

    k(γ)−k(γ′) = (γ′−γ) ∫Γ (k′ x′* p* + y′* q*) / Aγ(x′*,p*)
               ≥ (γ′−γ) k′_lo ∫Γ x′* p* / Aγ(x′*,p*).

Now use the fine-mesh (n=16) trial fields x′ at γ′=1/2 and p at γ=0.4692. Because m(x′)>0 and m(p)>0, rescale the positive Perron pairs by positive scalars so that m(x′*)=m(x′) and m(p*)=m(p). Then eₓ := x′*−x′ ∈ W and eₚ := p*−p ∈ W. Testing the true equations against eₓ and eₚ gives

    b_{k′,γ′}(eₓ,eₓ) = −b_{k′,γ′}(x′,eₓ) ≤ R′_tot ‖eₓ‖_{Aγ′},
    b_{k,γ}(eₚ,eₚ)   = −b_{k,γ}(eₚ,p)    ≤ P_tot  ‖eₚ‖_{Aγ},

where R′_tot = R′ + max(c′−k′_lo, k′_hi−c′) L_{x′} and P_tot = P + max(c−k_lo, k_hi−c) Lₚ, using the sharpened residual bounds R′, P and restricted dual-norm bounds L_{x′}² = Aγ′[x′]−.03 m(x′)²/|T|, Lₚ² = Aγ[p]−.03 m(p)²/|T|. By the reserved-boundary-energy coercivity bound,

    (k′_lo−k₀)‖eₓ‖²_{Aγ′} + k₀γ′‖Tr eₓ‖²_{L²(Γ)} ≤ R′_tot ‖eₓ‖_{Aγ′},
    (k_lo−k₀)‖eₚ‖²_{Aγ}   + k₀γ ‖Tr eₚ‖²_{L²(Γ)} ≤ P_tot  ‖eₚ‖_{Aγ}.

For any a>0, b≥0, u,t,R≥0, the inequality a u² + b t² ≤ R u implies 4 a b t² ≤ R² and a u² ≤ R u (proved by completing the square: 4ab t² ≤ 4a(Ru−au²) = R²−(R−2au)² ≤ R²; formalized on integers in Lean as `reservedTraceBound`), and hence u ≤ R/a by dividing the nonnegative real variable u. Hence

    ‖eₓ‖_{Aγ′} ≤ R′_tot / (k′_lo−k₀) ≤ 10.5693906475980542,
    ‖eₚ‖_{Aγ}  ≤ P_tot  / (k_lo−k₀)  ≤ 10.0680544227615614,
    ‖Tr eₓ‖_{L²(Γ)} ≤ R′_tot / (2√((k′_lo−k₀)k₀γ′)) ≤ 0.6640253808982425,
    ‖Tr eₚ‖_{L²(Γ)} ≤ P_tot  / (2√((k_lo−k₀)k₀γ))   ≤ 0.6531358513003802.

To bound ∫Γ x′* p* = ⟨Tr x′+Tr eₓ, Tr p+Tr eₚ⟩_{L²(Γ)} from below, apply the unconditional two-ball inner-product inequality: for any vectors u,v,e₁,e₂ in a real Hilbert space with ‖e₁‖≤r₁, ‖e₂‖≤r₂ and any scalar θ>0,

    ⟨u+e₁, v+e₂⟩ = ⟨u,v⟩ + ⟨e₁,v⟩ + ⟨u+e₁,e₂⟩
                 ≥ ⟨u,v⟩ + ⟨e₁,v⟩ − r₂‖u+e₁‖
                 ≥ ⟨u,v⟩ + ⟨e₁,v⟩ − (r₂/(2θ))(‖u+e₁‖² + θ²)
                 ≥ ⟨u,v⟩ − (r₂/(2θ))(‖u‖² + r₁² + θ²) + ⟨e₁, v − (r₂/θ)u⟩
                 ≥ ⟨u,v⟩ − (r₂/(2θ))(‖u‖² + r₁² + θ²) − r₁‖v − (r₂/θ)u‖,

using Cauchy–Schwarz twice and (‖u+e₁‖−θ)²≥0 (formalized in cleared-denominator form as `twoBallInnerProduct`). Taking u=Tr x′, v=Tr p, r₁=rₓ, r₂=rₚ and θ=3/4 clears denominators to

    24 ∫Γ x′* p* ≥ 24 ∫Γ x′p − rₚ(16‖Tr x′‖² + 16 rₓ² + 9) − 8 rₓ ‖3 Tr p − 4 rₚ Tr x′‖,

where ‖3 Tr p − 4 rₚ Tr x′‖² = 9‖Tr p‖² − 24 rₚ ∫Γ x′p + 16 rₚ² ‖Tr x′‖². Both independent cross-law integrators compute ∫Γ x′p = 5.1849041677046192… and confirm exact self-consistency of ‖Tr x′‖² and ‖Tr p‖² with the single-law residual logs, yielding

    ∫Γ x′* p* ≥ 2.2760207817660502.

For the positive denominator, since γ < γ′ we have Aγ[x′*] ≤ Aγ′[x′*], so Cauchy–Schwarz and the triangle inequality give

    0 < Aγ(x′*,p*) ≤ ‖x′*‖_{Aγ}‖p*‖_{Aγ} ≤ ‖x′*‖_{Aγ′}‖p*‖_{Aγ}
                   ≤ (‖x′‖_{Aγ′} + ‖eₓ‖_{Aγ′})(‖p‖_{Aγ} + ‖eₚ‖_{Aγ})
                   ≤ 47551.1466306757407224.

Combining all outward-rounded bounds (exact fractions in A, 256-bit Arb in B, and exact integer verification in Lean `shiftCert`, `shiftLowerBound`, and the joining theorem `shiftJoined`) yields the elementary real-variable corollary

    k(0.4692) − k(1/2) > 1.517073 × 10⁻⁶ = 0.1517073 pcm > 0.15 pcm.

## Exact 3D flux and boundary integration

For each of (x,p,y,q), use continuous tensor Q₂ interpolation of shared values with denominator 2³⁶, including diagonal symmetry checks. Let Pⱼ be shifted Legendre polynomials with Pⱼ(1)=1. Transform each direction at the left, midpoint and right nodes by the matrix with rows (1,4,1), (−3,0,3), (2,−4,2), divided by 6. The modal denominator is W₀=216·2³⁶. Write α=c for x,p and 1 for y,q, and the respective sources as Fy, Sq, Sx, Fp. All operations below are on full boxes. Each interior face has a single coordinate-oriented normal-component polynomial of transverse degrees ≤2 with denominator W₀. Its proposal averages the two raw coordinate derivatives times αDg and adds a graph-potential difference to the mean coefficient. The graph solve is untrusted. A stores this polynomial once, verifies both nodal-interpolant traces and checks both endpoints of the reconstructed normal polynomial. B evaluates it in local outward order from each side and compares every resulting coordinate-normal integer. In coordinate orientation, add to the mean the term hᵢ(φlow−φhigh) times 1 horizontally or 1/4 vertically. Potential ticks are 2⁻⁴⁴. Round the sum once to the nearest 1/W₀ with ties away from zero. Reversing the cell order and the direction signs preserves this integer. Both implementations compare the two polynomial field traces exactly. Axis traces vanish. On exposed faces the component is −sign·αγU with sign the outward normal coordinate. Here U is the trial field. Exterior multiplication uses the exact decimal inputs.

For each triple of modes ν take the source defect Zν=(αa_g U−C₀V)ν. Subtract (Hᵢ−Lᵢ)/hᵢ for every direction with νᵢ=0, using the other two indices on the high and low traces. Call the remainder Rν. For ν≠0 distribute Rν among directions with νᵢ>0 in proportion to weights (4,4,1), obtaining contributions Tᵢν to physical ∂ᵢQᵢ. For each fixed transverse pair, suppress it in the notation and form

    q₂=hᵢ Tᵢ₁/6,  q₃=hᵢ Tᵢ₂/10,
    q₀=(Hᵢ+Lᵢ)/2−q₂,  q₁=(Hᵢ−Lᵢ)/2−q₃.

These four modal coefficients define the component of degree (3,2,2) in directional order. Its endpoint values are exactly Lᵢ,Hᵢ. Since P₁′=2, P₂′=6P₁ and P₃′=2+10P₂, differentiation divides by hᵢ and gives the prescribed terms. Summation cancels every nonconstant defect. R₀ is retained. The piecewise vector therefore has distributional divergence in L² as proved above.

For the integer bookkeeping let G=W₀·10¹⁴ and Z₀=20n·30·360 where h=(10,10,20)/n. Face denominators divide G, Rν has denominator 20G, and the four gradient defect coefficients have denominator G Z₀. The possible nonzero weight sums are 1,4,5,8,9, all dividing 360. The degree 2,3 defects have signs opposite q₂,q₃, which is immaterial when squaring a component or the corresponding signed combination. On each cell integrate by modal weights 1/∏(2νᵢ+1) times volume, or the analogous area rule. The energy and coupling products are accumulated exactly. For each residual numerator take its absolute value, divide by the indicated power of two and round **up** to an integer before squaring. Restore the corresponding scale in the rational sum. The shifts are 48 for R₀, 66 for individual and signed fast gradient defects and 71 for the combination 27 times the right thermal gradient defect plus σ4 times the left. Divide the latter norm by 27. Signed 128-bit accumulators are split by thread, zone, term and modal weight. The build traps signed overflow. Python arbitrary integers and fractions combine the sums. In the logs, row types 0 and 1 are fuel masses and undifferentiated products, 2 and 3 first directional modes, 4 and 5 Robin traces, 6 divergence, 7 gradient, 8 second directional modes (even weight key means axial), 9 and 10 the plus and minus combinations. All residual bounds include all cells. The dual estimates need no smoothness across tips, corners or other material interfaces.

For the cross-law boundary integrals ∫Γ x′p, ∫Γ (x′)² and ∫Γ p² on the fine mesh (n=16, 165,376 lateral and 123,392 axial exposed Robin faces), Verifier A (`a/cross.cpp`) performs exact 2D shifted Legendre modal integration (denominator 36²·2⁷²·w) while Verifier B (`b/cross.cpp`) performs direct 2D tensor-product Q₂ Lagrange nodal mass integration using the exact 1D mass matrix M₁/30 with rows (4,2,−1), (2,16,2), (−1,2,4) (denominator 900·2⁷²). Both evaluate exact signed 128-bit sums over all 288,768 exposed faces and agree identically as exact rational numbers (checked directly in `verify_all.sh` per face category and in total); their 256-bit Arb enclosures overlap and contain those exact rational values, yield identical outward-rounded certificate integers, and match the single-law Robin norms in the residual logs.

## Numerical interface to Lean

A uses upper square roots (integer square root on a 10⁻⁴⁰ grid plus one unit). B encloses the same exact weighted integers with 256-bit Arb and demands unambiguous rounding. For each law and mesh both supply one line of bounds.tsv, followed by a fifth `shift` line carrying the outward-rounded quantitative shift certificate. In the four enclosure lines, the first six entries give gamma times 10⁴, n, k₀ times 1000, and c, lower, upper in 10⁻¹⁰ ticks; the remaining seven are M down, then σH−tv down, Nσ up and Lσ up for minus and then plus, in 10⁻¹⁶ units. A bisects and B solves the quadratic; both verify the adjacent failing tick. In the fifth `shift` line, the fields give `k0`, `g`, `gp`, `k_lo`, `kp_lo`, `shift_tick` (in 10⁻¹² absolute k units), followed by 14 outward-rounded 10⁻¹⁶-grid integers (`P_tot`, `R_tot`, `Ap_sqrt`, `Ax_sqrt`, `ep_A`, `ex_A`, `rp`, `rx`, `u2`, `v2`, `uv`, `w`, `fast_lb`, `denom_ub`). Lean checks strict margins, positivity of the upper-ray coefficients, refinement, and every step of the quantitative shift certificate from these data.

The Lean proofs (`import Init`, `set_option autoImplicit false`, 26 named theorems, axioms `{propext, Quot.sound}`) are integer algebra on cleared numerators, local coefficient tests, and abstract implications. Specifically: `coercivity` proves nonnegativity of the abstract pencil on the zero-mass kernel (instantiated externally with the reserved-boundary-energy pencil `b_{k₀,γ}(u,u) − k₀γ‖Tr u‖²`); `reservedTraceBound` proves `4 a b t² ≤ R² ∧ a u² ≤ R u` in integers; `twoBallInnerProduct` proves the cleared-denominator integer inequality; `shiftLowerBound` proves the abstract integer inequality `shift_lb ≤ k − kp`; `shiftCert` verifies all outward-rounded integer conditions and the strict margin `shift_tick * denom_ub * 100 < (gp − g) * kp_lo * fast_lb` with `1500000 < shift_tick`; `shiftJoined` applies `shiftCert` directly to `shiftLowerBound` on any common-denominator refinement `q > 0` to prove `1500000 * q < 1517073 * q ∧ 1517073 * q ≤ k_q − kp_q ∧ 1517073 * q * denom < (5000 − 4692) * (kp_q * fast_ip + therm_ip)`; and `externalBridge` takes the inertia upper bound and frozen numerical inputs as hypotheses and returns the Boolean pass flags `r.passes = true ∧ s.passes = true`. In `expansion` take the scaled slope and offset four times their physical values, both factors equal, and the extra offset zero. In `signedCorrection` take `R` as the right action on `e` and `action` as `−σ` times the left action. The theorem `restrictedSchur` models the decomposition and uniqueness through supplied hypotheses. The elementary real-variable deductions (`u ≤ R/a` from `a u² ≤ R u`, dividing by positive real denominators, and combining the real perturbation identity with positivity), the analytic passage to real spaces, IVT, the spectral theorems, PDE regularity, the inertia comparison, and external numerical computations remain outside the kernel. The named `integerInertia`, `cellSums`, and `crossIntegral` hypotheses in `externalBridge` identify the external obligations. The PDE enclosure and quantitative shift bound are computer-assisted.
