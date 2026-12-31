import Init

set_option autoImplicit false

/- Algebra on common-denominator numerators. Abstract spaces and the ordered
   spectral parameter need no representation. All finite tests use exact integers. -/
namespace Enclosure

-- In the dual pairing take a=Fu/t, b=tSu. The two decomposition
-- equations express a=C+E and b=C-E without requiring division by two.
theorem polarization {V : Type} (pair : V → V → Int)
    (sym : ∀ x y, pair x y = pair y x) (C E a b : V)
    (sum : ∀ z, pair a z = pair C z + pair E z)
    (dif : ∀ z, pair z b = pair z C - pair z E) :
    pair C C - pair E E = pair a b := by
  rw [sum, dif, dif, sym C E]
  omega

-- Scalar pivot, with r=d*s the numerator of the Schur form.
theorem completion (d x y z r : Int) (h : r = d*z - y*y) :
    d * (d*x*x + (x*y+x*y) + z) = (d*x+y)*(d*x+y) + r := by
  rw [h, Int.mul_add, Int.mul_add, Int.mul_add, Int.add_mul, Int.mul_add, Int.mul_add]
  have h₁ : d*(d*x*x) = d*x*(d*x) := by ac_rfl
  have h₂ : d*(x*y) = d*x*y := by ac_rfl
  rw [h₁, h₂, Int.mul_comm y (d*x)]
  omega

-- A border contribution 2t*lambda + t*shear becomes one difference
-- of squares after clearing a factor four. The shear may depend on all means.
theorem border (t l shear : Int) :
    (t+t)*((l+l)+shear) = (t+l)*(t+l) - (t-l)*(t-l) + (t+t)*shear := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  rw [Int.mul_comm l t]
  omega

-- Each lower-rounded Schur step may overcount the exact index.
inductive Elimination : Nat → Nat → Prop
  | empty : Elimination 0 0
  | pivot {i j k p : Nat} (sign : p ≤ 1) (bound : i ≤ j + p)
      (rest : Elimination j k) : Elimination i (k+p)

theorem indexUpper {i k : Nat} (h : Elimination i k) : i ≤ k := by
  induction h with
  | empty => exact Nat.le_refl _
  | pivot _ bound _ ih => exact Nat.le_trans bound (Nat.add_le_add_right ih _)

-- Sylvester additivity for the congruent blocks and the variational
-- meaning of a negative direction are explicit hypotheses.
theorem coercivity {V : Type} (mass energy lower pencil : V → Int)
    (z restricted total count : Nat)
    (split : total = z+1+restricted) (steps : Elimination total count)
    (budget : count ≤ z+1)
    (direction : ∀ v, mass v = 0 → lower v < 0 → 1 ≤ restricted)
    (minorant : ∀ v, mass v = 0 → lower v ≤ pencil v)
    (gap : Int) (v : V) (hv : mass v = 0) :
    restricted = 0 ∧ gap * energy v ≤ pencil v + gap * energy v := by
  have le := indexUpper steps
  rw [split] at le
  have hz : restricted = 0 := Nat.eq_zero_of_le_zero
    (Nat.le_of_add_le_add_left (a := z+1) (Nat.le_trans le budget))
  have nn : 0 ≤ lower v := Int.le_of_not_gt fun lt =>
    Nat.not_succ_le_zero 0 (Nat.le_trans (direction v hv lt) (Nat.le_of_eq hz))
  exact ⟨hz, Int.le_add_of_nonneg_left (Int.le_trans nn (minorant v hv))⟩

-- All zone constants here are scaled by one million. The squared
-- reciprocal lengths are 9/100 horizontally and 4/100 vertically.
def axisOK (K1 K2 loss1 loss2 reaction1 reaction2 C r : Int) : Bool :=
  let v := 986900
  let u := K1*r*9869-loss1*100000
  let w := K2*r*9869-loss2*100000
  let p := 180*u+3*reaction1*v
  let q := 180*w+3*reaction2*v
  decide (0 < u ∧ 0 < w ∧ 0 < p ∧ 0 < q ∧ (3*C*v)*(3*C*v) < p*q)

def cell (D1 D2 S A B F d e eta : Int) : Bool :=
  let C := F/5 + 5*S/4
  let K := 1021*A/1000
  let axis := axisOK (1021*D1/1000) D2 (d+eta) e K B C
  decide (0 < eta ∧ C*C ≤ (K+d)*(B+e) ∧ S*S ≤ 4*A*B ∧
    625*F*F ≤ 4761*A*B) && axis 9 && axis 4

theorem fiveMaterials :
    cell 1500000 400000 20000 30000 80000 135000 3400 0 1000 = true ∧
    cell 1500000 400000 20000 30000 85000 135000 3400 0 1000 = true ∧
    cell 1500000 400000 20000 30000 130000 135000 3400 0 1000 = true ∧
    cell 2000000 300000 40000 40000 10000 0 60000 14900 40000 = true ∧
    cell 2000000 300000 40000 40000 55000 0 60000 14900 40000 = true := by
  decide +kernel

-- Projection loss in one direction after clearing a common denominator.
theorem projected (D L G mean J P : Int)
    (loss : L ≤ D) (bessel : mean+3*J+5*P ≤ G) :
    D*mean + (D-L)*(3*J+5*P) ≤ D*G - L*(G-mean) := by
  have h := Int.mul_le_mul_of_nonneg_left bessel (Int.sub_nonneg.mpr loss)
  simp only [Int.sub_mul, Int.mul_add, Int.mul_sub] at h ⊢
  omega

theorem boxSum (x y z a b c : Int) (hx : x ≤ a) (hy : y ≤ b) (hz : z ≤ c) :
    x+y+z ≤ a+b+c := Int.add_le_add (Int.add_le_add hx hy) hz

theorem squareBound (x : Int) : 0 ≤ x*x := by
  rcases Int.le_total 0 x with h|h
  · exact Int.mul_nonneg h h
  · have u := Int.mul_nonneg (Int.neg_nonneg.mpr h) (Int.neg_nonneg.mpr h)
    simpa only [Int.neg_mul_neg] using u

-- Reserved-boundary-energy trace and energy error bounds:
-- from a*u^2 + b*t^2 <= R*u with a > 0, b >= 0 we deduce both 4*a*b*t^2 <= R^2
-- and a*u^2 <= R*u.
theorem reservedTraceBound (a b u t R : Int)
    (ha : 0 < a) (hb : 0 ≤ b)
    (coercive : a*u*u + b*t*t ≤ R*u) :
    4*a*b*t*t ≤ R*R ∧ a*u*u ≤ R*u := by
  have hbt : 0 ≤ b*t*t := by
    rw [Int.mul_assoc]
    exact Int.mul_nonneg hb (squareBound t)
  have he : a*u*u ≤ R*u := by omega
  have h1 : b*t*t ≤ R*u - a*u*u := by omega
  have scaled := Int.mul_le_mul_of_nonneg_left h1 (show 0 ≤ 4*a by omega)
  have sq := squareBound (R - (a*u + a*u))
  rw [Int.mul_sub] at scaled
  have h₂ : 4*a*(b*t*t) = 4*a*b*t*t := by ac_rfl
  have h₃ : 4*a*(R*u) = 4*(R*(a*u)) := by ac_rfl
  have h₄ : 4*a*(a*u*u) = 4*(a*u*(a*u)) := by ac_rfl
  rw [h₂, h₃, h₄] at scaled
  simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add] at sq
  rw [Int.mul_comm (a*u) R] at sq
  exact ⟨by omega, he⟩

-- Unconditional cleared-denominator two-ball inner-product lower bound for any theta > 0:
-- 2*theta*<u+e1, v+e2> >= 2*theta*<u,v> - r2*(||u||^2 + r1^2 + theta^2) - 2*r1*w
-- where w bounds ||theta*v - r2*u||.
theorem twoBallInnerProduct
    (theta r1 r2 nu2 ne1_2 nu1_2 nu1 ip_uv ip_ue1 ip_ve1 ip_u1e2 w : Int)
    (htheta : 0 < theta) (hr2 : 0 ≤ r2)
    (hnorm : nu1_2 = nu2 + (ip_ue1 + ip_ue1) + ne1_2)
    (hsq : nu1*nu1 = nu1_2)
    (hball1 : ne1_2 ≤ r1*r1)
    (hcs2 : -(r2*nu1) ≤ ip_u1e2)
    (hcs1 : -(r1*w) ≤ theta*ip_ve1 - r2*ip_ue1) :
    2*theta*ip_uv - r2*(nu2 + r1*r1 + theta*theta) - 2*r1*w ≤
    2*theta*(ip_uv + ip_ve1 + ip_u1e2) := by
  have amgm0 := squareBound (nu1 - theta)
  simp only [Int.sub_mul, Int.mul_sub] at amgm0
  rw [hsq, Int.mul_comm theta nu1] at amgm0
  have amgm : 2*theta*nu1 ≤ nu1_2 + theta*theta := by
    have c1 : 2*theta*nu1 = nu1*theta + nu1*theta := by
      rw [Int.mul_assoc, Int.mul_comm theta nu1]
      omega
    omega
  have step1 := Int.mul_le_mul_of_nonneg_left amgm hr2
  have step2 := Int.mul_le_mul_of_nonneg_left hcs2 (show 0 ≤ 2*theta by omega)
  have step3 := Int.mul_le_mul_of_nonneg_left hball1 hr2
  have step4 := Int.mul_le_mul_of_nonneg_left hcs1 (show 0 ≤ (2 : Int) by omega)
  have c2 : r2*(2*theta*nu1) = 2*theta*(r2*nu1) := by ac_rfl
  rw [c2] at step1
  rw [hnorm] at step1
  simp only [Int.mul_add, Int.mul_sub, Int.mul_neg] at step1 step2 step4 ⊢
  have c3 : 2*(r1*w) = 2*r1*w := by ac_rfl
  have c4 : 2*(theta*ip_ve1) = 2*theta*ip_ve1 := by ac_rfl
  have c5 : 2*(r2*ip_ue1) = r2*ip_ue1 + r2*ip_ue1 := by omega
  rw [c3, c4, c5] at step4
  omega

-- Quantitative Robin shift lower bound from the primal-adjoint perturbation identity
-- denom * (k - kp) = dgamma * (kp * fast_ip + therm_ip).
theorem shiftLowerBound
    (denom denom_ub dgamma k kp kp_lo fast_ip fast_lb therm_ip shift_lb : Int)
    (hden_pos : 0 < denom) (hden_ub : denom ≤ denom_ub)
    (hdg : 0 < dgamma) (hk_lo : 0 ≤ kp_lo) (hkp : kp_lo ≤ kp)
    (ht : 0 ≤ therm_ip) (hfl_pos : 0 < fast_lb) (hfl : fast_lb ≤ fast_ip)
    (hsl_pos : 0 < shift_lb)
    (hid : denom * (k - kp) = dgamma * (kp * fast_ip + therm_ip))
    (hcert : shift_lb * denom_ub ≤ dgamma * (kp_lo * fast_lb)) :
    shift_lb ≤ k - kp := by
  have h1 : kp_lo * fast_lb ≤ kp * fast_lb :=
    Int.mul_le_mul_of_nonneg_right hkp (Int.le_of_lt hfl_pos)
  have h2 : kp * fast_lb ≤ kp * fast_ip :=
    Int.mul_le_mul_of_nonneg_left hfl (Int.le_trans hk_lo hkp)
  have h3 : kp_lo * fast_lb ≤ kp * fast_ip + therm_ip := by omega
  have h4 : dgamma * (kp_lo * fast_lb) ≤ denom * (k - kp) := by
    rw [hid]
    exact Int.mul_le_mul_of_nonneg_left h3 (Int.le_of_lt hdg)
  have h5 : denom * shift_lb ≤ denom_ub * shift_lb :=
    Int.mul_le_mul_of_nonneg_right hden_ub (Int.le_of_lt hsl_pos)
  rw [Int.mul_comm denom_ub shift_lb] at h5
  have h6 : denom * shift_lb ≤ denom * (k - kp) := Int.le_trans h5 (Int.le_trans hcert h4)
  exact Int.le_of_mul_le_mul_left h6 hden_pos

-- For either orientation, action is minus sigma times the left action.
theorem signedCorrection (D e R action N : Int)
    (pos : 0 < D) (coercive : R ≤ -(D*e*e)) (dual : action-R ≤ N*e) :
    4*D*action ≤ N*N := by
  have bound : action ≤ N*e-D*e*e := by omega
  have scaled := Int.mul_le_mul_of_nonneg_left bound (show 0 ≤ 4*D by omega)
  have sq := squareBound (N-(D*e+D*e))
  rw [Int.mul_sub] at scaled
  have h₁ : 4*D*(N*e) = 4*(N*(D*e)) := by ac_rfl
  have h₂ : 4*D*(D*e*e) = 4*(D*e*(D*e)) := by ac_rfl
  rw [h₁,h₂] at scaled
  simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add] at sq
  rw [Int.mul_comm (D*e) N] at sq
  omega

theorem orientedSign (D base loss value : Int) (pos : 0 < D)
    (lower : D*(base-value) ≤ loss) (margin : loss < D*base) : 0 < value := by
  have h := Int.lt_of_mul_lt_mul_left (Int.lt_of_le_of_lt lower margin) (Int.le_of_lt pos)
  omega

-- Restricted and border tests determine the full weak equation.
theorem restrictedSchur {V : Type} (W : V → Prop) (b : V → V → Int)
    (nonzero : V → Prop) (u p : V) (hu : nonzero u)
    (restricted : ∀ w, W w → b u w = 0)
    (span : ∀ t, ∃ w c, W w ∧ b u t = b u w + c*b u p)
    (unique : ∀ v, nonzero v → (∀ t, b v t = 0) → ∃ c : Int, 0 < c ∧ c*b u p = 0) :
    b u p = 0 ↔ ∃ v, nonzero v ∧ ∀ t, b v t = 0 := by
  constructor
  · intro h
    refine ⟨u,hu,?_⟩
    intro t
    obtain ⟨w,c,hw,eq⟩ := span t
    rw [eq, restricted w hw,h,Int.mul_zero,Int.add_zero]
  · rintro ⟨v,hv,h⟩
    obtain ⟨c,hc,eq⟩ := unique v hv h
    exact (Int.mul_eq_zero.mp eq).resolve_left (Int.ne_of_gt hc)

def poly (a b c x : Int) := a*x*x+b*x+c

-- Coefficients of the cleared Schur lower bound.
theorem expansion (g b M R P X Y T x : Int) :
    (g+x)*(b+x*M-T)-(R+x*X)*(P+x*Y) =
    poly (M-X*Y) (M*g+b-T-R*Y-P*X) ((b-T)*g-R*P) x := by
  simp only [poly, Int.sub_mul, Int.mul_sub, Int.mul_add, Int.add_mul]
  have u : g*(x*M) = M*g*x := by ac_rfl
  have v : x*(x*M) = M*x*x := by ac_rfl
  have w : R*(x*Y) = R*Y*x := by ac_rfl
  have t : x*X*P = P*X*x := by ac_rfl
  have z : x*X*(x*Y) = X*Y*x*x := by ac_rfl
  rw [u,v,w,t,z,Int.mul_comm g b, Int.mul_comm g T, Int.mul_comm x b, Int.mul_comm x T]
  omega

theorem exclusion (a b c d x value factor : Int) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (hx : d ≤ x) (start : 0 < poly a b c d)
    (hf : 0 < factor) (bound : poly a b c x ≤ factor*value) :
    0 < value := by
  have sq := Int.le_trans
    (Int.mul_le_mul_of_nonneg_right (Int.mul_le_mul_of_nonneg_left hx ha) hd)
    (Int.mul_le_mul_of_nonneg_left hx (Int.mul_nonneg ha (Int.le_trans hd hx)))
  have inc : poly a b c d ≤ poly a b c x := Int.add_le_add
    (Int.add_le_add sq (Int.mul_le_mul_of_nonneg_left hx hb)) (Int.le_refl _)
  have pos := Int.lt_of_lt_of_le start (Int.le_trans inc bound)
  have lt : factor*0 < factor*value := by rw [Int.mul_zero]; exact pos
  exact Int.lt_of_mul_lt_mul_left lt (Int.le_of_lt hf)

-- An abstract strict order. IVT, the real eigenvalue correspondence and
-- the Perron property are imported as mathematical hypotheses, never computed.
theorem spectral {T Y : Type} [LT T] [LT Y]
    (tr : ∀ {a b c : T}, a < b → b < c → a < c)
    (total : ∀ a b : T, a < b ∨ a = b ∨ b < a)
    (irr : ∀ a : Y, ¬ a < a)
    (lo hi rho : T) (zero : Y) (f : T → Y) (eig : T → Prop)
    (signs : f lo < zero ∧ zero < f hi)
    (ivt : f lo < zero → zero < f hi → ∃ k, lo < k ∧ k < hi ∧ f k = zero)
    (roots : ∀ k, lo < k → (f k = zero ↔ eig k))
    (above : ∀ k, hi < k → zero < f k)
    (dominates : ∀ k, eig k → k < rho ∨ k = rho)
    (perron : (∃ k, lo < k ∧ eig k) → eig rho) :
    lo < rho ∧ rho < hi := by
  obtain ⟨k,lk,_,fk⟩ := ivt signs.1 signs.2
  have ek := (roots k lk).mp fk
  have lr : lo < rho := (dominates k ek).elim (tr lk) (fun e => e ▸ lk)
  have fr := (roots rho lr).mpr (perron ⟨k,lk,ek⟩)
  refine ⟨lr, ?_⟩
  rcases total rho hi with h|h|h
  · exact h
  · have u := signs.2
    rw [← h,fr] at u
    exact False.elim (irr _ u)
  · have u := above rho h
    rw [fr] at u
    exact False.elim (irr _ u)

-- External inputs are rounded outwards on a 10^16 grid. The centre
-- and endpoints use 10^10 ticks. Offset b bounds sigma H - tv below.
def test (k c lo hi M bm um lm bp up lp : Int) : Bool :=
  let S := (10000000000000000 : Int)
  let g := (c-k*10000000)*1000000
  let d := (c-lo)*1000000
  let e := (hi-c)*1000000
  let passes := fun (gap delta b u l : Int) =>
    decide ((u*S+delta*l)*(u*S+delta*l) < 4*S*gap*(delta*M+b*S))
  decide (k = 1021 ∧ 0 < d ∧ d < g ∧ 0 < e ∧ e < g ∧
    0 < M ∧ 0 < um ∧ 0 < lm ∧ 0 < up ∧ 0 < lp ∧
    lp*lp < 4*M*S ∧ 2*up*lp < 4*(g*M+bp*S)) &&
    passes (g-d) d bm um lm && passes (g+e) e bp up lp

-- Outward-rounded verification of the quantitative Robin shift on the 10^16 grid
-- with theta = 3/4 and shift_tick in 10^-12 absolute k units (1500000 = 0.15 pcm).
def shiftTest (k g gp k_lo kp_lo shift_tick P_tot R_tot Ap_sqrt Ax_sqrt
    ep_A ex_A rp rx u2 v2 uv w fast_lb denom_ub : Int) : Bool :=
  let S := (10000000000000000 : Int)
  let gap := k_lo - k * 10000000
  let gapp := kp_lo - k * 10000000
  let w_rad := 9 * v2 * S * S - 24 * rp * uv * S + 16 * rp * rp * u2
  let fast_rhs := 24 * uv * S * S - rp * (16 * u2 * S + 16 * rx * rx + 9 * S * S) - 8 * rx * w * S
  decide (k = 1021 ∧ g = 4692 ∧ gp = 5000 ∧
    k_lo = 10290641700 ∧ kp_lo = 10290598173 ∧
    0 < gap ∧ 0 < gapp ∧
    0 < P_tot ∧ 0 < R_tot ∧ 0 < Ap_sqrt ∧ 0 < Ax_sqrt ∧
    0 < ep_A ∧ 0 < ex_A ∧ 0 < rp ∧ 0 < rx ∧
    0 < u2 ∧ 0 < v2 ∧ 0 < uv ∧ 0 < w ∧ 0 < fast_lb ∧ 0 < denom_ub ∧
    P_tot * 10000000000 ≤ ep_A * gap ∧
    R_tot * 10000000000 ≤ ex_A * gapp ∧
    P_tot * P_tot * 100000000000000000 ≤ 4 * gap * k * g * rp * rp ∧
    R_tot * R_tot * 100000000000000000 ≤ 4 * gapp * k * gp * rx * rx ∧
    0 < w_rad ∧ w_rad ≤ w * w * S ∧
    24 * fast_lb * S * S ≤ fast_rhs ∧
    (Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) ≤ denom_ub * S ∧
    shift_tick * denom_ub * 100 < (gp - g) * kp_lo * fast_lb ∧
    1500000 < shift_tick)

theorem endpoints4692n8 :
    test 1021 10290737930 10289527941 10292056594 430711373750888031952 (-504557651077113) 4035093060594673 139081326925511137 (-504569624799129) 4012429738686611 2168816839032649662 = true := by
  decide +kernel

theorem endpoints4692n16 :
    test 1021 10290737371 10290641700 10290843479 430683929649037909160 (-40970785879883) 1145790573865640 139082227907456444 (-40995993656808) 1187162771516446 2168770657954501394 = true := by
  decide +kernel

theorem endpoints5000n8 :
    test 1021 10290695323 10289480227 10292021045 430558174231927457991 (-507013935505531) 4041622691083298 138932076722190796 (-507037293222670) 4020699204164724 2168731139618190543 = true := by
  decide +kernel

theorem endpoints5000n16 :
    test 1021 10290694771 10290598173 10290801965 430530304878169484953 (-41441120727951) 1150790265119612 138932927936246560 (-41468448891674) 1192568889334174 2168683799932077195 = true := by
  decide +kernel

theorem shiftCert :
    shiftTest 1021 4692 5000 10290641700 10290598173 1517073 811905024344011 851873575919690 2081820614545052304 2073051632308346322 100680544227615614 105693906475980542 6531358513003802 6640253808982425 20484226455496730 131389670278639230 51849041677046192 71384346535603368 22760207817660502 475511466306757407224 = true := by
  decide +kernel

-- Joining shiftCert directly with shiftLowerBound on any common-denominator
-- refinement q > 0 of the 10^12 eigenvalue grid (denom on 10^20, k_q and kp_q
-- on 10^12*q, fast_ip on 10^16, therm_ip on 10^28*q):
--   denom * (k_q - kp_q) = (5000 - 4692) * (kp_q * fast_ip + therm_ip).
theorem shiftJoined
    (q denom k_q kp_q fast_ip therm_ip : Int)
    (hq : 0 < q) (hden_pos : 0 < denom)
    (hden_ub : denom ≤ 475511466306757407224 * 10000)
    (hkp : 10290598173 * (100 * q) ≤ kp_q) (ht : 0 ≤ therm_ip)
    (hfl : 22760207817660502 ≤ fast_ip)
    (hid : denom * (k_q - kp_q) = (5000 - 4692) * (kp_q * fast_ip + therm_ip)) :
    1500000 * q < 1517073 * q ∧ 1517073 * q ≤ k_q - kp_q ∧
    1517073 * q * denom < (5000 - 4692) * (kp_q * fast_ip + therm_ip) := by
  have hcert := shiftCert
  dsimp only [shiftTest] at hcert
  have hprops := of_decide_eq_true hcert
  rcases hprops with ⟨_, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, hstrict, hthresh⟩
  have hthresh_q : 1500000 * q < 1517073 * q := Int.mul_lt_mul_of_pos_right hthresh hq
  have h100q : 0 < 100 * q := by omega
  have hstrict_q0 :
      (1517073 * 475511466306757407224 * 100) * (100 * q) <
      ((5000 - 4692) * 10290598173 * 22760207817660502) * (100 * q) :=
    Int.mul_lt_mul_of_pos_right hstrict h100q
  have hstrict_q :
      (1517073 * q) * (475511466306757407224 * 10000) <
      (5000 - 4692) * ((10290598173 * (100 * q)) * 22760207817660502) := by
    have hl : (1517073 * q) * (475511466306757407224 * 10000) =
        (1517073 * 475511466306757407224 * 100) * (100 * q) := by
      have h10k : (475511466306757407224 : Int) * 10000 =
          (475511466306757407224 * 100) * 100 := by decide
      rw [h10k]
      ac_rfl
    have hr : (5000 - 4692) * ((10290598173 * (100 * q)) * 22760207817660502) =
        ((5000 - 4692) * 10290598173 * 22760207817660502) * (100 * q) := by ac_rfl
    rw [hl, hr]
    exact hstrict_q0
  have hle : 1517073 * q ≤ k_q - kp_q :=
    shiftLowerBound denom (475511466306757407224 * 10000) (5000 - 4692)
      k_q kp_q (10290598173 * (100 * q)) fast_ip 22760207817660502 therm_ip (1517073 * q)
      hden_pos hden_ub (by omega) (by omega) hkp ht (by omega) hfl (by omega)
      hid (Int.le_of_lt hstrict_q)
  have hden_scaled :
      1517073 * q * denom ≤ (1517073 * q) * (475511466306757407224 * 10000) :=
    Int.mul_le_mul_of_nonneg_left hden_ub (by omega)
  have hrhs1 : (10290598173 * (100 * q)) * 22760207817660502 ≤ kp_q * 22760207817660502 :=
    Int.mul_le_mul_of_nonneg_right hkp (by omega)
  have hrhs2 : kp_q * 22760207817660502 ≤ kp_q * fast_ip :=
    Int.mul_le_mul_of_nonneg_left hfl (by omega)
  have hrhs3 : (10290598173 * (100 * q)) * 22760207817660502 ≤ kp_q * fast_ip + therm_ip := by omega
  have hrhs_q :
      (5000 - 4692) * ((10290598173 * (100 * q)) * 22760207817660502) ≤
      (5000 - 4692) * (kp_q * fast_ip + therm_ip) :=
    Int.mul_le_mul_of_nonneg_left hrhs3 (by omega)
  exact ⟨hthresh_q, hle, Int.lt_of_le_of_lt hden_scaled (Int.lt_of_lt_of_le hstrict_q hrhs_q)⟩

theorem refinement :
    (12:Nat)*(10290843479-10290641700) ≤ 10292056594-10289527941 ∧
    (12:Nat)*(10290801965-10290598173) ≤ 10292021045-10289480227 ∧
    (10290641700:Nat) < 10290801965 := by decide +kernel

-- Separate hypotheses identify the externally checked index, cell, and
-- cross-law boundary data. No enumeration of the matrix or witness is performed here.
structure Input where
  cutoff : Int
  centre : Int
  lo : Int
  hi : Int
  mass : Int
  bm : Int
  um : Int
  lm : Int
  bp : Int
  up : Int
  lp : Int

def Input.passes (r : Input) :=
  test r.cutoff r.centre r.lo r.hi r.mass r.bm r.um r.lm r.bp r.up r.lp

def frozen (r : Input) : Prop :=
  r = ⟨1021, 10290737930, 10289527941, 10292056594, 430711373750888031952, -504557651077113, 4035093060594673, 139081326925511137, -504569624799129, 4012429738686611, 2168816839032649662⟩ ∨
  r = ⟨1021, 10290737371, 10290641700, 10290843479, 430683929649037909160, -40970785879883, 1145790573865640, 139082227907456444, -40995993656808, 1187162771516446, 2168770657954501394⟩ ∨
  r = ⟨1021, 10290695323, 10289480227, 10292021045, 430558174231927457991, -507013935505531, 4041622691083298, 138932076722190796, -507037293222670, 4020699204164724, 2168731139618190543⟩ ∨
  r = ⟨1021, 10290694771, 10290598173, 10290801965, 430530304878169484953, -41441120727951, 1150790265119612, 138932927936246560, -41468448891674, 1192568889334174, 2168683799932077195⟩

structure ShiftInput where
  cutoff : Int
  g : Int
  gp : Int
  k_lo : Int
  kp_lo : Int
  shift_tick : Int
  P_tot : Int
  R_tot : Int
  Ap_sqrt : Int
  Ax_sqrt : Int
  ep_A : Int
  ex_A : Int
  rp : Int
  rx : Int
  u2 : Int
  v2 : Int
  uv : Int
  w : Int
  fast_lb : Int
  denom_ub : Int

def ShiftInput.passes (s : ShiftInput) :=
  shiftTest s.cutoff s.g s.gp s.k_lo s.kp_lo s.shift_tick s.P_tot s.R_tot
    s.Ap_sqrt s.Ax_sqrt s.ep_A s.ex_A s.rp s.rx s.u2 s.v2 s.uv s.w s.fast_lb s.denom_ub

def frozenShift (s : ShiftInput) : Prop :=
  s = ⟨1021, 4692, 5000, 10290641700, 10290598173, 1517073, 811905024344011, 851873575919690, 2081820614545052304, 2073051632308346322, 100680544227615614, 105693906475980542, 6531358513003802, 6640253808982425, 20484226455496730, 131389670278639230, 51849041677046192, 71384346535603368, 22760207817660502, 475511466306757407224⟩

theorem externalBridge (index : Nat) (r : Input) (s : ShiftInput)
    (integerInertia : index ≤ 89013) (cellSums : frozen r) (crossIntegral : frozenShift s) :
    index ≤ 89012+1 ∧ r.passes = true ∧ s.passes = true := by
  refine ⟨integerInertia, ?_, ?_⟩
  · rcases cellSums with h|h|h|h
    · rw [h]; exact endpoints4692n8
    · rw [h]; exact endpoints4692n16
    · rw [h]; exact endpoints5000n8
    · rw [h]; exact endpoints5000n16
  · rw [crossIntegral]; exact shiftCert

end Enclosure
