import Init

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

theorem indexUpper {i k} (h : Elimination i k) : i ≤ k := by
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

theorem refinement :
    (12:Nat)*(10290843479-10290641700) ≤ 10292056594-10289527941 ∧
    (12:Nat)*(10290801965-10290598173) ≤ 10292021045-10289480227 ∧
    (10290641700:Nat) < 10290801965 := by decide +kernel

-- Separate hypotheses identify the externally checked index and cell
-- data. No enumeration of the matrix or the witness is performed here.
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
theorem externalBridge (index : Nat) (r : Input)
    (integerInertia : index ≤ 89013) (cellSums : frozen r) :
    index ≤ 89012+1 ∧ r.passes = true := by
  refine ⟨integerInertia, ?_⟩
  rcases cellSums with h|h|h|h
  · rw [h]; exact endpoints4692n8
  · rw [h]; exact endpoints4692n16
  · rw [h]; exact endpoints5000n8
  · rw [h]; exact endpoints5000n16

end Enclosure
