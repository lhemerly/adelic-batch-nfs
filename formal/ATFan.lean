import Mathlib.Tactic
import Mathlib.Topology.Instances.Real.Lemmas

namespace ATFan
noncomputable section

-- The coordinates are real. The degree and both denominators are strictly positive.
def alg (a d : ℝ) := 1/d + d*a
def Feas (a d b g : ℝ) : Prop :=
  0 < a ∧ 0 < d ∧ 0 < g ∧ g ≤ b ∧
  2*a - (1/d)/(3*b) - alg a d/(3*g) + (b-g) ≥ b

def cost (m a d b g : ℝ) :=
  max (max (2*a-m) (5*b/2)) (max (2*a-(1/d)/(3*b)+(b-g)) (m/2+3*b/2))

theorem benchmark {m : ℝ} (hm : 0 ≤ m) (hm' : m ≤ 1/2) :
    Feas 1 (7/5) (4/5) (4/5) ∧ cost m 1 (7/5) (4/5) (4/5) ≤ 2 := by
  constructor
  · norm_num [Feas, alg]
  · simp only [cost, max_le_iff]
    constructor <;> constructor <;> norm_num <;> linarith

-- A rational AM-GM certificate valid throughout the competitive sublevel.
theorem cross_bound {a d b g : ℝ} (hf : Feas a d b g) (hb : b ≤ 4/5) :
    3*b*g < alg a d := by
  obtain ⟨ha,hd,hg,hgb,hy⟩ := hf
  have hb0 := hg.trans_le hgb
  have hr : 0 < 1/d := by positivity
  have hc : 0 < alg a d := by unfold alg; positivity
  let s := Real.sqrt a
  have hs : 0 < s := Real.sqrt_pos.2 ha
  have hsq : s^2 = a := Real.sq_sqrt ha.le
  have hid : (1/d)*d = 1 := by field_simp
  have hdalg : alg a d * d = 1 + d^2*a := by unfold alg; field_simp; ring
  have hlow : 2*s ≤ alg a d := by
    apply le_of_mul_le_mul_right _ hd
    rw [hdalg, ← hsq]
    nlinarith [sq_nonneg (d*s-1)]
  have hsum : 14/5*s ≤ 1/d + alg a d := by
    apply le_of_mul_le_mul_right _ hd
    rw [add_mul, hid, hdalg, ← hsq]
    nlinarith [sq_nonneg (d*s-7/5)]
  by_contra! hn
  have hsg : 5*s/6 ≤ g := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hb) hg.le]
  have bound (x y : ℝ) (hx : 0 ≤ x) (hy0 : 0 < y) (hy1 : y ≤ 4/5) :
      5/12*x ≤ x/(3*y) := by
    apply (le_div_iff₀ (by positivity : 0 < 3*y)).2
    nlinarith [mul_nonneg hx (sub_nonneg.mpr hy1)]
  have h1 := bound _ _ hr.le hb0 hb
  have h2 := bound _ _ hc.le hg (hgb.trans hb)
  have hsa : s ≤ a := by linarith
  have hs1 : s < 1 := by linarith
  nlinarith [mul_pos hs (sub_pos.mpr hs1)]

-- A positive fan on that sublevel yields strict slack at zero fan.
theorem slack {a d b g : ℝ} (hf : Feas a d b g) (hb : b ≤ 4/5) (h : g < b) :
    0 < 3*b*(2*a-b) - (1/d + alg a d) := by
  have hc := cross_bound hf hb
  obtain ⟨_, hd,hg,hgb,hy⟩ := hf
  have hb0 := hg.trans_le hgb
  have H : g + (1/d)/(3*b) + alg a d/(3*g) ≤ 2*a := by linarith
  have H' := mul_le_mul_of_nonneg_right H (show 0 ≤ 3*b*g by positivity)
  have E : (g + (1/d)/(3*b) + alg a d/(3*g)) * (3*b*g) =
      3*b*g^2+(1/d)*g+alg a d*b := by field_simp [ne_of_gt hb0, ne_of_gt hg, ne_of_gt hd]; ring
  rw [E] at H'
  by_contra! hbad
  nlinarith [mul_nonpos_of_nonpos_of_nonneg hbad hg.le,
    mul_pos (sub_pos.mpr h) (sub_pos.mpr hc)]

theorem strict_dominance {m a d b g : ℝ} (hm : 0 ≤ m) (hm' : m ≤ 1/2)
    (hf : Feas a d b g) (h : g < b) :
    ∃ A D B : ℝ, Feas A D B B ∧ cost m A D B B < cost m a d b g := by
  by_cases hcut : cost m a d b g ≤ 2
  · have Hb : 5*b/2 ≤ cost m a d b g :=
      (le_max_right _ _).trans (le_max_left _ _)
    have hs := slack hf (by linarith) h
    obtain ⟨ha, hd,hg,hgb,hy⟩ := hf
    have hb := hg.trans_le hgb
    let S := 3*b*(2*a-b) - (1/d + alg a d)
    obtain ⟨t,ht,ht'⟩ := exists_between (lt_min (lt_min ha hb)
      (div_pos (show 0 < S from hs) (show 0 < 6*a by positivity)))
    have hta := (lt_min_iff.mp (lt_min_iff.mp ht').1).1
    have htb := (lt_min_iff.mp (lt_min_iff.mp ht').1).2
    have htS := (lt_div_iff₀ (show 0 < 6*a by positivity)).mp (lt_min_iff.mp ht').2
    dsimp [S] at htS
    refine ⟨a-t,d,b-t, ⟨by linarith,hd,by linarith, le_rfl, ?_⟩, ?_⟩
    · have H : 1/d + alg (a-t) d ≤ 3*(b-t)*(2*(a-t)-(b-t)) := by
        unfold alg at *
        nlinarith [sq_nonneg t, mul_pos hd ht]
      have H' := (div_le_iff₀ (show 0 < 3*(b-t) by linarith)).2
        (show 1/d + alg (a-t) d ≤ (2*(a-t)-(b-t))*(3*(b-t)) by linarith)
      rw [add_div] at H'
      linarith
    · have Hdiv : (1/d)/(3*b) ≤ (1/d)/(3*(b-t)) :=
        div_le_div_of_nonneg_left (by positivity) (by linarith) (by linarith)
      unfold cost
      apply max_lt_max <;> apply max_lt_max <;> linarith
  · obtain ⟨hf0,hc0⟩ := benchmark hm hm'
    exact ⟨_,_,_,hf0,hc0.trans_lt (lt_of_not_ge hcut)⟩

theorem optimal_fan_zero {m a d b g : ℝ} (hm : 0 ≤ m) (hm' : m ≤ 1/2)
    (hf : Feas a d b g)
    (opt : ∀ A D B G, Feas A D B G → cost m a d b g ≤ cost m A D B G) :
    b-g = 0 := by
  by_contra hn
  obtain ⟨A,D,B,H,L⟩ := strict_dominance hm hm' hf (lt_of_le_of_ne hf.2.2.2.1
    (by intro e; exact hn (by linarith)))
  exact (not_lt_of_ge (opt A D B B H)) L

-- Only a numerical comparison at one point is stated in factory mode.
theorem factory_point {x : ℝ} (hx : x^3 = 14/3) :
    (197605/100000 : ℝ) < 5*x/4 := by
  by_contra! hn
  have h : x ≤ 8/5 := by linarith
  have H := pow_le_pow_left₀ (show 0 ≤ x by
    by_contra! H
    have := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg x) H.le
    nlinarith) h 3
  nlinarith


private abbrev Triple := ℝ × ℝ × ℝ
private def box : Set Triple := Set.Icc (0,0,0) (2,8,1)
private def region : Set Triple := box ∩ {x |
  2 + x.2.1^2*x.1 ≤ 3*x.2.2*x.2.1*(2*x.1-x.2.2)}

private theorem polynomial {a d b : ℝ} (ha : 0 < a) (hd : 0 < d) (hb : 0 < b) :
    Feas a d b b ↔ 2 + d^2*a ≤ 3*b*d*(2*a-b) := by
  have eq : ((1/d)/(3*b) + alg a d/(3*b))*(3*b*d) = 2+d^2*a := by
    unfold alg
    field_simp
    ring
  have pos : 0 < 3*b*d := by positivity
  constructor
  · intro H
    obtain ⟨_,_,_,_,h⟩ := H
    have k := (mul_le_mul_right pos).mpr (show (1/d)/(3*b) + alg a d/(3*b) ≤ 2*a-b by linarith)
    rw [eq] at k
    linarith
  · intro H
    rw [← eq] at H
    have k := (mul_le_mul_right pos).mp
      (show ((1/d)/(3*b) + alg a d/(3*b))*(3*b*d) ≤ (2*a-b)*(3*b*d) by linarith)
    exact ⟨ha,hd,hb,le_rfl,by linarith⟩

private theorem region_feas {x : Triple} (hx : x ∈ region) :
    Feas x.1 x.2.1 x.2.2 x.2.2 := by
  rcases x with ⟨a,d,b⟩
  change ((0 ≤ a ∧ 0 ≤ d ∧ 0 ≤ b) ∧ _) ∧ 2+d^2*a ≤ 3*b*d*(2*a-b) at hx
  obtain ⟨⟨⟨ha,hd,hb⟩,_⟩,H⟩ := hx
  have Hpos : 0 < 3*b*d*(2*a-b) := by nlinarith [mul_nonneg (sq_nonneg d) ha]
  have hd' : 0 < d := lt_of_le_of_ne hd (by rintro rfl; simp at Hpos)
  have hb' : 0 < b := lt_of_le_of_ne hb (by rintro rfl; simp at Hpos)
  have ha' : 0 < a := by
    have := pos_of_mul_pos_right Hpos (show 0 ≤ 3*b*d by positivity)
    linarith
  exact (polynomial ha' hd' hb').mpr H

private theorem embed {m a d b : ℝ} (hm' : m ≤ 1/2)
    (hf : Feas a d b b) (hc : cost m a d b b ≤ 2) : (a,d,b) ∈ region := by
  have ha := hf.1
  have hd := hf.2.1
  have hb := hf.2.2.1
  have H := (polynomial ha hd hb).mp hf
  simp only [cost,max_le_iff] at hc
  have hb1 : b ≤ 1 := by linarith [hc.1.2]
  have hd8 : d ≤ 8 := by
    by_contra! hn
    have k : 6*b < d := by linarith
    nlinarith [mul_pos (mul_pos (sub_pos.mpr k) hd) ha, mul_nonneg (sq_nonneg b) hd.le]
  exact ⟨⟨⟨ha.le,hd.le,hb.le⟩,⟨by change a ≤ 2; linarith [hc.1.1],hd8,hb1⟩⟩,H⟩

theorem attained {m : ℝ} (hm : 0 ≤ m) (hm' : m ≤ 1/2) :
    ∃ a d b : ℝ, Feas a d b b ∧
      ∀ A D B G, Feas A D B G → cost m a d b b ≤ cost m A D B G := by
  let f : Triple → ℝ := fun x => cost m x.1 x.2.1 x.2.2 x.2.2
  obtain ⟨hw,hw'⟩ := benchmark hm hm'
  have K : IsCompact region := isCompact_Icc.inter_right (isClosed_le (by fun_prop) (by fun_prop))
  have C : ContinuousOn f region := by
    intro x hx
    have H := region_feas hx
    have hd := H.2.1
    have hb := H.2.2.1
    apply ContinuousAt.continuousWithinAt
    dsimp [f,cost]
    fun_prop (disch := positivity)
  obtain ⟨x,hx,hmin⟩ := K.exists_isMinOn ⟨_,embed hm' hw hw'⟩ C
  have best := isMinOn_iff.mp hmin
  have h2 : f x ≤ 2 := (best _ (embed hm' hw hw')).trans hw'
  have single (A D B : ℝ) (H : Feas A D B B) : f x ≤ cost m A D B B := by
    by_cases hc : cost m A D B B ≤ 2
    · exact best _ (embed hm' H hc)
    · exact h2.trans (le_of_not_ge hc)
  refine ⟨_,_,_,region_feas hx,?_⟩
  intro A D B G H
  rcases lt_or_eq_of_le H.2.2.2.1 with h | rfl
  · obtain ⟨A',D',B',H',hlt⟩ := strict_dominance hm hm' H h
    exact (single _ _ _ H').trans hlt.le
  · exact single _ _ _ H

-- A competitive feasible point contradicting the sketch's uniform 0.8348 bound.
theorem sketch_counterexample :
    Feas (103/100) (11/10) (79/100) (78/100) ∧
    cost (1/4) (103/100) (11/10) (79/100) (78/100) < 197605/100000 ∧
    alg (103/100) (11/10)/3 < (8348/10000 : ℝ)^2 := by
  norm_num [Feas, cost, alg, max_def]

-- At the RAM transition u=2, tight testing gives b²d=1 and tight yield
-- gives 3bd(2a-b)=4. These are hypotheses about the reference RAM point.
theorem ram_transition {a d b : ℝ} (hu : d^2*a=2) (hbal : b^2*d=1)
    (hy : 3*b*d*(2*a-b)=4) :
    (2*b)^3=14/3 ∧ (197605/100000 : ℝ) < 5*b/2 := by
  have H : 12*b=7*d := by linear_combination d*hy + 3*d*hbal - 6*b*hu
  have hx : (2*b)^3=14/3 := by linear_combination (2/3:ℝ)*(b^2*H + 7*hbal)
  exact ⟨hx,by linarith [factory_point hx]⟩

#print axioms ram_transition
#print axioms sketch_counterexample
#print axioms attained

#print axioms benchmark
#print axioms cross_bound
#print axioms slack
#print axioms strict_dominance
#print axioms optimal_fan_zero
#print axioms factory_point
end
end ATFan
