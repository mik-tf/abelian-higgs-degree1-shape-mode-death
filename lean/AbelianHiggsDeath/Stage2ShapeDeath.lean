/-
  Stage 2: Monotonic Threshold Amplitude Crossing & k = 0 Shape-Mode Death
-/

namespace AbelianHiggsDeath

structure OrderedFieldOps (R : Type) where
  zero : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_total : ∀ a b : R, le a b ∨ le b a
  lt_trans : ∀ {a b c : R}, lt a b → lt b c → lt a c
  lt_of_lt_of_le : ∀ {a b c : R}, lt a b → le b c → lt a c
  lt_irrefl : ∀ a : R, ¬ lt a a
  le_of_lt : ∀ {a b : R}, lt a b → le a b
  lt_trichotomy : ∀ a b : R, lt a b ∨ a = b ∨ lt b a
  eq_or_lt_of_le : ∀ {a b : R}, le a b → a = b ∨ lt a b
  zero_add : ∀ a : R, add zero a = a
  add_lt_add_right : ∀ a b c : R, lt a b → lt (add a c) (add b c)
  mul_pos : ∀ a b : R, lt zero a → lt zero b → lt zero (mul a b)
  sub_self : ∀ a : R, sub a a = zero
  sub_pos : ∀ a b : R, lt a b → lt zero (sub b a)
  add_sub_cancel : ∀ a b : R, add (sub b a) a = b

def MonotoneLowerBound {R : Type} (F : OrderedFieldOps R) (f : R → R)
    (a b m : R) : Prop :=
  ∀ x y : R, F.le a x → F.le x y → F.le y b →
    F.le (F.mul (F.sub y x) m) (F.sub (f y) (f x))

theorem strict_mono_from_deriv_lb {R : Type} (F : OrderedFieldOps R)
    (f : R → R) (a b m : R)
    (hm : F.lt F.zero m) (hmono : MonotoneLowerBound F f a b m)
    {x y : R} (hx : F.le a x) (hxy : F.lt x y) (hy : F.le y b) :
    F.lt (f x) (f y) := by
  have hdiff : F.lt F.zero (F.sub y x) := F.sub_pos x y hxy
  have hprod : F.lt F.zero (F.mul (F.sub y x) m) := F.mul_pos (F.sub y x) m hdiff hm
  have hlb : F.le (F.mul (F.sub y x) m) (F.sub (f y) (f x)) := hmono x y hx (F.le_of_lt hxy) hy
  have hfy_pos : F.lt F.zero (F.sub (f y) (f x)) := F.lt_of_lt_of_le hprod hlb
  have hadd := F.add_lt_add_right F.zero (F.sub (f y) (f x)) (f x) hfy_pos
  rw [F.zero_add (f x), F.add_sub_cancel (f x) (f y)] at hadd
  exact hadd

theorem unique_crossing_in_bracket {R : Type} (F : OrderedFieldOps R)
    (c_grow : R → R) (lamL lamR lam1 lam2 m : R)
    (h1 : F.le lamL lam1) (h12 : F.le lam1 lam2) (h2 : F.le lam2 lamR)
    (hm : F.lt F.zero m)
    (hmono : MonotoneLowerBound F c_grow lamL lamR m)
    (hneg : F.lt (c_grow lam1) F.zero)
    (hpos : F.lt F.zero (c_grow lam2)) :
    (∀ lam : R, F.le lamL lam → F.le lam lam1 → F.lt (c_grow lam) F.zero) ∧
    (∀ lam : R, F.le lam2 lam → F.le lam lamR → F.lt F.zero (c_grow lam)) ∧
    (∀ x y : R, F.le lamL x → F.le x lamR → F.le lamL y → F.le y lamR →
      c_grow x = F.zero → c_grow y = F.zero → x = y) := by
  refine ⟨?_, ?_, ?_⟩
  · intro lam hla hl1
    rcases F.eq_or_lt_of_le hl1 with hEq | hLt
    · rw [hEq]; exact hneg
    · exact F.lt_trans (strict_mono_from_deriv_lb F c_grow lamL lamR m hm hmono hla hLt (F.le_trans h12 h2)) hneg
  · intro lam hl2 hlb
    rcases F.eq_or_lt_of_le hl2 with hEq | hLt
    · rw [← hEq]; exact hpos
    · exact F.lt_trans hpos (strict_mono_from_deriv_lb F c_grow lamL lamR m hm hmono (F.le_trans h1 h12) hLt hlb)
  · intro x y hax hxb hay hyb hcx hcy
    rcases F.lt_trichotomy x y with hxy | rfl | hyx
    · have hlt := strict_mono_from_deriv_lb F c_grow lamL lamR m hm hmono hax hxy hyb
      rw [hcx, hcy] at hlt
      exact absurd hlt (F.lt_irrefl F.zero)
    · rfl
    · have hlt := strict_mono_from_deriv_lb F c_grow lamL lamR m hm hmono hay hyx hxb
      rw [hcx, hcy] at hlt
      exact absurd hlt (F.lt_irrefl F.zero)

def IntermediateValueZero {R : Type} (F : OrderedFieldOps R) (f : R → R) (a b : R) : Prop :=
  F.le a b → F.lt (f a) F.zero → F.lt F.zero (f b) →
    ∃ c : R, F.le a c ∧ F.le c b ∧ f c = F.zero

theorem exists_unique_crossing_in_bracket {R : Type} (F : OrderedFieldOps R)
    (c_grow : R → R) (lamL lamR m : R)
    (hlr : F.le lamL lamR) (hm : F.lt F.zero m)
    (hmono : MonotoneLowerBound F c_grow lamL lamR m)
    (hneg : F.lt (c_grow lamL) F.zero)
    (hpos : F.lt F.zero (c_grow lamR))
    (hivt : IntermediateValueZero F c_grow lamL lamR) :
    ∃ c : R, F.le lamL c ∧ F.le c lamR ∧ c_grow c = F.zero ∧
      (∀ x : R, F.le lamL x → F.le x lamR → c_grow x = F.zero → x = c) := by
  rcases hivt hlr hneg hpos with ⟨c, hlc, hcr, hcz⟩
  have huniq := (unique_crossing_in_bracket F c_grow lamL lamR lamL lamR m
    (F.le_refl lamL) hlr (F.le_refl lamR) hm hmono hneg hpos).2.2
  refine ⟨c, hlc, hcr, hcz, ?_⟩
  intro x hx0 hx1 hxz
  exact huniq x c hx0 hx1 hlc hcr hxz hcz

structure K0EvenTransition where
  morseNegZero : Nat
  morseBelowThresh : Nat
  morseAboveThresh : Nat
  hNoInstability : morseNegZero = 0
  hOneShapeModeBelow : morseBelowThresh = 1
  hShapeModeDiedAbove : morseAboveThresh = 0

end AbelianHiggsDeath
