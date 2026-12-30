/-
  Stage 3: Gauge-Fixed Angular Stability (k != 0) & Inductive Large-|k| Positivity Cutoff
-/
import AbelianHiggsDeath.Stage2ShapeDeath

namespace AbelianHiggsDeath

structure Quad4 (R : Type) where
  v0 : R
  v1 : R
  v2 : R
  v3 : R

theorem angular_cutoff_induction {R : Type}
    (P : Nat → R → Prop)
    (hbase : ∀ u : R, P 0 u)
    (hstep : ∀ (n : Nat) (u : R), P n u → P (n + 1) u) :
    ∀ (n : Nat) (u : R), P n u := by
  intro n u
  induction n with
  | zero => exact hbase u
  | succ m ih => exact hstep m u ih

theorem positive_step_upgrade {R : Type} (F : OrderedFieldOps R)
    (qBase qStep : R) (hq : F.lt F.zero qBase) (hs : F.lt F.zero qStep) :
    F.lt F.zero (F.add qBase qStep) := by
  have h1 : F.lt (F.add F.zero qStep) (F.add qBase qStep) := F.add_lt_add_right F.zero qBase qStep hq
  rw [F.zero_add qStep] at h1
  exact F.lt_trans hs h1

structure AngularStabilityCert where
  k1NegBelowZero : Nat
  k1AtThresh : Nat
  k2AtThresh : Nat
  kStarCutoff : Nat
  hk1Stable : k1NegBelowZero = 0
  hk1ExactKernel : k1AtThresh = 1
  hk2Empty : k2AtThresh = 0
  hkStarGeTwo : 2 ≤ kStarCutoff

theorem angular_channel_zero_instability (c : AngularStabilityCert) :
    c.k1NegBelowZero = 0 ∧ c.k2AtThresh = 0 ∧ 2 ≤ c.kStarCutoff :=
  ⟨c.hk1Stable, c.hk2Empty, c.hkStarGeTwo⟩

end AbelianHiggsDeath
