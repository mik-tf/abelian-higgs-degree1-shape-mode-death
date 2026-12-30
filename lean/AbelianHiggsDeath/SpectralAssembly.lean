/-
  Spectral Assembly: Full Degree-1 Abelian-Higgs Shape-Mode Death & Stability Theorem
-/
import AbelianHiggsDeath.Stage1Profile
import AbelianHiggsDeath.Stage2ShapeDeath
import AbelianHiggsDeath.Stage3AngularCutoff

namespace AbelianHiggsDeath

structure ShapeModeDeathWitness {R : Type} (F : OrderedFieldOps R) where
  lamMin : R
  lamMax : R
  lamCrossLo : R
  lamCrossHi : R
  mDerivMin : R
  slabs : List (KrawczykSlab R)
  cGrow : R → R
  hCover : ContiguousCover F.le lamMin lamMax slabs
  hCrossBracket : F.le lamMin lamCrossLo ∧ F.le lamCrossLo lamCrossHi ∧ F.le lamCrossHi lamMax
  hmPos : F.lt F.zero mDerivMin
  hMono : MonotoneLowerBound F cGrow lamCrossLo lamCrossHi mDerivMin
  hNegLo : F.lt (cGrow lamCrossLo) F.zero
  hPosHi : F.lt F.zero (cGrow lamCrossHi)
  hIVT : IntermediateValueZero F cGrow lamCrossLo lamCrossHi
  k0Spec : K0EvenTransition
  kNonzeroSpec : AngularStabilityCert

theorem shape_mode_death_master {R : Type} (F : OrderedFieldOps R)
    (W : ShapeModeDeathWitness F) :
    (∀ lam : R, F.le W.lamMin lam → F.le lam W.lamMax →
      ∃ s ∈ W.slabs, NonemptySlab F.le s ∧ CoversPoint F.le s lam) ∧
    (∃ c : R, F.le W.lamCrossLo c ∧ F.le c W.lamCrossHi ∧ W.cGrow c = F.zero ∧
      ∀ x : R, F.le W.lamCrossLo x → F.le x W.lamCrossHi →
        W.cGrow x = F.zero → x = c) ∧
    W.k0Spec.morseNegZero = 0 ∧
    W.k0Spec.morseBelowThresh = 1 ∧
    W.k0Spec.morseAboveThresh = 0 ∧
    W.kNonzeroSpec.k1NegBelowZero = 0 ∧
    W.kNonzeroSpec.k1AtThresh = 1 ∧
    W.kNonzeroSpec.k2AtThresh = 0 ∧
    2 ≤ W.kNonzeroSpec.kStarCutoff := by
  have hcov := fun lam h0 h1 =>
    contiguous_cover_point F.le F.le_total W.hCover lam h0 h1
  have hcr := exists_unique_crossing_in_bracket F W.cGrow W.lamCrossLo W.lamCrossHi W.mDerivMin
    W.hCrossBracket.2.1 W.hmPos W.hMono W.hNegLo W.hPosHi W.hIVT
  exact ⟨hcov, hcr, W.k0Spec.hNoInstability, W.k0Spec.hOneShapeModeBelow, W.k0Spec.hShapeModeDiedAbove,
         W.kNonzeroSpec.hk1Stable, W.kNonzeroSpec.hk1ExactKernel, W.kNonzeroSpec.hk2Empty,
         W.kNonzeroSpec.hkStarGeTwo⟩

end AbelianHiggsDeath
