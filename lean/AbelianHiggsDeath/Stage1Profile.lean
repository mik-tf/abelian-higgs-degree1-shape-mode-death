/-
  Stage 1: Contiguous Vortex Profile Covering & Krawczyk Uniqueness Kernel
-/

namespace AbelianHiggsDeath

structure KrawczykSlab (R : Type) where
  lamLo : R
  lamHi : R
  c1Lo : R
  c1Hi : R
  c2Lo : R
  c2Hi : R
  dc1Lo : R
  dc1Hi : R

def NonemptySlab {R : Type} (le : R → R → Prop) (s : KrawczykSlab R) : Prop :=
  le s.lamLo s.lamHi ∧ le s.c1Lo s.c1Hi ∧ le s.c2Lo s.c2Hi ∧ le s.dc1Lo s.dc1Hi

def CoversPoint {R : Type} (le : R → R → Prop) (s : KrawczykSlab R) (lam : R) : Prop :=
  le s.lamLo lam ∧ le lam s.lamHi

inductive ContiguousCover {R : Type} (le : R → R → Prop) : R → R → List (KrawczykSlab R) → Prop where
  | single {a b : R} (s : KrawczykSlab R) :
      NonemptySlab le s → s.lamLo = a → s.lamHi = b → ContiguousCover le a b [s]
  | cons {a mid b : R} (s : KrawczykSlab R) (rest : List (KrawczykSlab R)) :
      NonemptySlab le s → s.lamLo = a → s.lamHi = mid →
      ContiguousCover le mid b rest → ContiguousCover le a b (s :: rest)

theorem contiguous_cover_endpoints {R : Type} (le : R → R → Prop)
    (le_trans : ∀ {x y z : R}, le x y → le y z → le x z)
    {a b : R} {slabs : List (KrawczykSlab R)}
    (hc : ContiguousCover le a b slabs) : le a b := by
  induction hc with
  | single s hs h0 h1 =>
      rw [← h0, ← h1]
      exact hs.1
  | cons s rest hs h0 hmid _ ih =>
      exact le_trans (by rw [← h0, ← hmid]; exact hs.1) ih

theorem contiguous_cover_point {R : Type} (le : R → R → Prop)
    (le_total : ∀ x y : R, le x y ∨ le y x)
    {a b : R} {slabs : List (KrawczykSlab R)}
    (hc : ContiguousCover le a b slabs) (lam : R) (ha : le a lam) (hb : le lam b) :
    ∃ s ∈ slabs, NonemptySlab le s ∧ CoversPoint le s lam := by
  induction hc with
  | single s hs h0 h1 =>
      refine ⟨s, .head _, hs, ?_, ?_⟩
      · rw [h0]; exact ha
      · rw [h1]; exact hb
  | cons s rest hs h0 hmid hrest ih =>
      rename_i a' mid b'
      cases le_total lam mid with
      | inl hle =>
          refine ⟨s, .head _, hs, ?_, ?_⟩
          · rw [h0]; exact ha
          · rw [hmid]; exact hle
      | inr hge =>
          rcases ih hge hb with ⟨s', hmem, hns, hcov⟩
          exact ⟨s', .tail _ hmem, hns, hcov⟩

end AbelianHiggsDeath
