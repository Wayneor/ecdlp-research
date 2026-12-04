import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Data.ZMod.Basic

theorem scalar_eq_iff_residue_eq {G : Type*} [AddGroup G] (P : G)
    (n : ℕ) (horder : addOrderOf P = n) (k₁ k₂ : ℤ) :
    k₁ • P = k₂ • P ↔ (k₁ : ZMod n) = (k₂ : ZMod n) := by
  rw [zsmul_eq_zsmul_iff_modEq, horder, ZMod.intCast_eq_intCast_iff]
