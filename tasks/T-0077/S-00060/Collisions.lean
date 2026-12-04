import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Prod

namespace ShoupCounting

variable {p k : ℕ} [Fact p.Prime]

/-- Inputs where at least one pair of distinct indices gives equal evaluations. -/
noncomputable def collisions (F : Fin k → Polynomial (ZMod p)) : Finset (ZMod p) := by
  classical
  exact Finset.univ.filter (fun x ↦ ∃ i j : Fin k, i < j ∧ (F i).eval x = (F j).eval x)

/-- A fixed guess also wins whenever the input equals the guess. -/
noncomputable def winning (F : Fin k → Polynomial (ZMod p)) (y : ZMod p) :
    Finset (ZMod p) := by
  classical
  exact Finset.univ.filter (fun x ↦
    (∃ i j : Fin k, i < j ∧ (F i).eval x = (F j).eval x) ∨ x = y)

theorem collision_card (F : Fin k → Polynomial (ZMod p))
    (hdeg : ∀ i, (F i).natDegree ≤ 1) (hdist : Function.Injective F) :
    (collisions F).card ≤ k * (k - 1) / 2 := by
  classical
  let pairs := Finset.univ.filter (fun ij : Fin k × Fin k ↦ ij.1 < ij.2)
  let zeros := fun ij : Fin k × Fin k ↦ (F ij.1 - F ij.2).roots.toFinset
  have hcover : collisions F ⊆ pairs.biUnion zeros := by
    intro x hx
    obtain ⟨i, j, hij, heval⟩ := (Finset.mem_filter.mp hx).2
    refine Finset.mem_biUnion.mpr ⟨(i, j), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hij⟩, ?_⟩
    apply Multiset.mem_toFinset.mpr
    apply (Polynomial.mem_roots (sub_ne_zero.mpr (hdist.ne hij.ne))).mpr
    change (F i - F j).eval x = 0
    simpa only [Polynomial.eval_sub, sub_eq_zero] using heval
  have hone (ij : Fin k × Fin k) : (zeros ij).card ≤ 1 := by
    exact (Multiset.toFinset_card_le _).trans <| (Polynomial.card_roots' _).trans <|
      (Polynomial.natDegree_sub_le _ _).trans (max_le (hdeg ij.1) (hdeg ij.2))
  calc
    (collisions F).card ≤ (pairs.biUnion zeros).card := Finset.card_le_card hcover
    _ ≤ pairs.card * 1 := Finset.card_biUnion_le_card_mul pairs zeros 1 (fun ij _ ↦ hone ij)
    _ = k * (k - 1) / 2 := by
      simp only [pairs, mul_one, Fintype.card_product_filter_lt, Fintype.card_fin,
        Nat.choose_two_right]

theorem winning_card (F : Fin k → Polynomial (ZMod p)) (y : ZMod p)
    (hdeg : ∀ i, (F i).natDegree ≤ 1) (hdist : Function.Injective F) :
    (winning F y).card ≤ k * (k - 1) / 2 + 1 := by
  classical
  have heq : winning F y = insert y (collisions F) := by
    ext x
    simp [winning, collisions, or_comm]
  rw [heq]
  exact (Finset.card_insert_le _ _).trans (Nat.add_le_add_right (collision_card F hdeg hdist) 1)

/-- Clearing the denominator in the uniform-input bound for k = m + 2. -/
theorem twice_winning_card (m : ℕ) (F : Fin (m + 2) → Polynomial (ZMod p)) (y : ZMod p)
    (hdeg : ∀ i, (F i).natDegree ≤ 1) (hdist : Function.Injective F) :
    2 * (winning F y).card ≤ m ^ 2 + 3 * m + 4 := by
  have h := winning_card F y hdeg hdist
  have hpred : m + 2 - 1 = m + 1 := by omega
  have hexpand : (m + 2) * (m + 1) = m*m + 3*m + 2 := by
    simp only [Nat.add_mul, Nat.mul_add, Nat.mul_one]
    omega
  rw [hpred, hexpand] at h
  rw [Nat.pow_two]
  omega

end ShoupCounting
