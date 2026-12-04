import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Data.Nat.ModEq

namespace ProjectionCRT

variable {G : Type*} [AddCommGroup G] {P Q : G} {m n k : ℕ}

private theorem projected_order (hP : addOrderOf P = m * n) (co : m.Coprime n) :
    addOrderOf (n • P) = m := by
  by_cases hn : n = 0
  · subst n
    have hm : m = 1 := (Nat.coprime_zero_right m).mp co
    simp [hm]
  · have hd : n ∣ addOrderOf P := by
      rw [hP]
      exact Nat.dvd_mul_left n m
    rw [addOrderOf_nsmul_of_dvd hn hd, hP, Nat.mul_div_cancel _ (Nat.pos_of_ne_zero hn)]

private theorem projected_iff (hP : addOrderOf P = m * n) (co : m.Coprime n)
    (hQ : Q = k • P) (r : ℕ) :
    r • (n • P) = n • Q ↔ Nat.ModEq m r k := by
  rw [hQ, smul_comm n k P, nsmul_eq_nsmul_iff_modEq, projected_order hP co]

theorem projection_equations (hP : addOrderOf P = m * n) (co : m.Coprime n)
    (hQ : Q = k • P) :
    n • Q = (k % m) • (n • P) ∧ m • Q = (k % n) • (m • P) := by
  have hP' : addOrderOf P = n * m := hP.trans (Nat.mul_comm m n)
  exact ⟨((projected_iff hP co hQ _).2 (Nat.mod_modEq k m)).symm,
    ((projected_iff hP' co.symm hQ _).2 (Nat.mod_modEq k n)).symm⟩

theorem projected_unique (hP : addOrderOf P = m * n) (co : m.Coprime n)
    (hQ : Q = k • P) {j : ℕ}
    (hm : j • (n • P) = n • Q) (hn : j • (m • P) = m • Q) :
    j % (m * n) = k % (m * n) := by
  have hP' : addOrderOf P = n * m := hP.trans (Nat.mul_comm m n)
  exact (Nat.modEq_and_modEq_iff_modEq_mul co).mp
    ⟨(projected_iff hP co hQ j).mp hm, (projected_iff hP' co.symm hQ j).mp hn⟩

theorem reconstruct (hP : addOrderOf P = m * n) (co : m.Coprime n)
    (hQ : Q = k • P) {r s : ℕ}
    (hr : r • (n • P) = n • Q) (hs : s • (m • P) = m • Q) :
    let c := (Nat.chineseRemainder co r s).val
    c % (m * n) = k % (m * n) ∧ c • P = Q := by
  let c := Nat.chineseRemainder co r s
  have hP' : addOrderOf P = n * m := hP.trans (Nat.mul_comm m n)
  have hc : Nat.ModEq (m * n) c.val k := (Nat.modEq_and_modEq_iff_modEq_mul co).mp
    ⟨c.property.1.trans ((projected_iff hP co hQ r).mp hr),
     c.property.2.trans ((projected_iff hP' co.symm hQ s).mp hs)⟩
  refine ⟨hc, ?_⟩
  rw [hQ, nsmul_eq_nsmul_iff_modEq, hP]
  exact hc

end ProjectionCRT
