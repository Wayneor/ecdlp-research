import Mathlib.GroupTheory.OrderOfElement

theorem order_eq_of_prime {G : Type*} [AddGroup G] (P : G) (n : ℕ)
    (hn : n.Prime) (hP : P ≠ 0) (h : n • P = 0) : addOrderOf P = n := by
  let _ : Fact n.Prime := ⟨hn⟩
  exact addOrderOf_eq_prime h hP
