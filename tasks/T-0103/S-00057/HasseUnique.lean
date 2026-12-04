import Mathlib.Tactic.Linarith

theorem multiple_unique_in_hasse_interval
    (p n h N B : ℤ) (hn : 0 < n) (_hB : 0 ≤ B)
    (hlarge : 16*p < n^2) (hradius : B^2 ≤ 4*p)
    (hdiv : n ∣ N)
    (h₁ : p+1-B ≤ h*n) (h₂ : h*n ≤ p+1+B)
    (h₃ : p+1-B ≤ N) (h₄ : N ≤ p+1+B) : N = h*n := by
  obtain ⟨k, rfl⟩ := hdiv
  have hwidth : 2*B < n := by
    by_contra! hle
    nlinarith [mul_nonneg (show 0 ≤ 2*B-n by omega)
      (show 0 ≤ 2*B+n by omega)]
  rcases lt_trichotomy k h with hlt | heq | hgt
  · nlinarith [mul_nonneg (le_of_lt hn) (show 0 ≤ h-k-1 by omega)]
  · rw [heq, mul_comm]
  · nlinarith [mul_nonneg (le_of_lt hn) (show 0 ≤ k-h-1 by omega)]
