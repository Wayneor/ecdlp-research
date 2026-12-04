import Mathlib.Algebra.GroupWithZero.Basic

/-! Montgomery batch inversion on a nonempty prefix and its remaining factors. -/

namespace MontgomeryBatch

/-- Value and counts of multiplication and inversion operations on field elements. -/
structure Counted (α : Type*) where
  val : α
  muls : Nat
  invs : Nat

def ret {α : Type*} (a : α) : Counted α := ⟨a, 0, 0⟩

def bind {α β : Type*} (x : Counted α) (f : α → Counted β) : Counted β :=
  let y := f x.val
  ⟨y.val, x.muls + y.muls, x.invs + y.invs⟩

variable {K : Type*} [CommGroupWithZero K]

def mulOp (a b : K) : Counted K := ⟨a * b, 1, 0⟩
def invOp (a : K) : Counted K := ⟨a⁻¹, 0, 1⟩

/-- Descend through the prefix products, invert the final product, then split each
prefix on the return path. The pair carries the inverse of the current prefix
and the ordered list of inverses of all remaining factors. -/
def nonempty : K → List K → Counted (K × List K)
  | a, [] => bind (invOp a) fun t => ret (t, [])
  | a, b :: bs =>
      bind (mulOp a b) fun ab =>
      bind (nonempty ab bs) fun parts =>
      bind (mulOp parts.1 b) fun ia =>
      bind (mulOp parts.1 a) fun ib =>
      ret (ia, ib :: parts.2)

/-- Total operation, with zero field operations on the empty input. -/
def batch : List K → Counted (List K)
  | [] => ret []
  | a :: xs => bind (nonempty a xs) fun parts => ret (parts.1 :: parts.2)

theorem nonempty_correct (xs : List K) (a : K) (ha : a ≠ 0)
    (hn : ∀ x ∈ xs, x ≠ 0) :
    nonempty a xs = ⟨(a⁻¹, xs.map (fun x => x⁻¹)), 3 * xs.length, 1⟩ := by
  induction xs generalizing a with
  | nil => rfl
  | cons b xs ih =>
    have hb : b ≠ 0 := hn b (by simp)
    have ht : ∀ x ∈ xs, x ≠ 0 := fun x hx => hn x (List.mem_cons_of_mem _ hx)
    have hrec := ih (a * b) (mul_ne_zero ha hb) ht
    have hleft : (a * b)⁻¹ * b = a⁻¹ := by
      rw [mul_comm a b, mul_inv_rev]
      exact inv_mul_cancel_right₀ hb _
    have hright : (a * b)⁻¹ * a = b⁻¹ := by
      rw [mul_inv_rev]
      exact inv_mul_cancel_right₀ ha _
    simp only [nonempty, bind, mulOp, ret, hrec, hleft, hright,
      List.map_cons, List.length_cons, Nat.mul_succ]
    congr 1
    omega

/-- Ordered output and exact operation counts for every list of nonzero inputs. -/
theorem batch_spec (xs : List K) (hn : ∀ x ∈ xs, x ≠ 0) :
    batch xs = ⟨xs.map (fun x => x⁻¹), 3 * (xs.length - 1), if xs.isEmpty then 0 else 1⟩ := by
  cases xs with
  | nil => rfl
  | cons a xs =>
    have ha : a ≠ 0 := hn a (by simp)
    have ht : ∀ x ∈ xs, x ≠ 0 := fun x hx => hn x (List.mem_cons_of_mem _ hx)
    simp [batch, bind, ret, nonempty_correct xs a ha ht]

/-- At any valid index this returns the inverse of the corresponding entry.
For an index beyond the end both sides are none. -/
theorem batch_getElem? (xs : List K) (hn : ∀ x ∈ xs, x ≠ 0) (i : Nat) :
    (batch xs).val[i]? = (xs[i]?).map (fun x : K => x⁻¹) := by
  rw [batch_spec xs hn]
  exact List.getElem?_map

end MontgomeryBatch
