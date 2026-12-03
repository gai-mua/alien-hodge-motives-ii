import Mathlib

/-!
# Positivity of the alien involution (Theorem U9, linear-algebra core)

In an orthonormal basis for the positive definite form `q` on the uniformised algebraic classes, the adjoint of an
endomorphism is its transpose, and `Tr (φ φ†) = ∑ φᵢⱼ²`, which is positive for `φ ≠ 0`.
-/

namespace SC2.Involution

open Matrix

variable {n : Type*} [Fintype n]

/-- `Tr (A Aᵀ)` is the sum of the squares of the entries. -/
theorem trace_mul_transpose (A : Matrix n n ℝ) :
    trace (A * Aᵀ) = ∑ i, ∑ j, A i j ^ 2 := by
  simp only [trace, diag_apply, Matrix.mul_apply, transpose_apply, sq]

/-- The involution is positive: `Tr (A Aᵀ) > 0` for `A ≠ 0`. -/
theorem trace_mul_transpose_pos (A : Matrix n n ℝ) (hA : A ≠ 0) :
    0 < trace (A * Aᵀ) := by
  rw [trace_mul_transpose]
  obtain ⟨i, j, hij⟩ : ∃ i j, A i j ≠ 0 := by
    by_contra h
    push Not at h
    exact hA (Matrix.ext h)
  have hpos : 0 < A i j ^ 2 := by positivity
  have hrow : 0 < ∑ j', A i j' ^ 2 :=
    lt_of_lt_of_le hpos
      (Finset.single_le_sum (f := fun j' => A i j' ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j))
  exact lt_of_lt_of_le hrow
    (Finset.single_le_sum (f := fun i' => ∑ j', A i' j' ^ 2)
      (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)) (Finset.mem_univ i))

/-- A self-adjoint matrix whose square has zero trace is zero (the radical step of U9). -/
theorem eq_zero_of_symm_trace_sq (B : Matrix n n ℝ) (hB : Bᵀ = B) (h : trace (B * B) = 0) : B = 0 := by
  by_contra hne
  have := trace_mul_transpose_pos B hne
  rw [hB] at this
  linarith

end SC2.Involution
