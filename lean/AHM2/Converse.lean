import Mathlib

/-!
# Converse direction: a negative direction off the Ramanujan interval

For every even `d = 2 (k + 1)` the periodic Temperley--Lieb Gram matrix has two semi-meanders
`a, b` whose diagram has `k` contractible loops and one non-contractible loop, so that the principal
`2 × 2` minor of `(-1)^(d/2) G(T)` on `{a, b}` is `[[2^(k+1), ±2^k T], [±2^k T, 2^(k+1)]]`.
For real `|T| > 2` this minor is indefinite.
-/

namespace SC2.Converse

/-- A binary form `A x² + 2 B x y + A y²` with `A < |B|` takes a negative value. -/
theorem quad_neg (A B : ℝ) (h : A < |B|) :
    ∃ x y : ℝ, A * x ^ 2 + 2 * B * x * y + A * y ^ 2 < 0 := by
  rcases le_or_gt 0 B with hB | hB
  · refine ⟨1, -1, ?_⟩
    rw [abs_of_nonneg hB] at h
    nlinarith
  · refine ⟨1, 1, ?_⟩
    rw [abs_of_neg hB] at h
    nlinarith

/-- The diagonal `2^(k+1)` is smaller than the off-diagonal `|2^k T|` when `|T| > 2`. -/
theorem minor_entries (k : ℕ) (T : ℝ) (hT : 2 < |T|) :
    (2 : ℝ) ^ (k + 1) < |(2 : ℝ) ^ k * T| := by
  have h0 : (0 : ℝ) < 2 ^ k := by positivity
  rw [abs_mul, abs_of_pos h0, pow_succ]
  nlinarith

/-- Off the Ramanujan interval the alien form of a quaternionic block has a negative direction. -/
theorem gram_not_posSemidef (k : ℕ) (T : ℝ) (hT : 2 < |T|) (ε : ℝ) (hε : ε = 1 ∨ ε = -1) :
    ∃ x y : ℝ, (2 : ℝ) ^ (k + 1) * x ^ 2 + 2 * (ε * (2 : ℝ) ^ k * T) * x * y
      + (2 : ℝ) ^ (k + 1) * y ^ 2 < 0 := by
  apply quad_neg
  have h := minor_entries k T hT
  rcases hε with rfl | rfl
  · simpa using h
  · have : |(-1 : ℝ) * 2 ^ k * T| = |(2 : ℝ) ^ k * T| := by
      rw [mul_assoc, abs_mul]; simp
    rw [this]; exact h

/-- The unitary surface: on the circle, `det (-M) = |a - b|²` for `n = 2`, written with
`a⁻¹ = conj a`, `b⁻¹ = conj b`: `4 - |a + b|² = |a - b|²` when `|a| = |b| = 1`. -/
theorem unitary_n2_det (a b : ℂ) (ha : Complex.normSq a = 1) (hb : Complex.normSq b = 1) :
    4 - Complex.normSq (a + b) = Complex.normSq (a - b) := by
  have h1 := Complex.normSq_add a b
  have h2 := Complex.normSq_sub a b
  linarith

end SC2.Converse
