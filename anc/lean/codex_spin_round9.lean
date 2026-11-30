import Mathlib

open scoped BigOperators

namespace SpinPrecessionRound9

/-- A positive left eigenvector certifies row bounds even for a signed matrix. -/
theorem signedRowCertificate {ι : Type*} [Fintype ι] [Nonempty ι]
    (A : ι → ι → ℝ) (x w : ι → ℝ) (σ lo hi : ℝ)
    (hx : ∀ i, 0 < x i) (hw : ∀ i, 0 < w i)
    (eigen : ∀ j, ∑ i, w i * A i j = σ * w j)
    (lower : ∀ i, lo * x i ≤ ∑ j, A i j * x j)
    (upper : ∀ i, ∑ j, A i j * x j ≤ hi * x i) :
    lo ≤ σ ∧ σ ≤ hi := by
  have mass : 0 < ∑ i, w i * x i :=
    Finset.sum_pos (fun i _ => mul_pos (hw i) (hx i)) Finset.univ_nonempty
  have weighted : ∑ i, w i * (∑ j, A i j * x j) = σ * (∑ i, w i * x i) := by
    calc
      _ = ∑ i, ∑ j, (w i * A i j) * x j := by
        simp only [Finset.mul_sum, mul_assoc]
      _ = ∑ j, ∑ i, (w i * A i j) * x j := Finset.sum_comm
      _ = σ * (∑ j, w j * x j) := by
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j _
        rw [← Finset.sum_mul, eigen, mul_assoc]
  constructor
  · apply le_of_mul_le_mul_right _ mass
    rw [← weighted, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => by
      simpa only [mul_left_comm lo (w i)] using mul_le_mul_of_nonneg_left (lower i) (hw i).le
  · apply le_of_mul_le_mul_right _ mass
    rw [← weighted, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => by
      simpa only [mul_left_comm hi (w i)] using mul_le_mul_of_nonneg_left (upper i) (hw i).le

/-- Diagonal similarity transports the positive eigenvector of the symmetric
weighted kernel to the left eigenvector of the signed row certificate. -/
theorem leftEigenFromSymmetric {ι : Type*} [Fintype ι]
    (K : ι → ι → ℝ) (d v : ι → ℝ) (σ : ℝ)
    (symm : ∀ i j, K i j = K j i)
    (eigen : ∀ j, ∑ i, (d j * K j i * d i) * v i = σ * v j) :
    ∀ j, ∑ i, (v i * d i) * (K i j * d j ^ 2) = σ * (v j * d j) := by
  intro j
  calc
    _ = (∑ i, (d j * K j i * d i) * v i) * d j := by
      rw [Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro i _
      rw [symm i j]
      ring
    _ = _ := by rw [eigen]; ring

/-- Absolute product error for a signed kernel and a rounded positive weight. -/
theorem signedEntryError (k kApprox weight weightApprox maxWeight eK eW : ℝ)
    (hk : |k| ≤ 1) (hw : 0 ≤ weightApprox) (hmax : weightApprox ≤ maxWeight)
    (hkError : |kApprox - k| ≤ eK) (hwError : |weightApprox - weight| ≤ eW) :
    |kApprox * weightApprox - k * weight| ≤ maxWeight * eK + eW := by
  have heK : 0 ≤ eK := (abs_nonneg _).trans hkError
  calc
    _ = |(kApprox - k) * weightApprox + k * (weightApprox - weight)| := by ring_nf
    _ ≤ |(kApprox - k) * weightApprox| + |k * (weightApprox - weight)| :=
      abs_add_le _ _
    _ ≤ _ := by
      rw [abs_mul, abs_mul, abs_of_nonneg hw]
      have first : |kApprox - k| * weightApprox ≤ maxWeight * eK := by
        calc
          _ ≤ eK * weightApprox := mul_le_mul_of_nonneg_right hkError hw
          _ ≤ eK * maxWeight := mul_le_mul_of_nonneg_left hmax heK
          _ = _ := mul_comm _ _
      have second : |k| * |weightApprox - weight| ≤ eW := by
        calc
          _ ≤ 1 * |weightApprox - weight| := mul_le_mul_of_nonneg_right hk (abs_nonneg _)
          _ ≤ eW := by simpa using hwError
      exact add_le_add first second

/-- The input to the row certificate can be checked with a single uniform
error radius times the sum of the positive trial coordinates. -/
theorem roundedRowCertificate {ι : Type*} [Fintype ι] [Nonempty ι]
    (A approx : ι → ι → ℝ) (x w : ι → ℝ) (σ lo hi error : ℝ)
    (hx : ∀ i, 0 < x i) (hw : ∀ i, 0 < w i)
    (eigen : ∀ j, ∑ i, w i * A i j = σ * w j)
    (entry : ∀ i j, |approx i j - A i j| ≤ error)
    (lower : ∀ i, lo * x i ≤ (∑ j, approx i j * x j) - error * ∑ j, x j)
    (upper : ∀ i, (∑ j, approx i j * x j) + error * ∑ j, x j ≤ hi * x i) :
    lo ≤ σ ∧ σ ≤ hi := by
  have radius (i : ι) : |(∑ j, approx i j * x j) - (∑ j, A i j * x j)| ≤
      error * ∑ j, x j := by
    rw [← Finset.sum_sub_distrib, Finset.mul_sum]
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    refine Finset.sum_le_sum fun j _ => ?_
    rw [← sub_mul, abs_mul, abs_of_pos (hx j)]
    exact mul_le_mul_of_nonneg_right (entry i j) (hx j).le
  apply signedRowCertificate A x w σ lo hi hx hw eigen
  · intro i
    have h := (abs_le.mp (radius i)).2
    linarith [lower i]
  · intro i
    have h := (abs_le.mp (radius i)).1
    linarith [upper i]

private theorem linearOnInterval (a b x lo hi : ℝ)
    (hxLo : lo ≤ x) (hxHi : x ≤ hi) (hlo : 0 ≤ a * lo + b) (hhi : 0 ≤ a * hi + b) :
    0 ≤ a * x + b := by
  rcases le_total 0 a with ha | ha
  · exact hlo.trans (add_le_add_left (mul_le_mul_of_nonneg_left hxLo ha) b)
  · exact hhi.trans (add_le_add_left (mul_le_mul_of_nonpos_left hxHi ha) b)

/-- Separate affinity means the four corners control the entire square. -/
theorem combinedAmplitudeBound (u v c a b : ℝ)
    (aLo : 3 / 4 ≤ a) (aHi : a ≤ 5) (bLo : 3 / 4 ≤ b) (bHi : b ≤ 5)
    (cornerLL : u * (3 / 4) * (3 / 4) + v ≤ c * (3 / 4 + 3 / 4))
    (cornerLH : u * (3 / 4) * 5 + v ≤ c * (3 / 4 + 5))
    (cornerHH : u * 5 * 5 + v ≤ c * (5 + 5)) :
    u * a * b + v ≤ c * (a + b) := by
  have atLow : 0 ≤ (c - u * (3 / 4)) * b + (c * (3 / 4) - v) := by
    apply linearOnInterval _ _ b (3 / 4) 5 bLo bHi <;> linarith
  have atHigh : 0 ≤ (c - u * 5) * b + (c * 5 - v) := by
    apply linearOnInterval _ _ b (3 / 4) 5 bLo bHi
    · linarith
    · linarith
  have interior := linearOnInterval (c - u * b) (c * b - v) a (3 / 4) 5 aLo aHi
    (by linarith) (by linarith)
  linarith

/-- The arithmetic implication of the analytic tail bounds, in units where
the product of the two right amplitudes is one and t = sqrt n. -/
theorem quantitativeTail (a b t D dh σ τ p q : ℝ)
    (aLo : 3 / 4 ≤ a) (aHi : a ≤ 5) (bLo : 3 / 4 ≤ b) (bHi : b ≤ 5)
    (tLo : 100 ≤ t) (Dpos : 0 < D) (Dupper : D ≤ 205 * a * b + 158)
    (step : dh * D ≤ (25 * a * b + 57 + (2 - 7 * t / 5) * (a + b)) / t ^ 4)
    (sigPos : 0 < σ + τ) (sigUpper : σ + τ ≤ 1)
    (stepScore : dh = 2 * (σ + τ) * (q - p)) :
    69 / (105800 * t ^ 3) ≤ p - q := by
  have tpos : 0 < t := by linarith
  have amp : 0 < a + b := by linarith
  have numerator := combinedAmplitudeBound 25 57 69 a b aLo aHi bLo bHi
    (by norm_num) (by norm_num) (by norm_num)
  have denominator := combinedAmplitudeBound 205 158 529 a b aLo aHi bLo bHi
    (by norm_num) (by norm_num) (by norm_num)
  have tailCoefficient : (69 / 100 : ℝ) * t ≤ (7 / 5 : ℝ) * t - 71 := by linarith
  have linear : 25 * a * b + 57 + (2 - 7 * t / 5) * (a + b) ≤
      -(69 / 100 * t) * (a + b) := by
    have bound := mul_le_mul_of_nonneg_right tailCoefficient amp.le
    linarith
  have dhBound : (69 / (100 * t ^ 3)) * (a + b) ≤ (-dh) * D := by
    have rhs := step.trans (div_le_div_of_nonneg_right linear (by positivity : 0 ≤ t ^ 4))
    have cancel : -(69 / 100 * t) * (a + b) / t ^ 4 = -(69 / (100 * t ^ 3)) * (a + b) := by
      field_simp
    rw [cancel] at rhs
    linarith
  have dhpos : 0 < -dh := by
    by_contra! h
    have product := mul_nonpos_of_nonpos_of_nonneg h Dpos.le
    have positive : 0 < (69 / (100 * t ^ 3)) * (a + b) := by positivity
    linarith
  have dhScaled : 69 / (52900 * t ^ 3) ≤ -dh := by
    have bound := dhBound.trans (mul_le_mul_of_nonneg_left (Dupper.trans denominator) dhpos.le)
    apply le_of_mul_le_mul_right _ amp
    have coefficient : (69 / (52900 * t ^ 3)) * 529 = 69 / (100 * t ^ 3) := by
      field_simp; ring
    calc
      _ = (69 / (100 * t ^ 3) * (a + b)) / 529 := by rw [← coefficient]; ring
      _ ≤ -dh * (529 * (a + b)) / 529 := div_le_div_of_nonneg_right bound (by norm_num)
      _ = _ := by ring
  have positiveGap : 0 < p - q := by
    by_contra! h
    have term := mul_nonpos_of_nonneg_of_nonpos (by positivity : 0 ≤ 2 * (σ + τ)) h
    linarith [show -dh = 2 * (σ + τ) * (p - q) by rw [stepScore]; ring]
  have scaledGap := mul_le_mul_of_nonneg_right sigUpper positiveGap.le
  have relation : 69 / (105800 * t ^ 3) = (69 / (52900 * t ^ 3)) / 2 := by ring
  rw [relation]
  apply (div_le_iff₀ (by norm_num : (0 : ℝ) < 2)).2
  linarith only [dhScaled, scaledGap, show -dh = 2 * (σ + τ) * (p - q) by rw [stepScore]; ring]

/-- The finite checker can compare two nonnegative quantities by squaring. -/
theorem gapFromSquare (g Q t : ℝ) (gPos : 0 < g) (Qpos : 0 < Q) (tPos : 0 < t)
    (square : (69 * (2 * Q)) ^ 2 ≤ (105800 * g) ^ 2 * (t ^ 2) ^ 3) :
    69 / (105800 * t ^ 3) ≤ g / (2 * Q) := by
  apply (div_le_div_iff₀ (by positivity) (by positivity)).2
  have bound : (69 * (2 * Q)) ^ 2 ≤ (g * (105800 * t ^ 3)) ^ 2 := by
    convert square using 1; ring
  exact le_of_pow_le_pow_left₀ (by norm_num) (by positivity) bound

/-- Exact finite certificates and the analytic tail imply the strict orders. -/
theorem joinOrders (integer half floorGap : ℕ → ℝ) (cutoff : ℕ)
    (integerStep : ∀ n, integer n < integer (n + 1))
    (gapPos : ∀ n, 0 < floorGap n)
    (finitePart : ∀ n < cutoff, floorGap n ≤ half n - half (n + 1))
    (tail : ∀ n ≥ cutoff, floorGap n ≤ half n - half (n + 1)) :
    StrictMono integer ∧ StrictAnti half := by
  refine ⟨strictMono_nat_of_lt_succ integerStep, strictAnti_nat_of_succ_lt ?_⟩
  intro n
  have bound : floorGap n ≤ half n - half (n + 1) := by
    rcases lt_or_ge n cutoff with h | h
    · exact finitePart n h
    · exact tail n h
  linarith [gapPos n]

#print axioms leftEigenFromSymmetric
#print axioms signedEntryError
#print axioms roundedRowCertificate
#print axioms quantitativeTail
#print axioms gapFromSquare
#print axioms joinOrders

end SpinPrecessionRound9
