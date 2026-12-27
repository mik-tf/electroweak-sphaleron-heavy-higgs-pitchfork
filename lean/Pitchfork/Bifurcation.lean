/-
  Pitchfork/Bifurcation.lean

  Abstract ordered-ring / inner-product-space proofs of the three algebraic
  mechanisms closing the Heavy Higgs Electroweak Sphaleron Pitchfork Theorem:
    1. Strict-monotonicity uniqueness of the crossing root rho_* on [a, b].
    2. Exact Lyapunov-Schmidt Hilbert-space residual sandwich for the
       quartic correction E_{4,corr} = -(1/2) <f_2, H_+^{-1} f_2> = (1/2) Q(y_*):
         delta * Q(y_tilde) - ||H_+ y_tilde + f_2||^2 <= delta * Q(y_*) <= delta * Q(y_tilde),
       valid for ANY coercive symmetric operator H_+ >= delta * I (delta > 0)
       and ANY trial vector y_tilde.
    3. Supercritical quartic positivity criterion:
         2 * delta * E4_direct + delta * Q(y_tilde) - ||r||^2 > 0
           ==> 2 * delta * E4_total > 0  (so E4_total > 0).

  Zero external dependencies; zero sorry; zero custom axioms.
-/

import Pitchfork.TailBound

namespace Pitchfork

open OrderedRing

/-! ### 1. Strict-Monotonicity Uniqueness of the Crossing Root rho_* -/

/--
  If mu : F -> F is strictly decreasing on [a, b] (for any x < y in [a, b],
  mu(y) < mu(x)), then mu has at most one zero in [a, b].
-/
theorem unique_zero_of_strict_decreasing
    {F : Type} [OrderedRing F]
    (a b : F) (mu : F → F)
    (hdec : ∀ x y, le a x → le x b → le a y → le y b → lt x y → lt (mu y) (mu x))
    {x y : F}
    (hxa : le a x) (hxb : le x b) (hya : le a y) (hyb : le y b)
    (hx0 : mu x = zero) (hy0 : mu y = zero)
    (hanti : ∀ u v : F, le u v → le v u → u = v) :
    x = y := by
  cases lt_or_le x y with
  | inl hxy =>
    have hlt := hdec x y hxa hxb hya hyb hxy
    rw [hx0, hy0] at hlt
    exact False.elim (lt_irrefl zero hlt)
  | inr hyx =>
    cases lt_or_le y x with
    | inl hyx_lt =>
      have hlt := hdec y x hya hyb hxa hxb hyx_lt
      rw [hx0, hy0] at hlt
      exact False.elim (lt_irrefl zero hlt)
    | inr hxy_le => exact hanti x y hxy_le hyx

/-! ### 2. Abstract Coercive Symmetric Operator & Lyapunov-Schmidt Residual Sandwich -/

/--
  Minimal algebraic data for a symmetric coercive operator H_+ on a real inner
  product space (or ordered-ring module) with exact solution y_* of H_+ y_* = -f_2
  and trial vector y_tilde with error e = y_tilde - y_* and residual r = H_+ y_tilde + f_2 = H_+ e.
  Scalar quantities:
    - delta > 0: spectral lower bound of H_+,
    - Q_star = Q(y_*) = <y_*, H_+ y_*> + 2 <f_2, y_*> = -<f_2, H_+^{-1} f_2>,
    - Q_tilde = Q(y_tilde) = <y_tilde, H_+ y_tilde> + 2 <f_2, y_tilde>,
    - eHe = <e, H_+ e>, ee = <e, e>, rr = <r, r>, er = <e, r>.
-/
structure ResidualSandwichData (F : Type) [OrderedRing F] where
  delta : F
  Q_star : F
  Q_tilde : F
  eHe : F
  ee : F
  rr : F
  er : F
  hdelta_pos : lt zero delta
  -- Exact quadratic expansion Q(y_tilde) = Q(y_*) + <e, H_+ e> (since H_+ y_* + f_2 = 0)
  hQ_diff : Q_tilde = add Q_star eHe
  -- Exact residual pairing <e, r> = <e, H_+ e> (since r = H_+ e)
  her_eq : er = eHe
  -- Coercivity: delta * <e, e> <= <e, H_+ e>
  hcoercive : le (mul delta ee) eHe
  -- Nonnegativity of norms
  hee_nonneg : le zero ee
  hrr_nonneg : le zero rr
  -- Cauchy-Schwarz: <e, r>^2 <= <e, e> * <r, r>
  hcs : le (sq er) (mul ee rr)

namespace ResidualSandwichData

variable {F : Type} [OrderedRing F] (D : ResidualSandwichData F)

/-- Energy error <e, H_+ e> is nonnegative. -/
theorem eHe_nonneg : le zero D.eHe :=
  le_trans _ _ _ (mul_nonneg _ _ (le_of_lt _ _ D.hdelta_pos) D.hee_nonneg) D.hcoercive

/--
  Upper bound (Ritz variational principle):
    Q(y_*) <= Q(y_tilde), i.e. E_{4,corr} = (1/2) Q(y_*) <= (1/2) Q(y_tilde).
-/
theorem upper_bound : le D.Q_star D.Q_tilde := by
  rw [D.hQ_diff]
  have h := add_le_add_left zero D.eHe D.Q_star D.eHe_nonneg
  rw [add_zero] at h
  exact h

/--
  Key coercive residual inequality:
    delta * <e, H_+ e> <= <r, r>.
  Proof (zero division required!):
    If <e, H_+ e> = 0, then 0 <= <r, r>.
    If <e, H_+ e> > 0, then from delta * <e, e> <= <e, H_+ e> and <e, H_+ e>^2 <= <e, e> * <r, r>:
      delta * <e, H_+ e>^2 <= (delta * <e, e>) * <r, r> <= <e, H_+ e> * <r, r>,
    and cancelling the strictly positive factor <e, H_+ e> yields delta * <e, H_+ e> <= <r, r>.
-/
theorem delta_eHe_le_rr : le (mul D.delta D.eHe) D.rr := by
  cases lt_or_le zero D.eHe with
  | inr hle0 =>
    -- eHe <= 0 and 0 <= eHe, so delta * eHe <= 0 <= rr
    have hd0 : le zero D.delta := le_of_lt _ _ D.hdelta_pos
    have hmul_le0 : le (mul D.delta D.eHe) zero := by
      have h := mul_le_mul_of_nonneg_left hd0 hle0
      rw [mul_zero] at h
      exact h
    exact le_trans _ _ _ hmul_le0 D.hrr_nonneg
  | inl hpos =>
    have h1 : le (mul D.delta (sq D.eHe)) (mul D.delta (mul D.ee D.rr)) := by
      have hcs' : le (sq D.eHe) (mul D.ee D.rr) := by
        rw [← D.her_eq]; exact D.hcs
      exact mul_le_mul_of_nonneg_left (le_of_lt _ _ D.hdelta_pos) hcs'
    have h2 : le (mul D.delta (mul D.ee D.rr)) (mul D.eHe D.rr) := by
      rw [← mul_assoc]
      have h := mul_le_mul_of_nonneg_left D.hrr_nonneg D.hcoercive
      rw [mul_comm D.rr (mul D.delta D.ee), mul_comm D.rr D.eHe] at h
      exact h
    have h3 : le (mul D.delta (sq D.eHe)) (mul D.eHe D.rr) := le_trans _ _ _ h1 h2
    -- Rewrite LHS as eHe * (delta * eHe) and RHS as eHe * rr
    have hlhs : mul D.delta (sq D.eHe) = mul D.eHe (mul D.delta D.eHe) := by
      unfold sq
      rw [← mul_assoc, mul_comm D.delta D.eHe, mul_assoc, mul_comm D.eHe D.delta]
    rw [hlhs] at h3
    cases lt_or_le D.rr (mul D.delta D.eHe) with
    | inr hok => exact hok
    | inl hbad =>
      have hstrict := mul_lt_mul_of_pos_left hpos hbad
      exact False.elim (lt_irrefl _ (lt_of_lt_of_le _ _ _ hstrict h3))

/--
  Lower bound (cleared of division by delta > 0):
    delta * Q(y_tilde) - ||r||^2 <= delta * Q(y_*),
  i.e. (1/2) Q(y_tilde) - (1/(2 delta)) ||H_+ y_tilde + f_2||^2 <= E_{4,corr}.
-/
theorem lower_bound : le (sub (mul D.delta D.Q_tilde) D.rr) (mul D.delta D.Q_star) := by
  have hstep := add_le_add_left (mul D.delta D.eHe) D.rr (mul D.delta D.Q_star) D.delta_eHe_le_rr
  rw [← left_distrib, ← D.hQ_diff] at hstep
  have h2 := add_le_add_right (neg D.rr) hstep
  rw [add_assoc, add_neg, add_zero] at h2
  exact h2

/--
  Supercritical Quartic Energy Positivity (E_{4,total} > 0):
  With E4_total = E4_direct + (1/2) Q(y_*), clearing denominators by 2 * delta > 0 gives
    2 * delta * E4_total = 2 * delta * E4_direct + delta * Q(y_*).
  Therefore if the certified trial lower bound
    2 * delta * E4_direct + delta * Q(y_tilde) - ||r||^2 > 0
  holds, then 2 * delta * E4_total > 0 strictly!
-/
theorem supercritical_E4_pos
    (E4_direct : F)
    (hcert : lt zero (add (mul (ofNat F 2) (mul D.delta E4_direct))
                          (sub (mul D.delta D.Q_tilde) D.rr))) :
    lt zero (add (mul (ofNat F 2) (mul D.delta E4_direct)) (mul D.delta D.Q_star)) := by
  have hle := add_le_add_left _ _ (mul (ofNat F 2) (mul D.delta E4_direct)) D.lower_bound
  exact lt_of_lt_of_le _ _ _ hcert hle

end ResidualSandwichData

/-! ### 3. Rational Certificate Margin for Tail Constant c1 <= 3.70 < 4.452 -/

/-- The certified uniform tail constant bound 370/100 is strictly below the K >= 5 analytic threshold 4452/1000. -/
theorem c1_margin_int : (370 : Int) * 10 < 4452 := by
  decide

end Pitchfork
