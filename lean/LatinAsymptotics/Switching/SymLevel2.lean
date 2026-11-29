import LatinAsymptotics.Switching.SymLevel

/-!
# The bad switch events under a switch of two other columns
-/

open Finset

namespace LatinAsymptotics.Switching

variable {m n : ℕ}

/-- A path switch in the columns `x`, `f` whose chain avoids the symbols `a`, `b` does not move
these symbols. -/
theorem pathSwap_pos {R : PRect m n} (hR : IsLatin R) {x f y a b : Fin n} (h1 : Occ x y R)
    (h2 : ¬ Occ f y R) (hno : ¬ TouchPair x f a b y (inv R)) :
    ∀ t, (t = a ∨ t = b) → ∀ r col, (pathSwap x f y R r col = t ↔ R r col = t) := by
  obtain ⟨r0, rfl⟩ := h1
  have h0 : IsStart R x f r0 := isStart_of_not_occ h2
  have hno' : ∀ r ∈ chainRows R x f r0, ∀ t, t = a ∨ t = b → R r x ≠ t ∧ R r f ≠ t := by
    intro r hr t ht
    have key : (R r x = t ∨ R r f = t) → Touch (inv R) x f (R r0 x) t := fun e ↦ by
      refine ⟨r0, inv_apply_eq.mpr rfl, ?_, r, ?_, e.imp inv_apply_eq.mpr inv_apply_eq.mpr⟩
      · rw [inv_inv]; exact h0
      · rw [inv_inv]; exact hr
    have hnt : ¬ Touch (inv R) x f (R r0 x) t := by
      rcases ht with rfl | rfl
      · exact fun e ↦ hno (Or.inl e)
      · exact fun e ↦ hno (Or.inr e)
    exact ⟨fun e ↦ hnt (key (Or.inl e)), fun e ↦ hnt (key (Or.inr e))⟩
  intro t ht r col
  rw [pathSwap_eq hR rfl]
  by_cases hr : r ∈ chainRows R x f r0
  · obtain ⟨n1, n2⟩ := hno' r hr t ht
    by_cases hx : col = x
    · subst hx; rw [swapOn_left hr]; exact ⟨fun e ↦ absurd e n2, fun e ↦ absurd e n1⟩
    by_cases hf : col = f
    · subst hf; rw [swapOn_right hr]; exact ⟨fun e ↦ absurd e n1, fun e ↦ absurd e n2⟩
    rw [swapOn_of_ne hx hf]
  · rw [swapOn_of_not_mem hr]

/-- **The bad event is unchanged by a path switch of two other columns that avoids `a`, `b`.** -/
theorem swBad_pathSwap {J : ℕ} {R : PRect m n} (hR : R ∈ Om m n J) {c c' s h a b x f y : Fin n}
    (hxc : x ≠ c) (hxc' : x ≠ c') (hfc : f ≠ c) (hfc' : f ≠ c') (hx : J ≤ x.val)
    (hf : J ≤ f.val) (ha : J ≤ a.val) (hb : J ≤ b.val) (v : Fin n)
    (h1 : Occ x y R) (h2 : ¬ Occ f y R) (hno : ¬ TouchPair x f a b y (inv R)) :
    SwBad c c' s h a b v (pathSwap x f y R) ↔ SwBad c c' s h a b v R := by
  have hL := (mem_Om.mp hR).1
  obtain ⟨p1, -, -, -⟩ := pathSwap_spec hR hx hf h1 h2
  set R' := pathSwap x f y R with hR'
  have hL' := (mem_Om.mp p1).1
  have pa := pathSwap_pos hL h1 h2 hno a (Or.inl rfl)
  have pb := pathSwap_pos hL h1 h2 hno b (Or.inr rfl)
  obtain ⟨r0, rfl⟩ := h1
  have col : ∀ col, col ≠ x → col ≠ f → ∀ r, R' r col = R r col := fun col n1 n2 r ↦ by
    rw [hR', pathSwap_eq hL rfl, swapOn_of_ne n1 n2]
  have oa : Occ v a R' ↔ Occ v a R := exists_congr fun r ↦ pa r v
  have ob : Occ v b R' ↔ Occ v b R := exists_congr fun r ↦ pb r v
  have hl : Link R' c c' s h ↔ Link R c c' s h :=
    link_congr hL' (col c hxc.symm hfc.symm) (col c' hxc'.symm hfc'.symm) s h
  simp only [SwBad, oa, ob, hl]
  refine and_congr_right fun o1 ↦ and_congr_right fun o2 ↦ and_congr_right fun _ ↦ ?_
  obtain ⟨q1, -, -, -⟩ := symSwap_spec p1 ha hb (oa.mpr o1) fun e ↦ o2 (ob.mp e)
  have e1 := symSwap_congr (v := v) hL hL' pa pb (col c hxc.symm hfc.symm)
  have e2 := symSwap_congr (v := v) hL hL' pa pb (col c' hxc'.symm hfc'.symm)
  rw [not_iff_not]
  exact link_congr (mem_Om.mp q1).1 e1 e2 s h

end LatinAsymptotics.Switching
