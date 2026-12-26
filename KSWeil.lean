/-
  JVMAI Zero-Dependency Lean 4 Formalization of Lemma L1:
  Kuga-Satake Correspondence Algebraicity <-> Weil Class Algebraicity
  (Pure Lean 4 Core — no Mathlib required)
-/

namespace KSWeil

/-- Minimal Q-algebra interface over Lean 4 core -/
class QAlg (A : Type) where
  zero : A
  one : A
  add : A → A → A
  neg : A → A
  mul : A → A → A
  smul : Int → A → A
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  add_neg : ∀ x, add x (neg x) = zero
  smul_zero : ∀ x, smul 0 x = zero
  smul_one : ∀ x, smul 1 x = x
  smul_add : ∀ c x y, smul c (add x y) = add (smul c x) (smul c y)
  add_smul : ∀ c d x, smul (c + d) x = add (smul c x) (smul d x)
  smul_mul : ∀ c d x, smul c (smul d x) = smul (c * d) x
  qdiv : ∀ (c : Int) (x : A), c ≠ 0 → ∃ y, smul c y = x

/-- Subalgebra of algebraic cohomology classes (closed under 0, 1, +, *, and Z/Q-scaling) -/
structure AlgSubalgebra (A : Type) [QAlg A] where
  carrier : A → Prop
  zero_mem : carrier QAlg.zero
  one_mem : carrier QAlg.one
  add_mem : ∀ {x y}, carrier x → carrier y → carrier (QAlg.add x y)
  mul_mem : ∀ {x y}, carrier x → carrier y → carrier (QAlg.mul x y)
  smul_mem : ∀ (c : Int) {x}, carrier x → carrier (QAlg.smul c x)
  qdiv_mem : ∀ (c : Int) {x}, c ≠ 0 → carrier (QAlg.smul c x) → carrier x

/-- Polynomial expressions over generator index type ι -/
inductive Poly (ι : Type) where
  | const : Int → Poly ι
  | var   : ι → Poly ι
  | add   : Poly ι → Poly ι → Poly ι
  | mul   : Poly ι → Poly ι → Poly ι

namespace Poly
def eval {ι A : Type} [QAlg A] (g : ι → A) : Poly ι → A
  | const c => QAlg.smul c QAlg.one
  | var i   => g i
  | add p q => QAlg.add (eval g p) (eval g q)
  | mul p q => QAlg.mul (eval g p) (eval g q)

theorem eval_mem {ι A : Type} [QAlg A] (S : AlgSubalgebra A) (g : ι → A)
    (hg : ∀ i, S.carrier (g i)) : ∀ p : Poly ι, S.carrier (eval g p)
  | const c => S.smul_mem c S.one_mem
  | var i   => hg i
  | add p q => S.add_mem (eval_mem S g hg p) (eval_mem S g hg q)
  | mul p q => S.mul_mem (eval_mem S g hg p) (eval_mem S g hg q)
end Poly

/-- Abstract cohomology setup for Lemma L1:
  - Alg   : algebraic classes (closed under +, *, scaling)
  - Ops   : pullback, pushforward, Kunneth projectors, and cycle compositions
  - gen   : FFT for SL_4 (Direction <=): Gamma is a polynomial in generators from Alg or Ops(W)
  - T1,T2 : Casimir contractions (Direction =>) with non-zero determinant det = a*d - b*c != 0 -/
structure Setup (ι A : Type) [QAlg A] where
  Alg : AlgSubalgebra A
  Ops : (A → A) → Prop
  ops_mem : ∀ T, Ops T → ∀ x, Alg.carrier x → Alg.carrier (T x)
  Wre : A
  Wim : A
  Γ : A
  g : ι → A
  P : Poly ι
  gen : Γ = Poly.eval g P
  gen_alg : ∀ i, Alg.carrier (g i) ∨ ∃ T, Ops T ∧ (g i = T Wre ∨ g i = T Wim)
  T₁ : A → A
  T₂ : A → A
  T₁_mem : Ops T₁
  T₂_mem : Ops T₂
  a : Int
  b : Int
  c : Int
  d : Int
  det : Int
  h_det : det = a * d - b * c
  h_det_ne : det ≠ 0
  c₁ : T₁ Γ = QAlg.add (QAlg.smul a Wre) (QAlg.smul b Wim)
  c₂ : T₂ Γ = QAlg.add (QAlg.smul c Wre) (QAlg.smul d Wim)

def KSAlg {ι A : Type} [QAlg A] (S : Setup ι A) : Prop := S.Alg.carrier S.Γ
def WeilAlg {ι A : Type} [QAlg A] (S : Setup ι A) : Prop :=
  S.Alg.carrier S.Wre ∧ S.Alg.carrier S.Wim

/-- Algebraic 2x2 elimination over QAlg: recovers det * Wre and det * Wim in Alg -/
theorem elim_re {A : Type} [QAlg A] (x y : A) (a b c d : Int) :
    QAlg.add (QAlg.smul d (QAlg.add (QAlg.smul a x) (QAlg.smul b y)))
             (QAlg.smul (-b) (QAlg.add (QAlg.smul c x) (QAlg.smul d y)))
    = QAlg.smul (a * d - b * c) x := by
  rw [QAlg.smul_add, QAlg.smul_add, QAlg.smul_mul, QAlg.smul_mul, QAlg.smul_mul, QAlg.smul_mul]
  rw [← QAlg.add_assoc]
  have hswap : QAlg.add (QAlg.add (QAlg.smul (d * a) x) (QAlg.smul (d * b) y)) (QAlg.smul (-b * c) x)
             = QAlg.add (QAlg.add (QAlg.smul (d * a) x) (QAlg.smul (-b * c) x)) (QAlg.smul (d * b) y) := by
    rw [QAlg.add_assoc, QAlg.add_comm (QAlg.smul (d * b) y), ← QAlg.add_assoc]
  rw [hswap, QAlg.add_assoc]
  rw [← QAlg.add_smul, ← QAlg.add_smul]
  have h1 : d * a + -b * c = a * d - b * c := by rw [Int.mul_comm d a, Int.neg_mul]; omega
  have h2 : d * b + -b * d = 0 := by rw [Int.mul_comm d b, Int.neg_mul]; omega
  rw [h1, h2, QAlg.smul_zero, QAlg.add_comm, QAlg.zero_add]

theorem elim_im {A : Type} [QAlg A] (x y : A) (a b c d : Int) :
    QAlg.add (QAlg.smul (-c) (QAlg.add (QAlg.smul a x) (QAlg.smul b y)))
             (QAlg.smul a (QAlg.add (QAlg.smul c x) (QAlg.smul d y)))
    = QAlg.smul (a * d - b * c) y := by
  rw [QAlg.smul_add, QAlg.smul_add, QAlg.smul_mul, QAlg.smul_mul, QAlg.smul_mul, QAlg.smul_mul]
  rw [← QAlg.add_assoc]
  have hswap : QAlg.add (QAlg.add (QAlg.smul (-c * a) x) (QAlg.smul (-c * b) y)) (QAlg.smul (a * c) x)
             = QAlg.add (QAlg.add (QAlg.smul (-c * a) x) (QAlg.smul (a * c) x)) (QAlg.smul (-c * b) y) := by
    rw [QAlg.add_assoc, QAlg.add_comm (QAlg.smul (-c * b) y), ← QAlg.add_assoc]
  rw [hswap, QAlg.add_assoc]
  rw [← QAlg.add_smul, ← QAlg.add_smul]
  have h1 : -c * a + a * c = 0 := by rw [Int.mul_comm a c, Int.neg_mul]; omega
  have h2 : -c * b + a * d = a * d - b * c := by rw [Int.mul_comm (-c) b, Int.mul_neg]; omega
  rw [h1, h2, QAlg.smul_zero, QAlg.zero_add]

/-- Main Equivalence (Lemma L1): KSAlg <-> WeilAlg (up to non-zero determinant scaling det != 0) -/
theorem ks_iff_weil {ι A : Type} [QAlg A] (S : Setup ι A) : KSAlg S ↔ WeilAlg S := by
  constructor
  · intro h
    have h1 : S.Alg.carrier (S.T₁ S.Γ) := S.ops_mem S.T₁ S.T₁_mem S.Γ h
    have h2 : S.Alg.carrier (S.T₂ S.Γ) := S.ops_mem S.T₂ S.T₂_mem S.Γ h
    rw [S.c₁] at h1
    rw [S.c₂] at h2
    refine ⟨?_, ?_⟩
    · have hc := S.Alg.add_mem (S.Alg.smul_mem S.d h1) (S.Alg.smul_mem (-S.b) h2)
      rw [elim_re, ← S.h_det] at hc
      exact S.Alg.qdiv_mem S.det S.h_det_ne hc
    · have hc := S.Alg.add_mem (S.Alg.smul_mem (-S.c) h1) (S.Alg.smul_mem S.a h2)
      rw [elim_im, ← S.h_det] at hc
      exact S.Alg.qdiv_mem S.det S.h_det_ne hc
  · rintro ⟨hre, him⟩
    unfold KSAlg
    rw [S.gen]
    apply Poly.eval_mem
    intro i
    rcases S.gen_alg i with h | ⟨T, hT, h | h⟩
    · exact h
    · rw [h]; exact S.ops_mem T hT S.Wre hre
    · rw [h]; exact S.ops_mem T hT S.Wim him

/-- Unconditional Direction (<=): WeilAlg -> KSAlg via Weyl's FFT polynomial generation -/
theorem ks_of_weil {ι A : Type} [QAlg A] (S : Setup ι A) : WeilAlg S → KSAlg S := by
  rintro ⟨hre, him⟩
  unfold KSAlg
  rw [S.gen]
  apply Poly.eval_mem
  intro i
  rcases S.gen_alg i with h | ⟨T, hT, h | h⟩
  · exact h
  · rw [h]; exact S.ops_mem T hT S.Wre hre
  · rw [h]; exact S.ops_mem T hT S.Wim him

end KSWeil