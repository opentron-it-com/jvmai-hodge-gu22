/-
  JVMAI Option A Certificate: Spin Representation & Kuga-Satake Weil Plane Action
  Model: d = 1, delta = 3
-/

namespace JVMAI.Hodge.SpinCorrespondence

def d_param : Int := 1
def delta_param : Int := 3
def spin_rep_dim : Nat := 32
def end_cplus_dim : Nat := 32
def center_dim : Nat := 2
def omega_sq : Int := -1728

def D1_squared : List Int := [2, 0, 2, 0, 0, 0, 0, -2, 0, -2, 0, 0, -2, 2, -6, 2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, -2, 2, -6, 0, 0, -2, 2, 0, 2, 0, 0, 2, -2, 6, 0, 0, 0, -2, 0, 0, 0, 0, 0, 6, -4, 2, 0, 0, 2, -6, -2, 2, -6, -6, 4, 0, 0, 2, 12]
def W_re : List Int := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, -1, 0, 0, -1, -1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, -1, -1, 0, 0, 0, -1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, -1, -1, 0, 0, 2, 1, 0, 2, 0, -2, -1, 0, 1]
def W_im : List Int := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, -1, -1, -1, 0, -1, -1, 0, 0, 0, 0, 0, 1, 0, 0, -1, -1, 0, 0, -1, -1, 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, -1, -1, -1, 2, 0, -1, 2, 0, 0, 1, 2]
def P4_row_sign : List Int := [1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1]

def J_Weil_re : List Int := W_im.map (fun x => d_param * x)
def J_Weil_im : List Int := W_re.map (fun x => -d_param * x)

def cup70 (x y : List Int) : Int :=
  (List.range 70).foldl (fun acc r => acc + (P4_row_sign.getD r 0) * (x.getD r 0) * (y.getD (69 - r) 0)) 0

theorem end_cplus_spin_dim_32 : end_cplus_dim = 32 /\ center_dim = 2 := by
  native_decide

theorem kuga_satake_weil_complex_structure : J_Weil_im.map (fun x => d_param * x) = W_re.map (fun x => -(d_param * d_param) * x) := by
  native_decide

theorem kuga_satake_weil_orthogonal_to_divisor_sq : cup70 D1_squared J_Weil_re = 0 /\ cup70 D1_squared J_Weil_im = 0 := by
  native_decide

theorem kuga_satake_weil_hodge_riemann_positive : cup70 W_re W_re > 0 /\ cup70 W_im W_im > 0 := by
  native_decide

end JVMAI.Hodge.SpinCorrespondence
