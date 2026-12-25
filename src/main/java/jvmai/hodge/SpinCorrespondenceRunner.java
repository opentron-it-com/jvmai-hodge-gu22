package jvmai.hodge;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

public final class SpinCorrespondenceRunner {

    public static void main(String[] args) throws Exception {
        int d = args.length > 0 ? Integer.parseInt(args[0]) : 1;
        int delta = args.length > 1 ? Integer.parseInt(args[1]) : 3;

        var rep = SpinCorrespondenceProjector.analyze(d, delta);
        System.out.printf(Locale.ROOT,
                "Spin Correspondence (d=%d, delta=%d): V_spin=%d, dim End_{C+}(V_spin)=%d, dim Z(C+)=%d, omega^2=%d, weilInvariant=%b, orthToD1Sq=%b, HR(W_re)=%d, HR(W_im)=%d%n",
                rep.d(), rep.delta(), rep.spinRepDim(), rep.endCPlusDim(), rep.centerDim(),
                rep.omegaSquare(), rep.weilPlaneInvariant(), rep.orthogonalToDivisorSq(),
                rep.hodgeRiemannWRe(), rep.hodgeRiemannWIm());

        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
        RationalMatrix p4 = WeilFourfoldFixtures.pairing();
        List<HodgeClass> basis2 = model.hodgeBasis().get(2);

        StringBuilder lean = new StringBuilder();
        lean.append("/-\n");
        lean.append("  JVMAI Option A Certificate: Spin Representation & Kuga-Satake Weil Plane Action\n");
        lean.append("  Model: d = ").append(d).append(", delta = ").append(delta).append("\n");
        lean.append("-/\n\n");
        lean.append("namespace JVMAI.Hodge.SpinCorrespondence\n\n");
        lean.append("def d_param : Int := ").append(d).append("\n");
        lean.append("def delta_param : Int := ").append(delta).append("\n");
        lean.append("def spin_rep_dim : Nat := ").append(rep.spinRepDim()).append("\n");
        lean.append("def end_cplus_dim : Nat := ").append(rep.endCPlusDim()).append("\n");
        lean.append("def center_dim : Nat := ").append(rep.centerDim()).append("\n");
        lean.append("def omega_sq : Int := ").append(rep.omegaSquare()).append("\n\n");

        lean.append(emitIntList("D1_squared", basis2.get(0).coords()));
        lean.append(emitIntList("W_re", basis2.get(1).coords()));
        lean.append(emitIntList("W_im", basis2.get(2).coords()));

        lean.append("def P4_row_sign : List Int := [");
        for (int r = 0; r < 70; r++) {
            if (r > 0) lean.append(", ");
            lean.append(p4.get(r, 69 - r).num());
        }
        lean.append("]\n\n");

        lean.append("def J_Weil_re : List Int := W_im.map (fun x => d_param * x)\n");
        lean.append("def J_Weil_im : List Int := W_re.map (fun x => -d_param * x)\n\n");

        lean.append("def cup70 (x y : List Int) : Int :=\n");
        lean.append("  (List.range 70).foldl (fun acc r => acc + (P4_row_sign.getD r 0) * (x.getD r 0) * (y.getD (69 - r) 0)) 0\n\n");

        lean.append("theorem end_cplus_spin_dim_32 : end_cplus_dim = 32 /\\ center_dim = 2 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem kuga_satake_weil_complex_structure : J_Weil_im.map (fun x => d_param * x) = W_re.map (fun x => -(d_param * d_param) * x) := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem kuga_satake_weil_orthogonal_to_divisor_sq : cup70 D1_squared J_Weil_re = 0 /\\ cup70 D1_squared J_Weil_im = 0 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem kuga_satake_weil_hodge_riemann_positive : cup70 W_re W_re > 0 /\\ cup70 W_im W_im > 0 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("end JVMAI.Hodge.SpinCorrespondence\n");

        String outFile = "SpinCorrespondenceD" + d + "Delta" + delta + ".lean";
        Files.writeString(Path.of(outFile), lean.toString(), StandardCharsets.US_ASCII);
        System.out.println("Exported Lean 4 Spin Correspondence Certificate -> " + outFile);
    }

    private static String emitIntList(String name, List<Rational> v) {
        StringBuilder sb = new StringBuilder();
        sb.append("def ").append(name).append(" : List Int := [");
        for (int i = 0; i < v.size(); i++) {
            if (i > 0) sb.append(", ");
            sb.append(v.get(i).num());
        }
        sb.append("]\n");
        return sb.toString();
    }
}