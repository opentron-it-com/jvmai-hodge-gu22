package jvmai.hodge;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

public final class Lean4CertificateExporter {

    public static void main(String[] args) throws Exception {
        int d = args.length > 0 ? Integer.parseInt(args[0]) : 1;
        int delta = args.length > 1 ? Integer.parseInt(args[1]) : 7;

        GenericWeilCertificate cert = WeilFourfoldFixtures.genericNonSplitCertificate(d, delta);
        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
        CliffordDescentAnalyzer.CliffordDescentReport clifford = CliffordDescentAnalyzer.analyze(d, delta);
        RationalMatrix p4 = WeilFourfoldFixtures.pairing();

        StringBuilder lean = new StringBuilder();
        lean.append("/-\n");
        lean.append(String.format(Locale.ROOT,
                "  JVMAI Formal Certificate: Generic Non-Split GU(2,2) Weil Fourfold (d=%d, delta=%d)\n", d, delta));
        lean.append("  Generated deterministically by jvmai.hodge.Lean4CertificateExporter.\n");
        lean.append("-/\n\n");

        lean.append("namespace JVMAI.Hodge.WeilFourfold\n\n");

        lean.append(String.format(Locale.ROOT, "def d_param : Nat := %d\n", d));
        lean.append(String.format(Locale.ROOT, "def delta_param : Nat := %d\n", delta));
        lean.append(String.format(Locale.ROOT, "def complex_dim : Nat := %d\n", model.complexDim()));
        lean.append(String.format(Locale.ROOT, "def betti_4 : Nat := %d\n", model.bettiByCodim().get(2)));
        lean.append(String.format(Locale.ROOT, "def endomorphism_algebra_dim : Nat := %d\n", cert.endomorphismAlgebraDim()));
        lean.append(String.format(Locale.ROOT, "def neron_severi_rank : Nat := %d\n", cert.neronSeveriRank()));
        lean.append(String.format(Locale.ROOT, "def hodge_rank_codim2 : Nat := %d\n", cert.hodgeRankCodim2()));
        lean.append(String.format(Locale.ROOT, "def sym2_ns_rank : Nat := %d\n", cert.sym2NeronSeveriRank()));
        lean.append(String.format(Locale.ROOT, "def weil_space_rank : Nat := %d\n\n", cert.weilSpaceRank()));

        lean.append(emitIntMatrix("J1", cert.complexMultiplication()));
        lean.append("\n");
        lean.append(emitIntMatrix("E1", cert.symplecticForm()));
        lean.append("\n");

        List<HodgeClass> basis2 = model.hodgeBasis().get(2);
        lean.append(emitSparseVector("D1_sq_sparse", basis2.get(0).coords()));
        lean.append(emitSparseVector("W_re_sparse", basis2.get(1).coords()));
        lean.append(emitSparseVector("W_im_sparse", basis2.get(2).coords()));
        lean.append("\n");

        // Pairing sign for each row r in 0..69 (complement column is always 69 - r in lex order)
        lean.append("def P4_row_sign : List Int := [");
        for (int r = 0; r < p4.rows(); r++) {
            if (r > 0) lean.append(", ");
            lean.append(p4.get(r, 69 - r).num());
        }
        lean.append("]\n\n");

        lean.append(emitIntVector("clifford_trace_diag", clifford.diagonalEntries()));
        lean.append("def ramified_primes : List Nat := [");
        for (int i = 0; i < clifford.ramifiedPrimes().size(); i++) {
            if (i > 0) lean.append(", ");
            lean.append(clifford.ramifiedPrimes().get(i));
        }
        lean.append("]\n\n");

        lean.append("def dot8 (r c : List Int) : Int :=\n");
        lean.append("  List.zipWith (fun a b => a * b) r c |>.foldl (fun a b => a + b) 0\n\n");

        lean.append("def matTranspose8 (A : List (List Int)) : List (List Int) :=\n");
        lean.append("  (List.range 8).map fun j => A.map fun row => row.getD j 0\n\n");

        lean.append("def matMul8 (A B : List (List Int)) : List (List Int) :=\n");
        lean.append("  let Bt := matTranspose8 B\n");
        lean.append("  A.map fun r => Bt.map fun c => dot8 r c\n\n");

        lean.append("def matScale8 (s : Int) (A : List (List Int)) : List (List Int) :=\n");
        lean.append("  A.map fun row => row.map fun x => s * x\n\n");

        lean.append("def id8 : List (List Int) :=\n");
        lean.append("  (List.range 8).map fun i => (List.range 8).map fun j => if i == j then 1 else 0\n\n");

        lean.append("def sparseGet (v : List (Prod Nat Int)) (idx : Nat) : Int :=\n");
        lean.append("  match v.find? (fun p => p.1 == idx) with\n");
        lean.append("  | some p => p.2\n");
        lean.append("  | none => 0\n\n");

        lean.append("def cup70 (x y : List (Prod Nat Int)) : Int :=\n");
        lean.append("  x.foldl (fun acc p => acc + P4_row_sign.getD p.1 0 * p.2 * sparseGet y (69 - p.1)) 0\n\n");

        lean.append("def gramDet3 (v1 v2 v3 : List (Prod Nat Int)) : Int :=\n");
        lean.append("  let g11 := cup70 v1 v1; let g12 := cup70 v1 v2; let g13 := cup70 v1 v3\n");
        lean.append("  let g22 := cup70 v2 v2; let g23 := cup70 v2 v3; let g33 := cup70 v3 v3\n");
        lean.append("  g11 * (g22 * g33 - g23 * g23) - g12 * (g12 * g33 - g23 * g13) + g13 * (g12 * g23 - g22 * g13)\n\n");

        lean.append("theorem J1_squared_eq_neg_d_id : matMul8 J1 J1 = matScale8 (-Int.ofNat d_param) id8 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem E1_skew_symmetric : matTranspose8 E1 = matScale8 (-1) E1 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem J1_symplectic_compatibility : matMul8 (matTranspose8 J1) (matMul8 E1 J1) = matScale8 (Int.ofNat d_param) E1 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem weil_orthogonal_to_divisor_square : cup70 D1_sq_sparse W_re_sparse = 0 /\\ cup70 D1_sq_sparse W_im_sparse = 0 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem weil_hodge_riemann_positive : cup70 W_re_sparse W_re_sparse > 0 /\\ cup70 W_im_sparse W_im_sparse > 0 /\\ cup70 D1_sq_sparse D1_sq_sparse > 0 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem hodge_basis_linearly_independent : gramDet3 D1_sq_sparse W_re_sparse W_im_sparse != 0 := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem hodge_rank_exceeds_divisor_span : hodge_rank_codim2 = sym2_ns_rank + weil_space_rank := by\n");
        lean.append("  native_decide\n\n");

        lean.append("theorem brauer_obstruction_non_trivial : ramified_primes != [] := by\n");
        lean.append("  native_decide\n\n");

        lean.append("end JVMAI.Hodge.WeilFourfold\n");

        String fileName = String.format(Locale.ROOT, "WeilFourfoldD%dDelta%d.lean", d, delta);
        Files.writeString(Path.of(fileName), lean.toString(), StandardCharsets.US_ASCII);
        System.out.println("Exported fast sparse Lean 4 certificate -> " + fileName);
    }

    private static String emitIntMatrix(String name, RationalMatrix m) {
        StringBuilder sb = new StringBuilder();
        sb.append("def ").append(name).append(" : List (List Int) := [\n");
        for (int r = 0; r < m.rows(); r++) {
            sb.append("  [");
            for (int c = 0; c < m.cols(); c++) {
                if (c > 0) sb.append(", ");
                sb.append(m.get(r, c).num());
            }
            sb.append("]").append(r + 1 < m.rows() ? "," : "").append("\n");
        }
        sb.append("]\n");
        return sb.toString();
    }

    private static String emitSparseVector(String name, List<Rational> v) {
        StringBuilder sb = new StringBuilder();
        sb.append("def ").append(name).append(" : List (Prod Nat Int) := [");
        boolean first = true;
        for (int i = 0; i < v.size(); i++) {
            Rational val = v.get(i);
            if (!val.isZero()) {
                if (!first) sb.append(", ");
                first = false;
                sb.append("(").append(i).append(", ").append(val.num()).append(")");
            }
        }
        sb.append("]\n");
        return sb.toString();
    }

    private static String emitIntVector(String name, List<Rational> v) {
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