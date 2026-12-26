package jvmai.hodge;

import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

/**
 * Emits sparse non-zero rows of L2_mat and columns of Lam2_mat so Lean 4's kernel
 * reducer (`by decide`) verifies L2_mat * Lam2_mat = 54 * I_28 within browser memory limits.
 */
public final class LefschetzLambdaVerifier {

    public static void main(String[] args) throws Exception {
        int d = args.length > 0 ? Integer.parseInt(args[0]) : 1;
        int delta = args.length > 1 ? Integer.parseInt(args[1]) : 3;

        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
        List<Rational> d1Sq = model.hodgeBasis().get(2).get(0).coords();

        int[][] basis2 = new int[28][2];
        int idx2 = 0;
        for (int i = 0; i < 8; i++) {
            for (int j = i + 1; j < 8; j++) {
                basis2[idx2++] = new int[]{i, j};
            }
        }

        int[][] basis6 = new int[28][6];
        int idx6 = 0;
        for (int mask = 0; mask < 256; mask++) {
            if (Integer.bitCount(mask) == 6) {
                int p = 0;
                for (int b = 0; b < 8; b++) {
                    if (((mask >> b) & 1) != 0) basis6[idx6][p++] = b;
                }
                idx6++;
            }
        }

        int[][] basis4 = new int[70][4];
        int idx4 = 0;
        for (int mask = 0; mask < 256; mask++) {
            if (Integer.bitCount(mask) == 4) {
                int p = 0;
                for (int b = 0; b < 8; b++) {
                    if (((mask >> b) & 1) != 0) basis4[idx4][p++] = b;
                }
                idx4++;
            }
        }

        Rational[][] L2 = new Rational[28][28];
        for (int r = 0; r < 28; r++) {
            for (int c = 0; c < 28; c++) L2[r][c] = Rational.ZERO;
        }

        for (int c = 0; c < 28; c++) {
            int[] b2 = basis2[c];
            int mask2 = (1 << b2[0]) | (1 << b2[1]);
            for (int k = 0; k < 70; k++) {
                Rational coeff4 = d1Sq.get(k);
                if (coeff4.isZero()) continue;
                int[] b4 = basis4[k];
                int mask4 = (1 << b4[0]) | (1 << b4[1]) | (1 << b4[2]) | (1 << b4[3]);
                if ((mask4 & mask2) != 0) continue;
                int mask6 = mask4 | mask2;
                int sign = wedgeSign(b4, b2);
                int r = findMask6(basis6, mask6);
                L2[r][c] = L2[r][c].add(coeff4.mul(Rational.of(sign, 1L)));
            }
        }

        Rational[][] aug = new Rational[28][56];
        for (int r = 0; r < 28; r++) {
            for (int c = 0; c < 28; c++) {
                aug[r][c] = L2[r][c];
                aug[r][c + 28] = (r == c) ? Rational.ONE : Rational.ZERO;
            }
        }
        for (int col = 0; col < 28; col++) {
            int pivot = col;
            while (aug[pivot][col].isZero()) pivot++;
            Rational[] tmp = aug[pivot];
            aug[pivot] = aug[col];
            aug[col] = tmp;

            Rational div = aug[col][col];
            for (int j = 0; j < 56; j++) aug[col][j] = aug[col][j].div(div);
            for (int r = 0; r < 28; r++) {
                if (r != col && !aug[r][col].isZero()) {
                    Rational f = aug[r][col];
                    for (int j = 0; j < 56; j++) aug[r][j] = aug[r][j].sub(f.mul(aug[col][j]));
                }
            }
        }

        BigInteger scaleL = BigInteger.ONE;
        BigInteger scaleInv = BigInteger.ONE;
        for (int r = 0; r < 28; r++) {
            for (int c = 0; c < 28; c++) {
                scaleL = lcm(scaleL, L2[r][c].den());
                scaleInv = lcm(scaleInv, aug[r][c + 28].den());
            }
        }

        BigInteger[][] intL2 = new BigInteger[28][28];
        BigInteger[][] intLam2 = new BigInteger[28][28];
        for (int r = 0; r < 28; r++) {
            for (int c = 0; c < 28; c++) {
                intL2[r][c] = L2[r][c].num().multiply(scaleL.divide(L2[r][c].den()));
                Rational invEntry = aug[r][c + 28];
                intLam2[r][c] = invEntry.num().multiply(scaleInv.divide(invEntry.den()));
            }
        }
        BigInteger totalScale = scaleL.multiply(scaleInv);

        StringBuilder lean = new StringBuilder();
        lean.append("/-\n");
        lean.append("  JVMAI Kernel-Verified Sparse Certificate: 28x28 Hard Lefschetz L^2 & Inverse\n");
        lean.append("  Model: d = ").append(d).append(", delta = ").append(delta).append("\n");
        lean.append("-/\n\n");
        lean.append("namespace JVMAI.Hodge.LefschetzLambda\n\n");
        lean.append("def total_scale : Int := ").append(totalScale).append("\n\n");

        // Emit sparse rows of L2_mat: List (Nat x List (Nat x Int))
        lean.append("def L2_sparse_rows : List (Nat × List (Nat × Int)) := [\n");
        for (int r = 0; r < 28; r++) {
            lean.append("  (").append(r).append(", [");
            boolean first = true;
            for (int c = 0; c < 28; c++) {
                if (!intL2[r][c].equals(BigInteger.ZERO)) {
                    if (!first) lean.append(", ");
                    lean.append("(").append(c).append(", ").append(intL2[r][c]).append(")");
                    first = false;
                }
            }
            lean.append("])").append(r < 27 ? ",\n" : "\n");
        }
        lean.append("]\n\n");

        // Emit sparse columns of Lam2_mat: List (Nat x List (Nat x Int))
        lean.append("def Lam2_sparse_cols : List (Nat × List (Nat × Int)) := [\n");
        for (int c = 0; c < 28; c++) {
            lean.append("  (").append(c).append(", [");
            boolean first = true;
            for (int r = 0; r < 28; r++) {
                if (!intLam2[r][c].equals(BigInteger.ZERO)) {
                    if (!first) lean.append(", ");
                    lean.append("(").append(r).append(", ").append(intLam2[r][c]).append(")");
                    first = false;
                }
            }
            lean.append("])").append(c < 27 ? ",\n" : "\n");
        }
        lean.append("]\n\n");

        lean.append("def lookupVal : List (Nat × Int) → Nat → Int\n");
        lean.append("  | [], _ => 0\n");
        lean.append("  | (k, v) :: rest, idx => if k == idx then v else lookupVal rest idx\n\n");

        lean.append("def sparseDot (row col : List (Nat × Int)) : Int :=\n");
        lean.append("  row.foldl (fun acc (k, v) => acc + v * lookupVal col k) 0\n\n");

        lean.append("def checkAllRows : List (Nat × List (Nat × Int)) → Bool\n");
        lean.append("  | [] => true\n");
        lean.append("  | (r, row) :: rest =>\n");
        lean.append("    (Lam2_sparse_cols.all fun (c, col) =>\n");
        lean.append("      sparseDot row col == (if r == c then total_scale else 0)) && checkAllRows rest\n\n");

        lean.append("theorem hard_lefschetz_L2_invertible : checkAllRows L2_sparse_rows = true := by\n");
        lean.append("  decide\n\n");

        lean.append("end JVMAI.Hodge.LefschetzLambda\n");

        String outFile = "LefschetzLambdaD" + d + "Delta" + delta + ".lean";
        Files.writeString(Path.of(outFile), lean.toString(), StandardCharsets.UTF_8);
        System.out.printf(Locale.ROOT, "Exported Low-Memory Sparse 28x28 Lean 4 Certificate -> %s%n", outFile);
    }

    private static BigInteger lcm(BigInteger a, BigInteger b) {
        if (a.equals(BigInteger.ZERO) || b.equals(BigInteger.ZERO)) return BigInteger.ZERO;
        return a.divide(a.gcd(b)).multiply(b).abs();
    }

    private static int wedgeSign(int[] a, int[] b) {
        int[] combined = new int[a.length + b.length];
        System.arraycopy(a, 0, combined, 0, a.length);
        System.arraycopy(b, 0, combined, a.length, b.length);
        int inv = 0;
        for (int i = 0; i < combined.length; i++) {
            for (int j = i + 1; j < combined.length; j++) {
                if (combined[i] > combined[j]) inv++;
            }
        }
        return (inv % 2 == 0) ? 1 : -1;
    }

    private static int findMask6(int[][] basis6, int mask6) {
        for (int r = 0; r < 28; r++) {
            int m = 0;
            for (int x : basis6[r]) m |= (1 << x);
            if (m == mask6) return r;
        }
        throw new IllegalStateException("Mask6 not found");
    }
}