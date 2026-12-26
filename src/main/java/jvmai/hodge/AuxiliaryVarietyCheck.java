package jvmai.hodge;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Sound necessary conditions for an auxiliary abelian variety A (dim g) carrying the
 * Kuga-Satake / Spin action of a K3-type lattice T of rank n, signature (2, n-2).
 * Stateless, integer-only, thread-safe. A pass means "not refuted", never "exists".
 */
public final class AuxiliaryVarietyCheck {

    public record Report(boolean ok, List<String> violations) {
        public Report { violations = List.copyOf(violations); }
    }

    private AuxiliaryVarietyCheck() {}

    /** @param n rank of T (signature (2,n-2)); g = dim A; h10/h01 = Hodge numbers of H^1(A). */
    public static Report check(int n, long g, long h10, long h01) {
        List<String> v = new ArrayList<>();
        if (n < 3) { v.add("need n >= 3"); return new Report(false, v); }
        if (g <= 0) v.add("g must be positive");
        if (h10 != g || h01 != g) v.add("weight-1 Hodge numbers must be h10=h01=g");
        if (n - 2 < 62 && g > (1L << (n - 2)))
            v.add("g=" + g + " exceeds Kuga-Satake bound 2^(n-2)");

        // dim of (half-)spin representation of Spin(2, n-2) over C
        int m = n / 2;
        int spinExp = (n % 2 == 0) ? m - 1 : m;
        if (spinExp >= 62) return new Report(v.isEmpty(), v);
        long spin = 1L << spinExp;

        long minG = (2 * g >= spin) ? 0 : 1;
        if (minG == 1) v.add("2g=" + (2 * g) + " < spin dim " + spin + ": no faithful spin rep");

        if (n % 2 == 0) {
            int r = (((2 - (n - 2)) % 8) + 8) % 8; // (p-q) mod 8, p=2, q=n-2
            boolean complexOrQuat = (r == 2 || r == 4 || r == 6);
            if (complexOrQuat && g < spin)
                v.add("(p-q) mod 8 = " + r + " (complex/quaternionic spin): need g >= " + spin);
        }
        return new Report(v.isEmpty(), v);
    }

    /** Hodge numbers {h20, h11, h02} of Lambda^2 V_+ for Hermitian signature (a,b), a+b = 4. */
    public static long[] lambda2Numbers(int a, int b) {
        return new long[] { (long) a * (a - 1) / 2, (long) a * b, (long) b * (b - 1) / 2 };
    }

    /** Weil piece Lambda^4 V_+ is pure (2,2) iff a = b = 2 (a+b = 4). */
    public static boolean weilPieceIsType22(int a, int b) { return a == 2 && b == 2; }

    /** K3-type (h20 = 1) condition for Lambda^2 V_+. */
    public static boolean lambda2IsK3Type(int a, int b) { return lambda2Numbers(a, b)[0] == 1; }

    public static void main(String[] args) {
        System.out.println("check(6, 4, 4, 4) [Weil fourfold]: " + check(6, 4, 4, 4));
        System.out.println("check(6, 2, 2, 2) [Abelian surface]: " + check(6, 2, 2, 2));
        System.out.println("check(21, 2^19, 2^19, 2^19) [Generic K3]: " + check(21, 1L << 19, 1L << 19, 1L << 19));
        System.out.println("lambda2Numbers(2, 2): " + Arrays.toString(lambda2Numbers(2, 2)));
        System.out.println("weilPieceIsType22(2, 2): " + weilPieceIsType22(2, 2) + ", lambda2IsK3Type(2, 2): " + lambda2IsK3Type(2, 2));
    }
}