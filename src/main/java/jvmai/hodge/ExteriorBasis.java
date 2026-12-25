package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Single source of truth for the exterior algebra on Q^8 (bit i = e_{i+1}).
 * Subsets are generated recursively, so index order is lexicographic by construction.
 * Immutable after class initialisation, so safe to publish across threads.
 */
final class ExteriorBasis {

    static final int N = 8;
    /** MASKS[k][i] = i-th k-subset bitmask in lex order. */
    static final int[][] MASKS = new int[N + 1][];
    /** INDEX[mask] = position of mask within its degree (a mask determines its degree). */
    private static final int[] INDEX = new int[1 << N];
    /** Exact 70x70 intersection pairing on H^4, identical to the one exposed by WeilFourfoldFixtures. */
    static final RationalMatrix PAIRING4;

    static {
        for (int k = 0; k <= N; k++) {
            List<Integer> out = new ArrayList<>();
            gen(0, k, 0, out);
            MASKS[k] = out.stream().mapToInt(Integer::intValue).toArray();
            for (int i = 0; i < MASKS[k].length; i++) INDEX[MASKS[k][i]] = i;
        }
        int n = MASKS[4].length;                       // 70
        Rational[][] g = new Rational[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                int mi = MASKS[4][i], mj = MASKS[4][j];
                g[i][j] = (mi & mj) != 0 ? Rational.ZERO : Rational.of(sign(mi, mj), 1L);
            }
        java.util.List<Rational> flat = new ArrayList<>(n * n); for (Rational[] row : g) java.util.Collections.addAll(flat, row); PAIRING4 = new RationalMatrix(n, n, flat);
        if (PAIRING4.rank() != n) throw new IllegalStateException("H^4 pairing is degenerate");
    }

    private ExteriorBasis() {}

    /** Lex-order generation of k-subsets of {0..N-1}. */
    private static void gen(int start, int k, int mask, List<Integer> out) {
        if (k == 0) { out.add(mask); return; }
        for (int i = start; i <= N - k; i++) gen(i + 1, k - 1, mask | (1 << i), out);
    }

    /** Position of a basis mask within its degree. */
    static int index(int mask) { return INDEX[mask]; }

    /** Sign of e_I ^ e_J for disjoint I, J: (-1)^{#{(i in I, j in J) : i > j}}. */
    static int sign(int mi, int mj) {
        int inv = 0;
        for (int i = 0; i < N; i++)
            if ((mi >> i & 1) != 0) inv += Integer.bitCount(mj & ((1 << i) - 1));
        return (inv & 1) == 0 ? 1 : -1;
    }

    /** Exact H^4 intersection product <x, y> using the precomputed matrix. */
    static Rational pair4(Rational[] x, Rational[] y) {
        Rational s = Rational.ZERO;
        for (int i = 0; i < x.length; i++) {
            if (x[i].isZero()) continue;
            for (int j = 0; j < y.length; j++) {
                if (y[j].isZero()) continue;
                Rational p = PAIRING4.get(i, j);
                if (p.isZero()) continue;
                s = s.add(x[i].mul(y[j]).mul(p));
            }
        }
        return s;
    }
}
