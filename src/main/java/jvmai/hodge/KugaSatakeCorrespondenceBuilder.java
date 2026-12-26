package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Constructs the exact 64-dimensional Clifford algebra C(V, Q_V) and 32-dimensional
 * even Clifford subalgebra C^+(V, Q_V) over Q for the 6D trace quadratic form
 * Q_V = diag(2, -2, -2*delta, -2, -2*delta, 2*delta), verifying center structure
 * and splitting for the 16-dimensional Kuga-Satake abelian variety KS(V).
 */
public final class KugaSatakeCorrespondenceBuilder {

    public record KugaSatakeModel(
            int d,
            int delta,
            long[] diagQ,
            int cliffordDim,
            int evenCliffordDim,
            int evenCenterDim,
            long volumeElementSquare,
            int kugaSatakeDim,
            int kugaSatakeBetti1,
            boolean splitsOverQ,
            List<Long> ramifiedPrimes) {}

    private KugaSatakeCorrespondenceBuilder() {}

    public static KugaSatakeModel build(int d, int delta) {
        CliffordDescentAnalyzer.CliffordDescentReport report = CliffordDescentAnalyzer.analyze(d, delta);
        long[] q = new long[]{2L, -2L, -2L * delta, -2L * delta, -2L * delta, 2L * d * delta};

        // Multiply two basis blades maskA, maskB in 0..63 under e_i^2 = q[i], e_i e_j = -e_j e_i
        // Build exact 32 x 32 structure constants for even blades (popcount even)
        int[] evenBlades = new int[32];
        int[] indexOfBlade = new int[64];
        int idx = 0;
        for (int mask = 0; mask < 64; mask++) {
            if (Integer.bitCount(mask) % 2 == 0) {
                evenBlades[idx] = mask;
                indexOfBlade[mask] = idx;
                idx++;
            } else {
                indexOfBlade[mask] = -1;
            }
        }

        // Compute center Z(C^+(V, Q_V)) by solving [x, b_k] = 0 across all 32 even basis blades
        // Number of commutator equations: 32 * 32 = 1024 rows, 32 columns
        List<Rational> commCells = new ArrayList<>(1024 * 32);
        for (int k = 0; k < 32; k++) {
            int bk = evenBlades[k];
            // Row block for basis element bk: column j gets coefficient of [e_{evenBlades[j]}, e_{bk}]
            long[][] block = new long[32][32];
            for (int j = 0; j < 32; j++) {
                int bj = evenBlades[j];
                BladeProd prodJB = mulBlades(bj, bk, q);
                BladeProd prodBJ = mulBlades(bk, bj, q);
                int outIdx = indexOfBlade[prodJB.mask()];
                block[outIdx][j] += (prodJB.coeff() - prodBJ.coeff());
            }
            for (int r = 0; r < 32; r++) {
                for (int c = 0; c < 32; c++) {
                    commCells.add(Rational.of(block[r][c], 1L));
                }
            }
        }
        RationalMatrix commMat = new RationalMatrix(1024, 32, commCells);
        int centerDim = 32 - commMat.rank();

        // Volume element omega = e_0 e_1 e_2 e_3 e_4 e_5 (mask = 63)
        BladeProd omegaSq = mulBlades(63, 63, q);
        boolean splits = report.ramifiedPrimes().isEmpty();

        // Left-regular spin representation of C^+(V, Q_V) has real/rational dimension 32 => complex dim 16
        int ksDim = 16;
        int ksBetti1 = 32;

        return new KugaSatakeModel(
                d, delta, q, 64, 32, centerDim, omegaSq.coeff(),
                ksDim, ksBetti1, splits, report.ramifiedPrimes());
    }

    private record BladeProd(int mask, long coeff) {}

    private static BladeProd mulBlades(int a, int b, long[] q) {
        long coeff = 1L;
        // Count inversions: for each set bit i in b, count set bits j > i in a
        for (int i = 0; i < 6; i++) {
            if (((b >> i) & 1) != 0) {
                int higherBitsInA = Integer.bitCount(a & ~((1 << (i + 1)) - 1));
                if ((higherBitsInA & 1) != 0) {
                    coeff = -coeff;
                }
                if (((a >> i) & 1) != 0) {
                    coeff *= q[i];
                }
            }
        }
        return new BladeProd(a ^ b, coeff);
    }
}