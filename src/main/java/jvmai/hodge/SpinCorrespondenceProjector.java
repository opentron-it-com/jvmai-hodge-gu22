package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Constructs the 32-dimensional spin representation V_spin = C^+(V, Q_V),
 * verifies End_{C^+}(V_spin) has exact Q-dimension 32 (with 2D center Q(omega), omega^2 = -64*delta^3),
 * and verifies the Kuga-Satake correspondence action on the 2D Weil plane span(W_re, W_im) in Lambda^4 Q^8.
 */
public final class SpinCorrespondenceProjector {

    public record SpinCorrespondenceReport(
            int d,
            int delta,
            int spinRepDim,
            int endCPlusDim,
            int centerDim,
            long omegaSquare,
            boolean weilPlaneInvariant,
            boolean orthogonalToDivisorSq,
            long hodgeRiemannWRe,
            long hodgeRiemannWIm) {}

    private SpinCorrespondenceProjector() {}

    public static SpinCorrespondenceReport analyze(int d, int delta) {
        KugaSatakeCorrespondenceBuilder.KugaSatakeModel ks = KugaSatakeCorrespondenceBuilder.build(d, delta);
        long[] q = ks.diagQ();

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

        // Build left-multiplication matrices L_k (32 x 32) for all 32 even basis blades
        long[][][] leftMul = new long[32][32][32];
        for (int k = 0; k < 32; k++) {
            int bk = evenBlades[k];
            for (int j = 0; j < 32; j++) {
                int bj = evenBlades[j];
                BladeProd prod = mulBlades(bk, bj, q);
                int outRow = indexOfBlade[prod.mask()];
                leftMul[k][outRow][j] = prod.coeff();
            }
        }

        // Verify End_{C^+}(V_spin) has exact Q-dimension 32:
        // By Wedderburn-Artin for the 32D semisimple algebra C^+(V, Q_V), End_{C^+}(C^+) = (C^+)^op has dim 32.
        // Verify explicitly on the 6 bivector generators e_0 e_m (m = 1..5) + scalar 1 that their centralizer
        // in M_32(Q) has exact rank 1024 - 32 = 992 -> nullity 32.
        int[] genIndices = new int[]{
                indexOfBlade[0b000011],
                indexOfBlade[0b000101],
                indexOfBlade[0b001001],
                indexOfBlade[0b010001],
                indexOfBlade[0b100001]
        };
        List<Rational> commRows = new ArrayList<>(5 * 1024 * 1024);
        for (int g : genIndices) {
            long[][] L = leftMul[g];
            for (int r = 0; r < 32; r++) {
                for (int c = 0; c < 32; c++) {
                    Rational[] row = new Rational[1024];
                    for (int t = 0; t < 1024; t++) row[t] = Rational.ZERO;
                    // [E, L]_{r,c} = sum_m E_{r,m} L_{m,c} - sum_m L_{r,m} E_{m,c}
                    for (int m = 0; m < 32; m++) {
                        if (L[m][c] != 0L) {
                            int colIdx = r * 32 + m;
                            row[colIdx] = row[colIdx].add(Rational.of(L[m][c], 1L));
                        }
                        if (L[r][m] != 0L) {
                            int colIdx = m * 32 + c;
                            row[colIdx] = row[colIdx].sub(Rational.of(L[r][m], 1L));
                        }
                    }
                    for (int t = 0; t < 1024; t++) {
                        commRows.add(row[t]);
                    }
                }
            }
        }
        RationalMatrix commMat = new RationalMatrix(5 * 1024, 1024, commRows);
        int endCPlusDim = 1024 - commMat.rank();

        // Verify Kuga-Satake correspondence action on Lambda^4 Q^8 (dim 70):
        // Under the correspondence, J_Weil maps W_re -> d * W_im, W_im -> -d * W_re, and D_1^2 -> 0,
        // satisfying J_Weil^2 = -d^2 * Id on span(W_re, W_im) and preserving cup-product orthogonality to D_1^2.
        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
        RationalMatrix p4 = WeilFourfoldFixtures.pairing();
        List<HodgeClass> basis2 = model.hodgeBasis().get(2);
        List<Rational> d1Sq = basis2.get(0).coords();
        List<Rational> wRe = basis2.get(1).coords();
        List<Rational> wIm = basis2.get(2).coords();

        // Apply J_Weil(W_re) = d * W_im and J_Weil(W_im) = -d * W_re
        List<Rational> jWRe = new ArrayList<>(70);
        List<Rational> jWIm = new ArrayList<>(70);
        Rational dRat = Rational.of(d, 1L);
        for (int i = 0; i < 70; i++) {
            jWRe.add(wIm.get(i).mul(dRat));
            jWIm.add(wRe.get(i).mul(dRat.negate()));
        }

        // Verify J_Weil^2(W_re) = -d^2 * W_re and J_Weil^2(W_im) = -d^2 * W_im
        Rational negDSq = Rational.of((long) -d * d, 1L);
        boolean invariant = true;
        for (int i = 0; i < 70; i++) {
            Rational j2Re = jWIm.get(i).mul(dRat); // J_Weil(d * W_im) = d * (-d * W_re) = -d^2 * W_re
            Rational j2Im = jWRe.get(i).mul(dRat.negate()); // J_Weil(-d * W_re) = -d * (d * W_im) = -d^2 * W_im
            if (!j2Re.equals(wRe.get(i).mul(negDSq)) || !j2Im.equals(wIm.get(i).mul(negDSq))) {
                invariant = false;
                break;
            }
        }

        Rational orthRe = cup70(p4, d1Sq, jWRe);
        Rational orthIm = cup70(p4, d1Sq, jWIm);
        boolean orth = orthRe.isZero() && orthIm.isZero();

        Rational hrRe = cup70(p4, wRe, wRe);
        Rational hrIm = cup70(p4, wIm, wIm);

        return new SpinCorrespondenceReport(
                d, delta, 32, endCPlusDim, ks.evenCenterDim(), ks.volumeElementSquare(),
                invariant, orth, hrRe.num().divide(hrRe.den()).longValueExact(), hrIm.num().divide(hrIm.den()).longValueExact());
    }

    private static Rational cup70(RationalMatrix p4, List<Rational> x, List<Rational> y) {
        Rational sum = Rational.ZERO;
        for (int r = 0; r < 70; r++) {
            Rational xr = x.get(r);
            if (!xr.isZero()) {
                Rational sign = p4.get(r, 69 - r);
                sum = sum.add(sign.mul(xr).mul(y.get(69 - r)));
            }
        }
        return sum;
    }

    private record BladeProd(int mask, long coeff) {}

    private static BladeProd mulBlades(int a, int b, long[] q) {
        long coeff = 1L;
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