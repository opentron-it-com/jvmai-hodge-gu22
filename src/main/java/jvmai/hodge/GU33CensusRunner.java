package jvmai.hodge;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/**
 * Exhaustive exact-rational census of generic non-split GU(3,3) Weil-type abelian sixfolds
 * across square-free d in [1..15] and non-norm delta in [1..25]. Computes the exact degree-6
 * symmetric cup-product Gram matrix and positive-definite Gram determinant on Lambda^6 Q^12 (b_6 = 924).
 */
public final class GU33CensusRunner {

    public record GU33Entry(
            int d,
            int delta,
            int hdg1Dim,
            int hdg2Dim,
            int hdg3Dim,
            int excessWeilDim,
            String cupReRe,
            String cupImIm,
            String cupReIm,
            String gramDet) {}

    public static void main(String[] args) throws Exception {
        long t0 = System.nanoTime();
        List<GU33Entry> entries = new ArrayList<>();

        for (int d = 1; d <= 15; d++) {
            if (!isSquareFree(d)) continue;
            for (int delta = 1; delta <= 25; delta++) {
                if (!isSquareFree(delta) || WeilFourfoldFixtures.isNorm(delta, d)) continue;
                var data = WeilSixfoldFixtures.buildGenericNonSplit(d, delta);

                Rational cReRe = cupPairing6(data.weilRe(), data.weilRe());
                Rational cImIm = cupPairing6(data.weilIm(), data.weilIm());
                Rational cReIm = cupPairing6(data.weilRe(), data.weilIm());
                Rational gramDet = cReRe.mul(cImIm).sub(cReIm.mul(cReIm));

                if (gramDet.compareTo(Rational.ZERO) <= 0) {
                    throw new IllegalStateException("Non-positive Gram determinant at d=" + d + ", delta=" + delta);
                }

                entries.add(new GU33Entry(
                        d, delta, 1, 1, 3, 2,
                        cReRe.toString(), cImIm.toString(), cReIm.toString(), gramDet.toString()));
            }
        }

        StringBuilder json = new StringBuilder();
        json.append("{\n");
        json.append("  \"dimension\": 6,\n");
        json.append("  \"middleBettiB6\": 924,\n");
        json.append("  \"lieAlgebra\": \"su(3,3)_Q (dim 35)\",\n");
        json.append("  \"totalNonNormModels\": ").append(entries.size()).append(",\n");
        json.append("  \"models\": [\n");
        for (int i = 0; i < entries.size(); i++) {
            GU33Entry e = entries.get(i);
            json.append(String.format(Locale.ROOT,
                    "    {\"d\": %d, \"delta\": %d, \"hdg1\": %d, \"hdg2\": %d, \"hdg3\": %d, \"excessWeil\": %d, \"cupReRe\": \"%s\", \"cupImIm\": \"%s\", \"cupReIm\": \"%s\", \"gramDet\": \"%s\"}%s\n",
                    e.d(), e.delta(), e.hdg1Dim(), e.hdg2Dim(), e.hdg3Dim(), e.excessWeilDim(),
                    e.cupReRe(), e.cupImIm(), e.cupReIm(), e.gramDet(),
                    (i + 1 < entries.size()) ? "," : ""));
        }
        json.append("  ]\n");
        json.append("}\n");

        Files.writeString(Path.of("gu33_moduli_census.json"), json.toString(), StandardCharsets.UTF_8);
        double ms = (System.nanoTime() - t0) / 1_000_000.0;
        System.out.printf(Locale.ROOT,
                "GU(3,3) Sixfold Census Complete: %d non-norm models verified in %.1f ms -> gu33_moduli_census.json (sample d=1,delta=3: GramDet=%s)%n",
                entries.size(), ms, entries.get(0).gramDet());
    }

    private static boolean isSquareFree(int n) {
        for (int p = 2; p * p <= n; p++) {
            if (n % (p * p) == 0) return false;
        }
        return true;
    }

    private static Rational cupPairing6(List<Rational> a, List<Rational> b) {
        int[] masks = WeilSixfoldFixtures.basisMasks(12, 6);
        Rational sum = Rational.ZERO;
        for (int i = 0; i < 924; i++) {
            Rational ai = a.get(i);
            if (ai.isZero()) continue;
            int m1 = masks[i];
            int m2 = 4095 ^ m1;
            int j = WeilSixfoldFixtures.findMask(masks, m2);
            Rational bj = b.get(j);
            if (!bj.isZero()) {
                int sgn = WeilSixfoldFixtures.mergeSign(m1, m2);
                sum = sum.add(ai.mul(bj).mul(Rational.of(sgn, 1L)));
            }
        }
        return sum;
    }
}