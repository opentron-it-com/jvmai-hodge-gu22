package jvmai.hodge;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

/**
 * Stage 2 (Twisted Descent): Computes minimal imaginary quadratic splitting fields F = Q(sqrt(m)) (m < 0)
 * for all 511 ramified GU(2,2) Clifford Brauer models (w_2(Q_V)_p = -1).
 * Restricting m < 0 ensures F_infty = C splits the real place unconditionally.
 */
public final class TwistedDescentAnalyzer {

    public record SplittingReport(
            int d,
            int delta,
            List<Long> ramifiedPrimes,
            int splittingDiscriminantM,
            boolean splitsEverywhereOverF,
            int galoisDegreeOverQ) {}

    private TwistedDescentAnalyzer() {}

    public static SplittingReport findMinimalSplittingField(int d, int delta) {
        var clifford = CliffordDescentAnalyzer.analyze(d, delta);
        List<Long> ram = clifford.ramifiedPrimes();
        if (ram.isEmpty()) {
            return new SplittingReport(d, delta, ram, 1, true, 1);
        }

        // Only search negative square-free integers m < 0 so F \otimes R = C splits the real place
        for (int k = 1; k <= 500; k++) {
            if (!isSquareFree(k)) continue;
            int m = -k;
            boolean splitsAll = true;
            for (long p : ram) {
                if (isLocalSquare(m, p)) {
                    splitsAll = false;
                    break;
                }
            }
            if (splitsAll) {
                return new SplittingReport(d, delta, ram, m, true, 2);
            }
        }
        return new SplittingReport(d, delta, ram, 0, false, 0);
    }

    private static boolean isSquareFree(int n) {
        int a = Math.abs(n);
        for (int p = 2; p * p <= a; p++) {
            if (a % (p * p) == 0) return false;
        }
        return true;
    }

    private static boolean isLocalSquare(int m, long p) {
        long val = m;
        int vp = 0;
        while (val % p == 0) {
            val /= p;
            vp++;
        }
        if ((vp & 1) != 0) return false;
        long u = ((val % p) + p) % p;
        if (p == 2L) {
            long u8 = ((val % 8L) + 8L) % 8L;
            return u8 == 1L;
        }
        return modPow(u, (p - 1L) / 2L, p) == 1L;
    }

    private static long modPow(long base, long exp, long mod) {
        long res = 1L;
        long b = base % mod;
        long e = exp;
        while (e > 0) {
            if ((e & 1L) == 1L) res = (res * b) % mod;
            b = (b * b) % mod;
            e >>= 1;
        }
        return res;
    }

    public static void main(String[] args) throws Exception {
        int totalModels = 0;
        int ramifiedCount = 0;
        int allSplitCount = 0;

        for (int d = 1; d <= 50; d++) {
            if (!isSquareFree(d)) continue;
            for (int delta = 1; delta <= 50; delta++) {
                if (WeilFourfoldFixtures.isNorm(delta, d)) continue;
                totalModels++;
                var rep = findMinimalSplittingField(d, delta);
                if (!rep.ramifiedPrimes().isEmpty()) {
                    ramifiedCount++;
                    if (rep.splitsEverywhereOverF() && rep.galoisDegreeOverQ() == 2 && rep.splittingDiscriminantM() < 0) {
                        allSplitCount++;
                    }
                }
            }
        }
        System.out.printf(Locale.ROOT,
                "Stage 2 Full Census (1 <= d, delta <= 50, total=%d): %d/%d ramified models split over imaginary quadratic F/Q!%n",
                totalModels, allSplitCount, ramifiedCount);
    }
}