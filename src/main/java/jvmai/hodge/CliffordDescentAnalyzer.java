package jvmai.hodge;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

/**
 * Exact arithmetic analyzer for the 6-dimensional Kuga-Satake trace quadratic form
 * and local Hasse-Witt / Brauer descent invariants on generic GU(2,2) Weil fourfolds.
 */
public final class CliffordDescentAnalyzer {

    public record CliffordDescentReport(
            int d,
            int delta,
            RationalMatrix gram6x6,
            List<Rational> diagonalEntries,
            Rational signedDiscriminant,
            Map<Long, Integer> hasseWittByPrime,
            List<Long> ramifiedPrimes,
            boolean trivialBrauerObstruction) {

        public String toJson() {
            StringBuilder hw = new StringBuilder("{");
            boolean first = true;
            for (var e : hasseWittByPrime.entrySet()) {
                if (!first) hw.append(", ");
                first = false;
                hw.append("\"").append(e.getKey()).append("\": ").append(e.getValue());
            }
            hw.append("}");
            return String.format(Locale.ROOT, """
                    {
                      "d": %d,
                      "delta": %d,
                      "diagonal_form": %s,
                      "signed_discriminant": "%s",
                      "hasse_witt_by_prime": %s,
                      "ramified_primes": %s,
                      "trivial_brauer_obstruction": %b
                    }""",
                    d, delta, diagonalEntries, signedDiscriminant, hw, ramifiedPrimes, trivialBrauerObstruction);
        }
    }

    private CliffordDescentAnalyzer() {}

    /**
     * Analyzes the 6-dimensional primitive Kuga-Satake trace quadratic space V = Im(Lambda^2_K H)
     * associated with the signature-(2,2) Hermitian form H = diag(1, 1, -1, -delta) over K = Q(sqrt(-d)).
     */
    public static CliffordDescentReport analyze(int d, int delta) {
        GenericWeilCertificate cert = WeilFourfoldFixtures.genericNonSplitCertificate(d, delta);
        if (!cert.deltaIsNonNorm() || !cert.signatureIs22()) {
            throw new IllegalArgumentException("Expected non-norm signature-(2,2) Weil certificate");
        }

        // Standard basis of Lambda^2_K(K^4) (6 complex / 6 rational trace dimensions) for H = diag(1, 1, -1, -delta).
        // For i < j in {0,1,2,3}, the induced Hermitian pairing on e_i ^_K e_j has norm h_i * h_j.
        // Taking the Kuga-Satake real trace form Q_V(x) = Tr_{K/Q}(H^(2)(x, x)) = 2 * h_i * h_j
        // yields a 6-dimensional rational quadratic space of signature (2, 4).
        long[] h = {1L, 1L, -1L, -(long) delta};
        List<Rational> diag = new ArrayList<>(6);
        List<Rational> cells = new ArrayList<>(36);
        int idx = 0;
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                Rational entry = Rational.of(2L * h[i] * h[j], 1L);
                diag.add(entry);
                for (int col = 0; col < 6; col++) {
                    cells.add(col == idx ? entry : Rational.ZERO);
                }
                idx++;
            }
        }
        RationalMatrix gram = new RationalMatrix(6, 6, cells);

        // Signed discriminant: (-1)^(6*5/2) * prod(a_i) = - prod(a_i)
        Rational prod = Rational.ONE;
        for (Rational a : diag) prod = prod.mul(a);
        Rational signedDisc = Rational.ZERO.sub(prod);

        // Collect all primes dividing 2 * d * delta and all diagonal numerators/denominators
        Set<Long> primes = new TreeSet<>();
        primes.add(2L);
        addPrimeFactors(primes, d);
        addPrimeFactors(primes, delta);
        for (Rational a : diag) {
            addPrimeFactors(primes, a.num().abs().longValueExact());
            addPrimeFactors(primes, a.den().longValueExact());
        }

        Map<Long, Integer> hwMap = new TreeMap<>();
        List<Long> ramified = new ArrayList<>();
        for (long p : primes) {
            int w2 = 1;
            for (int i = 0; i < 6; i++) {
                for (int j = i + 1; j < 6; j++) {
                    w2 *= hilbertRational(diag.get(i), diag.get(j), p);
                }
            }
            hwMap.put(p, w2);
            if (w2 == -1) ramified.add(p);
        }

        return new CliffordDescentReport(
                d, delta, gram, List.copyOf(diag), signedDisc,
                Collections.unmodifiableMap(hwMap), List.copyOf(ramified), ramified.isEmpty());
    }

    private static int hilbertRational(Rational a, Rational b, long p) {
        long aa = a.num().multiply(a.den()).longValueExact();
        long bb = b.num().multiply(b.den()).longValueExact();
        return hilbert(aa, bb, p);
    }

    private static void addPrimeFactors(Set<Long> out, long n) {
        long x = Math.abs(n);
        for (long p = 2; p * p <= x; p++) {
            while (x % p == 0) {
                out.add(p);
                x /= p;
            }
        }
        if (x > 1) out.add(x);
    }

    private static int hilbert(long a, long b, long p) {
        int al = 0, be = 0;
        while (a % p == 0) { a /= p; al++; }
        while (b % p == 0) { b /= p; be++; }
        if (p == 2) {
            long ea = ((a % 8 + 8) % 8 - 1) / 2, eb = ((b % 8 + 8) % 8 - 1) / 2;
            long wa = (((a % 16) * (a % 16) - 1) / 8), wb = (((b % 16) * (b % 16) - 1) / 8);
            long e = ea * eb + al * wb + be * wa;
            return (e & 1) == 0 ? 1 : -1;
        }
        long eps = ((p - 1) / 2) * al * be;
        int s = (eps & 1) == 0 ? 1 : -1;
        if ((be & 1) == 1) s *= legendre(a, p);
        if ((al & 1) == 1) s *= legendre(b, p);
        return s;
    }

    private static int legendre(long a, long p) {
        a = ((a % p) + p) % p;
        long r = 1, e = (p - 1) / 2, x = a;
        while (e > 0) {
            if ((e & 1) == 1) r = r * x % p;
            x = x * x % p;
            e >>= 1;
        }
        return r == 1 ? 1 : -1;
    }
}
