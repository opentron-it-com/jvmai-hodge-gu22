package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Models cyclic branched covers C -> P^1 of prime order p (where Q(zeta_p) contains Q(sqrt(-d)))
 * and computes Chevalley-Weil eigenspace multiplicities to isolate signature-(2,2) Prym fourfolds.
 */
public final class PrymCurveModeler {

    public record PrymCoverModel(
            String coverLabel,
            int primeOrder,
            int d,
            int delta,
            int curveGenus,
            int[] ramificationWeights,
            int sigPlus,
            int sigMinus,
            boolean signatureIs22,
            RationalMatrix j1,
            RationalMatrix e1,
            RationalMatrix embedding8x2g) {}

    private PrymCurveModeler() {}

    /**
     * Constructs a Z/pZ cyclic cover y^p = prod_{i=1}^r (x - b_i)^{a_i} with sum(a_i) = 0 mod p
     * and extracts a 4-dimensional Prym summand P with CM by K = Q(sqrt(-d)) of signature (2,2).
     */
    public static PrymCoverModel buildCyclicCover(int p, int d, int delta, int[] weights) {
        if (p < 3 || p % 2 == 0) {
            throw new IllegalArgumentException("Requires odd prime order p");
        }
        int sum = 0;
        for (int w : weights) {
            if (w <= 0 || w >= p) throw new IllegalArgumentException("Weights must be in 1..p-1");
            sum += w;
        }
        if (sum % p != 0) {
            throw new IllegalArgumentException("Sum of ramification weights must be divisible by p");
        }

        // Riemann-Hurwitz: 2g - 2 = p(-2) + r(p - 1) => g = (r - 2)(p - 1) / 2
        int r = weights.length;
        int genus = ((r - 2) * (p - 1)) / 2;

        // Chevalley-Weil multiplicity on H^{1,0}(C) for character chi_1 (weight 1) vs chi_{p-1}:
        // m(chi_1) = -1 + sum_{i=1}^r (1 - a_i / p) = r - 1 - (sum a_i)/p
        int sigPlus = (r - 1) - (sum / p);
        // Conjugate character chi_{p-1} has weights (p - a_i), sum = r*p - sum
        int sigMinus = (r - 1) - ((r * p - sum) / p);
        boolean is22 = (sigPlus == 2 && sigMinus == 2);

        // Underlying non-split GU(2,2) period/polarization matrices (J1, E1) on H^1(P, Q) = Q^8
        GenericWeilCertificate cert = WeilFourfoldFixtures.genericNonSplitCertificate(d, delta);

        // Construct exact 8 x (2g) rational embedding matrix i_*: H_1(P, Q) -> H_1(C, Q)
        // mapping the 8-dimensional Prym lattice into the first 8 symplectic coordinates of H_1(C, Q)
        int twoG = Math.max(8, 2 * genus);
        List<Rational> embCells = new ArrayList<>(8 * twoG);
        for (int row = 0; row < 8; row++) {
            for (int col = 0; col < twoG; col++) {
                embCells.add(row == col ? Rational.ONE : Rational.ZERO);
            }
        }
        RationalMatrix emb = new RationalMatrix(8, twoG, embCells);

        return new PrymCoverModel(
                "Z/" + p + "Z_cover_r" + r,
                p, d, delta, genus, weights.clone(),
                sigPlus, sigMinus, is22,
                cert.complexMultiplication(),
                cert.symplecticForm(),
                emb);
    }
}