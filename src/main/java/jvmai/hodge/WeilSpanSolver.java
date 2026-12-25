package jvmai.hodge;

import java.util.List;
import java.util.Locale;

/**
 * Exact rational solver over Q for v_alg = c0 * D_1^2 + c1 * W_re + c2 * W_im in Lambda^4 Q^8 (dim 70).
 */
public final class WeilSpanSolver {

    public record SpanSolution(
            String cycleName,
            boolean inHodgeSpace,
            Rational c0DivisorSq,
            Rational c1WeilRe,
            Rational c2WeilIm,
            boolean realizesNonDivisorWeilClass) {

        public String toJson() {
            return String.format(Locale.ROOT,
                    "{\"cycle\": \"%s\", \"in_hdg2\": %b, \"c0_D1_sq\": \"%s\", \"c1_W_re\": \"%s\", \"c2_W_im\": \"%s\", \"realizes_weil_class\": %b}",
                    cycleName, inHodgeSpace, c0DivisorSq, c1WeilRe, c2WeilIm, realizesNonDivisorWeilClass);
        }
    }

    private WeilSpanSolver() {}

    public static SpanSolution solve(int d, int delta, AbelJacobiCycleMap.GeometricCycleClass cycle) {
        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
        List<HodgeClass> basis = model.hodgeBasis().get(2);
        List<Rational> b0 = basis.get(0).coords();
        List<Rational> b1 = basis.get(1).coords();
        List<Rational> b2 = basis.get(2).coords();
        List<Rational> target = cycle.classVector70();

        Rational[][] aug = new Rational[70][4];
        for (int r = 0; r < 70; r++) {
            aug[r][0] = b0.get(r);
            aug[r][1] = b1.get(r);
            aug[r][2] = b2.get(r);
            aug[r][3] = target.get(r);
        }

        // Exact Gauss-Jordan RREF over Q
        int lead = 0;
        for (int r = 0; r < 70 && lead < 3; r++) {
            int i = r;
            while (aug[i][lead].isZero()) {
                i++;
                if (i == 70) {
                    i = r;
                    lead++;
                    if (lead == 3) break;
                }
            }
            if (lead == 3) break;

            Rational[] temp = aug[i];
            aug[i] = aug[r];
            aug[r] = temp;

            Rational div = aug[r][lead];
            for (int j = 0; j < 4; j++) {
                aug[r][j] = aug[r][j].div(div);
            }
            for (int k = 0; k < 70; k++) {
                if (k != r && !aug[k][lead].isZero()) {
                    Rational factor = aug[k][lead];
                    for (int j = 0; j < 4; j++) {
                        aug[k][j] = aug[k][j].sub(factor.mul(aug[r][j]));
                    }
                }
            }
            lead++;
        }

        for (int r = 3; r < 70; r++) {
            if (!aug[r][3].isZero()) {
                return new SpanSolution(cycle.cycleName(), false, Rational.ZERO, Rational.ZERO, Rational.ZERO, false);
            }
        }

        Rational c0 = aug[0][3];
        Rational c1 = aug[1][3];
        Rational c2 = aug[2][3];
        boolean nonDivisor = !c1.isZero() || !c2.isZero();
        return new SpanSolution(cycle.cycleName(), true, c0, c1, c2, nonDivisor);
    }
}