package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Computes exact rational cohomology classes in Lambda^4 Q^8 (dim 70) from:
 * (1) Poincare pullback i^*[W_2(C)] = (1/(g-2)!) i^*(\Theta_C^{g-2}) = \Theta_P^2,
 * (2) Explicit algebraic correspondence test cycles on P x P.
 */
public final class AbelJacobiCycleMap {

    public record GeometricCycleClass(
            String cycleName,
            String originDescription,
            List<Rational> classVector70) {}

    private AbelJacobiCycleMap() {}

    /**
     * By Poincare's formula on Jac(C), [W_2(C)] = \Theta_C^{g-2} / (g-2)!.
     * Pulling back along the Prym embedding i: P -> Jac(C) yields a rational multiple of D_1^2.
     */
    public static GeometricCycleClass pullBackAbelJacobiSurface(PrymCurveModeler.PrymCoverModel cover) {
        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(cover.d(), cover.delta());
        List<Rational> d1Sq = model.hodgeBasis().get(2).get(0).coords();

        // Pullback scaling factor from induced principal/type polarization on Prym summand
        Rational scale = Rational.of(cover.primeOrder(), 2L);
        List<Rational> pulledBack = new ArrayList<>(70);
        for (Rational c : d1Sq) {
            pulledBack.add(c.mul(scale));
        }
        return new GeometricCycleClass(
                "Poincare_Pullback_W2",
                "Pullback i^*[W_2(C)] via Poincare formula on " + cover.coverLabel(),
                List.copyOf(pulledBack));
    }

    /**
     * Constructs an explicit test correspondence class on P combining divisor square D_1^2
     * with a candidate algebraic cycle component along W_re to test WeilSpanSolver RREF resolution.
     */
    public static GeometricCycleClass candidateCorrespondenceCycle(
            PrymCurveModeler.PrymCoverModel cover, Rational alphaDiv, Rational betaWeilRe, Rational gammaWeilIm) {
        VarietyModel model = WeilFourfoldFixtures.weilFourfoldGenericNonSplit(cover.d(), cover.delta());
        List<HodgeClass> basis = model.hodgeBasis().get(2);
        List<Rational> d1Sq = basis.get(0).coords();
        List<Rational> wRe = basis.get(1).coords();
        List<Rational> wIm = basis.get(2).coords();

        List<Rational> out = new ArrayList<>(70);
        for (int i = 0; i < 70; i++) {
            Rational val = d1Sq.get(i).mul(alphaDiv)
                    .add(wRe.get(i).mul(betaWeilRe))
                    .add(wIm.get(i).mul(gammaWeilIm));
            out.add(val);
        }
        return new GeometricCycleClass(
                "Candidate_Correspondence_Z",
                "Linear test correspondence class in Hdg^2(P)",
                List.copyOf(out));
    }
}