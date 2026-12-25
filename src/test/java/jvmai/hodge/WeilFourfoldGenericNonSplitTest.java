package jvmai.hodge;

import static jvmai.hodge.ExteriorOracle.*;
import static jvmai.hodge.WeilFourfoldFixtures.*;
import static org.junit.jupiter.api.Assertions.*;

import java.time.Duration;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

class WeilFourfoldGenericNonSplitTest {

    private static List<String> ids(List<HodgeClass> hs) { return hs.stream().map(HodgeClass::id).toList(); }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"0,3", "-1,3", "-2147483648,3", "1,0", "1,-3", "1,-2147483648",   // out of domain
                "1,1", "1,2", "1,5", "1,9", "2,3", "3,7", "7,2"})                  // delta is a norm
    void rejectsInvalidInput_withIllegalArgument_andNeverHangs(int d, int delta) {
        // isNorm(0, d) / isNorm(x, 0) loop forever: the domain guard must run before isNorm.
        assertTimeoutPreemptively(Duration.ofSeconds(2), () -> {
            assertThrows(IllegalArgumentException.class, () -> weilFourfoldGenericNonSplit(d, delta));
            assertThrows(IllegalArgumentException.class, () -> genericNonSplitCertificate(d, delta));
            assertThrows(IllegalArgumentException.class, () -> genericNonSplitPolarization(d, delta));
        });
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2", "1,6", "1,12", "4,3"})
    void certificate_hasContractValues_andMatricesSatisfyStatedIdentities(int d, int delta) {
        GenericWeilCertificate c = genericNonSplitCertificate(d, delta);
        assertAll("contract MUST-values",
                () -> assertEquals(d, c.d()),
                () -> assertEquals(delta, c.delta()),
                () -> assertEquals(0, c.hermitianDeterminant().compareTo(q(delta)),
                        "det_K(H) must equal delta itself, not delta up to squares/norms"),
                () -> assertTrue(c.signatureIs22()),
                () -> assertTrue(c.deltaIsNonNorm()),
                () -> assertFalse(isNorm(delta, d)),
                () -> assertEquals(16, c.kInvariantTwoFormRank()),
                () -> assertEquals(2, c.endomorphismAlgebraDim()),
                () -> assertEquals(1, c.neronSeveriRank()),
                () -> assertEquals(3, c.hodgeRankCodim2()),
                () -> assertEquals(1, c.sym2NeronSeveriRank()),
                () -> assertEquals(2, c.weilSpaceRank()),
                () -> assertTrue(c.weilIndependentOfSym2NeronSeveri()));

        Rational[][] j = dense(c.complexMultiplication()), e = dense(c.symplecticForm());
        assertArrayEquals(scale(identity(8), q(-d)), mul(j, j), "J^2 = -d*I");
        assertArrayEquals(scale(e, q(-1)), transpose(e), "E is skew");
        assertEquals(8, rank(e), "E is nondegenerate");
        assertArrayEquals(scale(e, q(d)), mul(transpose(j), mul(e, j)), "J^T E J = d*E");
        assertEquals(28 - 16, rank(derivation(j, M2)), "independent recount of the K-invariant 2-forms");

        boolean couplesPlanes = false;
        for (int r = 0; r < 8; r++) for (int k = 0; k < 8; k++) couplesPlanes |= r / 2 != k / 2 && !j[r][k].isZero();
        assertTrue(couplesPlanes, "J must not be plane-diagonal");
        assertEquals(c, genericNonSplitCertificate(d, delta), "equal arguments -> equals() results");
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2", "1,6", "1,12", "4,3"})
    void model_hasExactContractShape_andIsImmutable(int d, int delta) {
        VarietyModel m = weilFourfoldGenericNonSplit(d, delta);
        assertEquals("weil-4fold-generic-K=Q(sqrt-" + d + ")-delta=" + delta, m.id());
        assertEquals(4, m.complexDim());
        assertEquals(Map.of(1, 28, 2, 70), m.bettiByCodim());
        assertEquals(Map.of(2, pairing()), m.pairing());
        assertEquals(List.of(ID_D1), ids(m.hodgeBasis().get(1)));
        assertEquals(List.of(ID_D1_SQUARED, ID_W_RE, ID_W_IM), ids(m.hodgeBasis().get(2)));
        assertEquals(Set.of(2), m.knownSubvarieties().keySet());
        assertEquals(1, m.knownSubvarieties().get(2).size(), "more than one known cycle re-creates the 45 s search");
        assertEquals(m.hodgeBasis().get(2).get(0).coords(),
                m.knownSubvarieties().get(2).get(0).cycleClass().coords(), "known cycle must be exactly D1*D1");
        assertEquals(m, weilFourfoldGenericNonSplit(d, delta));

        assertThrows(UnsupportedOperationException.class, () -> m.hodgeBasis().get(2).add(null));
        assertThrows(UnsupportedOperationException.class,
                () -> m.hodgeBasis().get(2).get(1).coords().set(0, Rational.ONE));
        assertThrows(UnsupportedOperationException.class, () -> m.knownSubvarieties().get(2).clear());
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2", "1,6", "1,12", "4,3"})
    void model_classesSatisfyGeometricInvariants_andHodgeRiemannPreconditionsHold(int d, int delta) {
        VarietyModel m = weilFourfoldGenericNonSplit(d, delta);
        DefaultObstructionChecker.Polarization pol = genericNonSplitPolarization(d, delta);
        Rational[][] e = dense(genericNonSplitCertificate(d, delta).symplecticForm());
        Rational[][] p = dense(pairing());
        List<Rational> d1 = m.hodgeBasis().get(1).get(0).coords();
        List<Rational> d1sq = m.hodgeBasis().get(2).get(0).coords();
        List<Rational> wRe = m.hodgeBasis().get(2).get(1).coords(), wIm = m.hodgeBasis().get(2).get(2).coords();

        assertEquals(28, d1.size());
        for (int i = 0; i < 28; i++) {
            int a = Integer.numberOfTrailingZeros(M2[i]), b = 31 - Integer.numberOfLeadingZeros(M2[i]);
            assertEquals(e[a][b], d1.get(i), "D1 coordinate " + i + " must be E[" + a + "][" + b + "]");
        }
        assertEquals(d1, pol.omegaCoords(), "polarization must be this model's D1, not standardPolarization()");
        assertEquals(28, pol.wedgeColumns().size());
        for (int k = 0; k < 28; k++)
            assertEquals(wedge(d1, M2, unit(28, k), M2, M4), pol.wedgeColumns().get(k), "wedge column " + k);

        assertEquals(wedge(d1, M2, d1, M2, M4), d1sq, "D1*D1 must be the exact wedge square");
        assertTrue(form(p, d1sq, d1sq).signum() > 0, "D1^4 > 0, otherwise Hodge-Riemann is silently skipped");

        Rational[][] gram = new Rational[28][28];
        for (int a = 0; a < 28; a++)
            for (int b = 0; b < 28; b++) gram[a][b] = form(p, pol.wedgeColumns().get(a), pol.wedgeColumns().get(b));
        assertEquals(28, rank(gram), "singular Gram matrix would silently skip Hodge-Riemann");

        for (List<Rational> w : List.of(wRe, wIm)) {
            assertFalse(isZero(w));
            for (int k = 0; k < 28; k++)
                assertTrue(form(p, pol.wedgeColumns().get(k), w).isZero(), "D1 ^ W must vanish (primitive)");
            assertTrue(form(p, w, w).signum() > 0, "Q(W, W) > 0");
        }
        assertEquals(3, rank(rows(List.of(d1sq, wRe, wIm))), "hodgeBasis(2) must have rank 3");
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2", "1,12", "4,3"})
    void weilClasses_spanKernelOfDJSquaredPlus16d_underTheActionThatFixesD1(int d, int delta) {
        VarietyModel m = weilFourfoldGenericNonSplit(d, delta);
        Rational[][] j = dense(genericNonSplitCertificate(d, delta).complexMultiplication());
        List<Rational> d1 = m.hodgeBasis().get(1).get(0).coords();
        List<Rational> wRe = m.hodgeBasis().get(2).get(1).coords(), wIm = m.hodgeBasis().get(2).get(2).coords();

        boolean consistent = false;
        for (Rational[][] a : List.of(j, transpose(j))) {             // contract leaves J vs J^T on forms open
            if (!isZero(apply(derivation(a, M2), d1))) continue;      // D1 must be K-invariant under this action
            Rational[][] dj = derivation(a, M4);
            Rational[][] s = plus(mul(dj, dj), scale(identity(70), q(16L * d)));
            consistent |= rank(s) == 68 && isZero(apply(s, wRe)) && isZero(apply(s, wIm));
        }
        assertTrue(consistent, "no single action (J or J^T) both fixes D1 and puts W_re, W_im in the "
                + "2-dimensional kernel of D_J^2 + 16d; typical cause: non-eigenvector z_k when d != 1");
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"2147483647,3", "1,2147483647"})
    void largeParameters_areExactOrFailLoudly_neverSilentlyWrapped(int d, int delta) {
        assertTimeoutPreemptively(Duration.ofSeconds(10), () -> {
            try {
                GenericWeilCertificate c = genericNonSplitCertificate(d, delta);
                assertEquals(0, c.hermitianDeterminant().compareTo(q(delta)));
                assertEquals(2, c.weilSpaceRank());
                assertFalse(isZero(weilFourfoldGenericNonSplit(d, delta).hodgeBasis().get(2).get(1).coords()));
            } catch (ArithmeticException loud) {
                // acceptable: overflow detected (e.g. 16 * d in int, long-backed Rational)
            }
        });
    }

    @Test
    void coldConstruction_staysWithinOneSecondBudget() {
        long t0 = System.nanoTime();
        weilFourfoldGenericNonSplit(1, 11);                           // arguments used nowhere else: cold cache
        assertTrue(System.nanoTime() - t0 < 1_000_000_000L, "cold fixture construction exceeded 1 s");
    }
}