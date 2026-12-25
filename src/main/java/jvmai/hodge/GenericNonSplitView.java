package jvmai.hodge;

import java.util.List;
import java.util.Locale;

public final class GenericNonSplitView {

    public static final String SCOPE_DISCLAIMER =
            "Evidence-and-obstruction search on explicit finite models only; "
            + "this report neither proves nor disproves the Rational Hodge Conjecture in general.";

    private GenericNonSplitView() {}

    public static DefaultObstructionChecker checkerFor(int d, int delta) {
        return new DefaultObstructionChecker(false,
                WeilFourfoldFixtures.genericNonSplitPolarization(d, delta));
    }

    public static VarietyModel modelFor(int d, int delta) {
        return WeilFourfoldFixtures.weilFourfoldGenericNonSplit(d, delta);
    }

    public static String header(int d, int delta, int verified, int obstructed, int candidate, double seconds) {
        return String.format(Locale.ROOT,
                "=== Hunt GenericNonSplit (d=%d, delta=%d) -> verified=%d, obstructed=%d, candidate=%d (%.3fs) ===",
                d, delta, verified, obstructed, candidate, seconds);
    }

    public static String certificateJson(int d, int delta) {
        GenericWeilCertificate c = WeilFourfoldFixtures.genericNonSplitCertificate(d, delta);
        return String.format(Locale.ROOT, """
                {
                  "d": %d,
                  "delta": %d,
                  "hermitian_determinant": "%s",
                  "signature_is_22": %b,
                  "delta_is_non_norm": %b,
                  "k_invariant_two_form_rank": %d,
                  "endomorphism_algebra_dim": %d,
                  "neron_severi_rank": %d,
                  "hodge_rank_codim2": %d,
                  "sym2_neron_severi_rank": %d,
                  "weil_space_rank": %d,
                  "weil_independent_of_sym2_neron_severi": %b
                }""",
                c.d(), c.delta(), fraction(c.hermitianDeterminant()),
                c.signatureIs22(), c.deltaIsNonNorm(), c.kInvariantTwoFormRank(),
                c.endomorphismAlgebraDim(), c.neronSeveriRank(), c.hodgeRankCodim2(),
                c.sym2NeronSeveriRank(), c.weilSpaceRank(), c.weilIndependentOfSym2NeronSeveri());
    }

    public static String statusLabel(String status) {
        return switch (status) {
            case "VERIFIED_ALGEBRAIC" -> "verified algebraic (in Q-span of supplied cycles)";
            case "CANDIDATE" -> "candidate (not in the Q-span of the supplied cycles)";
            case "OBSTRUCTED" -> "obstructed (a necessary condition fails in this model)";
            default -> "inconclusive";
        };
    }

    public static <T> T byId(List<T> findings, String id, java.util.function.Function<T, String> idOf) {
        for (T f : findings) if (id.equals(idOf.apply(f))) return f;
        throw new java.util.NoSuchElementException("no finding for " + id);
    }

    private static String fraction(Rational r) {
        String s = r.toString();
        return s.contains("/") ? s : s + "/1";
    }
}
