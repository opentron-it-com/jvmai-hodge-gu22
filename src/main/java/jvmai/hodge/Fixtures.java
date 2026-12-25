package jvmai.hodge;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Built-in finite models. SCOPE: test fixtures only; nothing here bears on the general conjecture. */
public final class Fixtures {

    private Fixtures() {}

    private static List<Rational> vec(long... v) {
        List<Rational> l = new ArrayList<>(v.length);
        for (long x : v) l.add(Rational.of(x));
        return l;
    }

    /** P^n: H^{2p} is1-dimensional, spanned by h^p; the linear subspace of codim p realizes it. */
    public static VarietyModel projectiveSpace(int n) {
        if (n < 1) throw new IllegalArgumentException("n must be >= 1, got " + n);
        String id = "P" + n;
        Map<Integer, Integer> betti = new HashMap<>();
        Map<Integer, RationalMatrix> pairing = new HashMap<>();
        Map<Integer, List<HodgeClass>> basis = new HashMap<>();
        Map<Integer, List<AlgebraicSubvariety>> known = new HashMap<>();
        for (int p = 0; p <= n; p++) {
            betti.put(p, 1);
            pairing.put(p, RationalMatrix.ofLongs(1, 1, 1));      // h^p . h^(n-p) = 1
            HodgeClass h = new HodgeClass(id + ":h" + p, p, vec(1));
            basis.put(p, List.of(h));
            known.put(p, List.of(new AlgebraicSubvariety(id + ":linear-subspace-codim" + p, p, h)));
        }
        return new VarietyModel(id, n, betti, pairing, basis, known);
    }

    /**
     * E x E. H^2 basis [u, v, a1a2, a1b2, b1a2, b1b2] with u = vertical fiber, v = horizontal fiber.
     * Picard lattice (rank 3): vertical fiber u, horizontal fiber v, diagonal u + v + a1b2 - b1a2.
     * Intersection numbers: u.v = 1, u^2 = v^2 = 0, D.u = D.v = 1, D^2 = 0 (= 2 - 2g).
     */
    public static VarietyModel productOfCurves() {
        String id = "ExE";
        Map<Integer, Integer> betti = Map.of(0, 1, 1, 6, 2, 1);
        RationalMatrix h2 = RationalMatrix.ofLongs(6, 6,
                0, 1, 0, 0, 0, 0,
                1, 0, 0, 0, 0, 0,
                0, 0, 0, 0, 0, -1,
                0, 0, 0, 0, 1, 0,
                0, 0, 0, 1, 0, 0,
                0, 0, -1, 0, 0, 0);Map<Integer, RationalMatrix> pairing = Map.of(
                0, RationalMatrix.ofLongs(1, 1, 1),1, h2, 2, RationalMatrix.ofLongs(1, 1, 1));

        HodgeClass one = new HodgeClass(id + ":c0:fundamental", 0, vec(1));
        HodgeClass vertical = new HodgeClass(id + ":c1:vertical-fiber", 1, vec(1, 0, 0, 0, 0, 0));
        HodgeClass horizontal = new HodgeClass(id + ":c1:horizontal-fiber", 1, vec(0, 1, 0, 0, 0, 0));
        HodgeClass diagonal = new HodgeClass(id + ":c1:diagonal", 1, vec(1, 1, 0, 1, -1, 0));
        HodgeClass point = new HodgeClass(id + ":c2:point", 2, vec(1));

        Map<Integer, List<HodgeClass>> basis = Map.of(
                0, List.of(one), 1, List.of(vertical, horizontal, diagonal), 2, List.of(point));
        Map<Integer, List<AlgebraicSubvariety>> known = Map.of(
                0, List.of(new AlgebraicSubvariety(id + ":X", 0, one)),
                1, List.of(new AlgebraicSubvariety(id + ":vertical-fiber", 1, vertical),
                           new AlgebraicSubvariety(id + ":horizontal-fiber", 1, horizontal),
                           new AlgebraicSubvariety(id + ":diagonal", 1, diagonal)),
                2, List.of(new AlgebraicSubvariety(id + ":point", 2, point)));
        return new VarietyModel(id, 2, betti, pairing, basis, known);
    }

    /**
     * Fake surface whose codim-1 form is diag(1,1), signature (2,0), which the Hodge index theorem forbids.
     * h = e1 is known (h^2 = 1> 0); e2 gives (e2.e2)(h.h) = 1 > (e2.h)^2 = 0 => HODGE_RIEMANN_SIGNATURE.
     */
    public static VarietyModel syntheticObstructed() {
        String id = "synthetic-obstructed";
        HodgeClass one = new HodgeClass(id + ":c0:fundamental", 0, vec(1));
        HodgeClass e1 = new HodgeClass(id + ":c1:e1", 1, vec(1, 0));
        HodgeClass e2 = new HodgeClass(id + ":c1:e2", 1, vec(0, 1));
        HodgeClass point = new HodgeClass(id + ":c2:point", 2, vec(1));
        return new VarietyModel(id, 2,
                Map.of(0, 1, 1, 2, 2, 1),
                Map.of(0, RationalMatrix.ofLongs(1, 1, 1),1, RationalMatrix.ofLongs(2, 2, 1, 0, 0, 1),
                       2, RationalMatrix.ofLongs(1, 1, 1)),
                Map.of(0, List.of(one), 1, List.of(e1, e2), 2, List.of(point)),
                Map.of(0, List.of(new AlgebraicSubvariety(id + ":X", 0, one)),
                       1, List.of(new AlgebraicSubvariety(id + ":h", 1, e1)),
                       2, List.of(new AlgebraicSubvariety(id + ":point", 2, point))));
    }

    /** A threefold class with no known subvarieties and no applicable obstruction. */
    public static VarietyModel syntheticInconclusive() {
        String id = "synthetic-inconclusive";
        HodgeClass d = new HodgeClass(id + ":c1:D", 1, vec(1));
        return new VarietyModel(id, 3,
                Map.of(1, 1, 2, 1),
                Map.of(1, RationalMatrix.ofLongs(1, 1, 1), 2, RationalMatrix.ofLongs(1, 1, 1)),
                Map.of(1, List.of(d)),
                Map.of(1, List.of()));
    }
}