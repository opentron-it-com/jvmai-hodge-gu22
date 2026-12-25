package jvmai.hodge;

import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * Explicit finite model of X. SCOPE: evidence-and-obstruction search on finite models only;
 * nothing here proves or disproves the Rational Hodge Conjecture in general.
 */
public record VarietyModel(
        String id,
        int complexDim,
        Map<Integer, Integer> bettiByCodim,
        Map<Integer, RationalMatrix> pairing,
        Map<Integer, List<HodgeClass>> hodgeBasis,
        Map<Integer, List<AlgebraicSubvariety>> knownSubvarieties) {

    public VarietyModel {
        Objects.requireNonNull(id, "id");
        if (id.isEmpty()) throw new IllegalArgumentException("empty id");
        if (complexDim < 1) throw new IllegalArgumentException("complexDim < 1");
        bettiByCodim = Map.copyOf(bettiByCodim);
        pairing = Map.copyOf(pairing);
        hodgeBasis = copyListMap(hodgeBasis);
        knownSubvarieties = copyListMap(knownSubvarieties);

        for (var e : pairing.entrySet()) {
            if (e.getValue().rows() != e.getValue().cols())
                throw new IllegalArgumentException("pairing for codim " + e.getKey() + " is not square");
        }
        for (var e : hodgeBasis.entrySet()) {
            for (HodgeClass h : e.getValue()) checkClass(bettiByCodim, e.getKey(), h);
        }
        for (var e : knownSubvarieties.entrySet()) {
            for (AlgebraicSubvariety s : e.getValue()) {
                if (s.codim() != e.getKey())
                    throw new IllegalArgumentException("subvariety " + s.id() + " codim mismatch");
                checkClass(bettiByCodim, e.getKey(), s.cycleClass());
            }
        }
    }

    private static void checkClass(Map<Integer, Integer> betti, int p, HodgeClass h) {
        if (h.codim() != p) throw new IllegalArgumentException("class " + h.id() + " codim mismatch");
        Integer b = betti.get(p);
        if (b != null && h.coords().size() != b)
            throw new IllegalArgumentException("class " + h.id() + " has wrong coordinate count");
    }

    private static <T> Map<Integer, List<T>> copyListMap(Map<Integer, List<T>> m) {
        Map<Integer, List<T>> out = new HashMap<>();
        m.forEach((k, v) -> out.put(k, List.copyOf(v)));
        return Map.copyOf(out);
    }
}