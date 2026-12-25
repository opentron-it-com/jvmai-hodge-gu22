package jvmai.hodge;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;

/** Stateless, thread-safe, exact. */
public final class DefaultCycleClassMap implements CycleClassMap {

    @Override
    public boolean realizes(VarietyModel model, CycleCandidate cycle) {
        List<Rational> want = cycle.targetClass().coords();
        int n = want.size();
        Map<String, AlgebraicSubvariety> byId = new HashMap<>();
        for (AlgebraicSubvariety s : model.knownSubvarieties().getOrDefault(cycle.codim(), List.of())) {
            byId.putIfAbsent(s.id(), s);
        }
        Rational[] sum = new Rational[n];
        java.util.Arrays.fill(sum, Rational.ZERO);
        for (Map.Entry<String, Rational> e : cycle.coeffBySubvarietyId().entrySet()) {
            AlgebraicSubvariety s = byId.get(e.getKey());
            if (s == null || s.cycleClass().coords().size() != n) return false;
            List<Rational> v = s.cycleClass().coords();
            for (int i = 0; i < n; i++) sum[i] = sum[i].add(e.getValue().mul(v.get(i)));
        }
        for (int i = 0; i < n; i++) if (!sum[i].equals(want.get(i))) return false;
        return true;
    }

    @Override
    public Optional<CycleCandidate> solveInSpan(VarietyModel model, HodgeClass target) {
        int n = target.coords().size();
        Map<String, AlgebraicSubvariety> subs = new LinkedHashMap<>();
        for (AlgebraicSubvariety s : model.knownSubvarieties().getOrDefault(target.codim(), List.of())) {
            if (s.cycleClass().coords().size() == n) subs.putIfAbsent(s.id(), s);
        }
        List<AlgebraicSubvariety> cols = new ArrayList<>(subs.values());
        boolean zeroTarget = target.coords().stream().allMatch(Rational::isZero);
        if (zeroTarget) {
            return Optional.of(new CycleCandidate("span:" + target.id(), target.codim(), Map.of(), target));
        }
        if (cols.isEmpty()) return Optional.empty();

        List<Rational> cells = new ArrayList<>(n * cols.size());
        for (int r = 0; r < n; r++)
            for (AlgebraicSubvariety s : cols) cells.add(s.cycleClass().coords().get(r));
        RationalMatrix a = new RationalMatrix(n, cols.size(), cells);
        Optional<List<Rational>> x = a.solve(target.coords());
        if (x.isEmpty()) return Optional.empty();

        Map<String, Rational> coeffs = new LinkedHashMap<>();
        for (int j = 0; j < cols.size(); j++) {
            Rational c = x.get().get(j);
            if (!c.isZero()) coeffs.put(cols.get(j).id(), c);
        }
        return Optional.of(new CycleCandidate("span:" + target.id(), target.codim(), coeffs, target));
    }
}