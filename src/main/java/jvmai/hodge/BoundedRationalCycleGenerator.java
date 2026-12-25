package jvmai.hodge;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.TreeMap;
import java.util.TreeSet;

/**
 * Enumerates coefficient vectors over the known subvarieties (sorted by id) with every coefficient
 * p/q, |p| <= numeratorBound, 1 <= q <= denominatorBound. The order is odometer order (last digit
 * fastest), fully determined by (model, target); the seed does not change it. Stateless and thread-safe;
 * each returned iterator is single-consumer.
 */
public final class BoundedRationalCycleGenerator implements CycleGenerator {

    private final List<Rational> values;

    public BoundedRationalCycleGenerator() {
        this(2, 2);
    }

    public BoundedRationalCycleGenerator(int numeratorBound, int denominatorBound) {
        if (numeratorBound < 0 || denominatorBound < 1) throw new IllegalArgumentException("bad bounds");
        TreeSet<Rational> set = new TreeSet<>();
        for (int q = 1; q <= denominatorBound; q++)
            for (int p = -numeratorBound; p <= numeratorBound; p++) set.add(Rational.of(p, q));
        List<Rational> l = new ArrayList<>(set);
        l.sort(Comparator.<Rational, BigInteger>comparing(r -> r.num().abs().add(r.den())).thenComparing(r -> r));
        this.values = List.copyOf(l);   // zero first
    }

    @Override
    public Iterator<CycleCandidate> candidates(VarietyModel model, HodgeClass target, long seed) {
        TreeMap<String, AlgebraicSubvariety> sorted = new TreeMap<>();
        for (AlgebraicSubvariety s : model.knownSubvarieties().getOrDefault(target.codim(), List.of()))
            sorted.putIfAbsent(s.id(), s);
        final List<String> ids = new ArrayList<>(sorted.keySet());
        final int m = ids.size();
        final int k = values.size();

        return new Iterator<>() {
            private final int[] digits = new int[m];
            private boolean done = false;
            private long index = 0;

            @Override
            public boolean hasNext() {
                return !done;
            }

            @Override
            public CycleCandidate next() {
                if (done) throw new NoSuchElementException();
                Map<String, Rational> coeffs = new LinkedHashMap<>();
                for (int i = 0; i < m; i++) {
                    Rational v = values.get(digits[i]);
                    if (!v.isZero()) coeffs.put(ids.get(i), v);
                }
                CycleCandidate c = new CycleCandidate("bounded-" + index++, target.codim(), coeffs, target);
                int i = m - 1;
                while (i >= 0) {
                    if (++digits[i] < k) break;
                    digits[i] = 0;
                    i--;
                }
                if (i < 0) done = true;
                return c;
            }
        };
    }
}