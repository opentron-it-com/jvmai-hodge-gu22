package jvmai.hodge;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.ConcurrentHashMap;

/** Exact, immutable, thread-safe Weil-type abelian fourfold fixtures (dim 4, b_2 = 28, b_4 = 70). */
public final class WeilFourfoldFixtures {

    private static final int N = 8, B4 = 70, B2 = 28, NS_DIM = 16, NS_RANK_DEFECT = 12;
    private static final int CACHE_LIMIT = 256, GENERIC_CACHE_LIMIT = 64;

    public static final String ID_D1         = "D1";
    public static final String ID_D1_SQUARED = "D1*D1";
    public static final String ID_W_RE       = "W_re";
    public static final String ID_W_IM       = "W_im";

    private WeilFourfoldFixtures() {}

    /** Immutable shared tables, safely published by class initialization. */
    private static final class Tables {
        static final int[] MASKS = new int[B4];
        static final Map<Integer, Integer> INDEX;
        static final int[] H2_MASKS = new int[B2];
        static final Map<Integer, Integer> H2_INDEX;
        static final RationalMatrix PAIRING;

        static {
            Map<Integer, Integer> idx = new HashMap<>();
            int c = 0;
            for (int a = 0; a < N; a++)
                for (int b = a + 1; b < N; b++)
                    for (int cc = b + 1; cc < N; cc++)
                        for (int d = cc + 1; d < N; d++) {
                            int m = (1 << a) | (1 << b) | (1 << cc) | (1 << d);
                            MASKS[c] = m;
                            idx.put(m, c++);
                        }
            if (c != B4) throw new IllegalStateException("C(8,4) != 70");
            INDEX = Collections.unmodifiableMap(idx);

            Map<Integer, Integer> idx2 = new HashMap<>();
            int c2 = 0;
            for (int a = 0; a < N; a++)
                for (int b = a + 1; b < N; b++) {
                    int m = (1 << a) | (1 << b);
                    H2_MASKS[c2] = m;
                    idx2.put(m, c2++);
                }
            if (c2 != B2) throw new IllegalStateException("C(8,2) != 28");
            H2_INDEX = Collections.unmodifiableMap(idx2);

            Rational[][] g = new Rational[B4][B4];
            for (int i = 0; i < B4; i++)
                for (int j = 0; j < B4; j++) {
                    int mi = MASKS[i], mj = MASKS[j];
                    g[i][j] = ((mi & mj) != 0) ? zero() : rat(wedgeSign(mi, mj));
                }
            List<Rational> flat = new ArrayList<>(B4 * B4); for (Rational[] row : g) Collections.addAll(flat, row); PAIRING = new RationalMatrix(B4, B4, flat);
            if (PAIRING.rank() != B4) throw new IllegalStateException("pairing is degenerate");
        }
    }

    // ---------------------------------------------------------------- caches (ConcurrentHashMap, bounded)

    private record Key(int d, int delta) {}
    private static final ConcurrentHashMap<Key, VarietyModel> MODEL_B_CACHE = new ConcurrentHashMap<>();

    private record GenericKey(int d, int delta) {}
    private static final ConcurrentHashMap<GenericKey, GenericWeilBuilder.Data> GENERIC_CACHE = new ConcurrentHashMap<>();

    // ---------------------------------------------------------------- public API

    /** Model A: delta = 1 over Q(i); all Hodge classes backed by known subvarieties. */
    public static VarietyModel weilFourfoldDiscriminant1() {
        Forms f = forms(1, 1);
        List<Rational[]> all = new ArrayList<>(f.divisorProducts());
        all.addAll(f.weil());
        List<String> ids = List.of("D1*D1", "D1*D2", "D2*D2", "W_re", "W_im");
        List<String> sub = List.of("D1*D1", "D1*D2", "D2*D2",
                "Schoen-correspondence-re", "Schoen-correspondence-im");
        return build("weil-4fold-K=Q(i)-delta=1", ids, sub, all, all);
    }

    /**
     * Model B: delta not a norm from Q(sqrt(-d)). knownSubvarieties(2) = all 136 products of the
     * 16-dim J-eigenspace; hodgeBasis(1) = the 16 NS classes; hodgeBasis(2) = independent products + W_re, W_im.
     */
    public static VarietyModel weilFourfoldNonNormDiscriminant(int d, int delta) {
        if (d <= 0) throw new IllegalArgumentException("d must be positive");
        if (delta == 0) throw new IllegalArgumentException("delta must be nonzero");
        if (isNorm(delta, d))
            throw new IllegalArgumentException(delta + " is a norm from Q(sqrt(-" + d + "))");
        Key k = new Key(d, delta);
        VarietyModel cached = MODEL_B_CACHE.get(k);
        if (cached != null) return cached;
        if (MODEL_B_CACHE.size() >= CACHE_LIMIT) return buildModelB(d, delta);
        return MODEL_B_CACHE.computeIfAbsent(k, kk -> buildModelB(kk.d(), kk.delta()));
    }

    /** The exact 70x70 wedge pairing (shared, immutable). */
    public static RationalMatrix pairing() { return Tables.PAIRING; }

    /** Exact 28-dimensional ample polarization D1 and its 28x70 Lefschetz wedge operator. */
    public static DefaultObstructionChecker.Polarization standardPolarization() {
        List<Integer> h2Masks = new ArrayList<>(B2);
        for (int a = 0; a < N; a++)
            for (int b = a + 1; b < N; b++) h2Masks.add((1 << a) | (1 << b));

        Map<Integer, Long> d1 = new HashMap<>();
        for (int k = 0; k < 4; k++) d1.put((1 << (2 * k)) | (1 << (2 * k + 1)), 1L);

        List<Rational> omegaCoords = new ArrayList<>(B2);
        List<List<Rational>> wedgeCols = new ArrayList<>(B2);
        for (int m : h2Masks) {
            omegaCoords.add(rat(d1.getOrDefault(m, 0L)));
            wedgeCols.add(Arrays.asList(vec(wedge(d1, Map.of(m, 1L)))));
        }
        return new DefaultObstructionChecker.Polarization(omegaCoords, wedgeCols);
    }

    // ---------------------------------------------------------------- generic non-split model (GU(2,2))
    // Math lives only in GenericWeilBuilder. This class owns the one cache for this model and publishes
    // only immutable objects. The mapping function is pure and never touches the cache (non-reentrant).

    public static VarietyModel weilFourfoldGenericNonSplit(int d, int delta) {
        return toGenericModel(generic(d, delta));
    }

    public static GenericWeilCertificate genericNonSplitCertificate(int d, int delta) {
        return generic(d, delta).certificate();
    }

    public static DefaultObstructionChecker.Polarization genericNonSplitPolarization(int d, int delta) {
        return generic(d, delta).polarization();
    }

    /** Single cache path. Invalid arguments throw inside compute, so nothing is stored for them. */
    private static GenericWeilBuilder.Data generic(int d, int delta) {
        GenericKey k = new GenericKey(d, delta);
        GenericWeilBuilder.Data g = GENERIC_CACHE.get(k);
        if (g != null) return g;
        if (GENERIC_CACHE.size() >= GENERIC_CACHE_LIMIT) return GenericWeilBuilder.compute(d, delta);
        return GENERIC_CACHE.computeIfAbsent(k, kk -> GenericWeilBuilder.compute(kk.d(), kk.delta()));
    }

    /** Fresh immutable VarietyModel from shared Data. List.copyOf is applied in build helpers. */
    private static VarietyModel toGenericModel(GenericWeilBuilder.Data x) {
        int d = x.certificate().d();
        int delta = x.certificate().delta();
        return new VarietyModel(
                "weil-4fold-generic-K=Q(sqrt-" + d + ")-delta=" + delta, 4,
                Map.of(1, B2, 2, B4),
                Map.of(2, Tables.PAIRING),
                Map.of(1, List.of(hodgeClass(ID_D1, 1, x.d1())),
                       2, List.of(hodgeClass(ID_D1_SQUARED, 2, x.d1Squared()),
                                  hodgeClass(ID_W_RE, 2, x.wRe()),
                                  hodgeClass(ID_W_IM, 2, x.wIm()))),
                Map.of(2, List.of(subvariety(ID_D1_SQUARED, x.d1Squared()))));
    }

    // ---------------------------------------------------------------- Model B (full NS ring)

    private static VarietyModel buildModelB(int d, int delta) {
        Forms f = forms(d, delta);
        List<Rational[]> ns = neronSeveri(d, delta);

        List<HodgeClass> nsClasses = new ArrayList<>(NS_DIM);
        for (int i = 0; i < NS_DIM; i++) nsClasses.add(hodgeClass("NS_" + (i + 1), 1, ns.get(i)));

        List<Map<Integer, Rational>> forms2 = new ArrayList<>(NS_DIM);
        for (Rational[] v : ns) forms2.add(toForm(v));

        Echelon ech = new Echelon();
        List<HodgeClass> hodge4 = new ArrayList<>();
        List<AlgebraicSubvariety> subs = new ArrayList<>(NS_DIM * (NS_DIM + 1) / 2);
        for (int i = 0; i < NS_DIM; i++)
            for (int j = i; j < NS_DIM; j++) {
                String id = "NS_" + (i + 1) + "*NS_" + (j + 1);
                Rational[] v = vecQ(wedgeQ(forms2.get(i), forms2.get(j)));
                subs.add(subvariety(id, v));
                if (ech.add(v)) hodge4.add(hodgeClass(id, v));
            }
        if (subs.size() != NS_DIM * (NS_DIM + 1) / 2) throw new IllegalStateException("expected 136 products");

        String[] wid = {ID_W_RE, ID_W_IM};
        Rational[][] wv = {f.weil().get(0), f.weil().get(1)};
        for (int i = 0; i < 2; i++) {
            if (!ech.add(wv[i]))
                throw new IllegalStateException(wid[i] + " lies in Sym^2 NS(X)_Q; not an isolated Weil class");
            hodge4.add(hodgeClass(wid[i], wv[i]));
        }

        return new VarietyModel("weil-4fold-K=Q(sqrt-" + d + ")-delta=" + delta + "-nonnorm", 4,
                Map.of(1, B2, 2, B4),
                Map.of(2, Tables.PAIRING),
                Map.of(1, List.copyOf(nsClasses), 2, List.copyOf(hodge4)),
                Map.of(2, List.copyOf(subs)));
    }

    /**
     * Rational basis of NS(X)_Q = ker(J* - d I) in Lambda^2 Q^8, with J e_{2k} = t_k e_{2k+1},
     * J e_{2k+1} = -(d/t_k) e_{2k} (column convention). Verifies rank 12, kernel 16, D1 and D2 in kernel.
     */
    private static List<Rational[]> neronSeveri(int d, int delta) {
        long[] t = {1, 1, 1, delta};
        Rational[] c = new Rational[N];
        for (int k = 0; k < 4; k++) {
            c[2 * k] = rat(t[k]);
            c[2 * k + 1] = rat(-(long) d, t[k]);
        }
        Rational[][] m = new Rational[B2][B2];
        for (Rational[] row : m) Arrays.fill(row, zero());
        for (int col = 0; col < B2; col++) {
            int mask = Tables.H2_MASKS[col];
            int a = Integer.numberOfTrailingZeros(mask);
            int b = 31 - Integer.numberOfLeadingZeros(mask);
            int pa = a ^ 1, pb = b ^ 1;
            int sign = pa < pb ? 1 : -1;
            int row = Tables.H2_INDEX.get((1 << pa) | (1 << pb));
            m[row][col] = m[row][col].add(rat(sign).mul(c[a]).mul(c[b]));
        }
        for (int i = 0; i < B2; i++) m[i][i] = m[i][i].sub(rat(d));

        for (int variant = 0; variant < 2; variant++) {
            Rational[] dv = new Rational[B2];
            Arrays.fill(dv, zero());
            for (int k = 0; k < 4; k++)
                dv[Tables.H2_INDEX.get((1 << (2 * k)) | (1 << (2 * k + 1)))] =
                        rat(variant == 1 && k >= 2 ? -1 : 1);
            for (int r = 0; r < B2; r++) {
                Rational s = zero();
                for (int q = 0; q < B2; q++)
                    if (!m[r][q].isZero() && !dv[q].isZero()) s = s.add(m[r][q].mul(dv[q]));
                if (!s.isZero()) throw new IllegalStateException("D" + (variant + 1) + " not in NS(X)_Q");
            }
        }

        int rows = B2, cols = B2, r = 0;
        List<Integer> piv = new ArrayList<>();
        for (int col = 0; col < cols && r < rows; col++) {
            int p = r;
            while (p < rows && m[p][col].isZero()) p++;
            if (p == rows) continue;
            Rational[] tmp = m[r]; m[r] = m[p]; m[p] = tmp;
            Rational inv = Rational.ONE.div(m[r][col]);
            for (int j = col; j < cols; j++) m[r][j] = m[r][j].mul(inv);
            for (int i = 0; i < rows; i++) {
                if (i == r || m[i][col].isZero()) continue;
                Rational fct = m[i][col];
                for (int j = col; j < cols; j++) m[i][j] = m[i][j].sub(fct.mul(m[r][j]));
            }
            piv.add(col);
            r++;
        }
        if (r != NS_RANK_DEFECT) throw new IllegalStateException("rank(J*-dI)=" + r + ", expected 12");

        boolean[] isPivot = new boolean[cols];
        for (int pc : piv) isPivot[pc] = true;
        List<Rational[]> kernel = new ArrayList<>(NS_DIM);
        for (int fcol = 0; fcol < cols; fcol++) {
            if (isPivot[fcol]) continue;
            Rational[] v = new Rational[cols];
            Arrays.fill(v, zero());
            v[fcol] = Rational.ONE;
            for (int i = 0; i < r; i++) v[piv.get(i)] = zero().sub(m[i][fcol]);
            kernel.add(v);
        }
        if (kernel.size() != NS_DIM) throw new IllegalStateException("dim NS(X)_Q != 16");
        return kernel;
    }

    /** Incremental exact row-echelon basis. Local use only. */
    private static final class Echelon {
        private final List<Rational[]> rows = new ArrayList<>();
        private final List<Integer> pivots = new ArrayList<>();

        boolean add(Rational[] v) {
            Rational[] r = v.clone();
            for (int i = 0; i < rows.size(); i++) {
                int p = pivots.get(i);
                if (r[p].isZero()) continue;
                Rational f = r[p];
                Rational[] row = rows.get(i);
                for (int j = 0; j < r.length; j++) if (!row[j].isZero()) r[j] = r[j].sub(f.mul(row[j]));
            }
            int q = 0;
            while (q < r.length && r[q].isZero()) q++;
            if (q == r.length) return false;
            Rational inv = Rational.ONE.div(r[q]);
            for (int j = 0; j < r.length; j++) r[j] = r[j].mul(inv);
            rows.add(r);
            pivots.add(q);
            return true;
        }
    }

    // ---------------------------------------------------------------- construction

    private record Forms(List<Rational[]> divisorProducts, List<Rational[]> weil) {}

    /**
     * Divisor products D1^2, D1 D2, D2^2 and the Weil pair. The plane vectors are d*e_{2k} + s*t_k*e_{2k+1}
     * with s^2 = -d. This is the eigenvector of the column-convention J used by neronSeveri, for any d.
     * For d = 1 (t = 1) it reduces to the earlier e_{2k} + s e_{2k+1}, so Model A is unchanged.
     */
    private static Forms forms(int d, int delta) {
        Map<Integer, Long> d1 = new HashMap<>(), d2 = new HashMap<>();
        for (int k = 0; k < 4; k++) {
            int m = (1 << (2 * k)) | (1 << (2 * k + 1));
            d1.put(m, 1L);
            d2.put(m, k < 2 ? 1L : -1L);
        }
        List<Rational[]> prods = List.of(vec(wedge(d1, d1)), vec(wedge(d1, d2)), vec(wedge(d2, d2)));

        long[] t = {1, 1, 1, delta};
        Map<Integer, Long> re = new HashMap<>(), im = new HashMap<>();
        for (int S = 0; S < 16; S++) {
            int mask = 0, bits = Integer.bitCount(S);
            long c = 1;
            for (int k = 0; k < 4; k++) {
                boolean b = (S >> k & 1) != 0;
                mask |= 1 << (2 * k + (b ? 1 : 0));
                c = Math.multiplyExact(c, b ? t[k] : d);      // d for the a-part, t_k for the b-part
            }
            for (int j = 0; j < bits / 2; j++) c = Math.multiplyExact(c, -(long) d);   // s^2 = -d
            (bits % 2 == 0 ? re : im).merge(mask, c, Long::sum);  // odd # of s => imaginary part
        }
        return new Forms(prods, List.of(vec(re), vec(im)));
    }

    private static VarietyModel build(String id, List<String> hodgeIds, List<String> subIds,
                                      List<Rational[]> hodgeVecs, List<Rational[]> subVecs) {
        List<HodgeClass> hodge = new ArrayList<>();
        for (int i = 0; i < hodgeVecs.size(); i++) hodge.add(hodgeClass(hodgeIds.get(i), hodgeVecs.get(i)));
        List<AlgebraicSubvariety> subs = new ArrayList<>();
        for (int i = 0; i < subVecs.size(); i++) subs.add(subvariety(subIds.get(i), subVecs.get(i)));
        return new VarietyModel(id, 4,
                Map.of(2, B4),
                Map.of(2, Tables.PAIRING),
                Map.of(2, List.copyOf(hodge)),
                Map.of(2, List.copyOf(subs)));
    }

    // ---------------------------------------------------------------- exterior algebra

    /** Sign of e_I ^ e_J relative to sorted order (I, J disjoint). */
    private static int wedgeSign(int mi, int mj) {
        int inv = 0;
        for (int i = 0; i < N; i++)
            if ((mi >> i & 1) != 0) inv += Integer.bitCount(mj & ((1 << i) - 1));
        return (inv & 1) == 0 ? 1 : -1;
    }

    private static Map<Integer, Long> wedge(Map<Integer, Long> a, Map<Integer, Long> b) {
        Map<Integer, Long> r = new HashMap<>();
        for (var x : a.entrySet())
            for (var y : b.entrySet()) {
                if ((x.getKey() & y.getKey()) != 0) continue;
                long c = Math.multiplyExact(x.getValue(), y.getValue()) * wedgeSign(x.getKey(), y.getKey());
                r.merge(x.getKey() | y.getKey(), c, Long::sum);
            }
        return r;
    }

    private static Rational[] vec(Map<Integer, Long> form) {
        Rational[] v = new Rational[B4];
        Arrays.fill(v, zero());
        for (var e : form.entrySet()) {
            Integer i = Tables.INDEX.get(e.getKey());
            if (i == null) throw new IllegalStateException("non-degree-4 term");
            v[i] = rat(e.getValue());
        }
        return v;
    }

    private static Map<Integer, Rational> toForm(Rational[] v28) {
        Map<Integer, Rational> f = new HashMap<>();
        for (int i = 0; i < B2; i++) if (!v28[i].isZero()) f.put(Tables.H2_MASKS[i], v28[i]);
        return f;
    }

    private static Map<Integer, Rational> wedgeQ(Map<Integer, Rational> a, Map<Integer, Rational> b) {
        Map<Integer, Rational> r = new HashMap<>();
        for (var x : a.entrySet())
            for (var y : b.entrySet()) {
                if ((x.getKey() & y.getKey()) != 0) continue;
                Rational c = x.getValue().mul(y.getValue()).mul(rat(wedgeSign(x.getKey(), y.getKey())));
                r.merge(x.getKey() | y.getKey(), c, Rational::add);
            }
        return r;
    }

    private static Rational[] vecQ(Map<Integer, Rational> form) {
        Rational[] v = new Rational[B4];
        Arrays.fill(v, zero());
        for (var e : form.entrySet()) {
            Integer i = Tables.INDEX.get(e.getKey());
            if (i == null) throw new IllegalStateException("non-degree-4 term");
            v[i] = e.getValue();
        }
        return v;
    }

    // ---------------------------------------------------------------- norm test (Hilbert symbols)

    /** delta in N(Q(sqrt(-d))^x) iff (delta, -d)_v = 1 for all places v. */
    static boolean isNorm(long delta, long d) {
        if (delta < 0) return false;
        long b = -d;
        Set<Long> ps = new TreeSet<>();
        ps.add(2L);
        ps.addAll(primeFactors(Math.abs(delta)));
        ps.addAll(primeFactors(Math.abs(b)));
        for (long p : ps) if (hilbert(delta, b, p) != 1) return false;
        return true;
    }

    private static Set<Long> primeFactors(long n) {
        Set<Long> s = new TreeSet<>();
        for (long p = 2; p * p <= n; p++)
            while (n % p == 0) { s.add(p); n /= p; }
        if (n > 1) s.add(n);
        return s;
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
        while (e > 0) { if ((e & 1) == 1) r = r * x % p; x = x * x % p; e >>= 1; }
        return r == 1 ? 1 : -1;
    }

    // ---------------------------------------------------------------- ADAPTER (contract-type glue)
    // Arrays.asList(array) gives List<Rational>. List.of(array) would pick List.of(E) and yield List<Rational[]>.
    // List.copyOf makes each coordinate list immutable and detached from the source array.

    private static Rational rat(long n) { return Rational.of(n, 1L); }
    private static Rational rat(long n, long den) { return Rational.of(n, den); }
    private static Rational zero() { return Rational.ZERO; }
    private static HodgeClass hodgeClass(String id, Rational[] v) { return hodgeClass(id, 2, v); }
    private static HodgeClass hodgeClass(String id, int codim, Rational[] v) {
        return new HodgeClass(id, codim, List.copyOf(Arrays.asList(v)));
    }
    private static AlgebraicSubvariety subvariety(String id, Rational[] v) {
        return new AlgebraicSubvariety(id, 2, hodgeClass(id + ":class", v));
    }
}
