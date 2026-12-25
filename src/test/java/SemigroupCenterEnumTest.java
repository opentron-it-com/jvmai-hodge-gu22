import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.LongStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/** Default package on purpose: the class under test is in the default package. */
class SemigroupCenterEnumTest {

    static ExecutorService pool;

    @BeforeAll static void startPool() { pool = Executors.newFixedThreadPool(SemigroupCenterEnum.THREADS); }
    @AfterAll static void stopPool() { pool.shutdownNow(); }

    // ------------------------------------------------------------------ helpers

    static SemigroupCenterEnum.Solver solver(int n) {
        int[][] perms = SemigroupCenterEnum.allPerms(n);
        return new SemigroupCenterEnum.Solver(n, perms, SemigroupCenterEnum.inverses(perms));
    }

    /** Odometer over all n^(n*n) full tables. Returns false after the last one. */
    static boolean next(int[] tab, int n) {
        for (int i = tab.length - 1; i >= 0; i--) {
            if (++tab[i] < n) return true;
            tab[i] = 0;
        }
        return false;
    }

    /** Every canonical associative table, via generation mode at full depth. */
    static List<int[]> canonicalTables(int n) {
        var gen = solver(n);
        gen.collect = new ArrayList<>();
        gen.stopDepth = n * n;
        gen.dfs(0);
        for (int cell : gen.t) assertEquals(-1, cell, "dfs must restore t to -1");
        return gen.collect;
    }

    /** Contract worker protocol, single-threaded. limit < 0 skips filterActivePerms. One Result per prefix. */
    static List<SemigroupCenterEnum.Result> runPrefixes(int n, int limit) {
        int sd = SemigroupCenterEnum.splitDepth(n);
        int[][] perms = SemigroupCenterEnum.allPerms(n);
        int[][] invs = SemigroupCenterEnum.inverses(perms);
        var gen = new SemigroupCenterEnum.Solver(n, perms, invs);
        gen.collect = new ArrayList<>();
        gen.stopDepth = sd;
        gen.dfs(0);
        List<SemigroupCenterEnum.Result> out = new ArrayList<>();
        for (int[] pre : gen.collect) {
            var s = new SemigroupCenterEnum.Solver(n, perms, invs);
            System.arraycopy(pre, 0, s.t, 0, pre.length);
            if (limit >= 0) s.filterActivePerms(limit);
            s.dfs(sd);
            out.add(new SemigroupCenterEnum.Result(s.weighted, s.reps));
        }
        return out;
    }

    static void assertMatchesGroundTruth(int n, SemigroupCenterEnum.Result r) {
        assertEquals(n + 1, r.row().length, "row length n=" + n);
        assertArrayEquals(SemigroupCenterEnum.EXPECTED[n], r.row(), "row n=" + n);
        assertEquals(SemigroupCenterEnum.EXPECTED_REPS[n], r.reps(), "reps n=" + n);
        if (n >= 2) assertEquals(0, r.row()[n - 1], "n-1 central elements force the n-th to be central");
    }

    // ------------------------------------------------------------------ constants and pure helpers

    @Test
    void constants_areInternallyConsistent() {
        assertEquals(8, SemigroupCenterEnum.EXPECTED.length);
        assertEquals(8, SemigroupCenterEnum.EXPECTED_REPS.length);
        for (int n = 1; n <= 7; n++) {
            long[] row = SemigroupCenterEnum.EXPECTED[n];
            long sum = LongStream.of(row).sum();
            long reps = SemigroupCenterEnum.EXPECTED_REPS[n];
            assertEquals(n + 1, row.length);
            assertTrue(reps <= sum && sum <= 2 * reps, "n=" + n);
            assertTrue(2 * reps - sum >= row[n], "commutative classes are self-dual, n=" + n);
            if (n >= 2) assertEquals(0, row[n - 1]);
        }
        long r8 = SemigroupCenterEnum.N8_REPS_CHECKSUM, w8 = SemigroupCenterEnum.N8_WEIGHTED_TOTAL;
        assertTrue(r8 <= w8 && w8 <= 2 * r8);
    }

    @Test
    void splitDepth_isMinOf2nPlus2AndNSquared() {
        assertEquals(1, SemigroupCenterEnum.splitDepth(1));
        assertEquals(4, SemigroupCenterEnum.splitDepth(2));
        assertEquals(8, SemigroupCenterEnum.splitDepth(3));
        assertEquals(10, SemigroupCenterEnum.splitDepth(4));
        assertEquals(16, SemigroupCenterEnum.splitDepth(7));
        assertEquals(18, SemigroupCenterEnum.splitDepth(8));
    }

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 3, 4, 5, 6})
    void allPerms_areLexOrderedPermutations_identityFirst_andInversesInvert(int n) {
        int[][] perms = SemigroupCenterEnum.allPerms(n);
        int[][] invs = SemigroupCenterEnum.inverses(perms);
        int fact = 1;
        for (int i = 2; i <= n; i++) fact *= i;
        assertEquals(fact, perms.length);
        assertEquals(fact, invs.length);
        int[] identity = new int[n];
        for (int i = 0; i < n; i++) identity[i] = i;
        assertArrayEquals(identity, perms[0], "identity must be at index 0");
        for (int k = 0; k < perms.length; k++) {
            int[] sorted = perms[k].clone();
            Arrays.sort(sorted);
            assertArrayEquals(identity, sorted, "not a permutation at k=" + k);
            if (k > 0) assertTrue(Arrays.compare(perms[k - 1], perms[k]) < 0, "not lex ordered at k=" + k);
            for (int i = 0; i < n; i++) assertEquals(i, invs[k][perms[k][i]]);
        }
    }

    @Test
    void tableHelpers_onKnownSemigroups() {
        int[] leftZero = {0, 0, 1, 1}, rightZero = {0, 1, 0, 1}, nul = {0, 0, 0, 0};
        int[] nonAssoc = {1, 0, 0, 0};                       // (0*0)*1 = 0 but 0*(0*1) = 1
        int[] z3 = {0, 1, 2, 1, 2, 0, 2, 0, 1};
        int[] leftZeroWithIdentity = {0, 1, 2, 1, 1, 1, 2, 2, 2};

        assertTrue(SemigroupCenterEnum.isAssociative(leftZero, 2));
        assertTrue(SemigroupCenterEnum.isAssociative(z3, 3));
        assertTrue(SemigroupCenterEnum.isAssociative(leftZeroWithIdentity, 3));
        assertFalse(SemigroupCenterEnum.isAssociative(nonAssoc, 2));

        assertEquals(0, SemigroupCenterEnum.centerSize(leftZero, 2));
        assertEquals(2, SemigroupCenterEnum.centerSize(nul, 2));
        assertEquals(3, SemigroupCenterEnum.centerSize(z3, 3));
        assertEquals(1, SemigroupCenterEnum.centerSize(leftZeroWithIdentity, 3));

        int[] tr = SemigroupCenterEnum.transpose(leftZero, 2);
        assertNotSame(leftZero, tr);
        assertArrayEquals(rightZero, tr);
        assertArrayEquals(leftZero, SemigroupCenterEnum.transpose(tr, 2));
        assertArrayEquals(new int[] {0, 0, 1, 1}, leftZero, "transpose must not mutate its input");

        assertEquals("[]", SemigroupCenterEnum.arr(new long[0]));
        assertEquals("[0, 1]", SemigroupCenterEnum.arr(new long[] {0, 1}));
    }

    // ------------------------------------------------------------------ Solver

    @Test
    void lexOk_onFullTables_isTrueExactlyForCanonicalTables_n3() {
        int n = 3;
        var s = solver(n);
        var ref = solver(n);
        int[] tab = new int[n * n];
        do {
            System.arraycopy(tab, 0, s.t, 0, tab.length);
            boolean canonical = Arrays.equals(tab, ref.minImageInPlace(tab));
            assertEquals(canonical, s.lexOk(), Arrays.toString(tab));
        } while (next(tab, n));
    }

    @Test
    void minImageInPlace_isInvariantUnderRelabelling_n3() {
        int n = 3;
        int[][] perms = SemigroupCenterEnum.allPerms(n);
        var s = solver(n);
        int[] tab = {0, 1, 2, 1, 1, 1, 2, 2, 2};
        int[] canon = s.minImageInPlace(tab).clone();       // scratch buffer: copy before the next call
        assertTrue(Arrays.compare(canon, tab) <= 0);
        assertArrayEquals(canon, s.minImageInPlace(canon).clone(), "canon must be idempotent");
        for (int[] p : perms) {
            int[] img = new int[n * n];
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) img[p[a] * n + p[b]] = p[tab[a * n + b]];
            assertArrayEquals(canon, s.minImageInPlace(img).clone(), "perm " + Arrays.toString(p));
        }
    }

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 3, 4, 5})
    void dfs_atFullDepth_yieldsOneCanonicalAssociativeTablePerClass(int n) {
        List<int[]> tables = canonicalTables(n);
        var ref = solver(n);
        assertEquals(LongStream.of(SemigroupCenterEnum.EXPECTED[n]).sum(), tables.size());
        for (int[] tab : tables) {
            assertTrue(SemigroupCenterEnum.isAssociative(tab, n), Arrays.toString(tab));
            assertArrayEquals(tab, ref.minImageInPlace(tab).clone(), "not canonical");
        }
    }

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 3, 4, 5})
    void leaf_matchesContractDefinition_onEveryCanonicalTable(int n) {
        int[][] perms = SemigroupCenterEnum.allPerms(n);
        int[][] invs = SemigroupCenterEnum.inverses(perms);
        var ref = new SemigroupCenterEnum.Solver(n, perms, invs);
        for (int[] tab : canonicalTables(n)) {
            var s = new SemigroupCenterEnum.Solver(n, perms, invs);
            System.arraycopy(tab, 0, s.t, 0, tab.length);
            s.leaf();
            int c = Arrays.compare(tab, ref.minImageInPlace(SemigroupCenterEnum.transpose(tab, n)).clone());
            long[] want = new long[n + 1];
            if (c <= 0) want[SemigroupCenterEnum.centerSize(tab, n)] = (c == 0) ? 1 : 2;
            assertArrayEquals(want, s.weighted, Arrays.toString(tab));
            assertEquals(c <= 0 ? 1 : 0, s.reps, Arrays.toString(tab));
            assertArrayEquals(tab, s.t, "leaf must not mutate t");
        }
    }

    /** Guards the filter (findings #1, #2) and the cur<0 guard, using the limit n*n edge case. */
    @ParameterizedTest
    @ValueSource(ints = {3, 4, 5})
    void filterActivePerms_neverChangesAnyPrefixResult(int n) {
        List<SemigroupCenterEnum.Result> baseline = runPrefixes(n, -1);
        long[] row = new long[n + 1];
        long reps = 0;
        for (var r : baseline) {
            for (int k = 0; k <= n; k++) row[k] += r.row()[k];
            reps += r.reps();
        }
        assertMatchesGroundTruth(n, new SemigroupCenterEnum.Result(row, reps));

        for (int limit : new int[] {0, 1, n, SemigroupCenterEnum.splitDepth(n), n * n}) {
            List<SemigroupCenterEnum.Result> filtered = runPrefixes(n, limit);
            assertEquals(baseline.size(), filtered.size());
            for (int i = 0; i < baseline.size(); i++) {
                String where = "n=" + n + " limit=" + limit + " prefix#" + i;
                assertArrayEquals(baseline.get(i).row(), filtered.get(i).row(), where);
                assertEquals(baseline.get(i).reps(), filtered.get(i).reps(), where);
            }
        }
    }

    // ------------------------------------------------------------------ brute-force oracle

    static void assertBruteForceOracle(int n) {
        var s = solver(n);
        Map<String, int[]> classes = new HashMap<>();
        int[] tab = new int[n * n];
        do {
            if (SemigroupCenterEnum.isAssociative(tab, n)) {
                int[] canon = s.minImageInPlace(tab).clone();
                classes.putIfAbsent(Arrays.toString(canon), canon);
            }
        } while (next(tab, n));

        long[] hist = new long[n + 1];
        long reps = 0;
        for (int[] c : classes.values()) {
            hist[SemigroupCenterEnum.centerSize(c, n)]++;
            if (Arrays.compare(c, s.minImageInPlace(SemigroupCenterEnum.transpose(c, n)).clone()) <= 0) reps++;
        }
        assertArrayEquals(SemigroupCenterEnum.EXPECTED[n], hist, "oracle histogram n=" + n);
        assertEquals(SemigroupCenterEnum.EXPECTED_REPS[n], reps, "oracle reps n=" + n);

        Set<String> fromDfs = new HashSet<>();
        for (int[] t : canonicalTables(n)) fromDfs.add(Arrays.toString(t));
        assertEquals(classes.keySet(), fromDfs, "DFS canonical set differs from oracle (missing = over-pruned)");
    }

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 3})
    void bruteForceOracle_small(int n) { assertBruteForceOracle(n); }

    @Test
    @Tag("slow")    // 4^16 is about 4.3e9 tables
    void bruteForceOracle_n4() { assertBruteForceOracle(4); }

    // ------------------------------------------------------------------ compute (integration)

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 3, 4, 5, 6})
    void compute_matchesGroundTruth_andLeavesPoolRunning(int n) throws Exception {
        assertMatchesGroundTruth(n, SemigroupCenterEnum.compute(n, pool, false));
        assertFalse(pool.isShutdown(), "compute must never shut the pool down");
    }

    @ParameterizedTest
    @ValueSource(ints = {3, 4, 5})
    void compute_isIndependentOfPoolSize(int n) throws Exception {
        ExecutorService one = Executors.newSingleThreadExecutor();
        try {
            var a = SemigroupCenterEnum.compute(n, one, false);
            var b = SemigroupCenterEnum.compute(n, pool, false);
            assertArrayEquals(a.row(), b.row());
            assertEquals(a.reps(), b.reps());
        } finally {
            one.shutdownNow();
        }
    }

    @Test
    void compute_isSafeForConcurrentCallersOnOnePool() throws Exception {
        ExecutorService callers = Executors.newFixedThreadPool(2);
        try {
            Callable<SemigroupCenterEnum.Result> job = () -> SemigroupCenterEnum.compute(5, pool, false);
            for (var f : callers.invokeAll(List.of(job, job)))
                assertMatchesGroundTruth(5, f.get(120, TimeUnit.SECONDS));
        } finally {
            callers.shutdownNow();
        }
    }

    /**
     * Finding #5: a rejection in the middle of submission must cancel the futures already submitted.
     * The first 3 submits are accepted. The 4th is recorded by newTaskFor and then rejected, so it is
     * never added to compute's list and is excluded from the check.
     */
    @Test
    void compute_whenSubmitIsRejectedMidway_cancelsAlreadySubmittedFutures() {
        List<Future<?>> made = new CopyOnWriteArrayList<>();
        AtomicInteger executes = new AtomicInteger();
        ThreadPoolExecutor rejecting =
                new ThreadPoolExecutor(1, 1, 0L, TimeUnit.MILLISECONDS, new LinkedBlockingQueue<>()) {
                    @Override
                    protected <T> RunnableFuture<T> newTaskFor(Callable<T> callable) {
                        RunnableFuture<T> f = super.newTaskFor(callable);
                        made.add(f);
                        return f;
                    }

                    @Override
                    public void execute(Runnable command) {
                        if (executes.incrementAndGet() > 3) throw new RejectedExecutionException("test");
                        super.execute(command);
                    }
                };
        try {
            assertThrows(RejectedExecutionException.class,
                    () -> SemigroupCenterEnum.compute(5, rejecting, false));
            assertEquals(4, made.size(), "three accepted submits plus the rejected one");
            for (Future<?> f : made.subList(0, made.size() - 1)) {
                assertTrue(f.isDone(), "every accepted future must be cancelled or completed");
            }
        } finally {
            rejecting.shutdownNow();
        }
    }
}