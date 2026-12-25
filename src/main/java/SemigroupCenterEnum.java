import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Parallel enumerator for OEIS A391159:
 * T(n, k) = number of semigroups of order n, up to isomorphism, whose center has k elements.
 *
 * Thread-safety model: no static mutable state. Each task owns one Solver, which is thread-confined.
 * The permutation tables are fully built before the first submit and never written afterwards.
 * Results reach the caller only through Future.get(), which gives the happens-before edge.
 * The only state shared between tasks is an AtomicInteger used for progress logging.
 */
public final class SemigroupCenterEnum {

    static final int THREADS = 20;

    /** EXPECTED[n][k] = T(n,k), classes up to isomorphism with center size k. Index 0 is null. */
    static final long[][] EXPECTED = {
        null,
        {0, 1},
        {2, 0, 3},
        {6, 6, 0, 12},
        {55, 35, 40, 0, 58},
        {552, 387, 326, 325, 0, 325},
        {7954, 4849, 5739, 4770, 3179, 0, 2143},
        {143958, 77299, 278589, 904330, 159468, 46737, 0, 17291}
    };

    /** EXPECTED_REPS[n] = A001423(n), classes up to isomorphism or anti-isomorphism. Index 0 unused. */
    static final long[] EXPECTED_REPS = {0, 1, 4, 18, 126, 1160, 15973, 836021};

    /** A001423(8): compared against Result.reps. Confirm at https://oeis.org/A001423. */
    static final long N8_REPS_CHECKSUM = 1_843_120_128L;
    /** A027851(8): compared against sum(Result.row). Confirm at https://oeis.org/A027851. */
    static final long N8_WEIGHTED_TOTAL = 3_684_030_417L;

    static final String CERT_FILE = "oeis_a391159_n8_certificate.json";

    record Result(long[] row, long reps) {}

    private SemigroupCenterEnum() {}

    // ------------------------------------------------------------------ pure helpers

    static int splitDepth(int n) {
        return Math.min(2 * n + 2, n * n);
    }

    /** All n! permutations in lexicographic order; [0] is the identity. */
    static int[][] allPerms(int n) {
        List<int[]> out = new ArrayList<>();
        permute(new int[n], new boolean[n], 0, n, out);
        return out.toArray(new int[0][]);
    }

    private static void permute(int[] cur, boolean[] used, int d, int n, List<int[]> out) {
        if (d == n) {
            out.add(cur.clone());
            return;
        }
        for (int v = 0; v < n; v++) {
            if (used[v]) continue;
            used[v] = true;
            cur[d] = v;
            permute(cur, used, d + 1, n, out);
            used[v] = false;
        }
    }

    /** inverses(perms)[k][perms[k][i]] == i. */
    static int[][] inverses(int[][] perms) {
        int[][] invs = new int[perms.length][];
        for (int k = 0; k < perms.length; k++) {
            int[] p = perms[k];
            int[] inv = new int[p.length];
            for (int i = 0; i < p.length; i++) inv[p[i]] = i;
            invs[k] = inv;
        }
        return invs;
    }

    static boolean isAssociative(int[] table, int n) {
        for (int x = 0; x < n; x++) {
            for (int y = 0; y < n; y++) {
                int xy = table[x * n + y];
                for (int z = 0; z < n; z++) {
                    if (table[xy * n + z] != table[x * n + table[y * n + z]]) return false;
                }
            }
        }
        return true;
    }

    static int[] transpose(int[] table, int n) {
        int[] out = new int[n * n];
        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) out[b * n + a] = table[a * n + b];
        }
        return out;
    }

    static int centerSize(int[] table, int n) {
        int k = 0;
        for (int z = 0; z < n; z++) {
            boolean central = true;
            for (int x = 0; x < n && central; x++) {
                central = table[z * n + x] == table[x * n + z];
            }
            if (central) k++;
        }
        return k;
    }

    static String arr(long[] a) {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 0; i < a.length; i++) {
            if (i > 0) sb.append(", ");
            sb.append(a[i]);
        }
        return sb.append("]").toString();
    }

    // ------------------------------------------------------------------ per-task search state

    /**
     * NOT thread-safe: exactly one instance per task. perms and invs are shared read-only.
     *
     * Lex-leader pruning uses watched cells. A permutation whose comparison with t is blocked by an
     * unassigned cell w is parked in watch[w] together with the position q where it stopped. It is
     * re-examined only when w is assigned, and resumes at q. Cells before q are already assigned and
     * equal, and they stay fixed for the whole subtree, so resuming is valid. Parks are undone on
     * backtrack through a trail.
     */
    static final class Solver {
        private static final int Q_BITS = 7;                    // packed entry = (permIndex << 7) | q
        private static final int Q_MASK = (1 << Q_BITS) - 1;
        private static final int POLL_MASK = (1 << 14) - 1;     // interrupt poll period, in nodes

        final int n, nn;
        final int[] t;                  // working table; -1 = unassigned
        final long[] weighted;          // indexed by center size
        long reps;
        List<int[]> collect;            // non-null means prefix-generation mode
        int stopDepth;

        private final int[][] perms, invs;
        private final int[] rowOf, colOf;   // cell q -> row q/n, column q%n
        private final int[] active;         // indices into perms; active[0] is the identity
        private int activeCount;
        private final int[][] watch;        // watch[w] = packed (perm, q) entries waiting for cell w
        private final int[] watchSize;
        private int[] trail;                // cells parked on, in order, for undo
        private int trailSize;
        private final boolean blockLayout;  // perms[k][0] == k / (n-1)!, true for allPerms
        private final int[] scratchImg, scratchBest;
        private int ticks;

        Solver(int n, int[][] perms, int[][] invs) {
            if (n < 1 || n * n > Q_MASK) {
                throw new IllegalArgumentException("n must be in 1..11, got " + n);
            }
            if (perms.length == 0 || perms.length != invs.length) {
                throw new IllegalArgumentException("perms/invs size mismatch");
            }
            for (int i = 0; i < n; i++) {
                if (perms[0][i] != i) throw new IllegalArgumentException("perms[0] must be the identity");
            }
            this.n = n;
            this.nn = n * n;
            this.perms = perms;
            this.invs = invs;
            this.t = new int[nn];
            Arrays.fill(this.t, -1);
            this.weighted = new long[n + 1];
            this.rowOf = new int[nn];
            this.colOf = new int[nn];
            for (int q = 0; q < nn; q++) {
                rowOf[q] = q / n;
                colOf[q] = q % n;
            }
            final int total = perms.length;
            this.active = new int[total];
            for (int k = 0; k < total; k++) active[k] = k;
            this.activeCount = total;
            this.watch = new int[nn][];
            this.watchSize = new int[nn];
            this.trail = new int[64];
            this.scratchImg = new int[nn];
            this.scratchBest = new int[nn];
            boolean blocks = total % n == 0;
            final int size = total / n;
            for (int k = 0; blocks && k < total; k++) blocks = perms[k][0] == k / size;
            this.blockLayout = blocks;
        }

        /**
         * Drops active perms whose image is strictly greater than t at the first differing cell
         * within [0, limit). Those cells are fixed for the whole subtree, so the drop is sound.
         * Perms that are smaller, undecided, or equal are kept. The identity stays at index 0.
         */
        void filterActivePerms(int limit) {
            final int lim = Math.min(limit, nn);
            int out = 1;
            for (int e = 1; e < activeCount; e++) {
                final int k = active[e];
                final int[] p = perms[k], inv = invs[k];
                boolean keep = true;
                for (int q = 0; q < lim; q++) {
                    final int cur = t[q];
                    if (cur < 0) break;                               // undecided: keep
                    final int s = inv[rowOf[q]] * n + inv[colOf[q]];
                    if (s >= lim) break;                              // undecided within the limit: keep
                    final int v = t[s];
                    if (v < 0) break;                                 // undecided: keep
                    final int img = p[v];
                    if (img != cur) {
                        keep = img < cur;                             // greater: drop; smaller: keep
                        break;
                    }
                }
                if (keep) active[out++] = k;
            }
            activeCount = out;
        }

        /**
         * Requires t[pos] >= 0. Checks every associativity triple in which cell pos plays one of the
         * four roles. Each triple is checked when its last cell is assigned, so the check is complete
         * for any assignment order. Loops are unbounded on purpose: no ordering argument is needed.
         */
        boolean assocOkAt(int pos) {
            final int[] t = this.t;
            final int n = this.n;
            final int a = rowOf[pos], b = colOf[pos], ab = t[pos];
            final int an = a * n, bn = b * n, abn = ab * n;

            // Role 1: pos is the cell (x*y) with x=a, y=b.  Check (ab)*z == a*(b*z) for all z.
            for (int z = 0; z < n; z++) {
                final int l = t[abn + z];
                final int bz = t[bn + z];
                if (l >= 0 && bz >= 0) {
                    final int r = t[an + bz];
                    if (r >= 0 && l != r) return false;
                }
            }
            // Role 2: pos is the cell (y*z) with y=a, z=b.  Check (x*a)*b == x*(ab) for all x.
            for (int x = 0; x < n; x++) {
                final int xa = t[x * n + a];
                if (xa < 0) continue;
                final int l = t[xa * n + b];
                final int r = t[x * n + ab];
                if (l >= 0 && r >= 0 && l != r) return false;
            }
            // Role 3: pos is the outer cell (l*z) with l=a, z=b, where x*y = a.  Check x*(y*b) == ab.
            for (int x = 0; x < n; x++) {
                for (int y = 0; y < n; y++) {
                    if (t[x * n + y] != a) continue;
                    final int yb = t[y * n + b];
                    if (yb < 0) continue;
                    final int r = t[x * n + yb];
                    if (r >= 0 && r != ab) return false;
                }
            }
            // Role 4: pos is the outer cell (x*r) with x=a, r=b, where y*z = b.  Check (a*y)*z == ab.
            for (int y = 0; y < n; y++) {
                final int ay = t[an + y];
                if (ay < 0) continue;
                for (int z = 0; z < n; z++) {
                    if (t[y * n + z] != b) continue;
                    final int l = t[ay * n + z];
                    if (l >= 0 && l != ab) return false;
                }
            }
            return true;
        }

        /**
         * Requires t[pos] == -1. Returns the one value that associativity forces on cell pos, or -1.
         * The forcing comes from roles 3 and 4 of assocOkAt, so any other value fails there anyway.
         */
        private int forcedValue(int pos) {
            final int[] t = this.t;
            final int n = this.n;
            final int a = rowOf[pos], b = colOf[pos];
            for (int x = 0; x < n; x++) {
                for (int y = 0; y < n; y++) {
                    if (t[x * n + y] != a) continue;
                    final int yb = t[y * n + b];
                    if (yb < 0) continue;
                    final int r = t[x * n + yb];
                    if (r >= 0) return r;
                }
            }
            for (int y = 0; y < n; y++) {
                final int ay = t[a * n + y];
                if (ay < 0) continue;
                for (int z = 0; z < n; z++) {
                    if (t[y * n + z] != b) continue;
                    final int l = t[ay * n + z];
                    if (l >= 0) return l;
                }
            }
            return -1;
        }

        /** Stateless full scan over the active perms. Exact on a full table. Not used by dfs(). */
        boolean lexOk() {
            for (int e = 1; e < activeCount; e++) {
                final int k = active[e];
                final int[] p = perms[k], inv = invs[k];
                for (int q = 0; q < nn; q++) {
                    final int cur = t[q];
                    if (cur < 0) break;
                    final int v = t[inv[rowOf[q]] * n + inv[colOf[q]]];
                    if (v < 0) break;
                    final int img = p[v];
                    if (img < cur) return false;
                    if (img > cur) break;
                }
            }
            return true;
        }

        /** Canon of a full table over all of S_n. Returns a scratch buffer valid until the next call. */
        int[] minImageInPlace(int[] tab) {
            final int[] img = scratchImg, best = scratchBest;
            boolean first = true;
            for (int[] p : perms) {
                for (int a = 0; a < n; a++) {
                    final int pa = p[a] * n, an = a * n;
                    for (int b = 0; b < n; b++) {
                        img[pa + p[b]] = p[tab[an + b]];
                    }
                }
                if (first || Arrays.compare(img, best) < 0) {
                    System.arraycopy(img, 0, best, 0, nn);
                    first = false;
                }
            }
            return best;
        }

        private void park(int w, int k, int q) {
            int[] bucket = watch[w];
            final int size = watchSize[w];
            if (bucket == null) {
                bucket = new int[16];
                watch[w] = bucket;
            } else if (size == bucket.length) {
                bucket = Arrays.copyOf(bucket, size << 1);
                watch[w] = bucket;
            }
            bucket[size] = (k << Q_BITS) | q;
            watchSize[w] = size + 1;
            if (trailSize == trail.length) trail = Arrays.copyOf(trail, trailSize << 1);
            trail[trailSize++] = w;
        }

        /**
         * Continues comparing perm k's image with t from position q.
         * Returns false iff the image is provably lex-smaller, which prunes the subtree.
         * Otherwise the perm is parked on the unassigned cell blocking it, or dropped as greater.
         */
        private boolean scan(int k, int q) {
            final int[] t = this.t, p = perms[k], inv = invs[k];
            final int[] rowOf = this.rowOf, colOf = this.colOf;
            final int n = this.n, nn = this.nn;
            for (; q < nn; q++) {
                final int cur = t[q];
                if (cur < 0) {
                    park(q, k, q);
                    return true;
                }
                final int s = inv[rowOf[q]] * n + inv[colOf[q]];
                final int v = t[s];
                if (v < 0) {
                    park(s, k, q);
                    return true;
                }
                final int img = p[v];
                if (img != cur) return img > cur;
            }
            return true;   // identical to t: an automorphism, no constraint
        }

        /**
         * Requires cells [0,pos) assigned and cells [pos,nn) equal to -1.
         * If the thread is interrupted, throws CancellationException and leaves t partly assigned.
         * The Solver must then be discarded.
         */
        void dfs(int pos) {
            Arrays.fill(watchSize, 0);
            trailSize = 0;
            boolean ok = true;
            for (int e = 1; e < activeCount && ok; e++) {
                ok = scan(active[e], 0);
            }
            if (ok) expand(pos);
            Arrays.fill(watchSize, 0);
            trailSize = 0;
        }

        /**
         * Cell w = pos-1 has just been assigned. Re-examines exactly the perms waiting for w.
         * If w is a diagonal cell, re-filters the active perms for this subtree and restores them on return.
         */
        private void descend(int pos) {
            final int mark = trailSize;
            final int w = pos - 1;
            final int count = watchSize[w];
            final int[] bucket = watch[w];      // new parks go to cells >= pos, never to w
            boolean ok = true;
            for (int e = 0; e < count; e++) {
                final int packed = bucket[e];
                if (!scan(packed >>> Q_BITS, packed & Q_MASK)) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                if (rowOf[w] == colOf[w]) {
                    final int savedCount = activeCount;
                    final int[] saved = Arrays.copyOf(active, savedCount);
                    filterActivePerms(pos);
                    expand(pos);
                    System.arraycopy(saved, 0, active, 0, savedCount);
                    activeCount = savedCount;
                } else {
                    expand(pos);
                }
            }
            while (trailSize > mark) {
                watchSize[trail[--trailSize]]--;
            }
        }

        private void expand(int pos) {
            if (collect != null && pos == stopDepth) {
                collect.add(t.clone());
                return;
            }
            if (pos == nn) {
                leaf();
                return;
            }
            // Cooperative cancellation: Future.cancel(true) and shutdownNow() only set the interrupt flag.
            if ((++ticks & POLL_MASK) == 0 && Thread.currentThread().isInterrupted()) {
                throw new CancellationException("search interrupted");
            }
            int lo = 0;
            int hi = (pos == 0) ? 0 : n - 1;    // every canonical table has t[0] == 0 (idempotent e with e*e == e)
            final int forced = forcedValue(pos);
            if (forced >= 0) {
                lo = forced;
                if (forced < hi) hi = forced;
            }
            for (int v = lo; v <= hi; v++) {
                t[pos] = v;
                if (assocOkAt(pos)) descend(pos + 1);
            }
            t[pos] = -1;
        }

        /**
         * Requires t full and associative. Equivalent to c = Arrays.compare(t, canon(transpose(t))):
         * if some image of Tᵀ is lex-smaller than t, the class is represented by its transpose, so return.
         * Otherwise weight 1 if some image of Tᵀ equals t (self-anti-isomorphic), else 2.
         * Block skip: if t[0]==0, a perm in block d has image[0] = p[t[d*n+d]], which is 0 only if
         * t[d*n+d]==d. Otherwise image[0] > 0 and the whole block is greater, so it can be skipped.
         */
        void leaf() {
            final int[] t = this.t, rowOf = this.rowOf, colOf = this.colOf;
            final int n = this.n, nn = this.nn;
            final boolean skip = blockLayout && t[0] == 0;
            final int blocks = skip ? n : 1;
            final int size = perms.length / blocks;
            boolean selfDual = false;
            for (int d = 0; d < blocks; d++) {
                if (skip && t[d * n + d] != d) continue;
                for (int k = d * size, end = k + size; k < end; k++) {
                    final int[] inv = perms[k], p = invs[k];    // p is the inverse of inv
                    int q = 0;
                    for (; q < nn; q++) {
                        final int img = p[t[inv[colOf[q]] * n + inv[rowOf[q]]]];
                        final int cur = t[q];
                        if (img != cur) {
                            if (img < cur) return;              // transpose class holds the representative
                            break;
                        }
                    }
                    if (q == nn) selfDual = true;
                }
            }
            weighted[centerSize(t, n)] += selfDual ? 1 : 2;
            reps++;
        }
    }

    // ------------------------------------------------------------------ parallel driver

    /**
     * Computes row n. The result is deterministic and independent of pool size and scheduling.
     * No static mutable state, so concurrent calls from different caller threads on one pool are legal.
     * Must not be called from a thread of `pool` (fixed-pool starvation deadlock).
     * Never shuts the pool down. On any failure, cancels every future it submitted and rethrows.
     */
    static Result compute(int n, ExecutorService pool, boolean logProgress) throws Exception {
        final int[][] perms = allPerms(n);
        final int[][] invs = inverses(perms);
        final int sd = splitDepth(n);

        Solver gen = new Solver(n, perms, invs);
        gen.collect = new ArrayList<>();
        gen.stopDepth = sd;
        gen.dfs(0);
        final List<int[]> prefixes = gen.collect;   // read-only from here on
        final int totalTasks = prefixes.size();

        if (logProgress) {
            System.out.printf(Locale.ROOT,
                "[*] Partitioned n=%d into %d canonical prefix tasks across %d threads...%n",
                n, totalTasks, THREADS);
        }

        final int step = Math.max(1, totalTasks / 20);
        final AtomicInteger completed = new AtomicInteger();    // the only state shared between tasks
        final long tStart = System.nanoTime();
        final List<Future<Result>> fs = new ArrayList<>(totalTasks);

        boolean ok = false;
        try {
            for (int[] pre : prefixes) {
                fs.add(pool.submit(() -> {
                    Solver s = new Solver(n, perms, invs);         // thread-confined
                    System.arraycopy(pre, 0, s.t, 0, pre.length);
                    s.filterActivePerms(sd);
                    s.dfs(sd);
                    int done = completed.incrementAndGet();
                    if (logProgress && (done % step == 0 || done == totalTasks)) {
                        double elapsed = (System.nanoTime() - tStart) / 1e9;
                        double pct = (100.0 * done) / totalTasks;
                        double etaMin = (elapsed / done) * (totalTasks - done) / 60.0;
                        System.out.printf(Locale.ROOT,
                            "[PROGRESS n=%d] %5.1f%% (%d/%d tasks) | elapsed=%.1fs | ETA=%.1f min%n",
                            n, pct, done, totalTasks, elapsed, etaMin);
                    }
                    return new Result(s.weighted, s.reps);         // ownership passes via Future.get()
                }));
            }
            long[] row = new long[n + 1];
            long reps = 0;
            for (Future<Result> f : fs) {                          // deterministic merge order
                Result r = f.get();
                long[] part = r.row();
                for (int k = 0; k <= n; k++) row[k] += part[k];
                reps += r.reps();
            }
            ok = true;
            return new Result(row, reps);
        } finally {
            if (!ok) {
                for (Future<Result> f : fs) f.cancel(true);        // tasks poll the interrupt flag and stop
            }
        }
    }

    static void verifyGroundTruth(ExecutorService pool) throws Exception {
        for (int n = 1; n <= 7; n++) {
            final long t0 = System.nanoTime();
            final Result r = compute(n, pool, false);
            final double dt = (System.nanoTime() - t0) / 1e9;
            final long[] row = r.row();
            if (!Arrays.equals(row, EXPECTED[n])) {
                throw new AssertionError("n=" + n + " expected " + arr(EXPECTED[n]) + " got " + arr(row));
            }
            if (r.reps() != EXPECTED_REPS[n]) {
                throw new AssertionError("n=" + n + " expected reps " + EXPECTED_REPS[n] + " got " + r.reps());
            }
            System.out.printf(Locale.ROOT, "[VERIFIED] n=%d -> %s (%.3fs)%n", n, arr(row), dt);
        }
    }

    /** Pure and deterministic. Uses "\n" newlines, Locale.ROOT and %.3f for seconds. */
    static String certificateJson(Result r8, double n8Seconds, double totalSeconds) {
        long total = 0;
        for (long v : r8.row()) total += v;
        final boolean repsOk = r8.reps() == N8_REPS_CHECKSUM;
        final boolean totalOk = total == N8_WEIGHTED_TOTAL;

        StringBuilder sb = new StringBuilder(1024);
        sb.append("{\n");
        sb.append("  \"sequence\": \"OEIS A391159\",\n");
        sb.append("  \"verified_rows\": {\n");
        for (int n = 1; n <= 7; n++) {
            sb.append("    \"").append(n).append("\": ").append(arr(EXPECTED[n])).append(n < 7 ? ",\n" : "\n");
        }
        sb.append("  },\n");
        sb.append("  \"row_8\": ").append(arr(r8.row())).append(",\n");
        sb.append("  \"row_8_sum_up_to_isomorphism\": ").append(total).append(",\n");
        sb.append("  \"row_8_canonical_representatives_iso_or_anti_iso\": ").append(r8.reps()).append(",\n");
        sb.append("  \"checksum_iso_or_anti_iso_reps_expected_A001423\": ").append(N8_REPS_CHECKSUM).append(",\n");
        sb.append("  \"checksum_representatives_verified\": ").append(repsOk).append(",\n");
        sb.append("  \"checksum_weighted_total_expected_A027851\": ").append(N8_WEIGHTED_TOTAL).append(",\n");
        sb.append("  \"checksum_weighted_total_verified\": ").append(totalOk).append(",\n");
        sb.append("  \"threads\": ").append(THREADS).append(",\n");
        sb.append("  \"n8_elapsed_seconds\": ").append(String.format(Locale.ROOT, "%.3f", n8Seconds)).append(",\n");
        sb.append("  \"total_elapsed_seconds\": ").append(String.format(Locale.ROOT, "%.3f", totalSeconds)).append("\n");
        sb.append("}\n");
        return sb.toString();
    }

    /** Fails fast if the certificate cannot be written, before any long computation starts. */
    static void preflightWritable() throws IOException {
        Path dir = Path.of("").toAbsolutePath();
        if (!Files.isDirectory(dir) || !Files.isWritable(dir)) {
            throw new IOException("cannot write certificate in " + dir);
        }
    }

    /** Writes the certificate. On failure, prints the JSON to stdout so the result is not lost. */
    static void writeCertificate(String json) {
        try {
            Files.writeString(Path.of(CERT_FILE), json);
        } catch (IOException e) {
            System.out.print(json);
            throw new UncheckedIOException(e);
        }
    }

    public static void main(String[] args) throws Exception {
        final long start = System.nanoTime();
        preflightWritable();
        final ExecutorService pool = Executors.newFixedThreadPool(THREADS);
        try {
            verifyGroundTruth(pool);

            final long t8 = System.nanoTime();
            final Result r8 = compute(8, pool, true);
            final double dt8 = (System.nanoTime() - t8) / 1e9;
            final double secs = (System.nanoTime() - start) / 1e9;

            long total = 0;
            for (long v : r8.row()) total += v;

            final String json = certificateJson(r8, dt8, secs);
            writeCertificate(json);
            System.out.print(json);
            if (r8.reps() != N8_REPS_CHECKSUM || total != N8_WEIGHTED_TOTAL) {
                throw new AssertionError("n=8 checksum failed: reps=" + r8.reps() + " total=" + total);
            }
        } finally {
            pool.shutdownNow();     // interrupts workers; expand() polls the flag, so they exit promptly
        }
    }
}