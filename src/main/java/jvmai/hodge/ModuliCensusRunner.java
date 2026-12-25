package jvmai.hodge;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.Callable;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

public final class ModuliCensusRunner {

    record CensusEntry(
            int d,
            int delta,
            int verified,
            int obstructed,
            int candidate,
            boolean trivialBrauer,
            List<Long> ramifiedPrimes,
            double elapsedSeconds) {}

    public static void main(String[] args) throws Exception {
        int maxVal = args.length > 0 ? Integer.parseInt(args[0]) : 50;
        int threads = 16;

        // 1. Enumerate all square-free d and non-norm delta in [1..maxVal]
        List<int[]> tasks = new ArrayList<>();
        for (int d = 1; d <= maxVal; d++) {
            if (!isSquareFree(d)) continue;
            for (int delta = 1; delta <= maxVal; delta++) {
                if (!WeilFourfoldFixtures.isNorm(delta, d)) {
                    tasks.add(new int[]{d, delta});
                }
            }
        }

        long t0 = System.nanoTime();
        var outerPool = Executors.newFixedThreadPool(threads);
        var innerPool = Executors.newFixedThreadPool(4);
        List<CensusEntry> entries = new ArrayList<>(tasks.size());

        try {
            List<Callable<CensusEntry>> callables = new ArrayList<>(tasks.size());
            for (int[] pair : tasks) {
                int d = pair[0], delta = pair[1];
                callables.add(() -> {
                    var model = GenericNonSplitView.modelFor(d, delta);
                    var checker = GenericNonSplitView.checkerFor(d, delta);
                    var pipe = new HodgePipeline(
                            new BoundedRationalCycleGenerator(), new DefaultCycleClassMap(), checker);
                    var report = pipe.run(model, 2, PipelineConfig.defaults(), innerPool);
                    var clifford = CliffordDescentAnalyzer.analyze(d, delta);
                    return new CensusEntry(
                            d, delta,
                            (int) report.count(Status.VERIFIED_ALGEBRAIC),
                            (int) report.count(Status.OBSTRUCTED),
                            (int) report.count(Status.CANDIDATE),
                            clifford.trivialBrauerObstruction(),
                            clifford.ramifiedPrimes(),
                            report.elapsedSeconds());
                });
            }

            for (Future<CensusEntry> f : outerPool.invokeAll(callables)) {
                entries.add(f.get());
            }
        } finally {
            outerPool.shutdownNow();
            innerPool.shutdownNow();
        }

        // 2. Sort deterministically by (d, delta)
        entries.sort(Comparator.comparingInt(CensusEntry::d).thenComparingInt(CensusEntry::delta));

        long ramifiedCount = entries.stream().filter(e -> !e.trivialBrauer()).count();
        long trivialCount = entries.size() - ramifiedCount;
        double totalSeconds = (System.nanoTime() - t0) / 1e9;

        // 3. Build deterministic census JSON
        StringBuilder sb = new StringBuilder();
        sb.append("{\n");
        sb.append("  \"pipeline\": \"jvmai-hodge-gu22-census\",\n");
        sb.append(String.format(Locale.ROOT, "  \"bound\": %d,\n", maxVal));
        sb.append(String.format(Locale.ROOT, "  \"total_non_norm_models\": %d,\n", entries.size()));
        sb.append(String.format(Locale.ROOT, "  \"ramified_brauer_models\": %d,\n", ramifiedCount));
        sb.append(String.format(Locale.ROOT, "  \"trivial_brauer_models\": %d,\n", trivialCount));
        sb.append(String.format(Locale.ROOT, "  \"threads\": %d,\n", threads));
        sb.append(String.format(Locale.ROOT, "  \"total_elapsed_seconds\": %.3f,\n", totalSeconds));
        sb.append("  \"entries\": [\n");
        for (int i = 0; i < entries.size(); i++) {
            CensusEntry e = entries.get(i);
            sb.append(String.format(Locale.ROOT,
                    "    {\"d\": %d, \"delta\": %d, \"verified\": %d, \"obstructed\": %d, \"candidate\": %d, \"trivial_brauer\": %b, \"ramified_primes\": %s}%s\n",
                    e.d(), e.delta(), e.verified(), e.obstructed(), e.candidate(),
                    e.trivialBrauer(), e.ramifiedPrimes(), (i + 1 < entries.size() ? "," : "")));
        }
        sb.append("  ]\n}\n");

        String outFile = "gu22_moduli_census_" + maxVal + ".json";
        Files.writeString(Path.of(outFile), sb.toString(), StandardCharsets.UTF_8);

        System.out.printf(Locale.ROOT,
                "Census Complete (1..%d): %d models | Ramified Brauer=%d | Trivial Brauer=%d | Time=%.3fs -> Saved to %s%n",
                maxVal, entries.size(), ramifiedCount, trivialCount, totalSeconds, outFile);
    }

    private static boolean isSquareFree(int n) {
        for (int p = 2; p * p <= n; p++) {
            if (n % (p * p) == 0) return false;
        }
        return true;
    }
}