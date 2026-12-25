package jvmai.hodge;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.Iterator;
import java.util.List;
import java.util.Objects;
import java.util.Optional;
import java.util.concurrent.Callable;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;

/**
 * Orchestrator. SCOPE: evidence-and-obstruction search on explicit finite models.
 * It never proves or disproves the Rational Hodge Conjecture in general.
 */
public final class HodgePipeline {

    private final CycleGenerator gen;
    private final CycleClassMap map;
    private final ObstructionChecker checker;

    public HodgePipeline(CycleGenerator gen, CycleClassMap map, ObstructionChecker checker) {
        this.gen = Objects.requireNonNull(gen, "gen");
        this.map = Objects.requireNonNull(map, "map");
        this.checker = Objects.requireNonNull(checker, "checker");
    }

    /**
     * Must not be called from a thread of {@code pool}. Never shuts the pool down.
     * On any failure all futures are cancelled with cancel(true) and the original cause is rethrown.
     */
    public PipelineReport run(VarietyModel model, int codim, PipelineConfig cfg, ExecutorService pool)
            throws Exception {
        Objects.requireNonNull(model, "model");
        Objects.requireNonNull(cfg, "cfg");
        Objects.requireNonNull(pool, "pool");
        final long t0 = System.nanoTime();
        List<HodgeClass> targets = model.hodgeBasis().getOrDefault(codim, List.of());

        List<Future<Finding>> futures = new ArrayList<>(targets.size());
        boolean success = false;
        try {
            for (HodgeClass hc : targets) {
                Callable<Finding> task = () -> classify(model, hc, cfg);   // each task owns its iterator
                futures.add(pool.submit(task));
            }
            List<Finding> findings = new ArrayList<>(targets.size());
            for (Future<Finding> f : futures) {
                try {
                    findings.add(f.get());
                } catch (ExecutionException ee) {
                    Throwable cause = ee.getCause() != null ? ee.getCause() : ee;
                    if (cause instanceof Exception ex) throw ex;
                    if (cause instanceof Error er) throw er;
                    throw ee;
                }
            }
            findings.sort(Comparator.comparing(Finding::targetClassId));
            double secs = (System.nanoTime() - t0) / 1e9;
            success = true;
            return new PipelineReport(model.id(), codim, findings, cfg.threads(), secs);
        } finally {
            if (!success) {
                for (Future<Finding> f : futures) f.cancel(true);
            }
        }
    }

    /** Classifies one class synchronously on the caller thread. */
    public Finding classify(VarietyModel model, HodgeClass target, PipelineConfig cfg) {
        Objects.requireNonNull(model, "model");
        Objects.requireNonNull(target, "target");
        Objects.requireNonNull(cfg, "cfg");
        final String id = target.id();

        Optional<Obstruction> obs = checker.refute(model, target);
        Optional<CycleCandidate> span = map.solveInSpan(model, target);

        // 1. refutation wins, but a refutation coexisting with a verified cycle means an unsound checker.
        if (obs.isPresent()) {
            if (span.isPresent() && map.realizes(model, span.get())) {
                throw new IllegalStateException("unsound obstruction checker: class " + id
                        + " is both refuted (" + obs.get().kind() + ") and realized by a cycle");
            }
            return new Finding(id, Status.OBSTRUCTED, Optional.empty(), obs,
                    "refuted: " + obs.get().kind() + "; " + obs.get().witness());
        }

        // 2. exact span, re-checked by realizes()
        if (span.isPresent() && map.realizes(model, span.get())) {
            return new Finding(id, Status.VERIFIED_ALGEBRAIC, span, Optional.empty(),
                    "class lies in the Q-span of known subvariety classes");
        }

        // 4 (first clause). zero budget
        final long max = cfg.maxCandidatesPerClass();
        if (max == 0) {
            return inconclusive(id, "candidate budget is 0");
        }

        // 3. bounded candidate search
        final long timeoutMs = cfg.perClassTimeoutMillis();
        final long timeoutNanos = timeoutMs > Long.MAX_VALUE / 1_000_000L
                ? Long.MAX_VALUE : TimeUnit.MILLISECONDS.toNanos(timeoutMs);
        final long start = System.nanoTime();
        Iterator<CycleCandidate> it = gen.candidates(model, target, cfg.seed());
        long count = 0;
        while (it.hasNext()) {
            if (Thread.currentThread().isInterrupted()) {      // polled every candidate (<= 16,384 required)
                throw new CancellationException("classification interrupted for " + id);
            }
            if (count >= max) {
                return inconclusive(id, "candidate budget " + max + " reached before generator exhausted");
            }
            if (System.nanoTime() - start >= timeoutNanos) {
                return inconclusive(id, "timeout of " + timeoutMs + " ms reached after " + count + " candidates");
            }
            CycleCandidate c = it.next();
            count++;
            if (map.realizes(model, c)) {
                return new Finding(id, Status.VERIFIED_ALGEBRAIC, Optional.of(c), Optional.empty(),
                        "realized by generated candidate " + c.id());
            }
        }

        // 5. exhausted cleanly
        return new Finding(id, Status.CANDIDATE, Optional.empty(), Optional.empty(),
                "generator exhausted after " + count + " candidates without a realization; "
                        + "this is not a proof that the class is non-algebraic");
    }

    private static Finding inconclusive(String id, String why) {
        return new Finding(id, Status.INCONCLUSIVE, Optional.empty(), Optional.empty(), why);
    }
}