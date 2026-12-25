package jvmai.hodge;

import static jvmai.hodge.ExteriorOracle.*;
import static jvmai.hodge.WeilFourfoldFixtures.*;
import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

class GenericNonSplitPipelineIT {

    private static DefaultObstructionChecker checker(int d, int delta) {
        return new DefaultObstructionChecker(false, genericNonSplitPolarization(d, delta));
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2"})
    void checkerAndSpanMap_verifyD1Squared_andLeaveWeilClassesAsCandidates(int d, int delta) {
        VarietyModel m = weilFourfoldGenericNonSplit(d, delta);
        DefaultObstructionChecker lenient = checker(d, delta);
        DefaultObstructionChecker strict =
                new DefaultObstructionChecker(true, genericNonSplitPolarization(d, delta));
        DefaultCycleClassMap span = new DefaultCycleClassMap();

        for (HodgeClass h : m.hodgeBasis().get(2)) {
            boolean isD1Sq = h.id().equals(ID_D1_SQUARED);
            assertEquals(Optional.empty(), lenient.refute(m, h), h.id() + " must not be obstructed");
            assertEquals(isD1Sq, !span.solveInSpan(m, h).isEmpty(), h.id() + " span membership");
            if (!isD1Sq)                                              // contract: complete-span flag flips the result
                assertEquals(ObstructionKind.NOT_IN_CYCLE_CLASS_SPAN, strict.refute(m, h).orElseThrow().kind());
        }
    }

    /** Negative control: proves the fourfold Hodge-Riemann branch runs and refutes. */
    @Test
    void hodgeRiemann_refutesPrimitiveClassWithNegativeSquare() {
        int i = 0x55, c = 0xAA;                                       // e1^e3^e5^e7 and e2^e4^e6^e8
        Rational[] v = zeros(1, 70)[0];
        v[idx(M4, i)] = Rational.ONE;
        v[idx(M4, c)] = q(-sign(i, c));
        HodgeClass probe = new HodgeClass("probe", 2, List.of(v));
        assertTrue(form(dense(pairing()), probe.coords(), probe.coords()).signum() < 0, "oracle: Q(probe) = -2");

        VarietyModel m = new VarietyModel("hr-control", 4, Map.of(2, 70), Map.of(2, pairing()),
                Map.of(2, List.of(probe)), Map.of(2, List.of()));
        Optional<Obstruction> o = new DefaultObstructionChecker(false, standardPolarization()).refute(m, probe);
        assertEquals(ObstructionKind.HODGE_RIEMANN_SIGNATURE, o.orElseThrow().kind());
    }

    @Test
    void modelA_regression_shapeAndClassificationUnchanged() {
        VarietyModel a = weilFourfoldDiscriminant1();
        assertEquals("weil-4fold-K=Q(i)-delta=1", a.id());
        assertEquals(List.of("D1*D1", "D1*D2", "D2*D2", "W_re", "W_im"),
                a.hodgeBasis().get(2).stream().map(HodgeClass::id).toList());
        assertEquals(5, a.knownSubvarieties().get(2).size());
        DefaultObstructionChecker chk = new DefaultObstructionChecker(false, standardPolarization());
        DefaultCycleClassMap span = new DefaultCycleClassMap();
        for (HodgeClass h : a.hodgeBasis().get(2)) {
            assertEquals(Optional.empty(), chk.refute(a, h), h.id());
            assertFalse(span.solveInSpan(a, h).isEmpty(), h.id() + " must stay VERIFIED_ALGEBRAIC");
        }
    }

    /** Pins Model B and exposes the log discrepancy: posted source implies 36 + 2 = 38 classes. */
    @Test
    void modelB_characterization_behaviourUnchanged() {
        VarietyModel b = weilFourfoldNonNormDiscriminant(1, 3);
        List<String> ids = b.hodgeBasis().get(2).stream().map(HodgeClass::id).toList();
        assertEquals(136, b.knownSubvarieties().get(2).size());
        assertEquals(16, b.hodgeBasis().get(1).size());
        assertTrue(ids.containsAll(List.of("W_re", "W_im")), "Weil classes missing from Model B targets");
        assertEquals(38, ids.size(), "log showed 36 findings; if this fails the binary differs from the source");
    }

    @Test
    void sixteenThreads_coldCache_produceEqualResultsWithoutExceptions() throws Exception {
        int[][] args = {{1, 19}, {1, 23}, {3, 5}, {1, 19}};          // unused elsewhere: first call races
        ExecutorService pool = Executors.newFixedThreadPool(16);
        try {
            CountDownLatch go = new CountDownLatch(1);
            List<Future<List<Object>>> futures = new ArrayList<>();
            for (int t = 0; t < 64; t++) {
                int[] a = args[t % args.length];
                futures.add(pool.submit(() -> {
                    go.await();
                    return List.<Object>of(a[0] + "," + a[1], weilFourfoldGenericNonSplit(a[0], a[1]),
                            genericNonSplitCertificate(a[0], a[1]), genericNonSplitPolarization(a[0], a[1]));
                }));
            }
            go.countDown();
            Map<Object, List<Object>> first = new HashMap<>();
            for (Future<List<Object>> f : futures) {
                List<Object> r = f.get(60, TimeUnit.SECONDS);         // "Recursive update" ISE surfaces here
                assertEquals(first.computeIfAbsent(r.get(0), k -> r), r);
            }
        } finally {
            pool.shutdownNow();
        }
    }

    // ------------------------------------------------------------------ HodgePipeline end-to-end

    private record Outcome(Map<String, String> statusById, Map<String, String> noteById, double elapsedSeconds) {}

    /** BIND: map HodgePipeline.run(...) and its report (findings, elapsed_seconds) into Outcome. */
    private static Outcome runPipeline(VarietyModel model, ObstructionChecker checker) {
                var pipe = new HodgePipeline(new BoundedRationalCycleGenerator(), new DefaultCycleClassMap(), checker);
        var pool = Executors.newFixedThreadPool(4);
        try {
            var report = pipe.run(model, 2, PipelineConfig.defaults(), pool);
            Map<String, String> statuses = new HashMap<>();
            Map<String, String> notes = new HashMap<>();
            for (Finding f : report.findings()) {
                statuses.put(f.targetClassId(), f.status().name());
                notes.put(f.targetClassId(), f.note());
            }
            return new Outcome(statuses, notes, report.elapsedSeconds());
        } catch (Exception e) {
            throw new RuntimeException(e);
        } finally {
            pool.shutdownNow();
        }
    }

    @ParameterizedTest(name = "d={0}, delta={1}")
    @CsvSource({"1,3", "1,7", "2,5", "3,2"})
    void pipeline_reportsOneVerifiedTwoCandidates_underOneHundredMillis(int d, int delta) {
        Outcome o = runPipeline(weilFourfoldGenericNonSplit(d, delta), checker(d, delta));
        assertEquals(Map.of(ID_D1_SQUARED, "VERIFIED_ALGEBRAIC", ID_W_RE, "CANDIDATE", ID_W_IM, "CANDIDATE"),
                o.statusById());                                       // matched by id; implies obstructed = inconclusive = 0
        for (String id : List.of(ID_W_RE, ID_W_IM)) {
            String note = o.noteById().get(id).toLowerCase(Locale.ROOT);
            assertFalse(note.contains("open") || note.contains("counterexample") || note.contains("disprov"), note);
        }
        assertTrue(o.elapsedSeconds() < 0.1, "elapsed_seconds=" + o.elapsedSeconds());
    }

    @Test
    void pipeline_modelA_stillFiveVerifiedZeroCandidates() {
        Outcome o = runPipeline(weilFourfoldDiscriminant1(),
                new DefaultObstructionChecker(false, standardPolarization()));
        assertEquals(5, o.statusById().size());
        assertTrue(o.statusById().values().stream().allMatch("VERIFIED_ALGEBRAIC"::equals), o.statusById().toString());
    }
}