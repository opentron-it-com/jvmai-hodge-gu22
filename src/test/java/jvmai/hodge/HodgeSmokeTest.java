package jvmai.hodge;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Iterator;
import java.util.List;
import java.util.Optional;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class HodgeSmokeTest {

    private final HodgePipeline pipe = new HodgePipeline(new BoundedRationalCycleGenerator(),
            new DefaultCycleClassMap(), new DefaultObstructionChecker());

    @Test void rationalNormalizes() {
        assertEquals(Rational.of(1, 2), Rational.of(-2, -4));
        assertEquals(Rational.of(-1, 2), Rational.of(1, -2));
        assertEquals(Rational.ZERO, Rational.of(0, -7));
        assertEquals(1, Rational.of(0, -7).den().intValue());
        assertThrows(ArithmeticException.class, () -> Rational.of(1, 0));
        assertThrows(ArithmeticException.class, () -> Rational.ONE.div(Rational.ZERO));
    }

    @Test void matrixRankAndSolve() {
        RationalMatrix a = RationalMatrix.ofLongs(2, 2, 1, 2, 2, 4);
        assertEquals(1, a.rank());
        assertTrue(a.solve(List.of(Rational.of(3), Rational.of(6))).isPresent());
        assertTrue(a.solve(List.of(Rational.of(3), Rational.of(7))).isEmpty());
        RationalMatrix b = RationalMatrix.ofLongs(2, 2, 2, 0, 0, 4);
        assertEquals(List.of(Rational.of(1, 2), Rational.of(1, 4)),
                b.solve(List.of(Rational.ONE, Rational.ONE)).orElseThrow());
    }

    @Test void projectiveSpaceAllVerified() throws Exception {
        assertThrows(IllegalArgumentException.class, () -> Fixtures.projectiveSpace(0));
        ExecutorService pool = Executors.newFixedThreadPool(4);
        try {
            VarietyModel m = Fixtures.projectiveSpace(3);
            for (int p = 0; p <= 3; p++) {
                PipelineReport r = pipe.run(m, p, PipelineConfig.defaults(), pool);
                assertEquals(1, r.count(Status.VERIFIED_ALGEBRAIC));
            }
            assertFalse(pool.isShutdown());
        } finally { pool.shutdownNow(); }
    }

    @Test void productOfCurvesPicardRank3() throws Exception {
        ExecutorService pool = Executors.newFixedThreadPool(2);
        try {
            PipelineReport r = pipe.run(Fixtures.productOfCurves(), 1, PipelineConfig.defaults(), pool);
            assertEquals(3, r.findings().size());
            assertEquals(3, r.count(Status.VERIFIED_ALGEBRAIC));
            assertEquals(6, Fixtures.productOfCurves().pairing().get(1).rank());
        } finally { pool.shutdownNow(); }
    }

    @Test void obstructedAndInconclusive() {
        VarietyModel o = Fixtures.syntheticObstructed();
        Finding f = pipe.classify(o, o.hodgeBasis().get(1).get(1), PipelineConfig.defaults());
        assertEquals(Status.OBSTRUCTED, f.status());
        assertEquals(ObstructionKind.HODGE_RIEMANN_SIGNATURE, f.obstruction().orElseThrow().kind());

        VarietyModel i = Fixtures.syntheticInconclusive();
        HodgeClass t = i.hodgeBasis().get(1).get(0);
        assertEquals(Status.INCONCLUSIVE, pipe.classify(i, t,
                new PipelineConfig(1, 1000, 0, 0, false)).status());
        assertEquals(Status.CANDIDATE, pipe.classify(i, t, PipelineConfig.defaults()).status());
    }

    @Test void unsoundCheckerThrows() {
        ObstructionChecker bad = (m, t) -> Optional.of(
                new Obstruction(ObstructionKind.NOT_HODGE_TYPE_PP, t.id(), "always"));
        HodgePipeline p = new HodgePipeline(new BoundedRationalCycleGenerator(), new DefaultCycleClassMap(), bad);
        VarietyModel m = Fixtures.projectiveSpace(2);
        assertThrows(IllegalStateException.class,
                () -> p.classify(m, m.hodgeBasis().get(1).get(0), PipelineConfig.defaults()));
    }

    @Test void budgetAndTimeoutAreInconclusive() {
        CycleGenerator infinite = (m, t, s) -> new Iterator<>() {
            long i = 0;
            public boolean hasNext() { return true; }
            public CycleCandidate next() {
                return new CycleCandidate("c" + i++, t.codim(), java.util.Map.of(), t);
            }
        };
        HodgePipeline p = new HodgePipeline(infinite, new DefaultCycleClassMap(), (m, t) -> Optional.empty());
        VarietyModel m = Fixtures.syntheticInconclusive();
        HodgeClass t = m.hodgeBasis().get(1).get(0);
        assertEquals(Status.INCONCLUSIVE, p.classify(m, t, new PipelineConfig(1, 60_000, 100, 0, false)).status());
        assertEquals(Status.INCONCLUSIVE, p.classify(m, t, new PipelineConfig(1, 20, 1L << 40, 0, false)).status());
    }

    @Test void runRethrowsCauseAndKeepsPoolAlive() {
        HodgePipeline p = new HodgePipeline(new BoundedRationalCycleGenerator(), new DefaultCycleClassMap(),
                (m, t) -> { throw new IllegalStateException("boom"); });
        ExecutorService pool = Executors.newFixedThreadPool(2);
        try {
            VarietyModel m = Fixtures.projectiveSpace(2);
            IllegalStateException e = assertThrows(IllegalStateException.class,
                    () -> p.run(m, 1, PipelineConfig.defaults(), pool));
            assertEquals("boom", e.getMessage());
            assertFalse(pool.isShutdown());
        } finally { pool.shutdownNow(); }
    }

    @Test void jsonIsDeterministicAndOrdered() throws Exception {
        ExecutorService one = Executors.newSingleThreadExecutor();
        ExecutorService many = Executors.newFixedThreadPool(8);
        try {
            VarietyModel m = Fixtures.productOfCurves();
            PipelineReport a = pipe.run(m, 1, PipelineConfig.defaults(), one);
            PipelineReport b = pipe.run(m, 1, PipelineConfig.defaults(), many);
            assertEquals(a.findings(), b.findings());
            String j = new PipelineReport(a.varietyId(), 1, a.findings(), 1, 1.23456).toJson();
            String[] keys = {"\"pipeline\"", "\"scope_disclaimer\"", "\"variety_id\"", "\"codim\"",
                    "\"verified_algebraic\"", "\"obstructed\"", "\"candidate\"", "\"inconclusive\"",
                    "\"findings\"", "\"threads\"", "\"elapsed_seconds\""};
            int last = -1;
            for (String k : keys) { int i = j.indexOf(k); assertTrue(i > last, k); last = i; }
            assertTrue(j.contains("\"pipeline\": \"jvmai-hodge-hunt\""));
            assertTrue(j.contains("\"elapsed_seconds\": 1.235"));
            assertFalse(j.contains("\r"));
        } finally { one.shutdownNow(); many.shutdownNow(); }
    }
}