package jvmai.hodge;
import java.util.concurrent.*;

public class QuickRunner {
    public static void main(String[] args) throws Exception {
        int[][] cases = { {1, 3}, {1, 7}, {2, 5}, {3, 2} };
        var pool = Executors.newFixedThreadPool(8);
        try {
            for (int[] c : cases) {
                int d = c[0], delta = c[1];
                var model = GenericNonSplitView.modelFor(d, delta);
                var checker = GenericNonSplitView.checkerFor(d, delta);
                var pipe = new HodgePipeline(new BoundedRationalCycleGenerator(), new DefaultCycleClassMap(), checker);
                var report = pipe.run(model, 2, PipelineConfig.defaults(), pool);
                var clifford = CliffordDescentAnalyzer.analyze(d, delta);

                System.out.println(GenericNonSplitView.header(d, delta,
                        (int) report.count(Status.VERIFIED_ALGEBRAIC),
                        (int) report.count(Status.OBSTRUCTED),
                        (int) report.count(Status.CANDIDATE),
                        report.elapsedSeconds()));
                System.out.println(clifford.toJson());
            }
        } finally {
            pool.shutdownNow();
        }
    }
}
