package jvmai.hodge;

public record PipelineConfig(int threads, long perClassTimeoutMillis, long maxCandidatesPerClass,
                             long seed, boolean failFast) {
    public PipelineConfig {
        if (threads < 1) throw new IllegalArgumentException("threads < 1");
        if (perClassTimeoutMillis < 0) throw new IllegalArgumentException("negative timeout");
        if (maxCandidatesPerClass < 0) throw new IllegalArgumentException("negative maxCandidates");
    }

    public static PipelineConfig defaults() {
        return new PipelineConfig(16, 60_000, 1_000_000, 0, false);
    }
}