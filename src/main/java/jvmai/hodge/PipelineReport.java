package jvmai.hodge;

import java.util.List;
import java.util.Locale;
import java.util.Objects;

public record PipelineReport(String varietyId, int codim, List<Finding> findings,int threads, double elapsedSeconds) {

    public PipelineReport {
        Objects.requireNonNull(varietyId, "varietyId");
        findings = List.copyOf(findings);
    }

    public long count(Status s) {
        return findings.stream().filter(f -> f.status() == s).count();
    }

    /** Deterministic: "\n" newlines, Locale.ROOT, %.3f seconds, fixed key order. */
    public String toJson() {
        StringBuilder sb = new StringBuilder(512);
        sb.append("{\n");
        sb.append("  \"pipeline\": \"jvmai-hodge-hunt\",\n");
        sb.append("  \"scope_disclaimer\": \"Evidence-and-obstruction search on explicit finite models only; "
                + "this report neither proves nor disproves the Rational Hodge Conjecture in general.\",\n");
        sb.append("  \"variety_id\": ").append(quote(varietyId)).append(",\n");
        sb.append("  \"codim\": ").append(codim).append(",\n");
        sb.append("  \"verified_algebraic\": ").append(count(Status.VERIFIED_ALGEBRAIC)).append(",\n");
        sb.append("  \"obstructed\": ").append(count(Status.OBSTRUCTED)).append(",\n");
        sb.append("  \"candidate\": ").append(count(Status.CANDIDATE)).append(",\n");
        sb.append("  \"inconclusive\": ").append(count(Status.INCONCLUSIVE)).append(",\n");
        if (findings.isEmpty()) {
            sb.append("  \"findings\": [],\n");
        } else {
            sb.append("  \"findings\": [\n");
            for (int i = 0; i < findings.size(); i++) {
                Finding f = findings.get(i);
                sb.append("    {\"target_class_id\": ").append(quote(f.targetClassId()))
                  .append(", \"status\": ").append(quote(f.status().name()))
                  .append(", \"obstruction_kind\": ")
                  .append(f.obstruction().map(o -> quote(o.kind().name())).orElse("null"))
                  .append(", \"note\": ").append(quote(f.note())).append('}');
                sb.append(i + 1 < findings.size() ? ",\n" : "\n");
            }
            sb.append("  ],\n");
        }
        sb.append("  \"threads\": ").append(threads).append(",\n");
        sb.append("  \"elapsed_seconds\": ").append(String.format(Locale.ROOT, "%.3f", elapsedSeconds)).append('\n');
        sb.append("}\n");
        return sb.toString();
    }

    private static String quote(String s) {
        StringBuilder sb = new StringBuilder(s.length() + 2).append('"');
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            switch (c) {
                case '"' -> sb.append("\\\"");
                case '\\' -> sb.append("\\\\");
                case '\n' -> sb.append("\\n");
                case '\r' -> sb.append("\\r");
                case '\t' -> sb.append("\\t");
                default -> {
                    if (c < 0x20) sb.append(String.format(Locale.ROOT, "\\u%04x", (int) c));
                    else sb.append(c);
                }
            }
        }
        return sb.append('"').toString();
    }
}