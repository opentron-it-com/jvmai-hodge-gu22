package jvmai.hodge;

import java.util.Iterator;

/** Proposes candidate cycles. Deterministic given (model, target, seed). Implementations must be thread-safe. */
public interface CycleGenerator {
    /** Lazy, single-consumer iterator; never shared across threads. */
    Iterator<CycleCandidate> candidates(VarietyModel model, HodgeClass target, long seed);
}