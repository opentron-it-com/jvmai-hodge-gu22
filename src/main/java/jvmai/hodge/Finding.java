package jvmai.hodge;

import java.util.Objects;
import java.util.Optional;

/** One verdict per target Hodge class. */
public record Finding(String targetClassId, Status status, Optional<CycleCandidate> cycle,Optional<Obstruction> obstruction, String note) {
    public Finding {
        Objects.requireNonNull(targetClassId, "targetClassId");
        Objects.requireNonNull(status, "status");
        Objects.requireNonNull(cycle, "cycle");
        Objects.requireNonNull(obstruction, "obstruction");
        Objects.requireNonNull(note, "note");
        if (cycle.isPresent() != (status == Status.VERIFIED_ALGEBRAIC))
            throw new IllegalArgumentException("cycle must be present iff VERIFIED_ALGEBRAIC");
        if (obstruction.isPresent() != (status == Status.OBSTRUCTED))
            throw new IllegalArgumentException("obstruction must be present iff OBSTRUCTED");
    }
}