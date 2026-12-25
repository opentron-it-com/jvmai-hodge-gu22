package jvmai.hodge;

import java.util.Objects;

public record Obstruction(ObstructionKind kind, String targetClassId, String witness) {
    public Obstruction {
        Objects.requireNonNull(kind, "kind");
        Objects.requireNonNull(targetClassId, "targetClassId");
        Objects.requireNonNull(witness, "witness");
    }
}