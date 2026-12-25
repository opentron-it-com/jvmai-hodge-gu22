package jvmai.hodge;

import java.util.Objects;

/** A known irreducible subvariety with its cycle class. */
public record AlgebraicSubvariety(String id, int codim, HodgeClass cycleClass) {
    public AlgebraicSubvariety {
        Objects.requireNonNull(id, "id");
        Objects.requireNonNull(cycleClass, "cycleClass");
        if (id.isEmpty()) throw new IllegalArgumentException("empty id");
    }
}