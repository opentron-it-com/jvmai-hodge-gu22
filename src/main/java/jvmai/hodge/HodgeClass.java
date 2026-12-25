package jvmai.hodge;

import java.util.List;
import java.util.Objects;

/** Coordinates are w.r.t. the model's basis of H^{2p}(X,Q). */
public record HodgeClass(String id, int codim, List<Rational> coords) {
    public HodgeClass {
        Objects.requireNonNull(id, "id");
        if (id.isEmpty()) throw new IllegalArgumentException("empty id");
        if (codim < 0) throw new IllegalArgumentException("negative codim");
        coords = List.copyOf(coords);
    }
}