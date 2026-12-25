package jvmai.hodge;

import java.util.Map;
import java.util.Objects;

/** Q-linear combination of subvarieties; equals sum(coeff_i * [Z_i]). */
public record CycleCandidate(String id, int codim, Map<String, Rational> coeffBySubvarietyId,
                             HodgeClass targetClass) {
    public CycleCandidate {
        Objects.requireNonNull(id, "id");
        Objects.requireNonNull(targetClass, "targetClass");
        coeffBySubvarietyId = Map.copyOf(coeffBySubvarietyId);
    }
}