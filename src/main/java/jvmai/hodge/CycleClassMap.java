package jvmai.hodge;

import java.util.Optional;

public interface CycleClassMap {
    /** Exact check that sum(coeff*[Z_i]) == target class. */
    boolean realizes(VarietyModel model, CycleCandidate cycle);

    /** Exact: is the target in the Q-span of known subvariety classes? If so, return coefficients. */
    Optional<CycleCandidate> solveInSpan(VarietyModel model, HodgeClass target);
}