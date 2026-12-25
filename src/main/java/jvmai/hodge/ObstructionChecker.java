package jvmai.hodge;

import java.util.Optional;

public interface ObstructionChecker {
    /** Empty means "no obstruction found" (NOT a proof of algebraicity). Pure and thread-safe. */
    Optional<Obstruction> refute(VarietyModel model, HodgeClass target);
}