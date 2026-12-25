package jvmai.hodge;

/** Exact certificate for the generic non-split model. Immutable; all values from exact Rational RREF. */
public record GenericWeilCertificate(
    int d,
    int delta,
    RationalMatrix complexMultiplication,
    RationalMatrix symplecticForm,
    Rational hermitianDeterminant,
    boolean signatureIs22,
    boolean deltaIsNonNorm,
    int kInvariantTwoFormRank,
    int endomorphismAlgebraDim,
    int neronSeveriRank,
    int hodgeRankCodim2,
    int sym2NeronSeveriRank,
    int weilSpaceRank,
    boolean weilIndependentOfSym2NeronSeveri
) {}
