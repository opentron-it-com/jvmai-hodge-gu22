package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.Optional;

/**
 * Sound necessary conditions only, relative to the supplied finite model.
 * All state is final and immutable after construction, so instances are thread-safe.
 * Order: NOT_HODGE_TYPE_PP, INTERSECTION_PAIRING_MISMATCH, HODGE_RIEMANN_SIGNATURE, NOT_IN_CYCLE_CLASS_SPAN.
 */
public final class DefaultObstructionChecker implements ObstructionChecker {

    /**
     * Ample-polarization data for the fourfold primitive projection.
     * omegaCoords: omega in H^2(X,Q), length b_2.
     * wedgeColumns.get(j): H^4 coordinates of omega ^ e_j, one column per H^2 basis element e_j.
     * Immutable after construction.
     */
    public record Polarization(List<Rational> omegaCoords, List<List<Rational>> wedgeColumns) {
        public Polarization {
            Objects.requireNonNull(omegaCoords, "omegaCoords");
            Objects.requireNonNull(wedgeColumns, "wedgeColumns");
            if (omegaCoords.isEmpty() || wedgeColumns.size() != omegaCoords.size())
                throw new IllegalArgumentException("need exactly one wedge column per H^2 basis element");
            int rows = wedgeColumns.get(0).size();
            if (rows == 0) throw new IllegalArgumentException("empty H^4 coordinates");
            List<List<Rational>> cols = new ArrayList<>(wedgeColumns.size());
            for (List<Rational> c : wedgeColumns) {
                if (c.size() != rows) throw new IllegalArgumentException("ragged wedge columns");
                cols.add(List.copyOf(c));
            }
            omegaCoords = List.copyOf(omegaCoords);
            wedgeColumns = List.copyOf(cols);
        }
    }

    private final boolean knownSpanIsComplete;
    private final Polarization polarization;                 // null => fourfold test not run
    private final DefaultCycleClassMap spanMap = new DefaultCycleClassMap();

    public DefaultObstructionChecker() {
        this(false, null);
    }

    /** @param knownSpanIsComplete caller asserts that the known subvarieties span every algebraic class. */
    public DefaultObstructionChecker(boolean knownSpanIsComplete) {
        this(knownSpanIsComplete, null);
    }

    /**
     * @param polarization ample divisor data for 4-folds; if null the fourfold Hodge–Riemann test is skipped
     *                     (skipping is sound: it can only miss obstructions, never invent them).
     */
    public DefaultObstructionChecker(boolean knownSpanIsComplete, Polarization polarization) {
        this.knownSpanIsComplete = knownSpanIsComplete;
        this.polarization = polarization;
    }

    @Override
    public Optional<Obstruction> refute(VarietyModel model, HodgeClass target) {
        int p = target.codim();
        List<Rational> a = target.coords();
        boolean zero = a.stream().allMatch(Rational::isZero);

        // (p,p) type: a rational class outside the Q-span of the declared (p,p) basis is not of type (p,p).
        if (!zero) {
            List<HodgeClass> basis = model.hodgeBasis().getOrDefault(p, List.of());
            boolean inSpan = false;
            if (!basis.isEmpty() && basis.get(0).coords().size() == a.size()) {
                int rows = a.size(), cols = basis.size();
                List<Rational> cells = new ArrayList<>(rows * cols);
                for (int r = 0; r < rows; r++)
                    for (HodgeClass h : basis) cells.add(h.coords().get(r));
                inSpan = new RationalMatrix(rows, cols, cells).solve(a).isPresent();
            }
            if (!inSpan) {
                return Optional.of(new Obstruction(ObstructionKind.NOT_HODGE_TYPE_PP, target.id(),
                        "class is not in the Q-span of the model's (p,p) basis for codim " + p));
            }
        }

        RationalMatrix pair = model.pairing().get(p);
        if (pair != null) {
            String bad = null;
            if (pair.rows() != pair.cols()) bad = "pairing is not square";
            else if (pair.rows() != a.size()) bad = "pairing size " + pair.rows() + " != class dimension " + a.size();
            else if (pair.rank() < pair.rows()) bad = "pairing is degenerate (rank " + pair.rank() + " < " + pair.rows() + ")";
            else if (2 * p == model.complexDim() && !pair.equals(pair.transpose()))
                bad = "middle-degree pairing is not symmetric";
            if (bad != null) {
                return Optional.of(new Obstruction(ObstructionKind.INTERSECTION_PAIRING_MISMATCH, target.id(), bad));
            }
        }

        Optional<Obstruction> hr = hodgeIndexSurface(model, target);
        if (hr.isPresent()) return hr;

        hr = hodgeRiemannFourfold(model, target);
        if (hr.isPresent()) return hr;

        if (knownSpanIsComplete && !zero && spanMap.solveInSpan(model, target).isEmpty()) {
            return Optional.of(new Obstruction(ObstructionKind.NOT_IN_CYCLE_CLASS_SPAN, target.id(),
                    "class is not in the Q-span of the declared-complete known subvariety classes"));
        }
        return Optional.empty();
    }

    /**
     * Fourfold Hodge–Riemann test for a rational (2,2)-class alpha.
     * 1. alpha_prim = alpha - omega ^ beta, with beta chosen so that alpha_prim ^ omega = 0 (Gram projection onto
     *    the Q-orthogonal complement of omega·H^2, which equals ker(L) on H^4).
     * 2. Q(alpha_prim, alpha_prim) = alphaᵀ P alpha - rhsᵀ beta, exact, using the model's 70x70 pairing.
     * 3. Real primitive (2,2)-classes satisfy Q > 0 when omega is ample, so Q <= 0 with alpha_prim != 0 refutes.
     * If alpha_prim = 0 the class lies in omega·H^2 and HR gives no constraint: no obstruction.
     */
    private Optional<Obstruction> hodgeRiemannFourfold(VarietyModel model, HodgeClass t) {
        Polarization pol = polarization;
        if (pol == null || model.complexDim() != 4 || t.codim() != 2) return Optional.empty();

        RationalMatrix pair = model.pairing().get(2);
        List<Rational> a = t.coords();
        int n = a.size();
        int m = pol.omegaCoords().size();
        if (pair == null || pair.rows() != n || pair.cols() != n || pol.wedgeColumns().get(0).size() != n)
            return Optional.empty();                // cannot test: skipping is sound

        // Dense copies: P[i][k] pairing, W[k][j] = (omega ^ e_j)_k.
        Rational[][] P = dense(pair, n, n);
        Rational[][] W = new Rational[n][m];
        for (int j = 0; j < m; j++)
            for (int k = 0; k < n; k++) W[k][j] = pol.wedgeColumns().get(j).get(k);
        List<Rational> w = pol.omegaCoords();

        // Polarization sanity: omega^4 = (W·w)ᵀ P (W·w) must be > 0 (necessary for ample).
        Rational[] s = new Rational[n];
        for (int k = 0; k < n; k++) {
            Rational acc = Rational.ZERO;
            for (int j = 0; j < m; j++)
                if (!W[k][j].isZero() && !w.get(j).isZero()) acc = acc.add(W[k][j].mul(w.get(j)));
            s[k] = acc;
        }
        Rational w4 = Rational.ZERO;
        for (int i = 0; i < n; i++)
            for (int k = 0; k < n; k++)
                if (!s[i].isZero() && !s[k].isZero()) w4 = w4.add(s[i].mul(P[i][k]).mul(s[k]));
        if (w4.signum() <= 0) return Optional.empty();           // omega not positive: HR not applicable

        // K = Wᵀ P (m x n), sparse-aware: W columns are sparse, so most terms are skipped.
        Rational[][] K = new Rational[m][n];
        for (int j = 0; j < m; j++) java.util.Arrays.fill(K[j], Rational.ZERO);
        for (int j = 0; j < m; j++)
            for (int k = 0; k < n; k++) {
                Rational wk = W[k][j];
                if (wk.isZero()) continue;
                for (int i = 0; i < n; i++)
                    if (!P[k][i].isZero()) K[j][i] = K[j][i].add(wk.mul(P[k][i]));
            }

        // G = K W (Gram of omega·H^2), rhs = K alpha.
        Rational[][] G = new Rational[m][m];
        Rational[] rhs = new Rational[m];
        for (int j = 0; j < m; j++) {
            for (int l = 0; l < m; l++) {
                Rational acc = Rational.ZERO;
                for (int i = 0; i < n; i++)
                    if (!W[i][l].isZero()) acc = acc.add(K[j][i].mul(W[i][l]));
                G[j][l] = acc;
            }
            Rational acc = Rational.ZERO;
            for (int i = 0; i < n; i++)
                if (!a.get(i).isZero()) acc = acc.add(K[j][i].mul(a.get(i)));
            rhs[j] = acc;
        }

        Rational[] beta = solve(G, rhs);
        if (beta == null) return Optional.empty();              // singular Gram: polarization not Lefschetz-valid

        // alpha_prim = alpha - W beta; zero primitive part means no HR constraint.
        boolean primZero = true;
        for (int i = 0; i < n && primZero; i++) {
            Rational v = a.get(i);
            for (int j = 0; j < m; j++)
                if (!W[i][j].isZero() && !beta[j].isZero()) v = v.sub(W[i][j].mul(beta[j]));
            if (!v.isZero()) primZero = false;
        }
        if (primZero) return Optional.empty();

        // Q(alpha_prim, alpha_prim) = alphaᵀ P alpha - rhsᵀ beta (exact).
        Rational q = form(pair, a, a);
        for (int j = 0; j < m; j++) q = q.sub(rhs[j].mul(beta[j]));

        if (q.signum() > 0) return Optional.empty();
        return Optional.of(new Obstruction(ObstructionKind.HODGE_RIEMANN_SIGNATURE, t.id(),
                "fourfold Hodge–Riemann violated: primitive part of class has Q(alpha_prim,alpha_prim)=" + q
                        + " <= 0 (real primitive (2,2)-classes require Q > 0)"));
    }

    /** Hodge index theorem on a surface: for any h with h^2 > 0, a^2 * h^2 <= (a.h)^2. */
    private Optional<Obstruction> hodgeIndexSurface(VarietyModel model, HodgeClass t) {
        if (model.complexDim() != 2 || t.codim() != 1) return Optional.empty();
        RationalMatrix pair = model.pairing().get(1);
        int b = t.coords().size();
        if (pair == null || pair.rows() != b || pair.cols() != b) return Optional.empty();
        Rational aa = form(pair, t.coords(), t.coords());
        for (AlgebraicSubvariety s : model.knownSubvarieties().getOrDefault(1, List.of())) {
            List<Rational> h = s.cycleClass().coords();
            if (h.size() != b) continue;
            Rational hh = form(pair, h, h);
            if (hh.signum() <= 0) continue;
            Rational ah = form(pair, t.coords(), h);
            Rational lhs = aa.mul(hh);
            Rational rhs = ah.mul(ah);
            if (lhs.compareTo(rhs) > 0) {
                return Optional.of(new Obstruction(ObstructionKind.HODGE_RIEMANN_SIGNATURE, t.id(),
                        "Hodge index violated with h=" + s.id() + ": (a.a)(h.h)=" + lhs + " > (a.h)^2=" + rhs));
            }
        }
        return Optional.empty();
    }

    private static Rational form(RationalMatrix p, List<Rational> x, List<Rational> y) {
        Rational s = Rational.ZERO;
        for (int i = 0; i < x.size(); i++) {
            if (x.get(i).isZero()) continue;
            for (int j = 0; j < y.size(); j++) s = s.add(x.get(i).mul(p.get(i, j)).mul(y.get(j)));
        }
        return s;
    }

    private static Rational[][] dense(RationalMatrix m, int rows, int cols) {
        Rational[][] d = new Rational[rows][cols];
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++) d[i][j] = m.get(i, j);
        return d;
    }

    /** Exact Gauss–Jordan with nonzero pivoting. Returns null if A is singular. */
    private static Rational[] solve(Rational[][] A, Rational[] b) {
        int n = b.length;
        Rational[][] M = new Rational[n][n + 1];
        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, M[i], 0, n);
            M[i][n] = b[i];
        }
        for (int c = 0; c < n; c++) {
            int piv = c;
            while (piv < n && M[piv][c].isZero()) piv++;
            if (piv == n) return null;
            Rational[] tmp = M[c];
            M[c] = M[piv];
            M[piv] = tmp;
            Rational inv = Rational.ONE.div(M[c][c]);
            for (int j = c; j <= n; j++) M[c][j] = M[c][j].mul(inv);
            for (int r = 0; r < n; r++) {
                if (r == c || M[r][c].isZero()) continue;
                Rational f = M[r][c];
                for (int j = c; j <= n; j++) M[r][j] = M[r][j].sub(f.mul(M[c][j]));
            }
        }
        Rational[] x = new Rational[n];
        for (int i = 0; i < n; i++) x[i] = M[i][n];
        return x;
    }
}