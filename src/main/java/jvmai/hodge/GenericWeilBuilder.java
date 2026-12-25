package jvmai.hodge;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;

/**
 * THE single source of truth for the generic non-split Weil fourfold (GU(2,2)).
 *
 * Pure and stateless: compute(d, delta) uses only method-local state. The only shared data are the lex
 * tables written once in the static initialiser (safely published by class initialisation). It holds no
 * cache; WeilFourfoldFixtures owns the single bounded cache for this model.
 */
final class GenericWeilBuilder {

    /** One exact computation result. Package-private; arrays are copied into immutable lists by callers. */
    record Data(Rational[] d1, Rational[] d1Squared, Rational[] wRe, Rational[] wIm,
                GenericWeilCertificate certificate, DefaultObstructionChecker.Polarization polarization) {}

    /** Element x + s*y of Q(s), s^2 = -d. Immutable; method-local use only. */
    private record Ext(Rational re, Rational im) {
        /** (x1 + s y1)(x2 + s y2) with s^2 = sSq. */
        Ext mul(Ext o, Rational sSq) {
            return new Ext(re.mul(o.re).add(im.mul(o.im).mul(sSq)),
                           re.mul(o.im).add(im.mul(o.re)));
        }
    }

    private static final int N = 8;
    private static final Rational ZERO = Rational.ZERO;
    private static final int[][] MASKS = new int[N + 1][];   // MASKS[k]: lex-ordered k-subsets (bit i = e_{i+1})
    private static final int[] IDX = new int[1 << N];         // mask -> index within its degree

    static {
        for (int k = 0; k <= N; k++) {
            final int kk = k;
            MASKS[k] = IntStream.range(0, 1 << N).filter(m -> Integer.bitCount(m) == kk).boxed()
                    .sorted((a, b) -> {
                        if (a.intValue() == b.intValue()) return 0;
                        int x = a ^ b, low = x & -x;          // lowest differing index decides lex order
                        return (a & low) != 0 ? -1 : 1;
                    }).mapToInt(Integer::intValue).toArray();
            for (int i = 0; i < MASKS[k].length; i++) IDX[MASKS[k][i]] = i;
        }
    }

    private GenericWeilBuilder() {}

    // ------------------------------------------------------------------ main computation

    /**
     * @throws IllegalArgumentException if d <= 0, delta <= 0, or delta is a norm from Q(sqrt(-d))
     * @throws IllegalStateException    if any MUST-value of the certificate fails (fail-fast)
     */
    static Data compute(int d, int delta) {
        if (d <= 0) throw new IllegalArgumentException("d must be positive");
        if (delta <= 0) throw new IllegalArgumentException("delta must be positive");
        if (WeilFourfoldFixtures.isNorm(delta, d))
            throw new IllegalArgumentException(delta + " is a norm from Q(sqrt(-" + d + "))");

        // Canonical data: J0 and E0 = diag-plane forms with H = diag(1,1,-1,-delta).
        long[][] J0 = new long[N][N], E0 = new long[N][N];
        long[] h = {1, 1, -1, -(long) delta};
        for (int k = 0; k < 4; k++) {
            J0[2 * k + 1][2 * k] = 1;
            J0[2 * k][2 * k + 1] = -d;
            E0[2 * k][2 * k + 1] = -h[k];
            E0[2 * k + 1][2 * k] = h[k];
        }

        // Unimodular plane mixing S (upper unitriangular, det 1).
        long[][] S = ident();
        int[][] links = {{0, 2}, {1, 4}, {2, 6}, {3, 5}, {4, 7}, {0, 5}};
        for (int[] l : links) S[l[0]][l[1]] = 1;
        long[][] negN = new long[N][N];
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (i != j) negN[i][j] = -S[i][j];
        long[][] Sinv = ident(), term = ident();
        for (int m = 1; m < N; m++) { term = lmul(term, negN); Sinv = ladd(Sinv, term); }
        if (!Arrays.deepEquals(lmul(S, Sinv), ident())) throw ise("S * S^-1 != I");

        long[][] J1 = lmul(Sinv, lmul(J0, S));
        long[][] E1 = lmul(ltr(S), lmul(E0, S));

        // Mixed-basis structural checks.
        boolean mixed = false;
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (i / 2 != j / 2 && J1[i][j] != 0) mixed = true;
        if (!mixed) throw ise("J is plane-diagonal");
        long[][] J1sq = lmul(J1, J1);
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++)
            if (J1sq[i][j] != (i == j ? -(long) d : 0)) throw ise("J^2 != -d I");
        long[][] lhs = lmul(ltr(J1), lmul(E1, J1));
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            if (lhs[i][j] != (long) d * E1[i][j]) throw ise("J^T E J != d E");
            if (E1[i][j] != -E1[j][i]) throw ise("E not skew");
        }
        Echelon eRank = new Echelon();
        for (long[] row : E1) eRank.add(toRat(row));
        if (eRank.rank() != N) throw ise("E degenerate");

        // Hermitian determinant and signature in the K-basis u_k = Sinv e_{2k}.
        long[][] u = new long[4][N], Ju = new long[4][N];
        for (int k = 0; k < 4; k++) {
            for (int i = 0; i < N; i++) u[k][i] = Sinv[i][2 * k];
            Ju[k] = lmulv(J1, u[k]);
        }
        long det = 1;
        int pos = 0, neg = 0;
        for (int k = 0; k < 4; k++)
            for (int l = 0; l < 4; l++) {
                if (bil(E1, u[k], u[l]) != 0) throw ise("H not diagonal (E part)");
                if (k != l && bil(E1, u[k], Ju[l]) != 0) throw ise("H not diagonal (J part)");
            }
        for (int k = 0; k < 4; k++) {
            long hk = -bil(E1, u[k], Ju[k]);
            det = Math.multiplyExact(det, hk);
            if (hk > 0) pos++; else if (hk < 0) neg++;
        }
        boolean sig22 = pos == 2 && neg == 2;
        if (det != delta) throw ise("det H = " + det + " != delta");
        if (!sig22) throw ise("signature != (2,2)");

        Rational[][] J0r = toRat(J0), E0r = toRat(E0), Sr = toRat(S), J1r = toRat(J1);

        // su(H)_Q = { A : AJ = JA, A^T E + E A = 0, tr(AJ) = 0 }
        List<Rational[]> eq = new ArrayList<>();
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                Rational[] r1 = zeros(64), r2 = zeros(64);
                for (int k = 0; k < N; k++) {
                    r1[i * 8 + k] = r1[i * 8 + k].add(J0r[k][j]);
                    r1[k * 8 + j] = r1[k * 8 + j].sub(J0r[i][k]);
                    r2[k * 8 + i] = r2[k * 8 + i].add(E0r[k][j]);
                    r2[k * 8 + j] = r2[k * 8 + j].add(E0r[i][k]);
                }
                eq.add(r1);
                eq.add(r2);
            }
        Rational[] tr = zeros(64);
        for (int i = 0; i < N; i++) for (int k = 0; k < N; k++) tr[i * 8 + k] = J0r[k][i];
        eq.add(tr);
        List<Rational[]> gens = nullspace(eq, 64);
        if (gens.size() != 15) throw ise("dim su(H) = " + gens.size() + " != 15");

        Rational[] d1c = form2(E0r);
        Rational[] d1cSq = wedge(d1c, 2, d1c, 2);
        // Plane eigenvectors of the SAME matrix derivation() uses (see weilCanonical).
        Rational[][] w0 = weilCanonical(derivation(J0r, 1), d);
        Rational[] wRe0 = w0[0], wIm0 = w0[1];

        List<Rational[]> rows2 = new ArrayList<>();
        Echelon e4 = new Echelon(), comm = new Echelon();
        List<Rational[][]> der4 = new ArrayList<>();
        for (Rational[] gv : gens) {
            Rational[][] A = new Rational[N][N];
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) A[i][j] = gv[i * 8 + j];
            rows2.addAll(Arrays.asList(derivation(A, 2)));
            Rational[][] D4 = derivation(A, 4);
            der4.add(D4);
            for (Rational[] row : D4) e4.add(row);
            for (int i = 0; i < N; i++)                      // commutant: B A = A B
                for (int j = 0; j < N; j++) {
                    Rational[] r = zeros(64);
                    for (int k = 0; k < N; k++) {
                        r[i * 8 + k] = r[i * 8 + k].add(A[k][j]);
                        r[k * 8 + j] = r[k * 8 + j].sub(A[i][k]);
                    }
                    comm.add(r);
                }
        }
        List<Rational[]> nsKer = nullspace(rows2, 28);
        int nsRank = nsKer.size();
        int hodge4 = 70 - e4.rank();
        int endo = 64 - comm.rank();

        // rank(J* - d I) on Lambda^2 (columns fed as rows; rank(M) = rank(M^T)).
        Echelon jstar = new Echelon();
        for (int c = 0; c < 28; c++) {
            Rational[] col = pull(unit(28, c), 2, J0r);
            col[c] = col[c].sub(Rational.of(d, 1));
            jstar.add(col);
        }
        int kInv = 28 - jstar.rank();

        // ker(D_J^2 + 16 d I) on Lambda^4.
        Rational[][] DJ = derivation(J0r, 4);
        Rational sixteenD = Rational.of(16L * d, 1);
        Rational[][] Q = mul(DJ, DJ);
        Echelon weilE = new Echelon();
        for (int i = 0; i < 70; i++) { Q[i][i] = Q[i][i].add(sixteenD); weilE.add(Q[i]); }
        int weilRank = 70 - weilE.rank();

        if (nsRank != 1) throw ise("dim NS invariants = " + nsRank);
        Echelon prop = new Echelon();
        prop.add(nsKer.get(0));
        prop.add(d1c);
        if (prop.rank() != 1) throw ise("NS invariant is not proportional to D1");
        Echelon sym2 = new Echelon();
        sym2.add(wedge(nsKer.get(0), 2, nsKer.get(0), 2));
        int sym2Rank = sym2.rank();

        // Hodge classes are su(H)-invariant (canonical coordinates).
        for (Rational[][] D4 : der4)
            for (Rational[] v : List.of(d1cSq, wRe0, wIm0))
                for (Rational x : apply(D4, v)) if (!x.isZero()) throw ise("class not su(H)-invariant");

        // Canonical Weil classes must lie in ker(D_J^2 + 16d); eigen construction guarantees this.
        for (Rational[] w : List.of(wRe0, wIm0)) {
            Rational[] t2 = apply(DJ, apply(DJ, w));
            for (int i = 0; i < 70; i++)
                if (!t2[i].add(sixteenD.mul(w[i])).isZero()) throw ise("canonical Weil class not in ker(D_J^2+16d)");
        }

        // Mixed-basis classes.
        Rational[] d1 = form2(toRat(E1));
        Rational[] d1p = pull(d1c, 2, Sr);
        for (int i = 0; i < 28; i++) if (!d1[i].sub(d1p[i]).isZero()) throw ise("D1 != pullback of D1_canonical");
        Rational[] d1sq = wedge(d1, 2, d1, 2);
        Rational[] wRe = pull(wRe0, 4, Sr), wIm = pull(wIm0, 4, Sr);

        Rational[][] DJ1 = derivation(J1r, 4);
        for (Rational[] w : List.of(wRe, wIm)) {
            Rational[] t = apply(DJ1, apply(DJ1, w));
            for (int i = 0; i < 70; i++)
                if (!t[i].add(sixteenD.mul(w[i])).isZero()) throw ise("W not in ker(D_J^2 + 16d)");
            if (isZero(w)) throw ise("a Weil class is zero");
            for (Rational x : wedge(d1, 2, w, 4)) if (!x.isZero()) throw ise("W not primitive");
            if (pair(w, w).signum() <= 0) throw ise("Q(W,W) <= 0");
        }
        if (pair(d1sq, d1sq).signum() <= 0) throw ise("D1^4 <= 0");

        Echelon indep = new Echelon();
        boolean independent = indep.add(d1sq) && indep.add(wRe) && indep.add(wIm);

        boolean nonNorm = !WeilFourfoldFixtures.isNorm(delta, d);
        GenericWeilCertificate cert = new GenericWeilCertificate(d, delta,
                toMatrix(J1r), toMatrix(toRat(E1)),
                Rational.of(det, 1), sig22, nonNorm, kInv, endo, nsRank, hodge4, sym2Rank, weilRank, independent);
        if (!nonNorm || kInv != 16 || endo != 2 || nsRank != 1 || hodge4 != 3 || sym2Rank != 1
                || weilRank != 2 || !independent)
            throw ise("certificate failed: " + cert);

        // Polarization: omega = D1 in H^2 (28 coords); wedge column j = D1 ^ e_j (70 coords each).
        List<List<Rational>> cols = new ArrayList<>(28);
        for (int j = 0; j < 28; j++) cols.add(Arrays.asList(wedge(d1, 2, unit(28, j), 2)));
        DefaultObstructionChecker.Polarization pol =
                new DefaultObstructionChecker.Polarization(Arrays.asList(d1), cols);
        return new Data(d1, d1sq, wRe, wIm, cert, pol);
    }

    // ------------------------------------------------------------------ Weil classes

    /**
     * Re/Im of the wedge of one plane eigenvector per plane, for the eigenvalue s (s^2 = -d).
     *
     * M1 is the 8x8 coefficient matrix that derivation(J0,1) produces. Per plane k, B is its 2x2 block.
     * B^2 = -dI implies (B - sI)(B + sI) = 0, so every column of (B + sI) is an eigenvector for s.
     * Column 0 is (B00 + s, B10), which is never zero because of the s term. Reading the eigenvector
     * from the matrix itself makes this correct for every d and every J-convention, with no hard-coded
     * (d a + s t b) or (a + s b) formula. For d = 1 the result equals the earlier classes up to a scalar.
     * The 70 coefficients of the wedge are fixed by ascending plane order, so no sign is needed.
     */
    private static Rational[][] weilCanonical(Rational[][] M1, int d) {
        Rational sSq = Rational.of(-d, 1);
        Ext[][] u = new Ext[4][2];
        for (int k = 0; k < 4; k++) {
            Rational b00 = M1[2 * k][2 * k];
            Rational b10 = M1[2 * k + 1][2 * k];
            u[k][0] = new Ext(b00, Rational.ONE);     // b00 + s
            u[k][1] = new Ext(b10, ZERO);             // b10
        }
        Rational[] re = zeros(70), im = zeros(70);
        for (int T = 0; T < 16; T++) {
            int mask = 0;
            Ext c = new Ext(Rational.ONE, ZERO);
            for (int k = 0; k < 4; k++) {
                int bit = T >> k & 1;
                mask |= 1 << (2 * k + bit);            // ascending k => wedge sign +1
                c = c.mul(u[k][bit], sSq);
            }
            int t = IDX[mask];
            re[t] = c.re();
            im[t] = c.im();
        }
        return new Rational[][] {re, im};
    }

    private static GenericWeilCertificate placeholder() { return null; }

    // ------------------------------------------------------------------ exterior algebra

    private static int wedgeSign(int mi, int mj) {
        int inv = 0;
        for (int i = 0; i < N; i++) if ((mi >> i & 1) != 0) inv += Integer.bitCount(mj & ((1 << i) - 1));
        return (inv & 1) == 0 ? 1 : -1;
    }

    private static Rational[] wedge(Rational[] a, int ka, Rational[] b, int kb) {
        int[] ma = MASKS[ka], mb = MASKS[kb];
        Rational[] r = zeros(MASKS[ka + kb].length);
        for (int i = 0; i < ma.length; i++) {
            if (a[i].isZero()) continue;
            for (int j = 0; j < mb.length; j++) {
                if (b[j].isZero() || (ma[i] & mb[j]) != 0) continue;
                int t = IDX[ma[i] | mb[j]];
                Rational c = a[i].mul(b[j]);
                r[t] = wedgeSign(ma[i], mb[j]) > 0 ? r[t].add(c) : r[t].sub(c);
            }
        }
        return r;
    }

    /** Pull-back by B: e_a -> sum_b B[a][b] e_b, extended multiplicatively (same convention as derivation). */
    private static Rational[] pull(Rational[] f, int k, Rational[][] B) {
        Rational[] r = zeros(MASKS[k].length);
        for (int i = 0; i < f.length; i++) {
            if (f[i].isZero()) continue;
            Rational[] cur = null;
            int deg = 0;
            for (int a = 0; a < N; a++) {
                if ((MASKS[k][i] >> a & 1) == 0) continue;
                if (cur == null) { cur = B[a]; deg = 1; } else { cur = wedge(cur, deg, B[a], 1); deg++; }
            }
            for (int t = 0; t < r.length; t++) if (!cur[t].isZero()) r[t] = r[t].add(f[i].mul(cur[t]));
        }
        return r;
    }

    /**
     * Matrix of the derivation extending e_a -> sum_b A[a][b] e_b on Lambda^k (coefficient rows = target).
     * This is the pull-back convention; for k = 1 the coefficient matrix is A^T.
     */
    private static Rational[][] derivation(Rational[][] A, int k) {
        int n = MASKS[k].length;
        Rational[][] M = new Rational[n][n];
        for (Rational[] row : M) Arrays.fill(row, ZERO);
        for (int c = 0; c < n; c++) {
            int m = MASKS[k][c];
            for (int a = 0; a < N; a++) {
                if ((m >> a & 1) == 0) continue;
                int rest = m & ~(1 << a);
                for (int b = 0; b < N; b++) {
                    if (A[a][b].isZero() || (rest >> b & 1) != 0) continue;
                    int lo = Math.min(a, b), hi = Math.max(a, b);
                    int between = Integer.bitCount(rest & (((1 << hi) - 1) & ~((1 << (lo + 1)) - 1)));
                    int r = IDX[rest | (1 << b)];
                    M[r][c] = (between & 1) == 0 ? M[r][c].add(A[a][b]) : M[r][c].sub(A[a][b]);
                }
            }
        }
        return M;
    }

    private static Rational[] form2(Rational[][] E) {
        Rational[] f = zeros(28);
        for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) f[IDX[(1 << a) | (1 << b)]] = E[a][b];
        return f;
    }

    /** Intersection form on H^4 (same sign convention as WeilFourfoldFixtures.pairing()). */
    private static Rational pair(Rational[] x, Rational[] y) {
        Rational s = ZERO;
        for (int i = 0; i < 70; i++) {
            if (x[i].isZero()) continue;
            for (int j = 0; j < 70; j++) {
                if (y[j].isZero() || (MASKS[4][i] & MASKS[4][j]) != 0) continue;
                Rational c = x[i].mul(y[j]);
                s = wedgeSign(MASKS[4][i], MASKS[4][j]) > 0 ? s.add(c) : s.sub(c);
            }
        }
        return s;
    }

    // ------------------------------------------------------------------ exact linear algebra (method-local)

    /** Incremental echelon basis. Created per call; never shared between threads. */
    private static final class Echelon {
        private final List<Rational[]> rows = new ArrayList<>();
        private final List<Integer> piv = new ArrayList<>();

        int rank() { return rows.size(); }

        boolean add(Rational[] v) {
            Rational[] r = v.clone();
            for (int i = 0; i < rows.size(); i++) {
                int p = piv.get(i);
                if (r[p].isZero()) continue;
                Rational f = r[p];
                Rational[] row = rows.get(i);
                for (int j = p; j < r.length; j++) if (!row[j].isZero()) r[j] = r[j].sub(f.mul(row[j]));
            }
            int q = 0;
            while (q < r.length && r[q].isZero()) q++;
            if (q == r.length) return false;
            Rational inv = Rational.ONE.div(r[q]);
            for (int j = q; j < r.length; j++) if (!r[j].isZero()) r[j] = r[j].mul(inv);
            rows.add(r);
            piv.add(q);
            return true;
        }
    }

    /** Exact RREF kernel of the matrix whose rows are given (n columns). */
    private static List<Rational[]> nullspace(List<Rational[]> in, int n) {
        Rational[][] m = new Rational[in.size()][];
        for (int i = 0; i < m.length; i++) m[i] = in.get(i).clone();
        int r = 0;
        List<Integer> piv = new ArrayList<>();
        for (int col = 0; col < n && r < m.length; col++) {
            int p = r;
            while (p < m.length && m[p][col].isZero()) p++;
            if (p == m.length) continue;
            Rational[] t = m[r]; m[r] = m[p]; m[p] = t;
            Rational inv = Rational.ONE.div(m[r][col]);
            for (int j = col; j < n; j++) m[r][j] = m[r][j].mul(inv);
            for (int i = 0; i < m.length; i++) {
                if (i == r || m[i][col].isZero()) continue;
                Rational f = m[i][col];
                for (int j = col; j < n; j++) if (!m[r][j].isZero()) m[i][j] = m[i][j].sub(f.mul(m[r][j]));
            }
            piv.add(col);
            r++;
        }
        boolean[] isPiv = new boolean[n];
        for (int c : piv) isPiv[c] = true;
        List<Rational[]> ker = new ArrayList<>();
        for (int f = 0; f < n; f++) {
            if (isPiv[f]) continue;
            Rational[] v = zeros(n);
            v[f] = Rational.ONE;
            for (int i = 0; i < r; i++) v[piv.get(i)] = ZERO.sub(m[i][f]);
            ker.add(v);
        }
        return ker;
    }

    private static Rational[][] mul(Rational[][] X, Rational[][] Y) {
        int n = X.length, m = Y[0].length;
        Rational[][] R = new Rational[n][m];
        for (Rational[] row : R) Arrays.fill(row, ZERO);
        for (int i = 0; i < n; i++)
            for (int k = 0; k < Y.length; k++) {
                if (X[i][k].isZero()) continue;
                for (int j = 0; j < m; j++) if (!Y[k][j].isZero()) R[i][j] = R[i][j].add(X[i][k].mul(Y[k][j]));
            }
        return R;
    }

    private static Rational[] apply(Rational[][] M, Rational[] v) {
        Rational[] r = zeros(M.length);
        for (int i = 0; i < M.length; i++)
            for (int j = 0; j < v.length; j++)
                if (!M[i][j].isZero() && !v[j].isZero()) r[i] = r[i].add(M[i][j].mul(v[j]));
        return r;
    }

    // ------------------------------------------------------------------ small helpers

    private static RationalMatrix toMatrix(Rational[][] g) { List<Rational> c = new ArrayList<>(g.length * g[0].length); for (Rational[] r : g) c.addAll(Arrays.asList(r)); return new RationalMatrix(g.length, g[0].length, c); } private static Rational[] zeros(int n) { Rational[] v = new Rational[n]; Arrays.fill(v, ZERO); return v; }
    private static Rational[] unit(int n, int i) { Rational[] v = zeros(n); v[i] = Rational.ONE; return v; }
    private static boolean isZero(Rational[] v) { for (Rational x : v) if (!x.isZero()) return false; return true; }
    private static IllegalStateException ise(String m) { return new IllegalStateException("generic Weil fixture: " + m); }

    private static Rational[] toRat(long[] a) {
        Rational[] r = new Rational[a.length];
        for (int i = 0; i < a.length; i++) r[i] = Rational.of(a[i], 1);
        return r;
    }
    private static Rational[][] toRat(long[][] a) {
        Rational[][] r = new Rational[a.length][];
        for (int i = 0; i < a.length; i++) r[i] = toRat(a[i]);
        return r;
    }
    private static long[][] ident() { long[][] I = new long[N][N]; for (int i = 0; i < N; i++) I[i][i] = 1; return I; }
    private static long[][] lmul(long[][] a, long[][] b) {
        long[][] r = new long[N][N];
        for (int i = 0; i < N; i++) for (int k = 0; k < N; k++) {
            if (a[i][k] == 0) continue;
            for (int j = 0; j < N; j++) r[i][j] = Math.addExact(r[i][j], Math.multiplyExact(a[i][k], b[k][j]));
        }
        return r;
    }
    private static long[][] ladd(long[][] a, long[][] b) {
        long[][] r = new long[N][N];
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) r[i][j] = a[i][j] + b[i][j];
        return r;
    }
    private static long[][] ltr(long[][] a) {
        long[][] r = new long[N][N];
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) r[j][i] = a[i][j];
        return r;
    }
    private static long[] lmulv(long[][] a, long[] v) {
        long[] r = new long[N];
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) r[i] += a[i][j] * v[j];
        return r;
    }
    private static long bil(long[][] E, long[] x, long[] y) {
        long s = 0;
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) s += x[i] * E[i][j] * y[j];
        return s;
    }
}
