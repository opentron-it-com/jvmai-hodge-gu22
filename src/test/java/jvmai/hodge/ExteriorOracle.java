package jvmai.hodge;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.stream.IntStream;

/** Independent oracle: shares no code with WeilFourfoldFixtures. */
final class ExteriorOracle {
    static final int N = 8;
    static final int[] M2 = masks(2), M4 = masks(4);          // lex order; bit i == e_{i+1}

    private ExteriorOracle() {}

    static int[] masks(int k) {                               // lex order == descending bit-reversed mask
        return IntStream.range(0, 1 << N).filter(m -> Integer.bitCount(m) == k).boxed()
                .sorted(Comparator.comparingInt((Integer m) -> Integer.reverse(m) >>> 24).reversed())
                .mapToInt(Integer::intValue).toArray();
    }

    static int idx(int[] basis, int mask) {
        for (int i = 0; i < basis.length; i++) if (basis[i] == mask) return i;
        throw new AssertionError("not a basis mask: " + Integer.toBinaryString(mask));
    }

    /** Integer -> Rational using only ZERO/ONE/add/sub (no unverified factory). */
    static Rational q(long n) {
        Rational r = Rational.ZERO, b = Rational.ONE;
        for (long m = Math.abs(n); m != 0; m >>>= 1, b = b.add(b)) if ((m & 1) != 0) r = r.add(b);
        return n < 0 ? Rational.ZERO.sub(r) : r;
    }

    static int sign(int a, int b) {
        int inv = 0;
        for (int i = 0; i < N; i++) if ((a >> i & 1) != 0) inv += Integer.bitCount(b & ((1 << i) - 1));
        return (inv & 1) == 0 ? 1 : -1;
    }

    static Rational[][] zeros(int r, int c) {
        Rational[][] z = new Rational[r][c];
        for (Rational[] row : z) Arrays.fill(row, Rational.ZERO);
        return z;
    }

    static Rational[][] identity(int n) {
        Rational[][] z = zeros(n, n);
        for (int i = 0; i < n; i++) z[i][i] = Rational.ONE;
        return z;
    }

    static List<Rational> unit(int n, int i) { return List.of(identity(n)[i]); }

    static List<Rational> wedge(List<Rational> x, int[] bx, List<Rational> y, int[] by, int[] out) {
        Rational[] r = zeros(1, out.length)[0];
        for (int i = 0; i < bx.length; i++) {
            if (x.get(i).isZero()) continue;
            for (int j = 0; j < by.length; j++) {
                if (y.get(j).isZero() || (bx[i] & by[j]) != 0) continue;
                Rational c = x.get(i).mul(y.get(j));
                int t = idx(out, bx[i] | by[j]);
                r[t] = sign(bx[i], by[j]) > 0 ? r[t].add(c) : r[t].sub(c);
            }
        }
        return List.of(r);
    }

    static Rational[][] dense(RationalMatrix m) {
        Rational[][] a = new Rational[m.rows()][m.cols()];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) a[i][j] = m.get(i, j);
        return a;
    }

    static Rational[][] transpose(Rational[][] a) {
        Rational[][] t = new Rational[a[0].length][a.length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[0].length; j++) t[j][i] = a[i][j];
        return t;
    }

    static Rational[][] scale(Rational[][] a, Rational s) {
        Rational[][] r = new Rational[a.length][a[0].length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[0].length; j++) r[i][j] = a[i][j].mul(s);
        return r;
    }

    static Rational[][] plus(Rational[][] a, Rational[][] b) {
        Rational[][] r = new Rational[a.length][a[0].length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[0].length; j++) r[i][j] = a[i][j].add(b[i][j]);
        return r;
    }

    static Rational[][] mul(Rational[][] a, Rational[][] b) {
        Rational[][] c = zeros(a.length, b[0].length);
        for (int i = 0; i < a.length; i++)
            for (int k = 0; k < b.length; k++) {
                if (a[i][k].isZero()) continue;
                for (int j = 0; j < b[0].length; j++)
                    if (!b[k][j].isZero()) c[i][j] = c[i][j].add(a[i][k].mul(b[k][j]));
            }
        return c;
    }

    static List<Rational> apply(Rational[][] a, List<Rational> v) {
        Rational[] r = zeros(1, a.length)[0];
        for (int i = 0; i < a.length; i++)
            for (int j = 0; j < v.size(); j++)
                if (!a[i][j].isZero() && !v.get(j).isZero()) r[i] = r[i].add(a[i][j].mul(v.get(j)));
        return List.of(r);
    }

    static Rational form(Rational[][] p, List<Rational> x, List<Rational> y) {
        List<Rational> py = apply(p, y);
        Rational s = Rational.ZERO;
        for (int i = 0; i < x.size(); i++) if (!x.get(i).isZero()) s = s.add(x.get(i).mul(py.get(i)));
        return s;
    }

    static boolean isZero(List<Rational> v) { return v.stream().allMatch(Rational::isZero); }

    static Rational[][] rows(List<List<Rational>> vs) {
        return vs.stream().map(v -> v.toArray(new Rational[0])).toArray(Rational[][]::new);
    }

    static int rank(Rational[][] a) {
        List<Rational> cells = new ArrayList<>();
        for (Rational[] row : a) cells.addAll(Arrays.asList(row));
        return new RationalMatrix(a.length, a[0].length, cells).rank();
    }

    /** Derivation extension of m (m e_j = sum_r m[r][j] e_r) to the exterior power with the given basis. */
    static Rational[][] derivation(Rational[][] m, int[] basis) {
        Rational[][] d = zeros(basis.length, basis.length);
        for (int col = 0; col < basis.length; col++)
            for (int j = 0; j < N; j++) {
                if ((basis[col] >> j & 1) == 0) continue;
                int rest = basis[col] & ~(1 << j);
                for (int r = 0; r < N; r++) {
                    if ((rest >> r & 1) != 0 || m[r][j].isZero()) continue;
                    int flips = Integer.bitCount(rest & ((1 << j) - 1)) + Integer.bitCount(rest & ((1 << r) - 1));
                    int row = idx(basis, rest | 1 << r);
                    d[row][col] = (flips & 1) == 0 ? d[row][col].add(m[r][j]) : d[row][col].sub(m[r][j]);
                }
            }
        return d;
    }
}