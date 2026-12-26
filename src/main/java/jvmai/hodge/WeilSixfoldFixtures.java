package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;

/**
 * Stateless, thread-safe exact-rational fixtures for generic non-split GU(3,3)
 * Weil-type abelian sixfolds X (dim = 6) over K = Q(sqrt(-d)) with Hermitian
 * signature (3,3) and non-norm determinant delta.
 */
public final class WeilSixfoldFixtures {

    public record SixfoldData(
            int d,
            int delta,
            Rational[][] J,
            Rational[][] E,
            List<Rational[][]> su33Generators,
            List<Rational> d1Sq,
            List<Rational> d1Cube,
            List<Rational> weilRe,
            List<Rational> weilIm) {}

    private WeilSixfoldFixtures() {}

    public static SixfoldData buildGenericNonSplit(int d, int delta) {
        if (d <= 0 || delta <= 0) {
            throw new IllegalArgumentException("d and delta must be positive");
        }
        long[] h = new long[]{1L, -1L, 1L, -1L, 1L, -delta};

        Rational[][] J0 = zeroMat(12);
        Rational[][] E0 = zeroMat(12);
        for (int k = 0; k < 6; k++) {
            int x = 2 * k;
            int y = 2 * k + 1;
            J0[y][x] = Rational.ONE;
            J0[x][y] = Rational.of(-d, 1L);
            E0[x][y] = Rational.of(h[k], 1L);
            E0[y][x] = Rational.of(-h[k], 1L);
        }

        long[][] S = new long[12][12];
        for (int i = 0; i < 12; i++) S[i][i] = 1L;
        for (int i = 0; i < 11; i++) S[i][i + 1] = 1L;
        long[][] Sinv = invertUnitriangular(S);

        Rational[][] J = conj(S, J0, Sinv);
        Rational[][] E = cong(Sinv, E0);

        List<Rational[][]> gens = new ArrayList<>(35);

        for (int k = 0; k < 5; k++) {
            Rational[][] M0 = zeroMat(12);
            setKEntry(M0, k, k, Rational.ZERO, Rational.ONE, d);
            setKEntry(M0, 5, 5, Rational.ZERO, Rational.of(-1L, 1L), d);
            gens.add(conj(S, M0, Sinv));
        }

        for (int a = 0; a < 6; a++) {
            for (int b = a + 1; b < 6; b++) {
                Rational ratio = Rational.of(-h[a], h[b]);
                Rational negRatio = ratio.mul(Rational.of(-1L, 1L));

                Rational[][] Mre = zeroMat(12);
                setKEntry(Mre, a, b, Rational.ONE, Rational.ZERO, d);
                setKEntry(Mre, b, a, ratio, Rational.ZERO, d);
                gens.add(conj(S, Mre, Sinv));

                Rational[][] Mim = zeroMat(12);
                setKEntry(Mim, a, b, Rational.ZERO, Rational.ONE, d);
                setKEntry(Mim, b, a, Rational.ZERO, negRatio, d);
                gens.add(conj(S, Mim, Sinv));
            }
        }

        List<Rational> d1 = new ArrayList<>(66);
        for (int i = 0; i < 12; i++) {
            for (int j = i + 1; j < 12; j++) {
                d1.add(E[i][j]);
            }
        }

        List<Rational> d1Sq = wedge2x2(d1, d1);
        List<Rational> d1Cube = wedge4x2(d1Sq, d1);

        List<Rational> wRe0 = new ArrayList<>(924);
        List<Rational> wIm0 = new ArrayList<>(924);
        for (int mask = 0; mask < 4096; mask++) {
            if (Integer.bitCount(mask) != 6) continue;
            boolean validPairChoice = true;
            int yCount = 0;
            for (int k = 0; k < 6; k++) {
                int bit0 = (mask >> (2 * k)) & 1;
                int bit1 = (mask >> (2 * k + 1)) & 1;
                if (bit0 + bit1 != 1) {
                    validPairChoice = false;
                    break;
                }
                if (bit1 == 1) yCount++;
            }
            if (!validPairChoice) {
                wRe0.add(Rational.ZERO);
                wIm0.add(Rational.ZERO);
            } else {
                int half = yCount / 2;
                long powD = 1L;
                for (int p = 0; p < half; p++) powD *= (-d);
                if ((yCount & 1) == 0) {
                    wRe0.add(Rational.of(powD, 1L));
                    wIm0.add(Rational.ZERO);
                } else {
                    wRe0.add(Rational.ZERO);
                    wIm0.add(Rational.of(powD, 1L));
                }
            }
        }

        Rational[][] stInv = transposeRat(S);
        List<Rational> wRe = applyLambda6(stInv, wRe0);
        List<Rational> wIm = applyLambda6(stInv, wIm0);

        return new SixfoldData(d, delta, J, E, List.copyOf(gens),
                List.copyOf(d1Sq), List.copyOf(d1Cube), List.copyOf(wRe), List.copyOf(wIm));
    }

    private static void setKEntry(Rational[][] M, int rowK, int colK, Rational re, Rational im, int d) {
        int r0 = 2 * rowK, r1 = 2 * rowK + 1;
        int c0 = 2 * colK, c1 = 2 * colK + 1;
        M[r0][c0] = re;
        M[r1][c0] = im;
        M[r0][c1] = im.mul(Rational.of(-d, 1L));
        M[r1][c1] = re;
    }

    private static Rational[][] zeroMat(int n) {
        Rational[][] M = new Rational[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) M[i][j] = Rational.ZERO;
        }
        return M;
    }

    private static long[][] invertUnitriangular(long[][] U) {
        int n = U.length;
        long[][] aug = new long[n][2 * n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(U[i], 0, aug[i], 0, n);
            aug[i][n + i] = 1L;
        }
        for (int col = n - 1; col >= 0; col--) {
            for (int r = 0; r < col; r++) {
                long f = aug[r][col];
                if (f != 0L) {
                    for (int j = 0; j < 2 * n; j++) aug[r][j] -= f * aug[col][j];
                }
            }
        }
        long[][] inv = new long[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(aug[i], n, inv[i], 0, n);
        return inv;
    }

    private static Rational[][] conj(long[][] S, Rational[][] M, long[][] Sinv) {
        int n = M.length;
        Rational[][] tmp = zeroMat(n);
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                if (S[i][k] == 0L) continue;
                Rational sik = Rational.of(S[i][k], 1L);
                for (int j = 0; j < n; j++) {
                    if (!M[k][j].isZero()) tmp[i][j] = tmp[i][j].add(sik.mul(M[k][j]));
                }
            }
        }
        Rational[][] res = zeroMat(n);
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                if (tmp[i][k].isZero()) continue;
                for (int j = 0; j < n; j++) {
                    if (Sinv[k][j] != 0L) {
                        res[i][j] = res[i][j].add(tmp[i][k].mul(Rational.of(Sinv[k][j], 1L)));
                    }
                }
            }
        }
        return res;
    }

    private static Rational[][] cong(long[][] Sinv, Rational[][] E0) {
        int n = E0.length;
        long[][] SinvT = new long[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) SinvT[i][j] = Sinv[j][i];
        }
        return conj(SinvT, E0, Sinv);
    }

    private static Rational[][] transposeRat(long[][] M) {
        int n = M.length;
        Rational[][] T = zeroMat(n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) T[i][j] = Rational.of(M[j][i], 1L);
        }
        return T;
    }

    static List<Rational> wedge2x2(List<Rational> a, List<Rational> b) {
        int[] b2 = basisMasks(12, 2);
        int[] b4 = basisMasks(12, 4);
        Rational[] out = new Rational[495];
        for (int i = 0; i < 495; i++) out[i] = Rational.ZERO;

        for (int i = 0; i < 66; i++) {
            if (a.get(i).isZero()) continue;
            int m1 = b2[i];
            for (int j = 0; j < 66; j++) {
                if (b.get(j).isZero()) continue;
                int m2 = b2[j];
                if ((m1 & m2) != 0) continue;
                int m4 = m1 | m2;
                int sgn = mergeSign(m1, m2);
                int idx = findMask(b4, m4);
                out[idx] = out[idx].add(a.get(i).mul(b.get(j)).mul(Rational.of(sgn, 1L)));
            }
        }
        return List.of(out);
    }

    static List<Rational> wedge4x2(List<Rational> a, List<Rational> b) {
        int[] b4 = basisMasks(12, 4);
        int[] b2 = basisMasks(12, 2);
        int[] b6 = basisMasks(12, 6);
        Rational[] out = new Rational[924];
        for (int i = 0; i < 924; i++) out[i] = Rational.ZERO;

        for (int i = 0; i < 495; i++) {
            if (a.get(i).isZero()) continue;
            int m1 = b4[i];
            for (int j = 0; j < 66; j++) {
                if (b.get(j).isZero()) continue;
                int m2 = b2[j];
                if ((m1 & m2) != 0) continue;
                int m6 = m1 | m2;
                int sgn = mergeSign(m1, m2);
                int idx = findMask(b6, m6);
                out[idx] = out[idx].add(a.get(i).mul(b.get(j)).mul(Rational.of(sgn, 1L)));
            }
        }
        return List.of(out);
    }

    private static List<Rational> applyLambda6(Rational[][] A, List<Rational> vec) {
        int[] b6 = basisMasks(12, 6);
        Rational[] out = new Rational[924];
        for (int i = 0; i < 924; i++) out[i] = Rational.ZERO;

        for (int col = 0; col < 924; col++) {
            Rational v = vec.get(col);
            if (v.isZero()) continue;
            int[] cIdx = unpackMask(b6[col], 6);
            for (int row = 0; row < 924; row++) {
                int[] rIdx = unpackMask(b6[row], 6);
                Rational det6 = minor6(A, rIdx, cIdx);
                if (!det6.isZero()) {
                    out[row] = out[row].add(det6.mul(v));
                }
            }
        }
        return List.of(out);
    }

    private static Rational minor6(Rational[][] A, int[] r, int[] c) {
        return detRec(A, r, c, 0, 0);
    }

    private static Rational detRec(Rational[][] A, int[] r, int[] c, int rowPos, int usedMask) {
        if (rowPos == 6) return Rational.ONE;
        Rational sum = Rational.ZERO;
int sign = 1;
for (int j = 0; j < 6; j++) {
if (((usedMask >> j) & 1) != 0) continue;
Rational entry = A[r[rowPos]][c[j]];
if (!entry.isZero()) {
Rational sub = detRec(A, r, c, rowPos + 1, usedMask | (1 << j));
if (!sub.isZero()) {
Rational term = entry.mul(sub);
sum = (sign == 1) ? sum.add(term) : sum.sub(term);
}
}
sign = -sign;
}
return sum;
}
static int[] basisMasks(int n, int k) {
List<Integer> list = new ArrayList<>();
for (int m = 0; m < (1 << n); m++) {
if (Integer.bitCount(m) == k) list.add(m);
}
int[] res = new int[list.size()];
for (int i = 0; i < list.size(); i++) res[i] = list.get(i);
return res;
}
static int[] unpackMask(int mask, int k) {
int[] res = new int[k];
int p = 0;
for (int i = 0; i < 12; i++) {
if (((mask >> i) & 1) != 0) res[p++] = i;
}
return res;
}
static int findMask(int[] sortedMasks, int target) {
int lo = 0, hi = sortedMasks.length - 1;
while (lo <= hi) {
int mid = (lo + hi) >>> 1;
int v = sortedMasks[mid];
if (v == target) return mid;
if (v < target) lo = mid + 1;
else hi = mid - 1;
}
throw new IllegalStateException("Mask not found: " + target);
}
static int mergeSign(int m1, int m2) {
int inv = 0;
for (int b = 0; b < 12; b++) {
if (((m2 >> b) & 1) != 0) {
inv += Integer.bitCount(m1 & ~((1 << (b + 1)) - 1));
}
}
return ((inv & 1) == 0) ? 1 : -1;
}
}