package jvmai.hodge;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.Optional;

/** Immutable row-major exact matrix. Every operation is pure and thread-safe. */
public record RationalMatrix(int rows, int cols, List<Rational> cells) {

    public RationalMatrix {
        if (rows < 0 || cols < 0) throw new IllegalArgumentException("negative dimension");
        Objects.requireNonNull(cells, "cells");
        cells = List.copyOf(cells);
        if (cells.size() != rows * cols) {
            throw new IllegalArgumentException("cells.size() != rows*cols");
        }
    }

    public static RationalMatrix ofLongs(int rows, int cols, long... values) {
        if (values.length != rows * cols) throw new IllegalArgumentException("wrong value count");
        List<Rational> l = new ArrayList<>(values.length);
        for (long v : values) l.add(Rational.of(v));
        return new RationalMatrix(rows, cols, l);
    }

    public static RationalMatrix identity(int n) {
        List<Rational> l = new ArrayList<>(n * n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) l.add(i == j ? Rational.ONE : Rational.ZERO);
        return new RationalMatrix(n, n, l);
    }

    public Rational get(int r, int c) {
        if (r < 0 || r >= rows || c < 0 || c >= cols) throw new IndexOutOfBoundsException(r + "," + c);
        return cells.get(r * cols + c);
    }

    public RationalMatrix multiply(RationalMatrix o) {
        if (cols != o.rows) throw new IllegalArgumentException("dimension mismatch");
        List<Rational> out = new ArrayList<>(rows * o.cols);
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < o.cols; j++) {
                Rational s = Rational.ZERO;
                for (int k = 0; k < cols; k++) s = s.add(get(i, k).mul(o.get(k, j)));
                out.add(s);
            }
        return new RationalMatrix(rows, o.cols, out);
    }

    public RationalMatrix transpose() {
        List<Rational> out = new ArrayList<>(rows * cols);
        for (int j = 0; j < cols; j++)
            for (int i = 0; i < rows; i++) out.add(get(i, j));
        return new RationalMatrix(cols, rows, out);
    }

    private Rational[][] work(int extraCols) {
        Rational[][] a = new Rational[rows][cols + extraCols];
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++) a[i][j] = cells.get(i * cols + j);
        return a;
    }

    /** Exact rank by rational forward elimination. */
    public int rank() {
        Rational[][] a = work(0);
        int rank = 0;
        for (int c = 0; c < cols && rank < rows; c++) {
            int p = -1;
            for (int r = rank; r < rows; r++) if (!a[r][c].isZero()) { p = r; break; }
            if (p < 0) continue;
            Rational[] tmp = a[p]; a[p] = a[rank]; a[rank] = tmp;
            for (int r = rank + 1; r < rows; r++) {
                if (a[r][c].isZero()) continue;
                Rational f = a[r][c].div(a[rank][c]);
                for (int j = c; j < cols; j++) a[r][j] = a[r][j].sub(f.mul(a[rank][j]));
            }
            rank++;
        }
        return rank;
    }

    /** A*x = b. Returns one exact solution (free variables = 0), or empty if inconsistent. */
    public Optional<List<Rational>> solve(List<Rational> b) {
        Objects.requireNonNull(b, "b");
        if (b.size() != rows) throw new IllegalArgumentException("b.size() != rows");
        Rational[][] a = work(1);
        for (int i = 0; i < rows; i++) a[i][cols] = b.get(i);
        int[] pivotCol = new int[Math.min(rows, cols)];
        int rank = 0;
        for (int c = 0; c < cols && rank < rows; c++) {
            int p = -1;
            for (int r = rank; r < rows; r++) if (!a[r][c].isZero()) { p = r; break; }
            if (p < 0) continue;
            Rational[] tmp = a[p]; a[p] = a[rank]; a[rank] = tmp;
            Rational inv = a[rank][c];
            for (int j = c; j <= cols; j++) a[rank][j] = a[rank][j].div(inv);
            for (int r = 0; r < rows; r++) {
                if (r == rank || a[r][c].isZero()) continue;
                Rational f = a[r][c];
                for (int j = c; j <= cols; j++) a[r][j] = a[r][j].sub(f.mul(a[rank][j]));
            }
            pivotCol[rank++] = c;
        }
        for (int r = rank; r < rows; r++) if (!a[r][cols].isZero()) return Optional.empty();
        Rational[] x = new Rational[cols];
        java.util.Arrays.fill(x, Rational.ZERO);
        for (int r = 0; r < rank; r++) x[pivotCol[r]] = a[r][cols];
        return Optional.of(List.of(x));
    }
}