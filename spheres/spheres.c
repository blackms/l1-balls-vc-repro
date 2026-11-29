// Circumscribed l1-spheres of n = d+1 integer points in R^d.
//   exact_count : brute force over all (d+2)^d boxes, fraction-free Gauss-Jordan in __int128 (exact).
//   fast_count  : double precision, prefix boxes on coordinates 0..d-2 + univariate PL root finding in c_{d-1}
//                 (used for search only; every reported value is re-verified by exact_count and by fractions in Python).
// P is row-major n x d (long long), entries distinct within each column.
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef __int128 i128;
#define MAXD 10
#define MAXN 11

static void sort_cols(int d, int n, const long long *P, int ord[MAXD][MAXN], long long srt[MAXD][MAXN], int rnk[MAXD][MAXN]) {
    for (int j = 0; j < d; j++) {
        for (int i = 0; i < n; i++) ord[j][i] = i;
        for (int a = 1; a < n; a++) { int v = ord[j][a]; int b = a - 1;
            while (b >= 0 && P[ord[j][b]*d + j] > P[v*d + j]) { ord[j][b+1] = ord[j][b]; b--; } ord[j][b+1] = v; }
        for (int a = 0; a < n; a++) { srt[j][a] = P[ord[j][a]*d + j]; rnk[j][ord[j][a]] = a; }
    }
}

// exact: returns number of nonsingular boxes whose unique solution lies strictly inside the box and has r > 0.
// if out != NULL, writes the box index vectors K (d ints each) of the solutions, up to maxout solutions.
// *nsing receives the number of singular boxes.
long long exact_count(int d, const long long *P, int *out, long long maxout, long long *nsing) {
    int n = d + 1, m = d + 1;
    int ord[MAXD][MAXN], rnk[MAXD][MAXN]; long long srt[MAXD][MAXN];
    sort_cols(d, n, P, ord, srt, rnk);
    int K[MAXD]; memset(K, 0, sizeof K);
    long long cnt = 0, sing = 0;
    i128 a[MAXN][MAXN + 1];
    for (;;) {
        for (int i = 0; i < n; i++) {
            i128 b = 0;
            for (int j = 0; j < d; j++) { int s = (rnk[j][i] < K[j]) ? 1 : -1; a[i][j] = s; b += (i128)s * P[i*d + j]; }
            a[i][d] = -1; a[i][m] = b;
        }
        i128 prev = 1; int ok = 1;
        for (int k = 0; k < m && ok; k++) {
            int p = -1; for (int i = k; i < m; i++) if (a[i][k] != 0) { p = i; break; }
            if (p < 0) { ok = 0; break; }
            if (p != k) for (int c = 0; c <= m; c++) { i128 t = a[k][c]; a[k][c] = a[p][c]; a[p][c] = t; }
            i128 piv = a[k][k];
            for (int i = 0; i < m; i++) if (i != k) {
                i128 f = a[i][k];
                for (int c = 0; c <= m; c++) a[i][c] = (piv * a[i][c] - f * a[k][c]) / prev;
            }
            prev = piv;
        }
        if (!ok) sing++;
        else {
            i128 D = a[m-1][m-1];           // all diagonal entries equal D after the last step except possibly sign bookkeeping
            int inside = 1;
            // x_i = a[i][m] / a[i][i]
            i128 Dr = a[d][d], Nr = a[d][m];
            if (Dr < 0) { Dr = -Dr; Nr = -Nr; }
            if (Nr <= 0) inside = 0;
            for (int j = 0; j < d && inside; j++) {
                i128 Dj = a[j][j], Nj = a[j][m];
                if (Dj < 0) { Dj = -Dj; Nj = -Nj; }
                if (K[j] > 0 && !(Nj > (i128)srt[j][K[j]-1] * Dj)) inside = 0;
                if (K[j] < n && !(Nj < (i128)srt[j][K[j]] * Dj)) inside = 0;
            }
            (void)D;
            if (inside) { if (out && cnt < maxout) for (int j = 0; j < d; j++) out[cnt*d + j] = K[j]; cnt++; }
        }
        int j = d - 1; while (j >= 0 && K[j] == n) { K[j] = 0; j--; }
        if (j < 0) break; K[j]++;
    }
    if (nsing) *nsing = sing;
    return cnt;
}

// fast double version
long long fast_count(int d, const long long *P) {
    int n = d + 1;
    int ord[MAXD][MAXN], rnk[MAXD][MAXN]; long long srt[MAXD][MAXN];
    sort_cols(d, n, P, ord, srt, rnk);
    int dm = d - 1;                 // prefix coordinates 0..d-2 ; unknowns x = (c_0..c_{d-2}, r) : d unknowns, n = d+1 equations
    int K[MAXD]; memset(K, 0, sizeof K);
    long long cnt = 0;
    double B[MAXN][MAXD], L[MAXN][MAXD], bp[MAXN], w[MAXN], y[MAXN], g[MAXN], z[MAXD], x[MAXD];
    int perm[MAXN];
    const double eps = 1e-9;
    for (;;) {
        for (int i = 0; i < n; i++) {
            double b = 0;
            for (int j = 0; j < dm; j++) { int s = (rnk[j][i] < K[j]) ? 1 : -1; B[i][j] = s; b += s * (double)P[i*d + j]; }
            B[i][dm] = -1; bp[i] = b; perm[i] = i;
        }
        // LU with partial pivoting of the n x d matrix B (in place: U in upper part, L multipliers below)
        int rankok = 1;
        for (int k = 0; k < d; k++) {
            int p = k; double best = fabs(B[k][k]);
            for (int i = k + 1; i < n; i++) if (fabs(B[i][k]) > best) { best = fabs(B[i][k]); p = i; }
            if (best < 1e-7) { rankok = 0; break; }
            if (p != k) { for (int c = 0; c < d; c++) { double t = B[k][c]; B[k][c] = B[p][c]; B[p][c] = t; } int t = perm[k]; perm[k] = perm[p]; perm[p] = t; }
            for (int i = k + 1; i < n; i++) { double f = B[i][k] / B[k][k]; B[i][k] = f; for (int c = k + 1; c < d; c++) B[i][c] -= f * B[k][c]; }
        }
        if (rankok) {
            // left kernel: y^T L = 0 with L unit lower trapezoidal (n x d), y_{n-1} = 1
            y[n-1] = 1;
            for (int k = d - 1; k >= 0; k--) { double s = 0; for (int i = k + 1; i < n; i++) s += y[i] * B[i][k]; y[k] = -s; }
            for (int i = 0; i < n; i++) w[perm[i]] = y[i];
            double beta = 0, slope = 0; for (int i = 0; i < n; i++) { beta += w[i] * bp[i]; slope -= w[i]; }
            int jl = d - 1;
            // h(t) = sum_i w_i |t - p_i| ; kinks at srt[jl][0..n-1]
            double hprev = 0; { double v0 = (double)srt[jl][0]; for (int i = 0; i < n; i++) hprev += w[i] * fabs(v0 - (double)P[i*d + jl]); }
            for (int k = 0; k <= n; k++) {
                // interval k : (srt[k-1], srt[k]) with slope 'slope' ; hprev = h at left end (k>=1) or h at srt[0] for k=0
                double t; int has = 0;
                if (k == 0) { if (fabs(slope) > eps) { t = (double)srt[jl][0] + (beta - hprev) / slope; if (t < (double)srt[jl][0] - eps) has = 1; } }
                else {
                    double lo = (double)srt[jl][k-1];
                    if (fabs(slope) > eps) { t = lo + (beta - hprev) / slope;
                        if (t > lo + eps && (k == n || t < (double)srt[jl][k] - eps)) has = 1; }
                    if (k < n) hprev += slope * ((double)srt[jl][k] - lo);
                }
                if (has) {
                    for (int i = 0; i < n; i++) g[i] = bp[perm[i]] - fabs(t - (double)P[perm[i]*d + jl]);
                    for (int i = 0; i < d; i++) { double s = g[i]; for (int c = 0; c < i; c++) s -= B[i][c] * z[c]; z[i] = s; }
                    for (int i = d - 1; i >= 0; i--) { double s = z[i]; for (int c = i + 1; c < d; c++) s -= B[i][c] * x[c]; x[i] = s / B[i][i]; }
                    int inside = x[dm] > eps;
                    for (int j = 0; j < dm && inside; j++) {
                        if (K[j] > 0 && !(x[j] > (double)srt[j][K[j]-1] + eps)) inside = 0;
                        if (K[j] < n && !(x[j] < (double)srt[j][K[j]] - eps)) inside = 0;
                    }
                    if (inside) cnt++;
                }
                if (k < n) slope += 2 * w[ord[jl][k]];
            }
        }
        int j = dm - 1; while (j >= 0 && K[j] == n) { K[j] = 0; j--; }
        if (j < 0) break; K[j]++;
    }
    return cnt;
}
