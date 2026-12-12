/* Numerical proposals only. Each output row is a zero-based start number,
   estimated index, pair energy, then N Cartesian d-vectors. */
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { D = 6, N = 20, M = N*(D-1) + D*(D-1)/2 };
typedef double Point[D];
typedef double Matrix[M][M];
static int d, n, m, size;
static double s;
static uint64_t state;

static double random_coordinate(void)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (double)(state >> 11) * 0x1p-52 - 1.0;
}

static double dot(Point x, Point y)
{
    double a = 0;
    for (int k = 0; k < d; ++k) a += x[k]*y[k];
    return a;
}

static void normalize(Point x)
{
    double norm = sqrt(dot(x,x));
    for (int k = 0; k < d; ++k) x[k] /= norm;
}

static double pair_power(double q)
{
    if (s == 0) return 1;
    if (s == 1) return 1/sqrt(q);
    if (s == 2) return 1/q;
    return pow(q, -s/2);
}

/* Relax for a variable number of steps before Newton. The maximum
   incident weight scales the step down automatically near collisions.
   For s>0 divide both gradient and Hessian by s throughout. */
static void warmup(Point x[], int steps)
{
    for (int step = 0; step < steps; ++step) {
        Point g[N] = {{0}};
        double weights[N] = {0};
        for (int i = 1; i < n; ++i) {
            for (int j = 0; j < i; ++j) {
                double c = dot(x[i], x[j]), q = 2-2*c;
                if (q <= 0) return;
                double w = pair_power(q)/q;
                weights[i] += w;
                weights[j] += w;
                for (int k = 0; k < d; ++k) {
                    g[i][k] += w*(x[j][k] - c*x[i][k]);
                    g[j][k] += w*(x[i][k] - c*x[j][k]);
                }
            }
        }
        double largest = 0;
        for (int i = 0; i < n; ++i)
            largest = fmax(largest, weights[i]);
        double h = 1.8/((2+s)*largest);
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < d; ++k) x[i][k] -= h*g[i][k];
            normalize(x[i]);
        }
    }
}

/* Householder reflection taking +/- e_last to x. Its first d-1
   columns form an orthonormal tangent basis. */
static void frame(Point x, Point v[])
{
    double sign = x[d-1] < 0 ? -1 : 1;
    for (int a = 0; a < d-1; ++a) {
        double scale = x[a]/(1+sign*x[d-1]);
        for (int k = 0; k < d-1; ++k)
            v[a][k] = (a == k) - scale*x[k];
        v[a][d-1] = -sign*x[a];
    }
}

/* The border R consists of infinitesimal coordinate-plane rotations.
   Solve [H R; R^T 0] [u; lambda] = [-g; 0] to work horizontally,
   including away from critical points where H R need not vanish. */
static double system_matrix(Point x[], Point v[], Matrix h, double rhs[])
{
    double energy = 0;
    int t = d-1;
    for (int i = 0; i < n; ++i) {
        frame(x[i], v+i*t);
        for (int a = i*t; a < (i+1)*t; ++a) {
            int p = m;
            for (int k = 1; k < d; ++k)
                for (int l = 0; l < k; ++l) {
                    h[a][p] = h[p][a] = v[a][l]*x[i][k] - v[a][k]*x[i][l];
                    ++p;
                }
        }
        for (int j = 0; j < i; ++j) {
            double c = dot(x[i], x[j]), q = 2-2*c;
            if (!(q > 0)) return NAN;
            double f = pair_power(q), w = f/q, z = (s+2)*w/q;
            energy += s == 0 ? -log(q)/2 : f;
            /* Pair energy as a function of c. w and z are the first
               and second derivatives with the common scale removed. */
            double u[D], y[D];
            for (int a = 0; a < t; ++a) {
                u[a] = dot(x[j], v[i*t+a]);
                y[a] = dot(x[i], v[j*t+a]);
                rhs[i*t+a] -= w*u[a];
                rhs[j*t+a] -= w*y[a];
            }
            for (int a = 0; a < t; ++a) {
                int r = i*t+a, b = j*t+a;
                h[r][r] -= c*w;
                h[b][b] -= c*w;
                for (int k = 0; k < t; ++k) {
                    h[r][i*t+k] += z*u[a]*u[k];
                    h[b][j*t+k] += z*y[a]*y[k];
                    h[r][j*t+k] = h[j*t+k][r] =
                        w*dot(v[r], v[j*t+k]) + z*u[a]*y[k];
                }
            }
        }
    }
    return energy;
}

/* Partial pivoting. */
static int solve(Matrix a, double b[])
{
    for (int k = 0; k < size; ++k) {
        int p = k;
        for (int i = k+1; i < size; ++i)
            if (fabs(a[i][k]) > fabs(a[p][k])) p = i;
        if (!(fabs(a[p][k]) > 1e-13)) return 0;
        if (p != k) {
            for (int j = k; j < size; ++j) {
                double tmp = a[p][j];
                a[p][j] = a[k][j];
                a[k][j] = tmp;
            }
            double tmp = b[p];
            b[p] = b[k];
            b[k] = tmp;
        }
        for (int i = k+1; i < size; ++i) {
            double factor = a[i][k]/a[k][k];
            for (int j = k+1; j < size; ++j) a[i][j] -= factor*a[k][j];
            b[i] -= factor*b[k];
        }
    }
    for (int i = size-1; i >= 0; --i) {
        for (int j = i+1; j < size; ++j) b[i] -= a[i][j]*b[j];
        b[i] /= a[i][i];
        if (!isfinite(b[i])) return 0;
    }
    return 1;
}

/* At a root H R = 0. Lift the rotational zeros by R R^T, then count
   negative pivots. This hint is never used as a proof of inertia. */
static int index_hint(Matrix h)
{
    int count = 0;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            for (int k = m; k < size; ++k) h[i][j] += h[i][k]*h[j][k];
    for (int k = 0; k < m; ++k) {
        int p = k;
        for (int i = k+1; i < m; ++i)
            if (fabs(h[i][i]) > fabs(h[p][p])) p = i;
        if (!(fabs(h[p][p]) > 1e-10)) return -1;
        if (k != p) {
            for (int i = k; i < m; ++i) {
                double tmp = h[k][i];
                h[k][i] = h[p][i];
                h[p][i] = tmp;
            }
            for (int i = k; i < m; ++i) {
                double tmp = h[i][k];
                h[i][k] = h[i][p];
                h[i][p] = tmp;
            }
        }
        if (h[k][k] < 0) ++count;
        for (int i = k+1; i < m; ++i) {
            double factor = h[i][k]/h[k][k];
            for (int j = k+1; j < m; ++j) h[i][j] -= factor*h[k][j];
        }
    }
    return count;
}

static int search(int start)
{
    Point x[N], v[M];
    for (int i = 0; i < n; ++i) {
        do {
            for (int k = 0; k < d; ++k) x[i][k] = random_coordinate();
        } while (dot(x[i],x[i]) < 1e-10);
        normalize(x[i]);
    }
    const int steps[] = {120, 8, 20, 40, 240, 4};
    warmup(x, steps[start % 6]);
    for (int iter = 0; iter < 55; ++iter) {
        Matrix h = {{0}};
        double b[M] = {0};
        double energy = system_matrix(x, v, h, b);
        if (!isfinite(energy) || !solve(h, b)) return 0;
        double length = 0;
        for (int i = 0; i < m; ++i) length = fmax(length, fabs(b[i]));
        double damping = length > 0.25 ? 0.25/length : 1;
        for (int i = 0; i < n; ++i) {
            for (int a = i*(d-1); a < (i+1)*(d-1); ++a)
                for (int k = 0; k < d; ++k)
                    x[i][k] += damping*b[a]*v[a][k];
            normalize(x[i]);
        }
        if (length < 1e-11) {
            Matrix final = {{0}};
            double rhs[M] = {0};
            energy = system_matrix(x, v, final, rhs);
            if (!isfinite(energy)) return 0;
            for (int i = 0; i < m; ++i)
                if (!(fabs(rhs[i]) < 1e-9)) return 0;
            int index = index_hint(final);
            if (index < 0) return 0;
            printf("%d %d %.17g", start, index, energy);
            for (int i = 0; i < n; ++i)
                for (int k = 0; k < d; ++k) printf(" %.17g", x[i][k]);
            putchar('\n');
            return 1;
        }
    }
    return 0;
}

static int parse(char *str, int limit)
{
    char *end;
    errno = 0;
    long value = strtol(str, &end, 10);
    return (errno || *end || value < 1 || value > limit) ? 0 : (int)value;
}

int main(int argc, char **argv)
{
    if (argc != 5 && argc != 6) {
        fprintf(stderr, "usage: %s d N s starts [seed]\n", argv[0]);
        return 2;
    }
    d = parse(argv[1], D);
    n = parse(argv[2], N);
    int starts = parse(argv[4], 10000000);
    state = argc == 6 ? (uint64_t)parse(argv[5], 2147483647) : 12345;
    char *end;
    errno = 0;
    s = strtod(argv[3], &end);
    if (d < 3 || n < d || !starts || !state || end == argv[3] || *end ||
        errno || !(s >= 0 && s <= 64)) {
        fputs("require 3<=d<=6, d<=N<=20, 0<=s<=64, 1<=starts<=10000000, "
              "1<=seed<=2147483647\n", stderr);
        return 2;
    }
    m = n*(d-1);
    size = m+d*(d-1)/2;
    clock_t before = clock();
    int hits = 0;
    for (int i = 0; i < starts; ++i) hits += search(i);
    double dt = ((double)clock()-(double)before)/CLOCKS_PER_SEC;
    fprintf(stderr, "%d/%d proposals, %.1f starts/s (CPU)\n",
            hits, starts, dt > 0 ? starts/dt : 0);
    return fflush(stdout) == EOF || ferror(stdout);
}
