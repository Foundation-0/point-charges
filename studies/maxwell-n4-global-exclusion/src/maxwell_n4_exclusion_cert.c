/*
 * Independent fixed-point certificate checks. Only tree tags come from stdin.
 * All grid coordinates, intervals and witnesses below are generated here.
 * Compile with a C11 compiler supporting __int128.
 */
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int64_t I;
typedef __int128 W;
typedef struct { I l, u; } Interval;
typedef struct { I x[3]; } Vec;
typedef struct { I a[3][3]; } Matrix;

enum { D = 100000, T = 10000000, H = 625, N = 11 };
#define S INT64_C(100000000000000)
#define FOR(i) for (int i = 0; i < 3; ++i)
#define EACH(k) for (int k = 0; k < 4; ++k)

/* Sites and charges in units 1/D, centres in units 1/D^2. */
static const I q[] = {26712, 28010, 100000, 26274};
static const Vec a[] = {
    {{-35180, -27373, -20165}}, {{-5642, 44608, -21436}},
    {{-274, 705, 84585}}, {{40862, -17404, -19749}}
};
static const Vec centres[N] = {
    {{-2121669, 2152063, 15461827}}, {{-54019817, 21157599, -51360507}},
    {{1420766, -5454650, -25078398}}, {{58347684, -24345723, 45549944}},
    {{4137847, -32819135, -34199871}}, {{194484393, -80513508, 152888266}},
    {{39480524, 28742186, -45438123}}, {{-174691403, -131192695, 156058559}},
    {{-48684101, -35995873, 42669372}}, {{-30712037, 230377343, 160597393}},
    {{-8838630, 61531254, 43102188}}
};

static void require(bool ok) {
    if (!ok) {
        fputs("certificate mismatch\n", stderr);
        exit(EXIT_FAILURE);
    }
}

static I narrow(W x) {
    require(x >= INT64_MIN && x <= INT64_MAX);
    return (I)x;
}

static W minw(W x, W y) { return x < y ? x : y; }
static W maxw(W x, W y) { return x > y ? x : y; }
static W mag(W x) { return x < 0 ? -x : x; }
static W sq(I x) { return (W)x*x; }
static W cubed(I x) { return sq(x)*x; }

static I down(W x, W d) {
    require(d > 0);
    return narrow(x/d - (x%d < 0));
}

static I up(W x, W d) { return narrow(-(W)down(-x, d)); }

static I isqrt(W n) {
    I l = 0, u = 4*S;
    require(n >= 0 && n < sq(u));
    while (l+1 < u) {
        I k = (l+u)/2;
        if (sq(k) <= n) l = k;
        else u = k;
    }
    return l;
}

static Interval plus(Interval a0, Interval b) {
    return (Interval){narrow((W)a0.l+b.l), narrow((W)a0.u+b.u)};
}

static Interval times(Interval x, Interval y) {
    W p = (W)x.l*y.l, r = (W)x.l*y.u, s = (W)x.u*y.l, t = (W)x.u*y.u;
    return (Interval){down(minw(minw(p, r), minw(s, t)), S),
                      up(maxw(maxw(p, r), maxw(s, t)), S)};
}

static Interval ratio(Interval x, Interval y) {
    require(y.l > 0);
    return (Interval){down((W)x.l*S, x.l < 0 ? y.l : y.u),
                      up((W)x.u*S, x.u < 0 ? y.u : y.l)};
}

/* Local interval extensions of E(c) and DE(c+[-h,h]^3). */
typedef struct {
    Interval f[3], j[3][3];
    Matrix m, p;
    W d;
    int index;
    I ppm[3];
} Root;

static void enclose(Vec c, Root *r) {
    EACH(k) {
        I v[3];
        W norm2 = 0, trace = 0;
        FOR(i) {
            v[i] = c.x[i]*(S/D/D) - a[k].x[i]*(S/D);
            norm2 += sq(v[i]);
        }
        FOR(i) trace += norm2 - 3*sq(v[i]); /* common denominator r^5 */
        require(trace == 0);
        for (I h = 0; h <= S/1000000; h += S/1000000) {
            W lo = 0, hi = 0;
            Interval u[3];
            FOR(i) {
                u[i] = (Interval){v[i]-h, v[i]+h};
                lo += sq(narrow(maxw(0, mag(v[i])-h)));
                hi += sq(narrow(mag(v[i])+h));
            }
            Interval b = {down(lo, S), up(hi, S)};
            Interval rad = {isqrt((W)b.l*S), isqrt((W)b.u*S)+1};
            I z = q[k]*(S/D);
            Interval w = ratio(ratio((Interval){z, z}, b), rad);
            FOR(i) {
                if (!h) {
                    r->f[i] = plus(r->f[i], times(w, u[i]));
                    continue;
                }
                FOR(j) {
                    Interval f = ratio(times(u[i], u[j]), b);
                    I e = i == j ? S : 0;
                    Interval g = {narrow(e - (W)3*f.u), narrow(e - (W)3*f.l)};
                    r->j[i][j] = plus(r->j[i][j], times(w, g));
                }
            }
        }
    }
}

/* The checked cap |m_ij| <= 2T keeps cofactors below 8*10^14. */
static I cofactor(const Matrix *m, int i, int j) {
    int b = (i+1)%3, c = (i+2)%3, s = (j+1)%3, t = (j+2)%3;
    return m->a[b][s]*m->a[c][t] - m->a[c][s]*m->a[b][t];
}

static W determinant(const Matrix *m) {
    W d = 0;
    FOR(i) d += (W)m->a[0][i]*cofactor(m, 0, i);
    return d;
}

static bool morse(const Matrix *m, int index) {
    FOR(i) FOR(j)
        if (mag(m->a[i][j]) > 2*T || m->a[i][j] != m->a[j][i]) return false;
    if (m->a[0][0]+m->a[1][1]+m->a[2][2]) return false;
    W d = determinant(m);
    return (d < 0 && index == 1) || (d > 0 && index == 2);
}

/* Column 3 holds the centre residual. Columns 0..2 hold the derivative.
 * The bounds before this call give |p_ij| <= 8*10^14, |J_ij| <= 10^15
 * and |f_i| <= 10^8, so even the ppm numerator is below 10^37.
 */
static W residual(const Root *r, int i, int j) {
    W l = 0, u = 0;
    FOR(k) {
        I z = r->p.a[i][k];
        Interval x = j == 3 ? r->f[k] : r->j[k][j];
        l += (W)z*(z < 0 ? x.u : x.l);
        u += (W)z*(z < 0 ? x.l : x.u);
    }
    W target = i == j ? r->d : 0;
    return maxw(mag(target-l), mag(target-u));
}

static W krawczyk_row(const Root *r, int i) {
    W t = 1000000*residual(r, i, 3);
    FOR(j) t += residual(r, i, j);
    return t;
}

static void root(Vec c, Root *r) {
    enclose(c, r);
    FOR(i) {
        require(mag(r->f[i].l) <= S/1000000 && mag(r->f[i].u) <= S/1000000);
        FOR(j) {
            Interval t = r->j[i][j];
            require(mag(t.l) <= 10*S && mag(t.u) <= 10*S);
            r->m.a[i][j] = down(((W)t.l+t.u)*T, 2*S);
        }
    }
    r->m.a[2][2] = -r->m.a[0][0] - r->m.a[1][1];
    FOR(i) FOR(j) require(mag(r->m.a[i][j]) <= 2*T);
    FOR(i) FOR(j) r->p.a[i][j] = cofactor(&r->m, j, i);
    r->d = (S/T)*determinant(&r->m);
    r->index = r->d < 0 ? 1 : 2;
    require(morse(&r->m, r->index));
    /* B = m/T. ||I-B^-1 J|| < 1 preserves det sign along [B,J].
     * Together with the scaled residual the image fits the half cube.
     */
    FOR(i) {
        W t = krawczyk_row(r, i);
        require(2*t < mag(r->d));
        r->ppm[i] = up(t*1000000, mag(r->d));
    }
}

static bool disjoint(Vec x, Vec y) {
    W d = 0;
    FOR(i) d += sq(x.x[i]-y.x[i]);
    return d > sq(20000);
}

static bool exterior(Vec x, Vec n, const I *weights) {
    EACH(k) {
        W d = 0;
        FOR(i) d += (W)n.x[i]*(x.x[i]-a[k].x[i]);
        if (weights[k] <= 0 || d <= 0) return false;
    }
    return true;
}

static bool shield(int k, I h) {
    I b = 75000, others = 0;
    if (h <= 0 || h >= b) return false;
    EACH(j) if (j != k) {
        W d = 0;
        FOR(i) d += sq(a[j].x[i]-a[k].x[i]);
        if (d < sq(b)) return false;
        others += q[j];
    }
    return q[k]*sq(b-h) > others*sq(h);
}

/* Bracket the cube root of n/d. Here k <= 10^9+11 and d <= 10^5. */
static bool cube(W n, I d, I k) {
    return d > 0 && k >= 0 && cubed(k)*d <= n && n < cubed(k+1)*d;
}

/* A child has half-width H/D. Each term brackets r and q/r^3 in
 * units of 1/D. Projection is onto a signed coordinate axis.
 */
typedef struct { I l, u, w, z; } Term;
typedef struct { Vec c; Term terms[4]; int axis; } Box;

static Vec child(Vec parent, int i) {
    FOR(j) parent.x[j] += (i >> j) & 1 ? H : -H;
    return parent;
}

static void distance2(Vec c, Vec site, I *near, I *far) {
    /* On this grid |c_i-a_ki| < 2D, so sums of squares fit in int64. */
    I l = 0, u = 0;
    FOR(i) {
        I h = llabs(c.x[i]-site.x[i]);
        I x = h > H ? h-H : 0;
        l += x*x;
        u += (h+H)*(h+H);
    }
    *near = l;
    *far = u;
}

static bool radii(W near, W far, I l, I u) {
    return 0 < l && l <= u && sq(l) <= near && near <= far && far <= sq(u);
}

static bool box(const Box *b) {
    if (!b->axis || b->axis < -3 || b->axis > 3) return false;
    int j = abs(b->axis)-1;
    W margin = 0;
    EACH(k) {
        I near, far;
        distance2(b->c, a[k], &near, &far);
        Term t = b->terms[k];
        W n = q[k]*cubed(D);
        if (!radii(near, far, t.l, t.u) || t.w < 0 || t.w > t.z ||
            t.w*cubed(t.u) > n || t.z*cubed(t.l) < n) return false;
        I x = (b->axis > 0 ? 1 : -1)*(b->c.x[j]-a[k].x[j])-H;
        margin += (W)x*(x < 0 ? t.z : t.w);
    }
    return margin > 0;
}

static bool witness(Vec c, Box *b) {
    b->c = c;
    EACH(k) {
        I near, far;
        distance2(c, a[k], &near, &far);
        I l = isqrt(near), u = isqrt(far)+1;
        if (!l) return false;
        W n = q[k]*cubed(D);
        b->terms[k] = (Term){l, u, down(n, cubed(u)), up(n, cubed(l))};
    }
    for (int j = 1; j <= 3; ++j) {
        b->axis = j;
        if (box(b)) return true;
        b->axis = -j;
        if (box(b)) return true;
    }
    return false;
}

static bool octet(Vec parent, const Box *children, unsigned mask) {
    if (mask != 255) return false;
    for (int i = 0; i < 8; ++i) {
        Vec c = child(parent, i);
        FOR(j) if (c.x[j] != children[i].c.x[j]) return false;
        if (!box(&children[i])) return false;
    }
    return true;
}

static int rejected;
static void reject(bool accepted) {
    require(!accepted);
    ++rejected;
}

static void mutate(Vec parent, const Box *children) {
    for (int i = 0; i < 8; ++i) {
        reject(octet(parent, children, 255u ^ (1u << i)));
        Box b = children[i];
        b.axis *= -1;
        reject(box(&b));
        EACH(k) {
            b = children[i];
            b.terms[k].l++;
            reject(box(&b));
            b = children[i];
            b.terms[k].w++;
            reject(box(&b));
            b = children[i];
            b.terms[k].z--;
            reject(box(&b));
        }
    }
}

static Root roots[N];
static Box boxes[12*12*8];
static int count, histogram[6];

static void audit(void) {
    int degree = 0;
    Vec point = {{0, 0, D}}, normal = {{0, 0, 1}};
    FOR(axis) for (int sign = -1; sign <= 1; sign += 2) {
        Vec p = {{0, 0, 0}}, n = {{0, 0, 0}};
        p.x[axis] = sign*D;
        n.x[axis] = sign;
        require(exterior(p, n, q));
    }
    EACH(k) {
        require(shield(k, 12500));
        I bad[4];
        memcpy(bad, q, sizeof bad);
        bad[k] *= -1;
        reject(exterior(point, normal, bad));
        reject(shield(k, 70000));
    }
    for (int i = 0; i < N; ++i) {
        Root *r = &roots[i];
        root(centres[i], r);
        degree += r->index == 1 ? -1 : 1;
        for (int j = 0; j < i; ++j) require(disjoint(centres[i], centres[j]));
        reject(disjoint(centres[i], centres[i]));
        reject(morse(&r->m, 3-r->index));
        Matrix bad = r->m;
        bad.a[0][0]++;
        reject(morse(&bad, r->index));
        reject(exterior((Vec){{i, -i, D}}, (Vec){{0, 0, -1}}, q));
        Root flipped = *r;
        FOR(j) {
            FOR(h) flipped.p.a[j][h] *= -1;
            reject(2*krawczyk_row(&flipped, j) < mag(r->d));
        }
        I k = 1000000000+i;
        require(cube(cubed(k)*D-1, D, k-1));
        reject(cube(cubed(k)*D-1, D, k));
        /* At this exponent k-1 rounds up to k in binary64. */
        k = (INT64_C(1)<<54) + 4*(i+1);
        require(radii(sq(k-1), sq(k+1)+2, k-1, k+2));
        reject(radii(sq(k-1), sq(k+1)+2, k, k+2));
    }
    require(degree == -3);
    for (int x = -5; x <= 6; ++x) for (int y = -5; y <= 6; ++y) {
        Vec parent = {{5000*x, 5000*y, 10000}};
        Box *children = boxes + 8*count;
        int i = 0;
        while (i < 8 && witness(child(parent, i), children+i)) ++i;
        if (i != 8) continue;
        require(octet(parent, children, 255));
        for (int j = 0; j < 8; ++j) {
            int t = children[j].axis;
            ++histogram[2*(abs(t)-1)+(t < 0)];
        }
        if (count == 0) mutate(parent, children);
        ++count;
    }
    require(count > 0 && rejected >= 65);
}

#include "replay.h"

static void report(void) {
    printf("{\"box_axes\":[");
    for (int i = 0; i < 6; ++i) printf("%s%d", i ? "," : "", histogram[i]);
    printf("],\"mutants_rejected\":%d,\"octets\":%d,\"roots_index_and_row_ppm\":[",
           rejected, count);
    for (int i = 0; i < N; ++i) {
        Root *r = &roots[i];
        printf("%s[%d,%" PRId64 ",%" PRId64 ",%" PRId64 "]",
               i ? "," : "", r->index, r->ppm[0], r->ppm[1], r->ppm[2]);
    }
    printf("]");
    if (nodes) {
        printf(",\"tree\":{\"depth\":%d,\"nodes\":%" PRIu64 ",\"tags\":[", max_depth, nodes);
        for (int i = 0; i < 9; ++i) printf("%s%" PRIu64, i ? "," : "", tags[i]);
        printf("]}");
    }
    puts("}");
}

/* Prepared witness throughput. Each iteration checks one of each kind.
 * The loop reads distinct boxes and changes the remaining inputs too.
 */
static void benchmark(void) {
    const unsigned loops = 5000000;
    unsigned ok = 0;
    clock_t start = clock();
    for (unsigned i = 0; i < loops; ++i) {
        const Box *b = boxes + i%(8*count);
        const Root *r = roots + i%N;
        Vec x = b->c;
        x.x[2] += D;
        I k = 1000000+i, den = 1+i%D;
        ok += box(b);
        ok += exterior(x, (Vec){{1, 1, 8}}, q);
        ok += shield(i%4, 5000+i%10000);
        ok += cube(cubed(k)*den-1, den, k-1);
        ok += morse(&r->m, r->index);
        ok += 2*krawczyk_row(r, i%3) < mag(r->d);
    }
    clock_t elapsed = clock()-start;
    require(ok == loops*6 && elapsed > 0);
    printf("%u mixed checks, %" PRId64 " checks/s (CPU clock)\n",
           ok, (int64_t)ok*CLOCKS_PER_SEC/elapsed);
    ok = 0;
    start = clock();
    for (unsigned i = 0; i < loops; ++i) ok += box(boxes + i%(8*count));
    elapsed = clock()-start;
    require(ok == loops && elapsed > 0);
    printf("%u directional boxes, %" PRId64 " boxes/s (CPU clock)\n",
           ok, (int64_t)ok*CLOCKS_PER_SEC/elapsed);
}

int main(int argc, char **argv) {
    audit();
    if (argc == 1) report();
    else if (argc == 2 && !strcmp(argv[1], "--tree")) { replay(); report(); }
    else if (argc == 2 && !strcmp(argv[1], "--benchmark")) benchmark();
    else return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
