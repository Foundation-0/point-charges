/* Preorder proof for the original four charges. The input only supplies
 * the split decisions and witness types. Reconstruct the boxes, directions
 * and bounds here. audit() has already proved the shields and root cubes.
 */
#define GRID (INT64_C(2048)*D*D)
_Static_assert((W)GRID*GRID % S == 0, "exact squared-distance conversion");
_Static_assert(GRID % (1<<21) == 0, "exact dyadic splits");

typedef struct {
    Interval f[3], j[3][3];
    I curvature;
} ReplayJet;

/* Each coordinate lies in [-1,1]. Thus |x-a| < 4 and every sum of
 * squared grid displacements is at most 12*GRID^2. The guard on m bounds
 * the sum of q/m^2 by 51200 since the total charge is less than 2.
 */
static void replay_jet(Vec p, I h, ReplayJet *jet) {
    const W unit = (W)GRID*GRID/S;
    EACH(k) {
        Interval v[3];
        W centre2 = 0, near2 = 0;
        FOR(i) {
            I x = p.x[i] - a[k].x[i]*(GRID/D);
            centre2 += sq(x);
            near2 += sq(narrow(maxw(0, mag(x)-h)));
            v[i] = (Interval){down((W)x*S, GRID), up((W)x*S, GRID)};
        }
        I m = down(near2, unit);
        require(m >= S/160);
        Interval minimum = {m, m};
        I z = q[k]*(S/D);
        Interval weight = {z, z};
        I l = ratio(ratio(weight, minimum), minimum).u;
        jet->curvature = narrow((W)jet->curvature + l);

        Interval b = {down(centre2, unit), up(centre2, unit)};
        Interval radius = {isqrt((W)b.l*S), isqrt((W)b.u*S)+1};
        Interval w = ratio(ratio(weight, b), radius);
        FOR(i) {
            jet->f[i] = plus(jet->f[i], times(w, v[i]));
            FOR(j) {
                Interval t = ratio(times(v[i], v[j]), b);
                I e = i == j ? S : 0;
                Interval g = {narrow(e - (W)3*t.u), narrow(e - (W)3*t.l)};
                jet->j[i][j] = plus(jet->j[i][j], times(w, g));
            }
        }
    }
}

/* Round a cofactor direction towards zero. The proof below checks the
 * resulting integer vector directly. The cap keeps cross products within
 * 2*10^32 and the normalisation gives |d_i| <= S.
 */
static Vec replay_direction(const ReplayJet *jet, int tag) {
    Vec d = {{0, 0, 0}};
    if (tag <= 3) {
        d.x[tag-1] = S;
        return d;
    }
    I x[2][3];
    for (int k = 0; k < 2; ++k) FOR(j) {
        Interval b = jet->j[(tag-4+1+k)%3][j];
        x[k][j] = narrow(((W)b.l + b.u)/2);
        require(mag(x[k][j]) <= 100*S);
    }
    W y[3], peak = 0;
    FOR(i) {
        int j = (i+1)%3, k = (i+2)%3;
        y[i] = (W)x[0][j]*x[1][k] - (W)x[0][k]*x[1][j];
        peak = maxw(peak, mag(y[i]));
    }
    FOR(i) d.x[i] = narrow(y[i]/(peak/S+1));
    return d;
}

/* With radius 1/n, the Taylor remainder is at most 9*L/n^2 per
 * component. The projections keep their integer scale until the final
 * comparison. All terms are below 30*S*2^63 < 3*10^34.
 */
static bool replay_sign(Vec p, I h, int tag) {
    ReplayJet jet = {0};
    replay_jet(p, h, &jet);
    Vec d = replay_direction(&jet, tag);
    W length = 0, slope = 0, gap = 0, n = GRID/h;
    FOR(i) length += mag(d.x[i]);
    for (int j = 0; j <= 3; ++j) {
        W lo = 0, hi = 0;
        FOR(i) {
            Interval t = j == 3 ? jet.f[i] : jet.j[i][j];
            I z = d.x[i];
            lo += (W)z*(z < 0 ? t.u : t.l);
            hi += (W)z*(z < 0 ? t.l : t.u);
        }
        if (j == 3) gap = maxw(lo, -hi);
        else slope += maxw(hi, -lo);
    }
    W remainder = 9*length*jet.curvature;
    return gap > (slope+n-1)/n + (remainder+n*n-1)/(n*n);
}

static bool replay_leaf(Vec p, I h, int tag) {
    if (tag <= 6) return replay_sign(p, h, tag);
    if (tag == 7) {
        EACH(k) {
            W far = 0;
            FOR(i) far += sq(narrow(mag(p.x[i] - a[k].x[i]*(GRID/D)) + h));
            if (far <= sq(GRID/8)) return true;
        }
    } else {
        for (int k = 0; k < N; ++k) {
            W far = 0;
            FOR(i) far = maxw(far, mag(p.x[i] - centres[k].x[i]*(GRID/D/D)) + h);
            if (far <= GRID/1000000) return true;
        }
    }
    return false;
}

static uint64_t tags[9], nodes;
static int max_depth;

static void replay_node(Vec p, I h, int depth) {
    int c = getchar();
    require(c >= '0' && c <= '8');
    ++tags[c-'0'];
    ++nodes;
    if (depth > max_depth) max_depth = depth;
    if (c != '0') {
        require(replay_leaf(p, h, c-'0'));
        return;
    }
    require(h > GRID/(1<<21) && h%2 == 0);
    for (int k = 7; k >= 0; --k) {
        Vec child_centre = p;
        FOR(i) child_centre.x[i] += (k & (4>>i)) ? h/2 : -h/2;
        replay_node(child_centre, h/2, depth+1);
    }
}

static void replay(void) {
    replay_node((Vec){{0, 0, 0}}, GRID, 0);
    require(getchar() == '\n' && getchar() == EOF && !ferror(stdin));
}

#undef GRID
