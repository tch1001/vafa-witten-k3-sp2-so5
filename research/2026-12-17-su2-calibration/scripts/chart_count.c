/* Finite-field counts for the local chart of the Higgs stack at a polystable sheaf I (x) C^2
 * on a K3 surface (rank 2, trivial determinant), Ext^1(I,I) = C^(2n).
 *
 *   x = (x_1..x_2n) in sl_2^(2n),   mu(x) = sum_k [x_(2k-1), x_(2k)],   Phi in sl_2,
 *   f(x,Phi) = tr(Phi mu(x)),   Crit f = { mu(x) = 0, [Phi, x_i] = 0 for all i }.
 *
 * usage:  chart_count brute p n     every (x,Phi) enumerated from the definition (n = 1: any p; n = 2: p <= 5)
 *         chart_count fib   p n     the same numbers by fibring over Phi and over lines (p up to 23;
 *                                   the nullcone columns only for p <= 13, else -1)
 * output: one line  "p n N0 A B  A00 B00  A0n B0n  A0s B0s  A0t B0t  Anil Bnil  XNIL  MF"
 *   N0   = #{x : mu(x) = 0}
 *   A    = #Crit f(F_p),   B = #{(x,Phi,l) : (x,Phi) in Crit f, l a line of F_p^2 kept by Phi and by all x_i}
 *   the fibre over the polystable point (x in the nullcone), split by type:
 *   00 : x = 0, Phi = 0        0n : x = 0, Phi nilpotent nonzero
 *   0s : x = 0, Phi split semisimple      0t : x = 0, Phi nonsplit semisimple
 *   nil: x != 0 in the nullcone (all x_i in one nilpotent line), any Phi with (x,Phi) critical
 *   XNIL = number of x != 0 in the nullcone;  MF = #{(x,Phi) : f = 1}  (brute mode when cheap, else -1)
 * sl_2 element [[a,b],[c,-a]] is the triple (a,b,c).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int p;
typedef struct { int a, b, c; } E;
static inline int md(ll v) { int r = (int)(v % p); return r < 0 ? r + p : r; }
static inline E comm(E x, E y) {
    E r; r.a = md(x.b * y.c - y.b * x.c); r.b = md(2 * (x.a * y.b - y.a * x.b)); r.c = md(2 * (x.c * y.a - y.c * x.a)); return r; }
static inline int iszero(E x) { return x.a == 0 && x.b == 0 && x.c == 0; }
static inline int code(E x) { return (x.a * p + x.b) * p + x.c; }
static E dec(int k) { E r; r.c = k % p; k /= p; r.b = k % p; r.a = k / p; return r; }
/* line index m in 0..p: m < p is the span of (1,m), m = p is the span of (0,1) */
static inline int keeps(E x, int m) { return m == p ? x.b == 0 : md((ll)x.c - 2LL * x.a * m - (ll)x.b * m % p * m) == 0; }
static inline int nilon(E x, int m) { return keeps(x, m) && (m == p ? x.a == 0 : md(x.a + (ll)x.b * m) == 0); }
static inline int disc(E x) { return md((ll)x.a * x.a + (ll)x.b * x.c); }   /* -det */
static int issquare[64];
static inline int trf(E phi, E m) { return md(2LL * phi.a * m.a + (ll)phi.b * m.c + (ll)phi.c * m.b); }  /* tr(Phi m) */

/* #{x in elts^(2n) : mu(x) = 0}: commutators of all pairs of elts are tabulated, then convolved n times */
static ll *g_cnt, *g_cur, *g_nxt; static int *g_sc, *g_s1, *g_s2;
static ll count_mu0(const int *elts, int ne, int n) {
    int q3 = p * p * p, nsc = 0, n1 = 0, n2 = 0;
    for (int i = 0; i < ne; i++) { E xi = dec(elts[i]);
        for (int j = 0; j < ne; j++) { int c = code(comm(xi, dec(elts[j]))); if (!g_cnt[c]) g_sc[nsc++] = c; g_cnt[c]++; } }
    g_cur[0] = 1; g_s1[n1++] = 0;
    for (int k = 0; k < n; k++) {
        n2 = 0;
        for (int i = 0; i < n1; i++) { E u = dec(g_s1[i]); ll cu = g_cur[g_s1[i]];
            for (int j = 0; j < nsc; j++) { E v = dec(g_sc[j]); E s = { md(u.a + v.a), md(u.b + v.b), md(u.c + v.c) }; int c = code(s);
                if (!g_nxt[c]) g_s2[n2++] = c; g_nxt[c] += cu * g_cnt[g_sc[j]]; } }
        for (int i = 0; i < n1; i++) g_cur[g_s1[i]] = 0;
        ll *t = g_cur; g_cur = g_nxt; g_nxt = t; int *ts = g_s1; g_s1 = g_s2; g_s2 = ts; n1 = n2;
    }
    ll r = g_cur[0];
    for (int i = 0; i < n1; i++) g_cur[g_s1[i]] = 0;
    for (int j = 0; j < nsc; j++) g_cnt[g_sc[j]] = 0;
    (void)q3; return r;
}

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    int brute = !strcmp(argv[1], "brute"); p = atoi(argv[2]); int n = atoi(argv[3]); int d = 2 * n;
    int q3 = p * p * p; memset(issquare, 0, sizeof issquare);
    for (int i = 1; i < p; i++) issquare[(i * i) % p] = 1;
    ll N0 = 0, A = 0, B = 0, S[5][2], XNIL = 0, MF = -1; memset(S, 0, sizeof S);
    if (brute) {
        ll tot = 1; for (int i = 0; i < d; i++) tot *= q3;
        int domf = tot * q3 < 3000000000LL;            /* the level set f = 1 is counted only when that is cheap */
        if (domf) MF = 0;
        E x[4]; int idx[4] = {0, 0, 0, 0};
        for (ll t = 0; t < tot; t++) {
            ll u = t; for (int i = 0; i < d; i++) { idx[i] = (int)(u % q3); u /= q3; x[i] = dec(idx[i]); }
            E m = {0, 0, 0};
            for (int k = 0; k < n; k++) { E c = comm(x[2 * k], x[2 * k + 1]); m.a = md(m.a + c.a); m.b = md(m.b + c.b); m.c = md(m.c + c.c); }
            if (!iszero(m)) { if (domf) for (int f = 0; f < q3; f++) if (trf(dec(f), m) == 1) MF++; continue; }
            N0++;
            int x0 = 1; for (int i = 0; i < d; i++) if (idx[i]) x0 = 0;
            int nul = 0;                                   /* x in the nullcone: a line on which every x_i is nilpotent */
            for (int l = 0; l <= p && !nul; l++) { int ok = 1; for (int i = 0; i < d && ok; i++) ok = nilon(x[i], l); nul = ok; }
            if (nul && !x0) XNIL++;
            for (int f = 0; f < q3; f++) {
                E phi = dec(f); int ok = 1;
                for (int i = 0; i < d && ok; i++) ok = iszero(comm(phi, x[i]));
                if (!ok) continue;
                A++;
                int fl = 0;
                for (int l = 0; l <= p; l++) { int k2 = keeps(phi, l); for (int i = 0; i < d && k2; i++) k2 = keeps(x[i], l); fl += k2; }
                B += fl;
                if (!nul) continue;
                int ty;
                if (!x0) ty = 4; else if (f == 0) ty = 0; else { int dd = disc(phi); ty = dd == 0 ? 1 : (issquare[dd] ? 2 : 3); }
                S[ty][0]++; S[ty][1] += fl;
            }
        }
    } else {
        /* N0, and every other count of tuples with mu = 0, by convolution of commutator counts */
        g_cnt = calloc(q3, sizeof(ll)); g_cur = calloc(q3, sizeof(ll)); g_nxt = calloc(q3, sizeof(ll));
        g_sc = malloc(q3 * sizeof(int)); g_s1 = malloc(q3 * sizeof(int)); g_s2 = malloc(q3 * sizeof(int));
        int *all = malloc(q3 * sizeof(int)); for (int i = 0; i < q3; i++) all[i] = i;
        N0 = count_mu0(all, q3, n);
        /* fibre over Phi != 0: x in Z(Phi)^(2n) with mu = 0; Z(Phi) found by a scan of sl_2 */
        int *Z = malloc(q3 * sizeof(int));
        A = N0;
        for (int f = 1; f < q3; f++) {
            E phi = dec(f); int nz = 0;
            for (int i = 0; i < q3; i++) if (iszero(comm(phi, dec(i)))) Z[nz++] = i;
            A += count_mu0(Z, nz, n);
            int dd = disc(phi); int ty = dd == 0 ? 1 : (issquare[dd] ? 2 : 3);
            S[ty][0] += 1;                                  /* x = 0 */
            int fl = 0; for (int l = 0; l <= p; l++) fl += keeps(phi, l);
            S[ty][1] += fl;
        }
        S[0][0] = 1; S[0][1] = p + 1;
        /* flags: for each line l, x in b_l^(2n) with mu = 0 and Phi in b_l commuting with x */
        int *Bl = malloc(q3 * sizeof(int));
        int strata = p <= 13;                               /* the nullcone enumeration is done for p <= 13 only */
        if (!strata) { S[4][0] = S[4][1] = -1; XNIL = -1; }
        for (int l = 0; l <= p; l++) {
            int nb = 0; for (int i = 0; i < q3; i++) if (keeps(dec(i), l)) Bl[nb++] = i;
            B += count_mu0(Bl, nb, n);                      /* Phi = 0 */
            for (int fi = 0; fi < nb; fi++) { if (Bl[fi] == 0) continue; E phi = dec(Bl[fi]);
                int nz = 0; for (int i = 0; i < nb; i++) if (iszero(comm(phi, dec(Bl[i])))) Z[nz++] = Bl[i];
                B += count_mu0(Z, nz, n); }
            if (!strata) continue;
            /* nullcone points on this line: x_i in the nilpotent line n_l, x != 0; critical Phi are searched in the
               centraliser of the first nonzero entry and tested against every entry */
            int nn = 0; int *Nl = (int *)malloc(q3 * sizeof(int));
            for (int i = 0; i < q3; i++) if (nilon(dec(i), l)) Nl[nn++] = i;
            ll tot = 1; for (int i = 0; i < d; i++) tot *= nn;
            /* centraliser of each element of the nilpotent line, by a scan of sl_2 */
            int *zc = (int *)malloc((size_t)nn * q3 * sizeof(int)); int zn[64];
            for (int k = 0; k < nn; k++) { zn[k] = 0; for (int f = 0; f < q3; f++) if (iszero(comm(dec(f), dec(Nl[k])))) zc[(size_t)k * q3 + zn[k]++] = f; }
            for (ll t = 1; t < tot; t++) { ll u = t; E xx[4]; int first = -1, firstk = -1;
                for (int i = 0; i < d; i++) { int k = (int)(u % nn); xx[i] = dec(Nl[k]); u /= nn; if (first < 0 && !iszero(xx[i])) { first = i; firstk = k; } }
                XNIL++;
                int fk = firstk, nz = zn[fk]; int *Zk = zc + (size_t)fk * q3;
                for (int fi = 0; fi < nz; fi++) { E phi = dec(Zk[fi]); int ok = 1; for (int i = 0; i < d && ok; i++) ok = iszero(comm(phi, xx[i]));
                    if (!ok) continue;
                    S[4][0]++;
                    for (int l2 = 0; l2 <= p; l2++) { int k2 = keeps(phi, l2); for (int i = 0; i < d && k2; i++) k2 = keeps(xx[i], l2); S[4][1] += k2; } } }
            free(Nl); free(zc);
        }
    }
    printf("%d %d %lld %lld %lld", p, n, N0, A, B);
    for (int t = 0; t < 5; t++) printf(" %lld %lld", S[t][0], S[t][1]);
    printf(" %lld %lld\n", XNIL, MF);
    return 0;
}
