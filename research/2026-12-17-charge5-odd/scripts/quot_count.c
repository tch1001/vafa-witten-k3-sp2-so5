/* Brute-force point counts over F_p for the defect strata of the odd class (17 Dec 2026).
 * Usage: quot_count MODE p FORM      MODE in {O, D, A, C},  FORM in {s, n} (split / anisotropic plane P)
 *   O  one defect (charge 4):        alpha in P^3 = P(W^* (x) P)
 *   D  two defects at two points:    (alpha, beta) in P^3 x P^3
 *   A  two defects at one point, Q = k^2:        planes, as 2x4 matrices in reduced row echelon form
 *   C  two defects at one point, Q curvilinear with fixed direction: i = (row1; row2), N v2 = v1
 * Columns of i are ordered (f1 w1, f1 w2, f2 w1, f2 w2); f1, f2 isotropic (split) or g = diag(1, -delta).
 * Output: one line per class "key N F N1": N = semistable points, F = (point, rational equality flag) pairs,
 *         N1 = points with exactly one such flag.
 * Key digits: sub, rankI, c==0, S==0, T in C.N   (modes A, C);  number of vanishing moment maps (O, D).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static long p, delta; static int split;
static unsigned long long cntN[64], cntF[64], cnt1[64];
static long md(long x){ x %= p; if (x < 0) x += p; return x; }
static long nonres(void){ for (long d = 2; d < p; d++){ long e = 1; for (long k = 0; k < (p-1)/2; k++) e = e*d % p; if (e == p-1) return d; } return -1; }
/* classify a framing i = (r1; r2) (rows = v1, v2 components), nil = 1 if N = E12 acts (mode C) */
static void classify(const long *r1, const long *r2, int nil){
    long a1 = r1[0], b1 = r1[1], a2 = r2[0], b2 = r2[1];       /* I1 rows (a1,b1),(a2,b2) */
    long c1 = r1[2], e1 = r1[3], c2 = r2[2], e2 = r2[3];       /* I2 rows (c1,e1),(c2,e2) */
    int z1 = !(a1|b1|a2|b2), z2 = !(c1|e1|c2|e2);
    long d1 = md(a1*b2 - b1*a2), d2 = md(c1*e2 - e1*c2);
    long m11 = md(a1*e1 - b1*c1), m12 = md(a1*e2 - b1*c2), m21 = md(a2*e1 - b2*c1), m22 = md(a2*e2 - b2*c2);
    long mu = md(m12 - m21);
    int nflag = 0;
    if (split){
        if (z1 || z2) return;                                   /* a destabilising Lagrangian S_0 (x) L */
        if (nil){ if (!(a2|b2)) nflag++; if (!(c2|e2)) nflag++; }
        else    { if (d1 == 0) nflag++; if (d2 == 0) nflag++; }
    }
    long c = split ? mu : md(delta*d1 - d2);
    int sub = split ? (d1 != 0 || d2 != 0) : !(md(delta*d1 + d2) == 0 && mu == 0);
    /* rank of the 4x2 matrix (I1; I2): 2 unless all 2x2 minors vanish */
    int rk2 = (d1 || d2 || m11 || m12 || m21 || m22);
    int S0 = (md(2*m11) == 0 && md(m12 + m21) == 0 && md(2*m22) == 0);
    int TN = nil ? (md(m12 + m21) == 0 && m22 == 0) : 0;
    int key = (sub << 4) | (rk2 << 3) | ((c == 0) << 2) | (S0 << 1) | TN;
    cntN[key]++; cntF[key] += nflag; cnt1[key] += (nflag == 1);
}
static void next_proj(long *v, int n, int *done){              /* iterate normalised vectors of P^{n-1} */
    /* v has first nonzero entry 1; advance lexicographically */
    int piv = 0; while (piv < n && v[piv] == 0) piv++;
    for (int k = n-1; k > piv; k--){ if (v[k] < p-1){ v[k]++; return; } v[k] = 0; }
    if (piv == 0){ *done = 1; return; }
    v[piv] = 0; v[piv-1] = 1;
}
int main(int argc, char **argv){
    if (argc < 4) return 1;
    char mode = argv[1][0]; p = atol(argv[2]); split = (argv[3][0] == 's'); delta = nonres();
    memset(cntN, 0, sizeof cntN); memset(cntF, 0, sizeof cntF); memset(cnt1, 0, sizeof cnt1);
    if (mode == 'O' || mode == 'D'){
        long al[4] = {0,0,0,1}; int da = 0;
        while (!da){
            long ma = md(al[0]*al[3] - al[1]*al[2]);
            int a1z = !(al[0]|al[1]), a2z = !(al[2]|al[3]);
            if (mode == 'O'){
                if (!(split && (a1z || a2z))){ cntN[ma == 0]++; }
            } else {
                long be[4] = {0,0,0,1}; int db = 0;
                while (!db){
                    long mb = md(be[0]*be[3] - be[1]*be[2]);
                    int b1z = !(be[0]|be[1]), b2z = !(be[2]|be[3]);
                    if (!(split && ((a1z && b1z) || (a2z && b2z)))){
                        int key = (ma == 0) + (mb == 0);
                        cntN[key]++;
                        if (split){ int nf = (a1z != b1z) + (a2z != b2z); cntF[key] += nf; cnt1[key] += (nf == 1); }
                    }
                    next_proj(be, 4, &db);
                }
            }
            next_proj(al, 4, &da);
        }
    } else if (mode == 'A'){
        for (int i = 0; i < 4; i++) for (int j = i+1; j < 4; j++){
            int f1[4], n1 = 0, f2[4], n2 = 0;
            for (int k = i+1; k < 4; k++) if (k != j) f1[n1++] = k;
            for (int k = j+1; k < 4; k++) f2[n2++] = k;
            long tot = 1; for (int k = 0; k < n1+n2; k++) tot *= p;
            for (long t = 0; t < tot; t++){
                long r1[4] = {0,0,0,0}, r2[4] = {0,0,0,0}; long u = t;
                r1[i] = 1; r2[j] = 1;
                for (int k = 0; k < n1; k++){ r1[f1[k]] = u % p; u /= p; }
                for (int k = 0; k < n2; k++){ r2[f2[k]] = u % p; u /= p; }
                classify(r1, r2, 0);
            }
        }
    } else if (mode == 'C'){
        long r2[4] = {0,0,0,1}; int d2 = 0;
        while (!d2){
            int piv = 0; while (r2[piv] == 0) piv++;
            int fr[3], nf = 0; for (int k = 0; k < 4; k++) if (k != piv) fr[nf++] = k;
            long r1[4] = {0,0,0,0};
            for (long x = 0; x < p; x++){ r1[fr[0]] = x;
              for (long y = 0; y < p; y++){ r1[fr[1]] = y;
                for (long z = 0; z < p; z++){ r1[fr[2]] = z; classify(r1, r2, 1); } } }
            next_proj(r2, 4, &d2);
        }
    }
    for (int k = 0; k < 64; k++) if (cntN[k]) printf("%d %llu %llu %llu\n", k, cntN[k], cntF[k], cnt1[k]);
    return 0;
}
