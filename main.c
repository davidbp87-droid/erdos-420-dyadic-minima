// Erdős #420 finite census: F_C(n)=tau((n+h)!)/tau(n!), h=floor((ln n)^C),
// C=1,2,3, n<=N (default 5e7). Dyadic minima/maxima/means of log F_C.
// log tau(t!) is accumulated via logR[t]=log(tau(t!)/tau((t-1)!))
//   = sum_{p|t} log((e_p(t-1)+v_p(t)+1)/(e_p(t-1)+1)),
// computed by segmented factorisation; Kahan-compensated prefix sums are
// kept in a circular buffer (window h<=~5600 << buffer 16384).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static long long h_of(int C, long long n) {
    double v = log((double)n);
    if (C == 2) v = v * v;
    else if (C == 3) v = v * v * v;
    return (long long)floor(v);
}

int main(int argc, char **argv) {
    long long N = argc > 1 ? atoll(argv[1]) : 50000000LL;
    const char *outpath = argc > 2 ? argv[2] : "data/dyadic.csv";
    long long TMAX = N + h_of(3, N) + 2;
    int SQ = (int)sqrt((double)TMAX) + 1;
    char *comp = calloc(SQ + 1, 1);
    int *primes = malloc(sizeof(int) * (SQ + 1)); int np = 0;
    for (int i = 2; i <= SQ; i++) if (!comp[i]) {
        primes[np++] = i;
        if (1LL * i * i <= SQ) for (int j = i*i; j <= SQ; j += i) comp[j] = 1;
    }
    const long long BLOCK = 1 << 20;
    uint32_t *rem = malloc(sizeof(uint32_t) * BLOCK);
    double *acc = malloc(sizeof(double) * BLOCK);
    const int BUF = 16384, MASK = BUF - 1;
    double *prefix = calloc(BUF, sizeof(double));
    if (!rem || !acc || !prefix) return 1;
    // stats[C][k]: dyadic block [2^k,2^{k+1})
    double mn[4][32], mx[4][32], sum[4][32] = {{0}};
    long long argmn[4][32] = {{0}}, argmx[4][32] = {{0}}, cnt[32] = {0};
    long long cnt_lt2[4] = {0};
    for (int C = 1; C <= 3; C++) for (int k = 0; k < 32; k++) { mn[C][k] = 1e100; mx[C][k] = -1e100; }
    long long next_n[4] = {0, 3, 3, 3};
    double kahan_sum = 0, kahan_c = 0;
    prefix[1 & MASK] = 0; // log tau(1!)
    for (long long L = 2; L <= TMAX; L += BLOCK) {
        long long R = L + BLOCK - 1; if (R > TMAX) R = TMAX;
        long long sz = R - L + 1;
        for (long long i = 0; i < sz; i++) { rem[i] = (uint32_t)(L + i); acc[i] = 0; }
        for (int i = 0; i < np; i++) {
            long long p = primes[i];
            long long start = p * p;
            long long first = (L + p - 1) / p * p;
            if (first > start) start = first;
            for (long long m = start; m <= R; m += p) {
                uint32_t *r = &rem[m - L];
                int v = 0;
                while (*r % p == 0) { *r /= (uint32_t)p; v++; }
                long long q = (m - 1) / p, e = q;
                while (q >= p) { q /= p; e += q; }
                acc[m - L] += log1p((double)v / (double)(e + 1));
            }
        }
        for (long long t = L; t <= R; t++) {
            double logR = acc[t - L];
            if (rem[t - L] > 1) {
                long long P = rem[t - L];
                long long e = (t - 1) / P;
                logR += log1p(1.0 / (double)(e + 1));
            }
            double y = logR - kahan_c;
            double tmp = kahan_sum + y;
            kahan_c = (tmp - kahan_sum) - y;
            kahan_sum = tmp;
            prefix[t & MASK] = kahan_sum;
            for (int C = 1; C <= 3; C++) {
                while (next_n[C] <= N && next_n[C] + h_of(C, next_n[C]) == t) {
                    long long n = next_n[C];
                    double logF = prefix[t & MASK] - prefix[n & MASK];
                    int k = 63 - __builtin_clzll(n);
                    if (C == 1) cnt[k]++;
                    sum[C][k] += logF;
                    if (logF < mn[C][k]) { mn[C][k] = logF; argmn[C][k] = n; }
                    if (logF > mx[C][k]) { mx[C][k] = logF; argmx[C][k] = n; }
                    /* Tolerance: at n=3, F=2 exactly for C=1,2,3, but floating
                       logF can fall just below log(2); do not count it. */
                    if (logF < log(2.0) - 1e-9) cnt_lt2[C]++;
                    next_n[C]++;
                }
            }
        }
    }
    FILE *out = fopen(outpath, "w"); if (!out) return 1;
    fprintf(out, "C,lo,hi_exclusive,count,min_logF,argmin,max_logF,argmax,mean_logF\n");
    printf("N=%lld\n", N);
    for (int C = 1; C <= 3; C++) {
        printf("C=%d count_F_lt_2=%lld\n", C, cnt_lt2[C]);
        for (int k = 0; k < 32; k++) if (cnt[k]) {
            long long lo = 1LL << k, hi = lo << 1; if (hi > N + 1) hi = N + 1;
            if (lo < 3) lo = 3;
            fprintf(out, "%d,%lld,%lld,%lld,%.15f,%lld,%.15f,%lld,%.15f\n",
                    C, lo, hi, cnt[k], mn[C][k], argmn[C][k], mx[C][k], argmx[C][k],
                    sum[C][k] / cnt[k]);
            printf("C=%d dyadic [%lld,%lld) min_logF=%.12f argmin=%lld min_F=%.6f "
                   "max_logF=%.12f argmax=%lld mean_logF=%.12f\n",
                   C, lo, hi, mn[C][k], argmn[C][k], exp(mn[C][k]),
                   mx[C][k], argmx[C][k], sum[C][k] / cnt[k]);
        }
    }
    fclose(out);
    return 0;
}
