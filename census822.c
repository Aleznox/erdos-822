/* Erdős #822 census: distinct values <= N of n+phi(n), n+sigma(n),
 * n+tau(n), n+omega(n), for n >= 1 (values > N ignored; n+f(n) > n
 * for phi/sigma/tau, and n+omega(n) >= n with equality only at n=1,
 * so scanning n <= N is complete for values <= N).
 * Segmented factorisation; each thread owns its four bitmaps.
 * Usage: ./census822 N [block] [threads]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

static uint64_t Nglob;
static int nthreads;
static uint8_t **bitmaps; /* [thread][4][bytes] flattened per thread */

static void mark(int tid, int which, uint64_t v) {
    if (v > Nglob || v == 0) return;
    size_t bytes = (size_t)((Nglob + 8) / 8);
    uint8_t *bm = bitmaps[tid] + (size_t)which * bytes;
    bm[v >> 3] |= (uint8_t)(1u << (v & 7));
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s N [block] [threads]\n", argv[0]); return 1; }
    uint64_t N = strtoull(argv[1], NULL, 10);
    uint64_t BLOCK = argc > 2 ? strtoull(argv[2], NULL, 10) : (1u << 20);
    nthreads = argc > 3 ? atoi(argv[3]) : 4;
    Nglob = N;
    omp_set_num_threads(nthreads);

    /* primes up to sqrt(N) */
    uint64_t LIM = (uint64_t)sqrt((double)N) + 1;
    uint8_t *comp = calloc(LIM + 1, 1);
    uint32_t *primes = malloc((LIM + 1) * sizeof(uint32_t));
    int np = 0;
    for (uint64_t i = 2; i <= LIM; i++) if (!comp[i]) {
        primes[np++] = (uint32_t)i;
        if (i * i <= LIM) for (uint64_t j = i * i; j <= LIM; j += i) comp[j] = 1;
    }

    size_t bytes = (size_t)((N + 8) / 8);
    bitmaps = malloc(nthreads * sizeof(uint8_t *));
    for (int t = 0; t < nthreads; t++) {
        bitmaps[t] = calloc(4 * bytes, 1);
        if (!bitmaps[t]) { fprintf(stderr, "oom bitmaps\n"); return 1; }
    }

    double t0 = omp_get_wtime();
    uint64_t nblocks = (N + BLOCK - 1) / BLOCK;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint32_t *rem = malloc(BLOCK * sizeof(uint32_t));
        uint32_t *phi = malloc(BLOCK * sizeof(uint32_t));
        uint64_t *sig = malloc(BLOCK * sizeof(uint64_t));
        uint16_t *tau = malloc(BLOCK * sizeof(uint16_t));
        uint8_t *omg = malloc(BLOCK);
        #pragma omp for schedule(dynamic, 4)
        for (uint64_t b = 0; b < nblocks; b++) {
            uint64_t lo = b * BLOCK + 1;
            uint64_t hi = lo + BLOCK - 1; if (hi > N) hi = N;
            uint64_t m = hi - lo + 1;
            for (uint64_t i = 0; i < m; i++) {
                rem[i] = (uint32_t)(lo + i);
                phi[i] = (uint32_t)(lo + i);
                sig[i] = 1; tau[i] = 1; omg[i] = 0;
            }
            for (int pi = 0; pi < np; pi++) {
                uint32_t p = primes[pi];
                if ((uint64_t)p * p > hi && p > hi) break;
                uint64_t start = (lo + p - 1) / p * (uint64_t)p;
                for (uint64_t x = start; x <= hi; x += p) {
                    uint64_t i = x - lo;
                    if (rem[i] % p != 0) continue; /* cannot happen, safety */
                    int e = 0;
                    while (rem[i] % p == 0) { rem[i] /= p; e++; }
                    phi[i] = phi[i] / p * (p - 1);
                    uint64_t geom = 1, pw = 1;
                    for (int k = 0; k < e; k++) { pw *= p; geom += pw; }
                    sig[i] *= geom;
                    tau[i] *= (uint16_t)(e + 1);
                    omg[i]++;
                }
            }
            for (uint64_t i = 0; i < m; i++) {
                uint64_t n = lo + i;
                if (rem[i] > 1) {
                    uint32_t q = rem[i];
                    phi[i] = phi[i] / q * (q - 1);
                    sig[i] *= (uint64_t)q + 1;
                    tau[i] *= 2;
                    omg[i]++;
                }
                if (n == 1) phi[i] = 1;
                mark(tid, 0, n + phi[i]);
                mark(tid, 1, n + sig[i]);
                mark(tid, 2, n + tau[i]);
                mark(tid, 3, n + omg[i]);
            }
        }
        free(rem); free(phi); free(sig); free(tau); free(omg);
    }
    double t1 = omp_get_wtime();

    /* merge thread bitmaps into thread 0 */
    for (int t = 1; t < nthreads; t++)
        for (size_t i = 0; i < 4 * bytes; i++) bitmaps[0][i] |= bitmaps[t][i];

    const char *names[4] = {"phi", "sigma", "tau", "omega"};
    printf("N=%llu block=%llu threads=%d seconds=%.2f\n",
           (unsigned long long)N, (unsigned long long)BLOCK, nthreads, t1 - t0);
    /* checkpoints: powers of 10 up to N, plus N itself */
    uint64_t ck[16]; int nck = 0;
    for (uint64_t c = 1000; c <= N; c *= 10) ck[nck++] = c;
    if (nck == 0 || ck[nck - 1] != N) ck[nck++] = N;

    for (int w = 0; w < 4; w++) {
        uint8_t *bm = bitmaps[0] + (size_t)w * bytes;
        uint64_t count = 0, run = 0, best = 0, best_end = 0;
        int ci = 0;
        for (uint64_t v = 1; v <= N; v++) {
            if (bm[v >> 3] & (1u << (v & 7))) { count++; run = 0; }
            else { run++; if (run > best) { best = run; best_end = v; } }
            if (ci < nck && v == ck[ci]) {
                printf("%s checkpoint=%llu count=%llu longest_missing=%llu ending=%llu\n",
                       names[w], (unsigned long long)v, (unsigned long long)count,
                       (unsigned long long)best, (unsigned long long)best_end);
                ci++;
            }
        }
        /* FNV-1a hash of bitmap bytes covering 1..N */
        uint64_t h = 1469598103934665603ULL;
        for (size_t i = 0; i < bytes; i++) { h ^= bm[i]; h *= 1099511628211ULL; }
        printf("%s final count=%llu longest_missing=%llu ending=%llu fnv1a=%016llx\n",
               names[w], (unsigned long long)count, (unsigned long long)best,
               (unsigned long long)best_end, (unsigned long long)h);
    }
    return 0;
}
