// Count transversals of the Cayley table of Z_n (n odd, n <= 31): A006717 / A003111.
// T = sum_{R,S subseteq Z_n} (-1)^{|R|+|S|} prod_{j} #{r in R : r+j in S}
// (Ryser inclusion-exclusion over rows R, nested inclusion-exclusion over the symbol set S.)
// R is reduced modulo the affine group x -> u x + t (u a unit), with orbit weights.
// S is enumerated in Gray-code order with incremental column counts c[j] and a zero counter.
// Arithmetic: exact mod 2^64 and mod P = 2^61-1 (CRT gives the exact value for |T| < 2^124).
// Usage: trans n nthreads checkpoint_file   (resumable; prints total when all orbits done)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>
#endif

typedef unsigned __int128 u128;
static const uint64_t P = (1ULL << 61) - 1;
static inline uint64_t mulP(uint64_t a, uint64_t b) {
  u128 z = (u128)a * b; uint64_t lo = (uint64_t)(z & P), hi = (uint64_t)(z >> 61);
  uint64_t r = lo + hi; if (r >= P) r -= P; return r;
}
static inline uint64_t addP(uint64_t a, uint64_t b) { uint64_t r = a + b; if (r >= P) r -= P; return r; }
static inline uint64_t subP(uint64_t a, uint64_t b) { return a >= b ? a - b : a + P - b; }

static int n; static uint32_t MASK;
static int units[32], nu;
static uint32_t multab[32][4][256];
static uint32_t *reps; static uint32_t *repw; static long nreps;
static uint64_t *res64, *resP; static unsigned char *done;
static long next_idx; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static FILE *ck; static long ndone;
static time_t t0;

static inline uint32_t mulmap(int ui, uint32_t R) {
  return multab[ui][0][R & 255] | multab[ui][1][(R >> 8) & 255] | multab[ui][2][(R >> 16) & 255] | multab[ui][3][(R >> 24) & 255];
}
static inline uint32_t rot(uint32_t m, int t) { return t ? (((m << t) | (m >> (n - t))) & MASK) : m; }

// returns stabilizer size if R is the minimum of its affine orbit, else 0
static int canon(uint32_t R) {
  int stab = 0;
  for (int ui = 0; ui < nu; ui++) {
    uint32_t m = mulmap(ui, R);
    for (int t = 0; t < n; t++) { uint32_t im = rot(m, t); if (im < R) return 0; if (im == R) stab++; }
  }
  return stab;
}

typedef struct { uint32_t lo, hi; long cnt; uint32_t *buf; uint32_t *wb; } scanarg;
static void *scan(void *a_) {
  scanarg *a = a_; long c = 0; long cap = 1 << 16; a->buf = malloc(cap * 4); a->wb = malloc(cap * 4);
  long G = (long)nu * n;
  for (uint32_t R = a->lo; R < a->hi; R++) {
    int s = canon(R); if (!s) continue;
    if (c == cap) { cap *= 2; a->buf = realloc(a->buf, cap * 4); a->wb = realloc(a->wb, cap * 4); }
    a->buf[c] = R; a->wb[c] = (uint32_t)(G / s); c++;
  }
  a->cnt = c; return 0;
}


static uint32_t *nk; static uint8_t *nkw; static uint8_t *nkpc; static long nnk; static long pcstart[34];
static void gen_necklaces(void) {
  // FKM algorithm: binary necklaces of length n; weight = period p (class size)
  long cap = (1L << n) / n * 2 + 1024; nk = malloc(cap * 4); nkw = malloc(cap); nkpc = malloc(cap); nnk = 0;
  int a[40]; for (int i = 0; i <= n; i++) a[i] = 0;
  int i = 1;
  // iterative FKM (Ruskey): generates prenecklaces in lex order; necklace iff n % p == 0
  int p = 1;
  for (;;) {
    if (n % p == 0) { uint32_t S = 0; int pc = 0; for (int t = 1; t <= n; t++) if (a[t]) { S |= 1u << (t - 1); pc++; }
      if (nnk == cap) { cap *= 2; nk = realloc(nk, cap * 4); nkw = realloc(nkw, cap); nkpc = realloc(nkpc, cap); }
      nk[nnk] = S; nkw[nnk] = (uint8_t)p; nkpc[nnk] = (uint8_t)pc; nnk++; }
    // next prenecklace
    i = n; while (i > 0 && a[i] == 1) i--;
    if (i == 0) break;
    a[i] = 1; for (int t = i + 1; t <= n; t++) a[t] = a[t - i];
    p = i;
  }
}
static void sort_necklaces(void) {
  long cnt[34] = {0}; for (long q = 0; q < nnk; q++) cnt[nkpc[q]]++;
  pcstart[0] = 0; for (int p = 1; p <= n + 1; p++) pcstart[p] = pcstart[p - 1] + cnt[p - 1];
  uint32_t *a = malloc(nnk * 4); uint8_t *w = malloc(nnk), *pc = malloc(nnk); long pos[34]; memcpy(pos, pcstart, sizeof pos);
  for (long q = 0; q < nnk; q++) { long d = pos[nkpc[q]]++; a[d] = nk[q]; w[d] = nkw[q]; pc[d] = nkpc[q]; }
  free(nk); free(nkw); free(nkpc); nk = a; nkw = w; nkpc = pc;
}
// sR^n >= 2^127 means the u128 product of the n column counts (each <= sR) could overflow
static int isbig(int sR) { u128 v = 1; for (int j = 0; j < n; j++) { if (v > ((u128)1 << 127) / (unsigned)sR) return 1; v *= (unsigned)sR; } return 0; }
static void do_rep(long idx) {
  uint32_t R = reps[idx]; int sR = __builtin_popcount(R);
  uint64_t a64 = 0, aP = 0; int big = isbig(sR);
  int need = (n + sR - 1) / sR; long s0 = pcstart[need];
  int rl[32], k = 0; for (int x = 0; x < n; x++) if (R >> x & 1) rl[k++] = x;
  for (long s = s0; s < nnk; s++) {
    int pc = nkpc[s];
    { // fast coverage pre-check: every j must have R & rot(S,j) != 0  <=>  OR_r rot(S,-r) covers all positions
      uint32_t S = nk[s]; uint64_t D2 = (uint64_t)S | ((uint64_t)S << n); uint32_t cov = 0;
      for (int q = 0; q < k; q++) cov |= (uint32_t)(D2 >> rl[q]);
      if ((cov & MASK) != MASK) continue; }
    uint64_t D = (uint64_t)nk[s] | ((uint64_t)nk[s] << n);
    uint64_t w = nkw[s], p64, pP; int ok = 1;
    if (!big) {
      u128 prod = 1;
      for (int j = 0; j < n; j++) { uint32_t cj = __builtin_popcount(R & (uint32_t)(D >> j) & MASK); if (!cj) { ok = 0; break; } prod *= cj; }
      if (!ok) continue;
      p64 = (uint64_t)prod * w; pP = mulP((uint64_t)(prod % P), w);
    } else { // product may reach 2^128: reduce mod 2^64 and mod P separately
      uint64_t q64 = 1, qP = 1;
      for (int j = 0; j < n; j++) { uint32_t cj = __builtin_popcount(R & (uint32_t)(D >> j) & MASK); if (!cj) { ok = 0; break; } q64 *= cj; qP = mulP(qP, cj); }
      if (!ok) continue;
      p64 = q64 * w; pP = mulP(qP, w);
    }
    if ((pc + sR) & 1) { a64 -= p64; aP = subP(aP, pP); } else { a64 += p64; aP = addP(aP, pP); }
  }
  uint64_t w = repw[idx];
  res64[idx] = a64 * w; resP[idx] = mulP(aP, w % P);
}

static void *worker(void *arg) {
  (void)arg;
  for (;;) {
    long idx;
    pthread_mutex_lock(&mu);
    while (next_idx < nreps && done[next_idx]) next_idx++;
    idx = next_idx < nreps ? next_idx++ : -1;
    pthread_mutex_unlock(&mu);
    if (idx < 0) break;
    do_rep(idx);
    pthread_mutex_lock(&mu);
    done[idx] = 1; ndone++;
    fprintf(ck, "%ld %llu %llu v2\n", idx, (unsigned long long)res64[idx], (unsigned long long)resP[idx]); fflush(ck);
    if (ndone % 200 == 0) { double el = difftime(time(0), t0); fprintf(stderr, "[%ld/%ld] %.0fs\n", ndone, nreps, el); }
    pthread_mutex_unlock(&mu);
  }
  return 0;
}

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s n nthreads checkpoint\n", argv[0]); return 1; }
#ifdef _WIN32
  SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED);
#endif
  n = atoi(argv[1]); int nt = atoi(argv[2]); const char *ckf = argv[3];
  MASK = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
  nu = 0; for (int u = 1; u < n; u++) { int a = u, b = n; while (b) { int t = a % b; a = b; b = t; } if (a == 1) units[nu++] = u; }
  for (int ui = 0; ui < nu; ui++) for (int byte = 0; byte < 4; byte++) for (int v = 0; v < 256; v++) {
    uint32_t img = 0; for (int bit = 0; bit < 8; bit++) if (v >> bit & 1) { int x = byte * 8 + bit; if (x < n) img |= 1u << ((units[ui] * x) % n); }
    multab[ui][byte][v] = img; }
  t0 = time(0);
  // enumerate orbit representatives in parallel
  pthread_t th[256]; scanarg sa[256]; uint32_t top = MASK; // R from 1..MASK (R=0 contributes 0)
  uint64_t span = ((uint64_t)top + nt) / nt;
  for (int i = 0; i < nt; i++) { uint64_t lo = 1 + (uint64_t)i * span, hi = lo + span; if (hi > (uint64_t)top + 1) hi = (uint64_t)top + 1; if (lo > hi) lo = hi;
    sa[i].lo = (uint32_t)lo; sa[i].hi = (uint32_t)hi; pthread_create(&th[i], 0, scan, &sa[i]); }
  nreps = 0; for (int i = 0; i < nt; i++) { pthread_join(th[i], 0); nreps += sa[i].cnt; }
  reps = malloc(nreps * 4); repw = malloc(nreps * 4); long o = 0; uint64_t wsum = 0;
  for (int i = 0; i < nt; i++) { memcpy(reps + o, sa[i].buf, sa[i].cnt * 4); memcpy(repw + o, sa[i].wb, sa[i].cnt * 4); o += sa[i].cnt; }
  for (long i = 0; i < nreps; i++) wsum += repw[i];
  fprintf(stderr, "n=%d units=%d reps=%ld weightsum=%llu (expect %llu) scan %.0fs\n", n, nu, nreps, (unsigned long long)wsum, (unsigned long long)top, difftime(time(0), t0));
  if (wsum != top) { fprintf(stderr, "orbit weight check FAILED\n"); return 2; }
  gen_necklaces(); sort_necklaces(); { uint64_t ws=0; for(long q=0;q<nnk;q++) ws+=nkw[q]; fprintf(stderr,"necklaces=%ld weightsum=%llu (expect %llu)\n",nnk,(unsigned long long)ws,(unsigned long long)(1ULL<<n)); if(ws!=(1ULL<<n)){fprintf(stderr,"necklace check FAILED\n");return 2;} }
  res64 = calloc(nreps, 8); resP = calloc(nreps, 8); done = calloc(nreps, 1);
  // resume
  FILE *in = fopen(ckf, "r"); long redo = 0; if (in) { char line[256]; while (fgets(line, sizeof line, in)) { long idx; unsigned long long a, b; char tag[8] = ""; int f = sscanf(line, "%ld %llu %llu %7s", &idx, &a, &b, tag); if (f < 3) continue; if (idx < 0 || idx >= nreps || done[idx]) continue;
      if (isbig(__builtin_popcount(reps[idx])) && strcmp(tag, "v2")) { redo++; continue; } /* old-version line for a rep that could overflow: recompute */
      done[idx] = 1; res64[idx] = a; resP[idx] = b; ndone++; } fclose(in); }
  fprintf(stderr, "ignored %ld pre-fix checkpoint lines for overflow-prone reps\n", redo);
  fprintf(stderr, "resumed %ld done\n", ndone);
  ck = fopen(ckf, "a");
  for (int i = 0; i < nt; i++) pthread_create(&th[i], 0, worker, 0);
  for (int i = 0; i < nt; i++) pthread_join(th[i], 0);
  fclose(ck);
  if (ndone < nreps) { fprintf(stderr, "incomplete\n"); return 3; }
  uint64_t T64 = 0, TP = 0; for (long i = 0; i < nreps; i++) { T64 += res64[i]; TP = addP(TP, resP[i]); }
  // CRT: T = T64 + 2^64 * m, with T == TP mod P
  uint64_t two64modP = mulP(1ULL << 32, 1ULL << 32); // 2^64 mod P
  uint64_t inv = 1, base = two64modP, e = P - 2; while (e) { if (e & 1) inv = mulP(inv, base); base = mulP(base, base); e >>= 1; }
  uint64_t m = mulP(subP(TP, T64 % P), inv);
  u128 T = (u128)T64 + ((u128)m << 64);
  char buf[64]; int L = 0; u128 v = T; if (!v) buf[L++] = '0'; while (v) { buf[L++] = '0' + (int)(v % 10); v /= 10; }
  printf("n=%d reps=%ld T_mod2^64=%llu T_modP=%llu T=", n, nreps, (unsigned long long)T64, (unsigned long long)TP);
  for (int i = L - 1; i >= 0; i--) putchar(buf[i]);
  printf("  T/n=");
  // T divisible by n: print T/n
  u128 q = T / (unsigned)n; L = 0; v = q; if (!v) buf[L++] = '0'; while (v) { buf[L++] = '0' + (int)(v % 10); v /= 10; }
  for (int i = L - 1; i >= 0; i--) putchar(buf[i]);
  printf("  rem=%u time=%.0fs\n", (unsigned)(T % (unsigned)n), difftime(time(0), t0));
  return 0;
}
