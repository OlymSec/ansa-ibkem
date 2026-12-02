#include "cpucycles.h"
#include "ansa_antrag_bridge.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef BENCH_WARMUP
#define BENCH_WARMUP 4U
#endif
#ifndef BENCH_VECTORS
#define BENCH_VECTORS 32U
#endif

typedef struct {
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint64_t total_attempts;
  uint64_t checksum;
} antrag_keygen_bench_stats;

static uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z;

  *state += 0x9E3779B97F4A7C15ULL;
  z = *state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static void bench_seed_fill(unsigned char seed[32], const uint32_t idx) {
  uint64_t state = 0xA0761D6478BD642FULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < 4; block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8; j++) {
      seed[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static uint64_t elapsed_ns(const struct timespec *start,
                           const struct timespec *end) {
  return (uint64_t)(end->tv_sec - start->tv_sec) * 1000000000ULL +
         (uint64_t)(end->tv_nsec - start->tv_nsec);
}

static uint64_t bench_checksum_accumulate(const ANSA1_MAT_32 *basis,
                                          const ANSA1_POLY_32 *h,
                                          const uint64_t attempts) {
  uint64_t acc = attempts * 0x9E3779B97F4A7C15ULL;

  acc ^= (uint32_t)basis->mat[0][0].poly[0];
  acc = (acc << 7) | (acc >> (64 - 7));
  acc ^= (uint32_t)basis->mat[0][1].poly[ANSA1_N / 2];
  acc = (acc << 11) | (acc >> (64 - 11));
  acc ^= (uint32_t)basis->mat[1][0].poly[ANSA1_N - 1];
  acc = (acc << 13) | (acc >> (64 - 13));
  acc ^= (uint32_t)basis->mat[1][1].poly[ANSA1_N / 3];
  acc = (acc << 17) | (acc >> (64 - 17));
  acc ^= (uint32_t)h->poly[0];
  acc = (acc << 19) | (acc >> (64 - 19));
  acc ^= (uint32_t)h->poly[ANSA1_N / 2];
  acc = (acc << 23) | (acc >> (64 - 23));
  acc ^= (uint32_t)h->poly[ANSA1_N - 1];
  return acc;
}

static int bench_run(antrag_keygen_bench_stats *stats) {
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  uint32_t i;

  memset(stats, 0, sizeof(*stats));

  for (i = 0; i < BENCH_WARMUP; i++) {
    ANSA1_MAT_32 basis;
    ANSA1_POLY_32 h;
    unsigned char seed[32];

    bench_seed_fill(seed, 0x80000000U + i);
    if (ansa1_antrag_keygen(&basis, &h, seed, NULL) != 0) {
      fprintf(stderr, "warmup failed at round %u\n", i);
      return 1;
    }
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < BENCH_VECTORS; i++) {
    ANSA1_MAT_32 basis;
    ANSA1_POLY_32 h;
    unsigned char seed[32];
    uint64_t attempts = 0;

    bench_seed_fill(seed, i);
    if (ansa1_antrag_keygen(&basis, &h, seed, &attempts) != 0) {
      fprintf(stderr, "keygen failed at vector %u\n", i);
      return 1;
    }
    stats->total_attempts += attempts;
    stats->checksum ^= bench_checksum_accumulate(&basis, &h, attempts);
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);

  stats->total_cycles = (unsigned long long)(c1 - c0);
  stats->total_ns = elapsed_ns(&t0, &t1);
  return 0;
}

int main(void) {
  antrag_keygen_bench_stats stats;
  double total_ms;
  double avg_us;
  double avg_cycles;
  double avg_attempts;

  printf("Antrag keygen benchmark:\n");
  printf("  warmup rounds   : %u\n", BENCH_WARMUP);
  printf("  measured rounds : %u\n", BENCH_VECTORS);

  if (bench_run(&stats) != 0) {
    return 1;
  }

  total_ms = (double)stats.total_ns / 1000000.0;
  avg_us = (double)stats.total_ns / (double)BENCH_VECTORS / 1000.0;
  avg_cycles = (double)stats.total_cycles / (double)BENCH_VECTORS;
  avg_attempts = (double)stats.total_attempts / (double)BENCH_VECTORS;
  printf("new_latte          total=%.3f ms avg=%.3f us total_cycles=%llu "
         "avg_cycles=%.2f avg_attempts=%.2f checksum=%016llx\n",
         total_ms, avg_us, stats.total_cycles, avg_cycles, avg_attempts,
         (unsigned long long)stats.checksum);
  return 0;
}
