#include "cpucycles.h"
#include "kgc.h"
#include "ansa_antrag_bridge.h"
#include "id2poly.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#define EXTRACT_WARMUP 4U
#define EXTRACT_ROUNDS 64U
#define EXTRACT_ID_COUNT 16U

typedef struct {
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint64_t checksum;
} antrag_extract_bench_stats;

static uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z;

  *state += 0x9E3779B97F4A7C15ULL;
  z = *state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static void fill_seed32(unsigned char seed[32], const uint32_t idx) {
  uint64_t state = 0x6A09E667F3BCC909ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < 4; block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8; j++) {
      seed[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static void fill_extract_seed(
    unsigned char seed[ANSA2_ANTRAG_EXTRACT_SEED_BYTES], const uint32_t idx) {
  uint64_t state = 0x6A09E667F3BCC909ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < (ANSA2_ANTRAG_EXTRACT_SEED_BYTES / 8U); block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8; j++) {
      seed[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static void fill_id(unsigned char id[32], const uint32_t idx) {
  uint64_t state = 0x243F6A8885A308D3ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < 4; block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8; j++) {
      id[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static uint64_t elapsed_ns(const struct timespec *start,
                           const struct timespec *end) {
  return (uint64_t)(end->tv_sec - start->tv_sec) * 1000000000ULL +
         (uint64_t)(end->tv_nsec - start->tv_nsec);
}

static void print_bench_result(const char *name,
                               const antrag_extract_bench_stats *stats) {
  const double total_ms = (double)stats->total_ns / 1000000.0;
  const double avg_us =
      (double)stats->total_ns / (double)EXTRACT_ROUNDS / 1000.0;
  const double avg_cycles =
      (double)stats->total_cycles / (double)EXTRACT_ROUNDS;

  printf("%-18s total=%.3f ms avg=%.3f us total_cycles=%llu avg_cycles=%.2f "
         "checksum=%016llx\n",
         name, total_ms, avg_us, stats->total_cycles, avg_cycles,
         (unsigned long long)stats->checksum);
}

static int prepare_bases(ANSA2_MAT_32 bases[2], ANSA2_POLY_32 h[2]) {
  unsigned char seed[32];
  uint32_t i;

  for (i = 0; i < 2; i++) {
    fill_seed32(seed, 0x1000U + i);
    if (ansa2_antrag_keygen(&bases[i], &h[i], seed, NULL) != 0) {
      fprintf(stderr, "ansa2_antrag_keygen failed for basis %u\n", i);
      return 1;
    }
  }
  return 0;
}

static int prepare_id_polys(ANSA2_POLY_32 a_ibe[2][EXTRACT_ID_COUNT],
                            const ANSA2_POLY_32 h[2]) {
  unsigned char id[32];
  uint32_t i;
  uint32_t basis_idx;

  for (i = 0; i < EXTRACT_ID_COUNT; i++) {
    fill_id(id, i);
    for (basis_idx = 0; basis_idx < 2U; basis_idx++) {
      if (ansa2_id2poly(&a_ibe[basis_idx][i], &h[basis_idx], NULL, id,
                        sizeof(id)) != 0) {
        fprintf(stderr, "ansa2_id2poly failed at basis=%u id=%u\n",
                basis_idx, i);
        return 1;
      }
    }
  }
  return 0;
}

static uint64_t checksum_ibe(const ANSA2_POLY_32 *t) {
  uint64_t acc = 0x9E3779B97F4A7C15ULL;

  acc ^= (uint32_t)t->poly[0];
  acc = (acc << 7) | (acc >> (64 - 7));
  acc ^= (uint32_t)t->poly[ANSA2_N / 2];
  acc = (acc << 11) | (acc >> (64 - 11));
  acc ^= (uint32_t)t->poly[ANSA2_N - 1];
  return acc;
}

static int run_ibe_bench(const char *name, const ANSA2_MAT_32 *bases,
                         const uint32_t basis_count,
                         const ANSA2_POLY_32 a_ibe[2][EXTRACT_ID_COUNT],
                         antrag_extract_bench_stats *stats) {
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  uint32_t i;
  unsigned char seed[ANSA2_ANTRAG_EXTRACT_SEED_BYTES];
  ANSA2_POLY_32 t;

  memset(stats, 0, sizeof(*stats));
  for (i = 0; i < EXTRACT_WARMUP; i++) {
    fill_extract_seed(seed, 0x2000U + i);
    if (ansa2_antrag_extract_ibe_poly(&t, &bases[0],
                                       &a_ibe[0][i % EXTRACT_ID_COUNT],
                                       seed) != 0) {
      fprintf(stderr, "%s warmup failed\n", name);
      return 1;
    }
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa2_cpucycles();
  for (i = 0; i < EXTRACT_ROUNDS; i++) {
    fill_extract_seed(seed, 0x3000U + i);
    if (ansa2_antrag_extract_ibe_poly(&t, &bases[i % basis_count],
                                       &a_ibe[i % basis_count][i % EXTRACT_ID_COUNT],
                                       seed) != 0) {
      fprintf(stderr, "%s failed at round %u\n", name, i);
      return 1;
    }
    stats->checksum ^= checksum_ibe(&t);
  }
  c1 = ansa2_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);

  stats->total_cycles = (unsigned long long)(c1 - c0);
  stats->total_ns = elapsed_ns(&t0, &t1);
  print_bench_result(name, stats);
  return 0;
}

int main(void) {
  ANSA2_MAT_32 bases[2];
  ANSA2_POLY_32 h[2];
  ANSA2_POLY_32 a_ibe[2][EXTRACT_ID_COUNT];
  antrag_extract_bench_stats stats;

  printf("Antrag extract benchmark:\n");
  printf("  warmup rounds   : %u\n", EXTRACT_WARMUP);
  printf("  measured rounds : %u\n", EXTRACT_ROUNDS);
  printf("  id variants     : %u\n", EXTRACT_ID_COUNT);

  if (prepare_bases(bases, h) != 0 || prepare_id_polys(a_ibe, h) != 0) {
    return 1;
  }

  if (run_ibe_bench("ibe_hot_cache", bases, 1U, a_ibe, &stats) != 0) {
    return 1;
  }
  if (run_ibe_bench("ibe_cold_cache", bases, 2U, a_ibe, &stats) != 0) {
    return 1;
  }
  return 0;
}
