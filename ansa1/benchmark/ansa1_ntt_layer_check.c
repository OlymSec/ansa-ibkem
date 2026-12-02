#include <stdint.h>
#include <stdio.h>

int ansa1_x86_avx2_ntt_layer_selftest(const char **failed_name,
                                      uint64_t *failed_len,
                                      uint64_t *failed_pos);

int main(void) {
  const char *failed_name = "unknown";
  uint64_t failed_len = 0;
  uint64_t failed_pos = 0;

  if (ansa1_x86_avx2_ntt_layer_selftest(&failed_name, &failed_len,
                                        &failed_pos) != 0) {
    fprintf(stderr,
            "ANSA1 NTT layer self-test: FAIL (%s, len=%llu, pos=%llu)\n",
            failed_name, (unsigned long long)failed_len,
            (unsigned long long)failed_pos);
    return 1;
  }

  printf("ANSA1 NTT layer self-test: PASS\n");
  return 0;
}
