#include "ansa_antrag_bridge.h"
#include "param.h"

#include <stdio.h>

int main(void) {
  if (ansa2_antrag_sampler_selfcheck() != 0) {
    fprintf(stderr, "Antrag sampler self-check failed (Qs=2^%d)\n", ANSA_QS_LOG);
    return 1;
  }

  printf("Antrag sampler self-check: PASS (Qs=2^%d, R=%.2f)\n",
         ANSA_QS_LOG, (double)ANSA2_ANTRAG_R);
  return 0;
}
