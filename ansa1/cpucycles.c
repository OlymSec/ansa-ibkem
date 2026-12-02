#include "cpucycles.h"

long long ansa1_cpucycles() {
  unsigned long long result;

#if defined(__x86_64__) || defined(__i386__)
  asm volatile(".byte 15;.byte 49;shlq $32,%%rdx;orq %%rdx,%%rax"
               : "=a"(result)::"%rdx");
#elif defined(__aarch64__)
  asm volatile("mrs %0, cntvct_el0" : "=r"(result));
#else
  result = 0;
#endif

  return result;
}
