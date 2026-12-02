/* Adapted from Intel® Advanced Encryption Standard (Intel® AES) Instructions
 * Set - Rev 3.01
 * https://software.intel.com/sites/default/files/article/165683/aes-wp-2012-09-22-v01.pdf
 */

#include "fastrandombytes.h"
#include <stdint.h>
#include <string.h>

#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L) && \
    !defined(__STDC_NO_THREADS__)
#define ANSA1_THREAD_LOCAL _Thread_local
#else
#define ANSA1_THREAD_LOCAL __thread
#endif

#if 0

#else

#include "ansa_hash.h"

static ANSA1_THREAD_LOCAL KeccakWidth1600_SpongeInstance shake256_state;

#define ANSA1_RNG_BUF_SIZE 1024U

static ANSA1_THREAD_LOCAL unsigned char ansa1_rng_buf[ANSA1_RNG_BUF_SIZE];
static ANSA1_THREAD_LOCAL size_t ansa1_rng_buf_pos = ANSA1_RNG_BUF_SIZE;	

void ansa1_fastrandombytes_setseed(const unsigned char *randomness, const int rlen)
{
	KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
	KeccakWidth1600_SpongeAbsorb(&shake256_state, randomness, rlen);
	KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);
	ansa1_rng_buf_pos = ANSA1_RNG_BUF_SIZE;	
}

void ansa1_fastrandombytes_reset(void) {
  memset(&shake256_state, 0, sizeof(shake256_state));
  memset(ansa1_rng_buf, 0, sizeof(ansa1_rng_buf));
  ansa1_rng_buf_pos = ANSA1_RNG_BUF_SIZE;  
}

void ansa1_fastrandombytes_refill()
{
	KeccakWidth1600_SpongeSqueeze(&shake256_state, ansa1_rng_buf, ANSA1_RNG_BUF_SIZE);
	ansa1_rng_buf_pos = 0;
}

void ansa1_fastrandombytes(uint8_t *buf, unsigned long long n) {
  while (n > 0) {
    size_t chunk;

    if (ansa1_rng_buf_pos == ANSA1_RNG_BUF_SIZE) {
      ansa1_fastrandombytes_refill();
    }
    chunk = ANSA1_RNG_BUF_SIZE - ansa1_rng_buf_pos;
    if (chunk > n) {
      chunk = n;
    }
    memcpy(buf, ansa1_rng_buf + ansa1_rng_buf_pos, chunk);
    ansa1_rng_buf_pos += chunk;
    buf += chunk;
    n -= chunk;
  }
}

#endif
