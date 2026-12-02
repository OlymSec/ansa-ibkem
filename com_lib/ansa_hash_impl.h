#include "ansa_hash.h"

#ifdef ANSA_HASH_USE_LIGHT_HASH

#include <string.h>

#define ANSA_HASH_KECCAK_STATE_BITS 1600U
#define ANSA_HASH_SHA3_256_RATE_BYTES 136U
#define ANSA_HASH_SHA3_512_RATE_BYTES 72U
#define ANSA_HASH_SHAKE256_RATE_BYTES 136U
#define ANSA_HASH_SHA3_256_BYTES 32U
#define ANSA_HASH_SHA3_512_BYTES 64U

#ifndef ANSA_HASH_USE_COMPACT_KECCAK
static uint64_t ansa_hash_rotl64(uint64_t x, unsigned int n) {
  return (x << n) | (x >> (64U - n));
}

/* Fast Keccak-f[1600] permutation adapted from the local
 * SUPERCOP/TweetFIPS202-derived implementation. */
static void ansa_hash_keccakf1600(uint64_t state[25])
{
  static const uint64_t rc[24] = {
      UINT64_C(0x0000000000000001), UINT64_C(0x0000000000008082),
      UINT64_C(0x800000000000808a), UINT64_C(0x8000000080008000),
      UINT64_C(0x000000000000808b), UINT64_C(0x0000000080000001),
      UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008009),
      UINT64_C(0x000000000000008a), UINT64_C(0x0000000000000088),
      UINT64_C(0x0000000080008009), UINT64_C(0x000000008000000a),
      UINT64_C(0x000000008000808b), UINT64_C(0x800000000000008b),
      UINT64_C(0x8000000000008089), UINT64_C(0x8000000000008003),
      UINT64_C(0x8000000000008002), UINT64_C(0x8000000000000080),
      UINT64_C(0x000000000000800a), UINT64_C(0x800000008000000a),
      UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008080),
      UINT64_C(0x0000000080000001), UINT64_C(0x8000000080008008)};
  int round;

        uint64_t Aba, Abe, Abi, Abo, Abu;
        uint64_t Aga, Age, Agi, Ago, Agu;
        uint64_t Aka, Ake, Aki, Ako, Aku;
        uint64_t Ama, Ame, Ami, Amo, Amu;
        uint64_t Asa, Ase, Asi, Aso, Asu;
        uint64_t BCa, BCe, BCi, BCo, BCu;
        uint64_t Da, De, Di, Do, Du;
        uint64_t Eba, Ebe, Ebi, Ebo, Ebu;
        uint64_t Ega, Ege, Egi, Ego, Egu;
        uint64_t Eka, Eke, Eki, Eko, Eku;
        uint64_t Ema, Eme, Emi, Emo, Emu;
        uint64_t Esa, Ese, Esi, Eso, Esu;

        /* copyFromState(A, state) */
        Aba = state[ 0];
        Abe = state[ 1];
        Abi = state[ 2];
        Abo = state[ 3];
        Abu = state[ 4];
        Aga = state[ 5];
        Age = state[ 6];
        Agi = state[ 7];
        Ago = state[ 8];
        Agu = state[ 9];
        Aka = state[10];
        Ake = state[11];
        Aki = state[12];
        Ako = state[13];
        Aku = state[14];
        Ama = state[15];
        Ame = state[16];
        Ami = state[17];
        Amo = state[18];
        Amu = state[19];
        Asa = state[20];
        Ase = state[21];
        Asi = state[22];
        Aso = state[23];
        Asu = state[24];

        for( round = 0; round < 24; round += 2 )
        {
            /* prepareTheta */
            BCa = Aba^Aga^Aka^Ama^Asa;
            BCe = Abe^Age^Ake^Ame^Ase;
            BCi = Abi^Agi^Aki^Ami^Asi;
            BCo = Abo^Ago^Ako^Amo^Aso;
            BCu = Abu^Agu^Aku^Amu^Asu;

            /* thetaRhoPiChiIotaPrepareTheta(round, A, E) */
            Da = BCu^ansa_hash_rotl64(BCe, 1);
            De = BCa^ansa_hash_rotl64(BCi, 1);
            Di = BCe^ansa_hash_rotl64(BCo, 1);
            Do = BCi^ansa_hash_rotl64(BCu, 1);
            Du = BCo^ansa_hash_rotl64(BCa, 1);

            Aba ^= Da;
            BCa = Aba;
            Age ^= De;
            BCe = ansa_hash_rotl64(Age, 44);
            Aki ^= Di;
            BCi = ansa_hash_rotl64(Aki, 43);
            Amo ^= Do;
            BCo = ansa_hash_rotl64(Amo, 21);
            Asu ^= Du;
            BCu = ansa_hash_rotl64(Asu, 14);
            Eba =   BCa ^((~BCe)&  BCi );
            Eba ^= (uint64_t)rc[round];
            Ebe =   BCe ^((~BCi)&  BCo );
            Ebi =   BCi ^((~BCo)&  BCu );
            Ebo =   BCo ^((~BCu)&  BCa );
            Ebu =   BCu ^((~BCa)&  BCe );

            Abo ^= Do;
            BCa = ansa_hash_rotl64(Abo, 28);
            Agu ^= Du;
            BCe = ansa_hash_rotl64(Agu, 20);
            Aka ^= Da;
            BCi = ansa_hash_rotl64(Aka,  3);
            Ame ^= De;
            BCo = ansa_hash_rotl64(Ame, 45);
            Asi ^= Di;
            BCu = ansa_hash_rotl64(Asi, 61);
            Ega =   BCa ^((~BCe)&  BCi );
            Ege =   BCe ^((~BCi)&  BCo );
            Egi =   BCi ^((~BCo)&  BCu );
            Ego =   BCo ^((~BCu)&  BCa );
            Egu =   BCu ^((~BCa)&  BCe );

            Abe ^= De;
            BCa = ansa_hash_rotl64(Abe,  1);
            Agi ^= Di;
            BCe = ansa_hash_rotl64(Agi,  6);
            Ako ^= Do;
            BCi = ansa_hash_rotl64(Ako, 25);
            Amu ^= Du;
            BCo = ansa_hash_rotl64(Amu,  8);
            Asa ^= Da;
            BCu = ansa_hash_rotl64(Asa, 18);
            Eka =   BCa ^((~BCe)&  BCi );
            Eke =   BCe ^((~BCi)&  BCo );
            Eki =   BCi ^((~BCo)&  BCu );
            Eko =   BCo ^((~BCu)&  BCa );
            Eku =   BCu ^((~BCa)&  BCe );

            Abu ^= Du;
            BCa = ansa_hash_rotl64(Abu, 27);
            Aga ^= Da;
            BCe = ansa_hash_rotl64(Aga, 36);
            Ake ^= De;
            BCi = ansa_hash_rotl64(Ake, 10);
            Ami ^= Di;
            BCo = ansa_hash_rotl64(Ami, 15);
            Aso ^= Do;
            BCu = ansa_hash_rotl64(Aso, 56);
            Ema =   BCa ^((~BCe)&  BCi );
            Eme =   BCe ^((~BCi)&  BCo );
            Emi =   BCi ^((~BCo)&  BCu );
            Emo =   BCo ^((~BCu)&  BCa );
            Emu =   BCu ^((~BCa)&  BCe );

            Abi ^= Di;
            BCa = ansa_hash_rotl64(Abi, 62);
            Ago ^= Do;
            BCe = ansa_hash_rotl64(Ago, 55);
            Aku ^= Du;
            BCi = ansa_hash_rotl64(Aku, 39);
            Ama ^= Da;
            BCo = ansa_hash_rotl64(Ama, 41);
            Ase ^= De;
            BCu = ansa_hash_rotl64(Ase,  2);
            Esa =   BCa ^((~BCe)&  BCi );
            Ese =   BCe ^((~BCi)&  BCo );
            Esi =   BCi ^((~BCo)&  BCu );
            Eso =   BCo ^((~BCu)&  BCa );
            Esu =   BCu ^((~BCa)&  BCe );

            /* prepareTheta */
            BCa = Eba^Ega^Eka^Ema^Esa;
            BCe = Ebe^Ege^Eke^Eme^Ese;
            BCi = Ebi^Egi^Eki^Emi^Esi;
            BCo = Ebo^Ego^Eko^Emo^Eso;
            BCu = Ebu^Egu^Eku^Emu^Esu;

            /* thetaRhoPiChiIotaPrepareTheta(round+1, E, A) */
            Da = BCu^ansa_hash_rotl64(BCe, 1);
            De = BCa^ansa_hash_rotl64(BCi, 1);
            Di = BCe^ansa_hash_rotl64(BCo, 1);
            Do = BCi^ansa_hash_rotl64(BCu, 1);
            Du = BCo^ansa_hash_rotl64(BCa, 1);

            Eba ^= Da;
            BCa = Eba;
            Ege ^= De;
            BCe = ansa_hash_rotl64(Ege, 44);
            Eki ^= Di;
            BCi = ansa_hash_rotl64(Eki, 43);
            Emo ^= Do;
            BCo = ansa_hash_rotl64(Emo, 21);
            Esu ^= Du;
            BCu = ansa_hash_rotl64(Esu, 14);
            Aba =   BCa ^((~BCe)&  BCi );
            Aba ^= (uint64_t)rc[round+1];
            Abe =   BCe ^((~BCi)&  BCo );
            Abi =   BCi ^((~BCo)&  BCu );
            Abo =   BCo ^((~BCu)&  BCa );
            Abu =   BCu ^((~BCa)&  BCe );

            Ebo ^= Do;
            BCa = ansa_hash_rotl64(Ebo, 28);
            Egu ^= Du;
            BCe = ansa_hash_rotl64(Egu, 20);
            Eka ^= Da;
            BCi = ansa_hash_rotl64(Eka, 3);
            Eme ^= De;
            BCo = ansa_hash_rotl64(Eme, 45);
            Esi ^= Di;
            BCu = ansa_hash_rotl64(Esi, 61);
            Aga =   BCa ^((~BCe)&  BCi );
            Age =   BCe ^((~BCi)&  BCo );
            Agi =   BCi ^((~BCo)&  BCu );
            Ago =   BCo ^((~BCu)&  BCa );
            Agu =   BCu ^((~BCa)&  BCe );

            Ebe ^= De;
            BCa = ansa_hash_rotl64(Ebe, 1);
            Egi ^= Di;
            BCe = ansa_hash_rotl64(Egi, 6);
            Eko ^= Do;
            BCi = ansa_hash_rotl64(Eko, 25);
            Emu ^= Du;
            BCo = ansa_hash_rotl64(Emu, 8);
            Esa ^= Da;
            BCu = ansa_hash_rotl64(Esa, 18);
            Aka =   BCa ^((~BCe)&  BCi );
            Ake =   BCe ^((~BCi)&  BCo );
            Aki =   BCi ^((~BCo)&  BCu );
            Ako =   BCo ^((~BCu)&  BCa );
            Aku =   BCu ^((~BCa)&  BCe );

            Ebu ^= Du;
            BCa = ansa_hash_rotl64(Ebu, 27);
            Ega ^= Da;
            BCe = ansa_hash_rotl64(Ega, 36);
            Eke ^= De;
            BCi = ansa_hash_rotl64(Eke, 10);
            Emi ^= Di;
            BCo = ansa_hash_rotl64(Emi, 15);
            Eso ^= Do;
            BCu = ansa_hash_rotl64(Eso, 56);
            Ama =   BCa ^((~BCe)&  BCi );
            Ame =   BCe ^((~BCi)&  BCo );
            Ami =   BCi ^((~BCo)&  BCu );
            Amo =   BCo ^((~BCu)&  BCa );
            Amu =   BCu ^((~BCa)&  BCe );

            Ebi ^= Di;
            BCa = ansa_hash_rotl64(Ebi, 62);
            Ego ^= Do;
            BCe = ansa_hash_rotl64(Ego, 55);
            Eku ^= Du;
            BCi = ansa_hash_rotl64(Eku, 39);
            Ema ^= Da;
            BCo = ansa_hash_rotl64(Ema, 41);
            Ese ^= De;
            BCu = ansa_hash_rotl64(Ese, 2);
            Asa =   BCa ^((~BCe)&  BCi );
            Ase =   BCe ^((~BCi)&  BCo );
            Asi =   BCi ^((~BCo)&  BCu );
            Aso =   BCo ^((~BCu)&  BCa );
            Asu =   BCu ^((~BCa)&  BCe );
        }

        /* copyToState(state, A) */
        state[ 0] = Aba;
        state[ 1] = Abe;
        state[ 2] = Abi;
        state[ 3] = Abo;
        state[ 4] = Abu;
        state[ 5] = Aga;
        state[ 6] = Age;
        state[ 7] = Agi;
        state[ 8] = Ago;
        state[ 9] = Agu;
        state[10] = Aka;
        state[11] = Ake;
        state[12] = Aki;
        state[13] = Ako;
        state[14] = Aku;
        state[15] = Ama;
        state[16] = Ame;
        state[17] = Ami;
        state[18] = Amo;
        state[19] = Amu;
        state[20] = Asa;
        state[21] = Ase;
        state[22] = Asi;
        state[23] = Aso;
        state[24] = Asu;

}

#else
static uint64_t ansa_hash_rotl64(uint64_t x, unsigned int n) {
  return (x << n) | (x >> (64U - n));
}

/* Keccak-f[1600] constants and rho/pi schedule follow the compact
 * WOLFSSL_SHA3_SMALL path in ../wolfmldsa_sdk/src/sha3.c. */
static void ansa_hash_keccakf1600(uint64_t s[25]) {
  static const uint64_t rc[24] = {
      UINT64_C(0x0000000000000001), UINT64_C(0x0000000000008082),
      UINT64_C(0x800000000000808a), UINT64_C(0x8000000080008000),
      UINT64_C(0x000000000000808b), UINT64_C(0x0000000080000001),
      UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008009),
      UINT64_C(0x000000000000008a), UINT64_C(0x0000000000000088),
      UINT64_C(0x0000000080008009), UINT64_C(0x000000008000000a),
      UINT64_C(0x000000008000808b), UINT64_C(0x800000000000008b),
      UINT64_C(0x8000000000008089), UINT64_C(0x8000000000008003),
      UINT64_C(0x8000000000008002), UINT64_C(0x8000000000000080),
      UINT64_C(0x000000000000800a), UINT64_C(0x800000008000000a),
      UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008080),
      UINT64_C(0x0000000080000001), UINT64_C(0x8000000080008008)};
  static const unsigned int rotc[24] = {
      1U,  3U,  6U,  10U, 15U, 21U, 28U, 36U,
      45U, 55U, 2U,  14U, 27U, 41U, 56U, 8U,
      25U, 43U, 62U, 18U, 39U, 61U, 20U, 44U};
  static const unsigned int piln[24] = {
      10U, 7U,  11U, 17U, 18U, 3U, 5U,  16U,
      8U,  21U, 24U, 4U,  15U, 23U, 19U, 13U,
      12U, 2U,  20U, 14U, 22U, 9U, 6U,  1U};
  uint64_t bc[5];
  uint64_t t;
  uint64_t u;
  unsigned int round;
  unsigned int i;
  unsigned int j;

  for (round = 0; round < 24U; round++) {
    for (i = 0; i < 5U; i++) {
      bc[i] = s[i] ^ s[i + 5U] ^ s[i + 10U] ^ s[i + 15U] ^ s[i + 20U];
    }
    for (i = 0; i < 5U; i++) {
      t = bc[(i + 4U) % 5U] ^ ansa_hash_rotl64(bc[(i + 1U) % 5U], 1U);
      for (j = 0; j < 25U; j += 5U) {
        s[j + i] ^= t;
      }
    }

    t = s[1];
    for (i = 0; i < 24U; i++) {
      j = piln[i];
      u = s[j];
      s[j] = ansa_hash_rotl64(t, rotc[i]);
      t = u;
    }

    for (j = 0; j < 25U; j += 5U) {
      for (i = 0; i < 5U; i++) {
        bc[i] = s[j + i];
      }
      for (i = 0; i < 5U; i++) {
        s[j + i] ^= (~bc[(i + 1U) % 5U]) & bc[(i + 2U) % 5U];
      }
    }

    s[0] ^= rc[round];
  }
}
#endif

static uint64_t ansa_hash_load64(const unsigned char *x) {
  uint64_t r = 0;
  unsigned int i;

  for (i = 0; i < 8U; i++) {
    r |= ((uint64_t)x[i]) << (8U * i);
  }
  return r;
}

static void ansa_hash_store64(unsigned char *x, uint64_t u) {
  unsigned int i;

  for (i = 0; i < 8U; i++) {
    x[i] = (unsigned char)u;
    u >>= 8;
  }
}

static void ansa_hash_keccak_xor_bytes(KeccakWidth1600_SpongeInstance *sponge,
                                   size_t pos, const unsigned char *in,
                                   size_t len) {
  while (len != 0U && (pos & 7U) != 0U) {
    sponge->state[pos >> 3] ^= ((uint64_t)*in) << (8U * (pos & 7U));
    pos++;
    in++;
    len--;
  }
  while (len >= 8U) {
    sponge->state[pos >> 3] ^= ansa_hash_load64(in);
    pos += 8U;
    in += 8U;
    len -= 8U;
  }
  while (len != 0U) {
    sponge->state[pos >> 3] ^= ((uint64_t)*in) << (8U * (pos & 7U));
    pos++;
    in++;
    len--;
  }
}

static void ansa_hash_keccak_xor_byte(KeccakWidth1600_SpongeInstance *sponge,
                                  size_t pos, unsigned char in) {
  ansa_hash_keccak_xor_bytes(sponge, pos, &in, 1U);
}

static void ansa_hash_keccak_extract_bytes(
    const KeccakWidth1600_SpongeInstance *sponge, unsigned char *out,
    size_t pos, size_t len) {
  while (len != 0U && (pos & 7U) != 0U) {
    *out = (unsigned char)(sponge->state[pos >> 3] >> (8U * (pos & 7U)));
    pos++;
    out++;
    len--;
  }
  while (len >= 8U) {
    ansa_hash_store64(out, sponge->state[pos >> 3]);
    pos += 8U;
    out += 8U;
    len -= 8U;
  }
  while (len != 0U) {
    *out = (unsigned char)(sponge->state[pos >> 3] >> (8U * (pos & 7U)));
    pos++;
    out++;
    len--;
  }
}

int KeccakWidth1600_SpongeInitialize(KeccakWidth1600_SpongeInstance *sponge,
                                     unsigned int rate,
                                     unsigned int capacity) {
  if (sponge == NULL || rate == 0U || (rate & 7U) != 0U ||
      rate + capacity != ANSA_HASH_KECCAK_STATE_BITS) {
    return 1;
  }

  memset(sponge, 0, sizeof(*sponge));
  sponge->rate = (size_t)(rate >> 3);
  return 0;
}

int KeccakWidth1600_SpongeAbsorb(KeccakWidth1600_SpongeInstance *sponge,
                                 const unsigned char *data,
                                 size_t data_len) {
  if (sponge == NULL || (data == NULL && data_len != 0U) ||
      sponge->finalized) {
    return 1;
  }

  while (data_len != 0U) {
    size_t chunk;

    if (sponge->pos == 0U && data_len >= sponge->rate) {
      chunk = sponge->rate >> 3;
      while (chunk != 0U) {
        chunk--;
        sponge->state[chunk] ^= ansa_hash_load64(data + 8U * chunk);
      }
      ansa_hash_keccakf1600(sponge->state);
      data += sponge->rate;
      data_len -= sponge->rate;
      continue;
    }

    chunk = sponge->rate - sponge->pos;
    if (chunk > data_len) {
      chunk = data_len;
    }
    ansa_hash_keccak_xor_bytes(sponge, sponge->pos, data, chunk);
    sponge->pos += chunk;
    data += chunk;
    data_len -= chunk;
    if (sponge->pos == sponge->rate) {
      ansa_hash_keccakf1600(sponge->state);
      sponge->pos = 0;
    }
  }
  return 0;
}

int KeccakWidth1600_SpongeAbsorbLastFewBits(
    KeccakWidth1600_SpongeInstance *sponge, unsigned char delimited_data) {
  if (sponge == NULL || sponge->finalized) {
    return 1;
  }

  ansa_hash_keccak_xor_byte(sponge, sponge->pos, delimited_data);
  if ((delimited_data & 0x80U) != 0U && sponge->pos == sponge->rate - 1U) {
    ansa_hash_keccakf1600(sponge->state);
  }
  ansa_hash_keccak_xor_byte(sponge, sponge->rate - 1U, 0x80U);
  ansa_hash_keccakf1600(sponge->state);
  sponge->pos = 0;
  sponge->finalized = 1;
  return 0;
}

int KeccakWidth1600_SpongeSqueeze(KeccakWidth1600_SpongeInstance *sponge,
                                  unsigned char *out, size_t out_len) {
  if (sponge == NULL || (out == NULL && out_len != 0U) ||
      !sponge->finalized) {
    return 1;
  }

  while (out_len != 0U) {
    size_t chunk;

    if (sponge->pos == sponge->rate) {
      ansa_hash_keccakf1600(sponge->state);
      sponge->pos = 0;
    }
    chunk = sponge->rate - sponge->pos;
    if (chunk > out_len) {
      chunk = out_len;
    }
    ansa_hash_keccak_extract_bytes(sponge, out, sponge->pos, chunk);
    sponge->pos += chunk;
    out += chunk;
    out_len -= chunk;
  }
  return 0;
}

static int ansa_hash_keccak_hash(unsigned char *out, size_t out_len,
                                 const unsigned char *in, size_t in_len,
                                 unsigned int rate_bytes,
                                 unsigned char delimited_data) {
  KeccakWidth1600_SpongeInstance sponge;

  if (out == NULL || (in == NULL && in_len != 0U)) {
    return 1;
  }
  if (KeccakWidth1600_SpongeInitialize(
          &sponge, rate_bytes << 3,
          ANSA_HASH_KECCAK_STATE_BITS - (rate_bytes << 3)) != 0 ||
      KeccakWidth1600_SpongeAbsorb(&sponge, in, in_len) != 0 ||
      KeccakWidth1600_SpongeAbsorbLastFewBits(&sponge, delimited_data) != 0 ||
      KeccakWidth1600_SpongeSqueeze(&sponge, out, out_len) != 0) {
    return 1;
  }
  memset(&sponge, 0, sizeof(sponge));
  return 0;
}

int SHA3_256(unsigned char *out, const unsigned char *in, size_t in_len) {
  return ansa_hash_keccak_hash(out, ANSA_HASH_SHA3_256_BYTES, in, in_len,
                               ANSA_HASH_SHA3_256_RATE_BYTES, 0x06U);
}

int SHA3_512(unsigned char *out, const unsigned char *in, size_t in_len) {
  return ansa_hash_keccak_hash(out, ANSA_HASH_SHA3_512_BYTES, in, in_len,
                               ANSA_HASH_SHA3_512_RATE_BYTES, 0x06U);
}

int SHAKE256(unsigned char *out, size_t out_len, const unsigned char *in,
             size_t in_len) {
  return ansa_hash_keccak_hash(out, out_len, in, in_len,
                               ANSA_HASH_SHAKE256_RATE_BYTES, 0x1FU);
}

#endif
