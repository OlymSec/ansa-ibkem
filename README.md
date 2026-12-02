# ANSA-IBKEM host implementation

This repository accompanies *ANSA-IBKEM: Practical Quantum-Safe Identity-Based Key Encapsulation via Annular NTRU Trapdoors and Standardized PQC Arithmetic Reuse*. It contains the C implementations of ANSA-IBKEM1 and ANSA-IBKEM2, including master-key generation, identity-key extraction, encapsulation, decapsulation, and the host benchmarks for Section 6.3, Table 11.

| Directory | Ring degree | Compression $(d_u,d_v)$ | Compressed ciphertext body |
|---|---:|---:|---:|
| `ansa1/` | 1024 | (21,4) | 3,200 bytes |
| `ansa2/` | 2048 | (23,5) | 7,168 bytes |

Both use modulus 8,380,417 and BCH(511,384,29). The serialized ciphertext includes an additional one-byte configuration header.

## Build on 64-bit Linux

**XKCP is an external dependency.** Set `XKCP_DIR` to the absolute path of an XKCP build directory containing `libXKCP.a` and `libXKCP.a.headers/` for your host architecture. The paper used XKCP’s generic64 implementation. [XKCP](https://github.com/XKCP/XKCP)

The host build also uses GNU Make, GCC, Python 3, and development packages for GMP, MPFR, MPC, and OpenSSL. The ARM64 host build uses the included SIMDe headers.

```sh
export XKCP_DIR=/absolute/path/to/XKCP/bin/generic64
make -j4
make check
./ansa1/ansa1_ibkem_bench --csv
./ansa2/ansa_ibkem_bench --csv
```

On Linux ARM64 the default build uses the AArch64 NEON Montgomery NTT and the June 2026 full-correction BCH decoder. Set `ANSA1_NTT_MONT_AARCH64=0 ANSA2_NTT_MONT_AARCH64=0` on the make command line to select the portable transform.

Each benchmark reports operations per second for key generation, extraction, and raw and compressed encapsulation and decapsulation. The default is two ten-second repetitions per operation. Decapsulation uses a prepared identity-key context and verifies the resulting shared keys.

## Decapsulation measurements

`benchmarks/timings.csv` contains the follow-up ARM64 measurements comparing the two ciphertext formats. Times are nanoseconds per decapsulation. Rows marked `baseline` give whole-operation timings. Rows marked `profile` include ciphertext unpacking, polynomial decryption and BCH decoding, fallback hashing, and the re-encryption comparison. There are ten paired repetitions of 4,096 calls per format. These archived phase measurements used the portable transform. Table 11 reports aggregate throughput.

`benchmarks/profiling.patch` contains the instrumentation and timing driver used for the follow-up. In a scratch copy, apply its benchmark-driver hunks for a baseline run. Apply the KEM hunks and enable `PHASE_TIMERS` for the instrumented run.

```sh
export ANSA1_NTT_MONT_AARCH64=0 ANSA2_NTT_MONT_AARCH64=0
git apply --include='ansa*/benchmark/*' benchmarks/profiling.patch
make clean && make -j4
./ansa1/ansa1_ibkem_bench
./ansa2/ansa_ibkem_bench
git apply --include='ansa*/ansa_kem.c' benchmarks/profiling.patch
make clean && make -j4 CFLAGS_EXTRA=-DPHASE_TIMERS
./ansa1/ansa1_ibkem_bench
./ansa2/ansa_ibkem_bench
```

This release selects the paper’s compression widths and uses the July 9 ciphertext codec correction for re-encryption checks, including full-width rounding on the 2048 line. The retained phase timings predate that codec correction.
