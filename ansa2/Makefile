CC ?= gcc
AR ?= ar
RANLIB ?= ranlib
PYTHON ?= python3

ANSA2_HASH_IMPL ?= xkcp
ANSA2_POWER_HARDEN_EXTRACT ?= 0
ANSA2_EM_HARDEN_EXTRACT ?= 0
ANSA2_ANTRAG_XI ?= 0.9
ANSA2_NTT_MONTGOMERY ?= 1
ANSA2_NTT_DUAL_SHARED_RHS ?= $(if $(filter 1,$(ANSA2_NTT_MONTGOMERY)),1,0)
# Use the NEON Montgomery transform in native Linux ARM64 builds.
ANSA2_NTT_MONT_AARCH64 ?= $(if $(and $(filter Linux,$(shell uname -s)),$(filter aarch64 arm64,$(ARCH)),$(filter 1,$(ANSA2_NTT_MONTGOMERY))),1,0)
ANSA2_NTT_MONT_AARCH64_CONVERT ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_NTT_LAYERS ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_FIRST ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_LAYERS ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_SCALE ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_MUL_FIRST ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_NTT_LEN4 ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_NTT_LEN2 ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_NTT_LEN1 ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_LEN2 ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE ?= $(ANSA2_NTT_MONT_AARCH64)
ANSA2_NTT_MONT_X86_AVX2 ?= 0
ANSA2_NTT_PLANTARD_X86_AVX2 ?= 0
ARCH ?= $(shell uname -m)

ANTRAG_BRIDGE_DIR ?= kgc_opt
ANTRAG_BRIDGE_NAME := $(notdir $(ANTRAG_BRIDGE_DIR))

CFLAGS ?= -O3 -march=native -Wall
CFLAGS += -DANSA_LIB -funroll-loops -fPIC
CFLAGS += -DANSA2_ANTRAG_XI=$(ANSA2_ANTRAG_XI)
CFLAGS += $(CFLAGS_EXTRA)
CFLAGS += -I. -I$(ANTRAG_BRIDGE_DIR) -Ibenchmark

ifeq ($(strip $(ANTRAG_BRIDGE_NAME)),kgc_opt)
  CFLAGS += -DANSA2_ANTRAG_OPT_KGC=1
endif

ifeq ($(strip $(ANSA2_POWER_HARDEN_EXTRACT)),1)
  CFLAGS += -DANSA2_ANTRAG_POWER_HARDEN_EXTRACT=1
else ifneq ($(strip $(ANSA2_POWER_HARDEN_EXTRACT)),0)
  $(error ANSA2_POWER_HARDEN_EXTRACT must be 0 or 1)
endif
ifeq ($(strip $(ANSA2_EM_HARDEN_EXTRACT)),1)
  CFLAGS += -DANSA2_ANTRAG_EM_HARDEN_EXTRACT=1
else ifneq ($(strip $(ANSA2_EM_HARDEN_EXTRACT)),0)
  $(error ANSA2_EM_HARDEN_EXTRACT must be 0 or 1)
endif
ifeq ($(strip $(ANSA2_NTT_MONTGOMERY)),1)
else ifneq ($(strip $(ANSA2_NTT_MONTGOMERY)),0)
  $(error ANSA2_NTT_MONTGOMERY must be 0 or 1)
endif
ifeq ($(strip $(ANSA2_NTT_DUAL_SHARED_RHS)),1)
else ifneq ($(strip $(ANSA2_NTT_DUAL_SHARED_RHS)),0)
  $(error ANSA2_NTT_DUAL_SHARED_RHS must be 0 or 1)
endif
ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64)),1)
  ifneq ($(filter $(ARCH),aarch64 arm64),$(ARCH))
    $(error ANSA2_NTT_MONT_AARCH64 requires ARCH=aarch64 or ARCH=arm64)
  endif
  ifneq ($(strip $(ANSA2_NTT_MONTGOMERY)),1)
    $(error ANSA2_NTT_MONT_AARCH64 requires ANSA2_NTT_MONTGOMERY=1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_CONVERT)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_CONVERT=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_CONVERT)),0)
    $(error ANSA2_NTT_MONT_AARCH64_CONVERT must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LAYERS)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_NTT_LAYERS=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LAYERS)),0)
    $(error ANSA2_NTT_MONT_AARCH64_NTT_LAYERS must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_FIRST)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_FIRST=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_FIRST)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_FIRST must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LAYERS)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_LAYERS=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LAYERS)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_LAYERS must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_SCALE)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_SCALE=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_SCALE)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_SCALE must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_MUL_FIRST)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_MUL_FIRST=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_MUL_FIRST)),0)
    $(error ANSA2_NTT_MONT_AARCH64_MUL_FIRST must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN4)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_NTT_LEN4=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN4)),0)
    $(error ANSA2_NTT_MONT_AARCH64_NTT_LEN4 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN2)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_NTT_LEN2=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN2)),0)
    $(error ANSA2_NTT_MONT_AARCH64_NTT_LEN2 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN1)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_NTT_LEN1=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN1)),0)
    $(error ANSA2_NTT_MONT_AARCH64_NTT_LEN1 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN2)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_LEN2=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN2)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_LEN2 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL)),1)
    CFLAGS += -DANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL)),0)
    $(error ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA2_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE)),1)
    CFLAGS += -DANSA2_NTT_MONT_FUSE_INTT_FINAL_SCALE=1
  else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE)),0)
    $(error ANSA2_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE must be 0 or 1)
  endif
else ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64)),0)
  $(error ANSA2_NTT_MONT_AARCH64 must be 0 or 1)
endif
CFLAGS += -DANSA2_NTT_MONTGOMERY=$(strip $(ANSA2_NTT_MONTGOMERY))
CFLAGS += -DANSA2_NTT_DUAL_SHARED_RHS=$(strip $(ANSA2_NTT_DUAL_SHARED_RHS))
CFLAGS += -DANSA2_NTT_MONT_AARCH64=$(strip $(ANSA2_NTT_MONT_AARCH64))
ifeq ($(strip $(ANSA2_NTT_MONT_X86_AVX2)),1)
  ifneq ($(strip $(ANSA2_NTT_MONT_AARCH64)),0)
    $(error ANSA2_NTT_MONT_X86_AVX2 cannot be combined with ANSA2_NTT_MONT_AARCH64)
  endif
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_CONVERT=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_NTT_LAYERS=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_INTT_FIRST=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_INTT_LAYERS=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_INTT_SCALE=1
  CFLAGS += -DANSA2_NTT_MONT_X86_AVX2_MUL_FIRST=1
else ifneq ($(strip $(ANSA2_NTT_MONT_X86_AVX2)),0)
  $(error ANSA2_NTT_MONT_X86_AVX2 must be 0 or 1)
endif
ifeq ($(strip $(ANSA2_NTT_PLANTARD_X86_AVX2)),1)
  CFLAGS += -DANSA2_NTT_PLANTARD_X86_AVX2=1
else ifneq ($(strip $(ANSA2_NTT_PLANTARD_X86_AVX2)),0)
  $(error ANSA2_NTT_PLANTARD_X86_AVX2 must be 0 or 1)
endif
NTT_NATIVE_OBJS =
ifneq ($(filter 1,$(strip $(ANSA2_NTT_MONT_X86_AVX2)) $(strip $(ANSA2_NTT_PLANTARD_X86_AVX2))),)
  NTT_NATIVE_OBJS += ntt_x86_avx2.o
endif

NTT_SCRIPT = ntt_prec.py
NTT_TABLES = ntt_precomp_tables.inc
NTT_DEPS = $(NTT_SCRIPT) red.h param.h
ANSA2_ANTRAG_XI_STAMP := $(subst /,_over_,$(subst .,_,$(strip $(ANSA2_ANTRAG_XI))))
ANTRAG_CONFIG_STAMP = .ansa_antrag_config.production.xi-$(ANSA2_ANTRAG_XI_STAMP).powerharden-$(strip $(ANSA2_POWER_HARDEN_EXTRACT)).emharden-$(strip $(ANSA2_EM_HARDEN_EXTRACT))
NTT_CONFIG_STAMP = .ansa2_ntt_config.sharedrhs-$(strip $(ANSA2_NTT_DUAL_SHARED_RHS)).mont-$(strip $(ANSA2_NTT_MONTGOMERY)).montavx2-$(strip $(ANSA2_NTT_MONT_X86_AVX2)).plantavx2-$(strip $(ANSA2_NTT_PLANTARD_X86_AVX2))
NTT_CONFIG_STAMP := $(NTT_CONFIG_STAMP).ma$(strip $(ANSA2_NTT_MONT_AARCH64)).c$(strip $(ANSA2_NTT_MONT_AARCH64_CONVERT)).n$(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LAYERS)).f$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_FIRST)).i$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LAYERS)).z$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_SCALE)).u$(strip $(ANSA2_NTT_MONT_AARCH64_MUL_FIRST)).n4$(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN4)).n2$(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN2)).n1$(strip $(ANSA2_NTT_MONT_AARCH64_NTT_LEN1)).i2$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN2)).i4s$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)).i4d$(strip $(ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL)).fs$(strip $(ANSA2_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE))
LDLIBS ?=
LDLIBS += -Wl,-start-group
ifeq ($(strip $(ANSA2_HASH_IMPL)),light)
  CFLAGS += -DANSA2_USE_LIGHT_HASH
  HASH_OBJS = ansa_hash.o
else ifeq ($(strip $(ANSA2_HASH_IMPL)),xkcp)
  XKCP_DIR ?=
  XKCP_TARGET ?= generic64
  ifeq ($(strip $(XKCP_DIR)),)
    XKCP_ROOT ?= ../com_lib/third_party/XKCP
    XKCP_BUILD_DIR ?= $(XKCP_ROOT)/bin/$(XKCP_TARGET)
    XKCP_INC ?= $(XKCP_BUILD_DIR)
    XKCP_LIB ?= $(XKCP_BUILD_DIR)
    XKCP_LIBFILE ?= $(XKCP_BUILD_DIR)/libXKCP.a
  else
    XKCP_INC ?= $(XKCP_DIR)
    XKCP_LIB ?= $(XKCP_DIR)
  endif
  ifneq ($(strip $(XKCP_INC)),)
    CFLAGS += -I$(XKCP_INC)
  endif
  ifneq ($(strip $(XKCP_LIB)),)
    LDFLAGS += -L$(XKCP_LIB)
  endif
  LDLIBS += -lXKCP
else
  $(error ANSA2_HASH_IMPL must be xkcp or light)
endif

LDLIBS += -lgmp -lmpfr -lmpc
ifneq (,$(filter $(ARCH),x86_64 i386 i686))
else
  SIMDE_DIR ?= ../com_lib/third_party/simde
  CFLAGS += -I$(SIMDE_DIR)
  LDLIBS += -lcrypto
endif

 LDLIBS += -Wl,-end-group -lm -lrt

ANTRAG_BRIDGE_HDR := $(ANTRAG_BRIDGE_DIR)/ansa_antrag_bridge.h
ANTRAG_INTERNAL_HDR := $(ANTRAG_BRIDGE_DIR)/ansa_antrag_internal.h
ANTRAG_EXTRACT_SRC := $(ANTRAG_BRIDGE_DIR)/ansa_antrag_extract_native.c
ANTRAG_KEYGEN_SRC := $(ANTRAG_BRIDGE_DIR)/ansa_antrag_keygen.c
ANTRAG_NTRU_SRC := $(ANTRAG_BRIDGE_DIR)/ansa_antrag_solver.c
ANTRAG_SRC := $(ANTRAG_BRIDGE_DIR)/ansa_antrag.c

KGC_OBJS = $(ANTRAG_BRIDGE_DIR)/fft.o $(ANTRAG_BRIDGE_DIR)/hybs_extr.o \
	$(ANTRAG_BRIDGE_DIR)/kgc.o \
	$(ANTRAG_BRIDGE_DIR)/sample_fft.o
ANTRAG_OBJ = $(ANTRAG_BRIDGE_DIR)/antrag.o
ifeq ($(strip $(ANSA2_EM_HARDEN_EXTRACT)),1)
KGC_OBJS += $(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.o
endif
CORE_OBJS = $(HASH_OBJS) ansa_bch.o encode.o fastrandombytes.o id2poly.o \
	mat.o ntt.o $(NTT_NATIVE_OBJS) poly.o sample_z.o $(KGC_OBJS)
ANSA_OBJS = ansa_kem.o
OBJS = $(CORE_OBJS) $(ANSA_OBJS) $(ANTRAG_OBJ)

KEM_LIB = libansa2_kem.a
FULL_LIB = libansa2_full.a
KEM_OBJS = $(HASH_OBJS) ansa_kem.o ansa_bch.o encode.o fastrandombytes.o \
	id2poly.o ntt.o $(NTT_NATIVE_OBJS) randombytes.o sample_e.o

PROGRAM_IBE = ansa_ibe
PROGRAM_IBE_SPEC = ansa_ibe_spec
PROGRAM_BCH_SELFTEST = ansa2_bch_selftest
PROGRAM_IBKEM_BENCH = ansa_ibkem_bench
PROGRAM_ANTRAG_SAMPLER_CHECK = ansa_antrag_sampler_check
PROGRAM_CONFORMANCE_CHECK = ansa2_conformance_check
PROGRAM_ANTRAG_KEYGEN_BENCH = ansa2_antrag_keygen_bench_$(ANTRAG_BRIDGE_NAME)
PROGRAM_ANTRAG_EXTRACT_BENCH = ansa2_antrag_extract_bench_$(ANTRAG_BRIDGE_NAME)
PROGRAM_EXTRACT_PERF = ansa_extract_perf
PROGRAM_EXTRACT_WITNESS_PROFILE = ansa2_extract_witness_profile

CHECK_PROGRAMS = $(PROGRAM_IBE_SPEC) $(PROGRAM_BCH_SELFTEST) \
	$(PROGRAM_ANTRAG_SAMPLER_CHECK) $(PROGRAM_CONFORMANCE_CHECK)
PROFILE_PROGRAMS = $(PROGRAM_IBKEM_BENCH) $(PROGRAM_ANTRAG_KEYGEN_BENCH) \
	$(PROGRAM_ANTRAG_EXTRACT_BENCH) $(PROGRAM_EXTRACT_PERF) \
	$(PROGRAM_EXTRACT_WITNESS_PROFILE)
PROGRAMS = $(PROGRAM_IBE) $(CHECK_PROGRAMS) $(PROFILE_PROGRAMS)

.PHONY: all clean check bench kem full-lib profiles ibkem-bench antrag-keygen-bench \
	antrag-extract-bench extract-perf extract-witness-profile ntt-precomp \
	ntt-precomp-verify

all: kem $(PROGRAMS)

kem: $(KEM_LIB)

full-lib: $(FULL_LIB)

check: $(CHECK_PROGRAMS)
	./$(PROGRAM_IBE_SPEC)
	./$(PROGRAM_BCH_SELFTEST)
	./$(PROGRAM_ANTRAG_SAMPLER_CHECK)
	./$(PROGRAM_CONFORMANCE_CHECK)

bench: $(PROGRAM_IBE) $(PROGRAM_IBKEM_BENCH)
	./$(PROGRAM_IBE)
	./$(PROGRAM_IBKEM_BENCH)

profiles: $(PROFILE_PROGRAMS)

ibkem-bench: $(PROGRAM_IBKEM_BENCH)
	./$(PROGRAM_IBKEM_BENCH)

antrag-keygen-bench: $(PROGRAM_ANTRAG_KEYGEN_BENCH)
	./$(PROGRAM_ANTRAG_KEYGEN_BENCH)

antrag-extract-bench: $(PROGRAM_ANTRAG_EXTRACT_BENCH)
	./$(PROGRAM_ANTRAG_EXTRACT_BENCH)

extract-perf: $(PROGRAM_EXTRACT_PERF)
	./$(PROGRAM_EXTRACT_PERF)

extract-witness-profile: $(PROGRAM_EXTRACT_WITNESS_PROFILE)
	./$(PROGRAM_EXTRACT_WITNESS_PROFILE)

ntt-precomp: $(NTT_TABLES)

ntt-precomp-verify: $(NTT_TABLES)
	$(PYTHON) $(NTT_SCRIPT) --verify

$(NTT_TABLES): $(NTT_DEPS)
	$(PYTHON) $(NTT_SCRIPT) --emit-tables -o $(NTT_TABLES)

ntt.o: $(NTT_TABLES) $(NTT_CONFIG_STAMP) ntt_mont_aarch64.inc

ntt_x86_avx2.o: ntt_x86_avx2.c ntt.h poly.h param.h red.h $(NTT_TABLES) $(NTT_CONFIG_STAMP)
	$(CC) $(CFLAGS) -c -o $@ $<

$(ANTRAG_OBJ): $(ANTRAG_SRC) $(ANTRAG_EXTRACT_SRC) $(ANTRAG_KEYGEN_SRC) \
	$(ANTRAG_NTRU_SRC) $(ANTRAG_BRIDGE_HDR) $(ANTRAG_INTERNAL_HDR) \
	$(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.h
	$(CC) $(CFLAGS) -c -o $@ $(ANTRAG_SRC)

ansa_bch.o: ansa_bch.c ansa_bch.h ansa2_bch38429_tables.h ../com_lib/ansa_bch_impl.h param.h

ansa_hash.o: ansa_hash.c ansa_hash.h ../com_lib/ansa_hash.h ../com_lib/ansa_hash_impl.h

$(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.o: $(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.c \
	$(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.h poly.h ansa_hash.h randombytes.h

ifneq ($(strip $(XKCP_LIBFILE)),)
ifneq ($(wildcard $(XKCP_ROOT)/Makefile),)
$(XKCP_LIBFILE):
	$(MAKE) -C $(XKCP_ROOT) $(XKCP_TARGET)/libXKCP.a
endif

$(OBJS) $(KEM_OBJS): $(XKCP_LIBFILE)
endif

$(OBJS): $(ANTRAG_CONFIG_STAMP)

$(ANTRAG_CONFIG_STAMP):
	rm -f .ansa_antrag_config.*
	touch $@

$(NTT_CONFIG_STAMP):
	rm -f .ansa2_ntt_config.*
	touch $@

$(KEM_LIB): $(KEM_OBJS)
	rm -f $@
	$(AR) rcs $@ $(KEM_OBJS)
	$(RANLIB) $@

$(FULL_LIB): $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)
	$(RANLIB) $@

$(PROGRAM_IBE): $(OBJS) cpucycles.c randombytes.c benchmark/ibe_section4.c benchmark/test_ansa.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ibe_section4.c benchmark/test_ansa.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_IBE_SPEC): $(OBJS) cpucycles.c randombytes.c benchmark/ibe_section4.c benchmark/test_ansa_spec.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ibe_section4.c benchmark/test_ansa_spec.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_BCH_SELFTEST): ansa_bch.o ansa2_bch_selftest.c
	$(CC) $(CFLAGS) ansa_bch.o ansa2_bch_selftest.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_IBKEM_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/ansa_ibkem_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa_ibkem_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_SAMPLER_CHECK): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_sampler_selfcheck.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_sampler_selfcheck.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_CONFORMANCE_CHECK): $(OBJS) cpucycles.c randombytes.c benchmark/ansa2_conformance_check.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa2_conformance_check.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_KEYGEN_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_keygen_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_keygen_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_EXTRACT_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_extract_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_extract_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_EXTRACT_PERF): $(OBJS) cpucycles.c randombytes.c benchmark/ansa_extract_perf.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa_extract_perf.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_EXTRACT_WITNESS_PROFILE): $(OBJS) cpucycles.c randombytes.c benchmark/ansa2_extract_witness_profile.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa2_extract_witness_profile.c -o $@ $(LDFLAGS) $(LDLIBS)

clean:
	rm -f *.o kgc_opt/*.o .ansa_antrag_config.* .ansa2_kem_config.* \
		.ansa2_ntt_config.* \
		$(KEM_LIB) $(FULL_LIB) $(PROGRAMS)
