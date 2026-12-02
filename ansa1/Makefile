CC ?= gcc
AR ?= ar
RANLIB ?= ranlib
PYTHON ?= python3

ANSA1_HASH_IMPL ?= xkcp
ANSA1_POWER_HARDEN_EXTRACT ?= 0
ANSA1_EM_HARDEN_EXTRACT ?= 0
ANSA1_ANTRAG_XI ?= 0.9
ANSA1_NTT_OQS_STYLE ?= 0
ANSA1_NTT_AARCH64_ASM ?= 0
ANSA1_NTT_MONTGOMERY ?= $(if $(filter 1,$(ANSA1_NTT_AARCH64_ASM) $(ANSA1_NTT_OQS_STYLE)),0,1)
ANSA1_NTT_DUAL_SHARED_RHS ?= $(if $(filter 1,$(ANSA1_NTT_MONTGOMERY)),1,$(ANSA1_NTT_OQS_STYLE))
# Use the NEON Montgomery transform in native Linux ARM64 builds.
ANSA1_NTT_MONT_AARCH64 ?= $(if $(and $(filter Linux,$(shell uname -s)),$(filter aarch64 arm64,$(ARCH)),$(filter 1,$(ANSA1_NTT_MONTGOMERY))),1,0)
ANSA1_NTT_MONT_AARCH64_CONVERT ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_NTT_LAYERS ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_FIRST ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_LAYERS ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_SCALE ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_MUL_FIRST ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_NTT_LEN4 ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_NTT_LEN2 ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_NTT_LEN1 ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_LEN2 ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE ?= $(ANSA1_NTT_MONT_AARCH64)
ANSA1_NTT_MONT_X86_AVX2 ?= 0
ANSA1_NTT_MONT_X86_AVX2_NTT_LEN4 ?= 0
ANSA1_NTT_MONT_X86_AVX2_NTT_LEN2 ?= 1
ANSA1_NTT_MONT_X86_AVX2_NTT_LEN1 ?= 1
ANSA1_NTT_PLANTARD_X86_AVX2 ?= 0
ANSA1_NTT_PLANTARD_X86_AVX2_WIDE ?= $(ANSA1_NTT_PLANTARD_X86_AVX2)
ARCH ?= $(shell uname -m)

ANTRAG_BRIDGE_DIR ?= kgc_opt
ANTRAG_BRIDGE_NAME := $(notdir $(ANTRAG_BRIDGE_DIR))

CFLAGS ?= -O3 -march=native -Wall
CFLAGS += -DANSA_LIB -funroll-loops -fPIC
CFLAGS += -DANSA1_ANTRAG_XI=$(ANSA1_ANTRAG_XI)
CFLAGS += $(CFLAGS_EXTRA)
CFLAGS += -I. -I$(ANTRAG_BRIDGE_DIR) -Ibenchmark

ifeq ($(strip $(ANTRAG_BRIDGE_NAME)),kgc_opt)
  CFLAGS += -DANSA1_ANTRAG_OPT_KGC=1
endif

ifeq ($(strip $(ANSA1_POWER_HARDEN_EXTRACT)),1)
  CFLAGS += -DANSA1_ANTRAG_POWER_HARDEN_EXTRACT=1
else ifneq ($(strip $(ANSA1_POWER_HARDEN_EXTRACT)),0)
  $(error ANSA1_POWER_HARDEN_EXTRACT must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_EM_HARDEN_EXTRACT)),1)
  CFLAGS += -DANSA1_ANTRAG_EM_HARDEN_EXTRACT=1
else ifneq ($(strip $(ANSA1_EM_HARDEN_EXTRACT)),0)
  $(error ANSA1_EM_HARDEN_EXTRACT must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_OQS_STYLE)),1)
else ifneq ($(strip $(ANSA1_NTT_OQS_STYLE)),0)
  $(error ANSA1_NTT_OQS_STYLE must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_DUAL_SHARED_RHS)),1)
else ifneq ($(strip $(ANSA1_NTT_DUAL_SHARED_RHS)),0)
  $(error ANSA1_NTT_DUAL_SHARED_RHS must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_MONTGOMERY)),1)
else ifneq ($(strip $(ANSA1_NTT_MONTGOMERY)),0)
  $(error ANSA1_NTT_MONTGOMERY must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64)),1)
  ifneq ($(filter $(ARCH),aarch64 arm64),$(ARCH))
    $(error ANSA1_NTT_MONT_AARCH64 requires ARCH=aarch64 or ARCH=arm64)
  endif
  ifneq ($(strip $(ANSA1_NTT_MONTGOMERY)),1)
    $(error ANSA1_NTT_MONT_AARCH64 requires ANSA1_NTT_MONTGOMERY=1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_CONVERT)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_CONVERT=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_CONVERT)),0)
    $(error ANSA1_NTT_MONT_AARCH64_CONVERT must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LAYERS)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_NTT_LAYERS=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LAYERS)),0)
    $(error ANSA1_NTT_MONT_AARCH64_NTT_LAYERS must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_FIRST)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_FIRST=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_FIRST)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_FIRST must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LAYERS)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_LAYERS=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LAYERS)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_LAYERS must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_SCALE)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_SCALE=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_SCALE)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_SCALE must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_MUL_FIRST)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_MUL_FIRST=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_MUL_FIRST)),0)
    $(error ANSA1_NTT_MONT_AARCH64_MUL_FIRST must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN4)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_NTT_LEN4=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN4)),0)
    $(error ANSA1_NTT_MONT_AARCH64_NTT_LEN4 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN2)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_NTT_LEN2=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN2)),0)
    $(error ANSA1_NTT_MONT_AARCH64_NTT_LEN2 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN1)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_NTT_LEN1=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN1)),0)
    $(error ANSA1_NTT_MONT_AARCH64_NTT_LEN1 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN2)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_LEN2=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN2)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_LEN2 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL)),1)
    CFLAGS += -DANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL)),0)
    $(error ANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE)),1)
    CFLAGS += -DANSA1_NTT_MONT_FUSE_INTT_FINAL_SCALE=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE)),0)
    $(error ANSA1_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE must be 0 or 1)
  endif
else ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64)),0)
  $(error ANSA1_NTT_MONT_AARCH64 must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2)),1)
  ifneq ($(strip $(ANSA1_NTT_MONTGOMERY)),1)
    $(error ANSA1_NTT_MONT_X86_AVX2 requires ANSA1_NTT_MONTGOMERY=1)
  endif
  ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64)),0)
    $(error ANSA1_NTT_MONT_X86_AVX2 cannot be combined with ANSA1_NTT_MONT_AARCH64)
  endif
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_CONVERT=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_NTT_LAYERS=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_INTT_FIRST=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_INTT_LAYERS=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_INTT_SCALE=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_MUL_FIRST=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_WIDE=1
  ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN4)),1)
    CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_NTT_LEN4=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN4)),0)
    $(error ANSA1_NTT_MONT_X86_AVX2_NTT_LEN4 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN2)),1)
    CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_NTT_LEN2=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN2)),0)
    $(error ANSA1_NTT_MONT_X86_AVX2_NTT_LEN2 must be 0 or 1)
  endif
  ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN1)),1)
    CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_NTT_LEN1=1
  else ifneq ($(strip $(ANSA1_NTT_MONT_X86_AVX2_NTT_LEN1)),0)
    $(error ANSA1_NTT_MONT_X86_AVX2_NTT_LEN1 must be 0 or 1)
  endif
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_INTT_LEN2=1
  CFLAGS += -DANSA1_NTT_MONT_X86_AVX2_INTT_LEN4_SINGLE=1
else ifneq ($(strip $(ANSA1_NTT_MONT_X86_AVX2)),0)
  $(error ANSA1_NTT_MONT_X86_AVX2 must be 0 or 1)
endif
ifeq ($(strip $(ANSA1_NTT_PLANTARD_X86_AVX2)),1)
  ifneq ($(strip $(ANSA1_NTT_MONTGOMERY)),0)
    $(error ANSA1_NTT_PLANTARD_X86_AVX2 requires ANSA1_NTT_MONTGOMERY=0)
  endif
  ifneq ($(strip $(ANSA1_NTT_OQS_STYLE)),1)
    $(error ANSA1_NTT_PLANTARD_X86_AVX2 requires ANSA1_NTT_OQS_STYLE=1)
  endif
  ifneq ($(strip $(ANSA1_NTT_AARCH64_ASM)),0)
    $(error ANSA1_NTT_PLANTARD_X86_AVX2 cannot be combined with ANSA1_NTT_AARCH64_ASM)
  endif
  CFLAGS += -DANSA1_NTT_PLANTARD_X86_AVX2=1
  ifeq ($(strip $(ANSA1_NTT_PLANTARD_X86_AVX2_WIDE)),1)
    CFLAGS += -DANSA1_NTT_PLANTARD_X86_AVX2_WIDE=1
  else ifneq ($(strip $(ANSA1_NTT_PLANTARD_X86_AVX2_WIDE)),0)
    $(error ANSA1_NTT_PLANTARD_X86_AVX2_WIDE must be 0 or 1)
  endif
else ifneq ($(strip $(ANSA1_NTT_PLANTARD_X86_AVX2)),0)
  $(error ANSA1_NTT_PLANTARD_X86_AVX2 must be 0 or 1)
endif

NTT_NATIVE_OBJS =
ifeq ($(strip $(ANSA1_NTT_AARCH64_ASM)),1)
  ifneq ($(filter $(ARCH),aarch64 arm64),$(ARCH))
    $(error ANSA1_NTT_AARCH64_ASM requires ARCH=aarch64 or ARCH=arm64)
  endif
  ifneq ($(strip $(ANSA1_NTT_OQS_STYLE)),1)
    $(error ANSA1_NTT_AARCH64_ASM requires ANSA1_NTT_OQS_STYLE=1)
  endif
  ifneq ($(strip $(ANSA1_NTT_MONTGOMERY)),0)
    $(error ANSA1_NTT_AARCH64_ASM cannot be combined with ANSA1_NTT_MONTGOMERY)
  endif
  ifneq ($(strip $(ANSA1_NTT_MONT_AARCH64)),0)
    $(error ANSA1_NTT_AARCH64_ASM cannot be combined with ANSA1_NTT_MONT_AARCH64)
  endif
  NTT_NATIVE_OBJS += ntt_aarch64.o
else ifneq ($(strip $(ANSA1_NTT_AARCH64_ASM)),0)
  $(error ANSA1_NTT_AARCH64_ASM must be 0 or 1)
endif
ifneq ($(filter 1,$(strip $(ANSA1_NTT_MONT_X86_AVX2)) $(strip $(ANSA1_NTT_PLANTARD_X86_AVX2))),)
  NTT_NATIVE_OBJS += ntt_x86_avx2.o
endif
CFLAGS += -DANSA1_NTT_OQS_STYLE=$(strip $(ANSA1_NTT_OQS_STYLE))
CFLAGS += -DANSA1_NTT_DUAL_SHARED_RHS=$(strip $(ANSA1_NTT_DUAL_SHARED_RHS))
CFLAGS += -DANSA1_NTT_AARCH64_ASM=$(strip $(ANSA1_NTT_AARCH64_ASM))
CFLAGS += -DANSA1_NTT_MONTGOMERY=$(strip $(ANSA1_NTT_MONTGOMERY))
CFLAGS += -DANSA1_NTT_MONT_AARCH64=$(strip $(ANSA1_NTT_MONT_AARCH64))
NTT_SCRIPT = ntt_prec.py
NTT_TABLES = ntt_precomp_tables.inc
NTT_DEPS = $(NTT_SCRIPT) red.h param.h
ANSA1_ANTRAG_XI_STAMP := $(subst /,_over_,$(subst .,_,$(strip $(ANSA1_ANTRAG_XI))))
ANTRAG_CONFIG_STAMP = .ansa_antrag_config.production.xi-$(ANSA1_ANTRAG_XI_STAMP).powerharden-$(strip $(ANSA1_POWER_HARDEN_EXTRACT)).emharden-$(strip $(ANSA1_EM_HARDEN_EXTRACT))
NTT_CONFIG_STAMP = .ansa1_ntt.o$(strip $(ANSA1_NTT_OQS_STYLE)).s$(strip $(ANSA1_NTT_DUAL_SHARED_RHS)).aa$(strip $(ANSA1_NTT_AARCH64_ASM)).m$(strip $(ANSA1_NTT_MONTGOMERY)).ma$(strip $(ANSA1_NTT_MONT_AARCH64)).c$(strip $(ANSA1_NTT_MONT_AARCH64_CONVERT)).n$(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LAYERS)).f$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_FIRST)).i$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LAYERS)).z$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_SCALE)).u$(strip $(ANSA1_NTT_MONT_AARCH64_MUL_FIRST)).n4$(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN4)).n2$(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN2)).n1$(strip $(ANSA1_NTT_MONT_AARCH64_NTT_LEN1)).i2$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN2)).i4s$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_SINGLE)).i4d$(strip $(ANSA1_NTT_MONT_AARCH64_INTT_LEN4_DUAL)).fs$(strip $(ANSA1_NTT_MONT_AARCH64_FUSE_INTT_FINAL_SCALE)).x$(strip $(ANSA1_NTT_MONT_X86_AVX2)).p$(strip $(ANSA1_NTT_PLANTARD_X86_AVX2)).w$(strip $(ANSA1_NTT_PLANTARD_X86_AVX2_WIDE))
LDLIBS ?=
LDLIBS += -Wl,-start-group
ifeq ($(strip $(ANSA1_HASH_IMPL)),light)
  CFLAGS += -DANSA1_USE_LIGHT_HASH
  HASH_OBJS = ansa_hash.o
else ifeq ($(strip $(ANSA1_HASH_IMPL)),xkcp)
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
  $(error ANSA1_HASH_IMPL must be xkcp or light)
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
ifeq ($(strip $(ANSA1_EM_HARDEN_EXTRACT)),1)
KGC_OBJS += $(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.o
endif
CORE_OBJS = $(HASH_OBJS) ansa_bch.o encode.o fastrandombytes.o id2poly.o \
	mat.o ntt.o $(NTT_NATIVE_OBJS) poly.o sample_z.o $(KGC_OBJS)
ANSA_OBJS = ansa_kem.o
OBJS = $(CORE_OBJS) $(ANSA_OBJS) $(ANTRAG_OBJ)

KEM_LIB = libansa1_kem.a
FULL_LIB = libansa1_full.a
KEM_OBJS = $(HASH_OBJS) ansa_kem.o ansa_bch.o encode.o fastrandombytes.o \
	id2poly.o ntt.o $(NTT_NATIVE_OBJS) randombytes.o sample_e.o

PROGRAM_IBE = ansa1_ibe
PROGRAM_IBE_SPEC = ansa1_ibe_spec
PROGRAM_BCH_SELFTEST = ansa1_bch_selftest
PROGRAM_IBKEM_BENCH = ansa1_ibkem_bench
PROGRAM_ANTRAG_SAMPLER_CHECK = ansa1_antrag_sampler_check
PROGRAM_CONFORMANCE_CHECK = ansa1_conformance_check
PROGRAM_ANTRAG_KEYGEN_BENCH = ansa1_antrag_keygen_bench_$(ANTRAG_BRIDGE_NAME)
PROGRAM_ANTRAG_EXTRACT_BENCH = ansa1_antrag_extract_bench_$(ANTRAG_BRIDGE_NAME)
PROGRAM_EXTRACT_PERF = ansa1_extract_perf
PROGRAM_EXTRACT_WITNESS_PROFILE = ansa1_extract_witness_profile
PROGRAM_NTT_MICROBENCH = ansa1_ntt_microbench
PROGRAM_NTT_LAYER_CHECK = ansa1_ntt_layer_check
PROGRAM_KEM_PHASE_PROFILE = ansa1_kem_phase_profile

CHECK_PROGRAMS = $(PROGRAM_IBE_SPEC) $(PROGRAM_BCH_SELFTEST) \
	$(PROGRAM_ANTRAG_SAMPLER_CHECK) $(PROGRAM_CONFORMANCE_CHECK)
ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2)),1)
  CHECK_PROGRAMS += $(PROGRAM_NTT_LAYER_CHECK)
endif
PROFILE_PROGRAMS = $(PROGRAM_IBKEM_BENCH) $(PROGRAM_ANTRAG_KEYGEN_BENCH) \
	$(PROGRAM_ANTRAG_EXTRACT_BENCH) $(PROGRAM_EXTRACT_PERF) \
	$(PROGRAM_EXTRACT_WITNESS_PROFILE) $(PROGRAM_NTT_MICROBENCH) \
	$(PROGRAM_KEM_PHASE_PROFILE)
PROGRAMS = $(PROGRAM_IBE) $(CHECK_PROGRAMS) $(PROFILE_PROGRAMS)

.PHONY: all clean check bench kem full-lib profiles ibkem-bench antrag-keygen-bench \
	antrag-extract-bench extract-perf extract-witness-profile ntt-precomp \
	ntt-precomp-verify ntt-microbench kem-phase-profile

all: kem $(PROGRAMS)

kem: $(KEM_LIB)

full-lib: $(FULL_LIB)

check: $(CHECK_PROGRAMS)
	./$(PROGRAM_IBE_SPEC)
	./$(PROGRAM_BCH_SELFTEST)
	./$(PROGRAM_ANTRAG_SAMPLER_CHECK)
	./$(PROGRAM_CONFORMANCE_CHECK)
ifeq ($(strip $(ANSA1_NTT_MONT_X86_AVX2)),1)
	./$(PROGRAM_NTT_LAYER_CHECK)
endif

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

ntt-microbench: $(PROGRAM_NTT_MICROBENCH)
	./$(PROGRAM_NTT_MICROBENCH) $(NTT_MICROBENCH_ARGS)

kem-phase-profile: $(PROGRAM_KEM_PHASE_PROFILE)
	./$(PROGRAM_KEM_PHASE_PROFILE) $(KEM_PHASE_PROFILE_ARGS)

ntt-precomp: $(NTT_TABLES)

ntt-precomp-verify: $(NTT_TABLES)
	$(PYTHON) $(NTT_SCRIPT) --verify

$(NTT_TABLES): $(NTT_DEPS)
	$(PYTHON) $(NTT_SCRIPT) --emit-tables -o $(NTT_TABLES)

ntt.o: $(NTT_TABLES) $(NTT_CONFIG_STAMP)

ntt_aarch64.o: ntt_aarch64.S param.h red.h
	$(CC) $(CFLAGS) -c -o $@ $<

ntt_x86_avx2.o: ntt_x86_avx2.c ntt.h poly.h param.h red.h $(NTT_TABLES) $(NTT_CONFIG_STAMP)
	$(CC) $(CFLAGS) -c -o $@ $<

$(ANTRAG_OBJ): $(ANTRAG_SRC) $(ANTRAG_EXTRACT_SRC) $(ANTRAG_KEYGEN_SRC) \
	$(ANTRAG_NTRU_SRC) $(ANTRAG_BRIDGE_HDR) $(ANTRAG_INTERNAL_HDR) \
	$(ANTRAG_BRIDGE_DIR)/ansa_masked_fpr.h
	$(CC) $(CFLAGS) -c -o $@ $(ANTRAG_SRC)

ansa_bch.o: ansa_bch.c ansa_bch.h ansa1_bch38429_tables.h ../com_lib/ansa_bch_impl.h param.h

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
	rm -f .ansa1_ntt_config.*
	touch $@

$(KEM_LIB): $(KEM_OBJS)
	rm -f $@
	$(AR) rcs $@ $(KEM_OBJS)
	$(RANLIB) $@

$(FULL_LIB): $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)
	$(RANLIB) $@

$(PROGRAM_IBE): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibe_section4.c benchmark/ansa1_ibe.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibe_section4.c benchmark/ansa1_ibe.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_IBE_SPEC): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibe_section4.c benchmark/ansa1_ibe_spec.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibe_section4.c benchmark/ansa1_ibe_spec.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_BCH_SELFTEST): ansa_bch.o ansa1_bch_selftest.c
	$(CC) $(CFLAGS) ansa_bch.o ansa1_bch_selftest.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_IBKEM_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibkem_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ibkem_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_SAMPLER_CHECK): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_sampler_selfcheck.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_sampler_selfcheck.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_CONFORMANCE_CHECK): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_conformance_check.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_conformance_check.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_KEYGEN_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_keygen_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_keygen_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_ANTRAG_EXTRACT_BENCH): $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_extract_bench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/test_antrag_extract_bench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_EXTRACT_PERF): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_extract_perf.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_extract_perf.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_EXTRACT_WITNESS_PROFILE): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_extract_witness_profile.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_extract_witness_profile.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_NTT_MICROBENCH): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ntt_microbench.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_ntt_microbench.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_NTT_LAYER_CHECK): $(OBJS) randombytes.c benchmark/ansa1_ntt_layer_check.c
	$(CC) $(CFLAGS) $(OBJS) randombytes.c benchmark/ansa1_ntt_layer_check.c -o $@ $(LDFLAGS) $(LDLIBS)

$(PROGRAM_KEM_PHASE_PROFILE): $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_kem_phase_profile.c
	$(CC) $(CFLAGS) $(OBJS) cpucycles.c randombytes.c benchmark/ansa1_kem_phase_profile.c -o $@ $(LDFLAGS) $(LDLIBS)

clean:
	rm -f *.o kgc_opt/*.o .ansa_antrag_config.* .ansa1_kem_config.* \
		.ansa1_ntt_config.* \
		$(KEM_LIB) $(FULL_LIB) $(PROGRAMS) $(PROGRAM_NTT_LAYER_CHECK)
