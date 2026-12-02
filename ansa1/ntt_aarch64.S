/*
 * AArch64 scalar helpers for ANSA1 N=1024 Plantard NTT kernels.
 *
 * These helpers intentionally keep ANSA1's existing twiddle tables and
 * Plantard domain. The structure follows the OQS/native approach of replacing
 * narrow public-control loops with assembly, without importing ML-DSA's
 * incompatible N=256 Montgomery tables.
 */

#if defined(__aarch64__)

#if defined(__ELF__)
.section .note.GNU-stack,"",@progbits
#endif

.text
.balign 4

.macro load_q q
        mov     w\q, #0xe001
        movk    w\q, #0x7f, lsl #16
.endm

.macro load_plantard_convert r
        mov     x\r, #0xbad1
        movk    x\r, #0xcf51, lsl #16
        movk    x\r, #0xf10c, lsl #32
        movk    x\r, #0xb7b9, lsl #48
.endm

.macro load_plantard_r r
        mov     x\r, #0x2001
        movk    x\r, #0x0380, lsl #16
        movk    x\r, #0x4060, lsl #32
        movk    x\r, #0x180a, lsl #48
.endm

.macro load_twiddles2 ptr, r0, r1, h0, h1, vlo, vhi
        ldp     x\r0, x\r1, [x\ptr], #16
        dup     \vlo\().2s, w\r0
        ins     \vlo\().s[1], w\r1
        lsr     x\h0, x\r0, #32
        lsr     x\h1, x\r1, #32
        dup     \vhi\().2s, w\h0
        ins     \vhi\().s[1], w\h1
.endm

.macro save_d8_d11
        stp     d8, d9, [sp, #-32]!
        .cfi_adjust_cfa_offset 32
        stp     d10, d11, [sp, #16]
.endm

.macro restore_d8_d11
        ldp     d10, d11, [sp, #16]
        ldp     d8, d9, [sp], #32
        .cfi_adjust_cfa_offset -32
.endm

.macro plantard_const out, a, factor, q, tmp
        mul     \tmp, \a, \factor
        lsr     \tmp, \tmp, #32
        add     \tmp, \tmp, #1
        mul     \tmp, \tmp, \q
        lsr     \out, \tmp, #32
.endm

.macro plantard_mul out, a, b, plantard_r, q, tmp
        mul     \tmp, \a, \b
        mul     \tmp, \tmp, \plantard_r
        lsr     \tmp, \tmp, #32
        add     \tmp, \tmp, #1
        mul     \tmp, \tmp, \q
        lsr     \out, \tmp, #32
.endm

.macro plantard_mul_vec out, a, b, rlo, rhi, qvec, onevec
        umull   v16.2d, \a\().2s, \b\().2s
        umull2  v17.2d, \a\().4s, \b\().4s
        ushr    v18.2d, v16.2d, #32
        ushr    v19.2d, v17.2d, #32
        xtn     v20.2s, v16.2d
        xtn     v21.2s, v17.2d
        xtn     v22.2s, v18.2d
        xtn     v23.2s, v19.2d

        umull   v16.2d, v20.2s, \rlo\().2s
        umull   v17.2d, v21.2s, \rlo\().2s
        ushr    v16.2d, v16.2d, #32
        ushr    v17.2d, v17.2d, #32
        umull   v18.2d, v20.2s, \rhi\().2s
        umull   v19.2d, v21.2s, \rhi\().2s
        add     v16.2d, v16.2d, v18.2d
        add     v17.2d, v17.2d, v19.2d
        umull   v18.2d, v22.2s, \rlo\().2s
        umull   v19.2d, v23.2s, \rlo\().2s
        add     v16.2d, v16.2d, v18.2d
        add     v17.2d, v17.2d, v19.2d

        xtn     v16.2s, v16.2d
        xtn2    v16.4s, v17.2d
        add     v16.4s, v16.4s, \onevec\().4s
        cmeq    v17.4s, v16.4s, #0
        umull   v18.2d, v16.2s, \qvec\().2s
        umull2  v19.2d, v16.4s, \qvec\().4s
        ushr    v18.2d, v18.2d, #32
        ushr    v19.2d, v19.2d, #32
        xtn     \out\().2s, v18.2d
        xtn2    \out\().4s, v19.2d
        and     v17.16b, v17.16b, \qvec\().16b
        add     \out\().4s, \out\().4s, v17.4s
.endm

.macro con_sub out, in, q, tmp
        subs    \tmp, \in, \q
        csel    \out, \tmp, \in, hs
.endm

.macro con_add out, in, q, tmp
        asr     \tmp, \in, #63
        and     \tmp, \tmp, \q
        add     \out, \in, \tmp
.endm

.macro plantard_const_vec out, a, blo, bhi, qvec, onevec
        umull   v16.2d, \a\().2s, \blo\().2s
        umull2  v17.2d, \a\().4s, \blo\().4s
        ushr    v16.2d, v16.2d, #32
        ushr    v17.2d, v17.2d, #32
        umull   v18.2d, \a\().2s, \bhi\().2s
        umull2  v19.2d, \a\().4s, \bhi\().4s
        xtn     v18.2s, v18.2d
        xtn     v19.2s, v19.2d
        uaddw   v16.2d, v16.2d, v18.2s
        uaddw   v17.2d, v17.2d, v19.2s
        xtn     v16.2s, v16.2d
        xtn2    v16.4s, v17.2d
        add     v16.4s, v16.4s, \onevec\().4s
        cmeq    v17.4s, v16.4s, #0
        umull   v18.2d, v16.2s, \qvec\().2s
        umull2  v19.2d, v16.4s, \qvec\().4s
        ushr    v18.2d, v18.2d, #32
        ushr    v19.2d, v19.2d, #32
        xtn     \out\().2s, v18.2d
        xtn2    \out\().4s, v19.2d
        and     v17.16b, v17.16b, \qvec\().16b
        add     \out\().4s, \out\().4s, v17.4s
.endm

.macro plantard_const_vec2 out, a, blo, bhi, qvec, onevec
        umull   v16.2d, \a\().2s, \blo\().2s
        ushr    v16.2d, v16.2d, #32
        umull   v17.2d, \a\().2s, \bhi\().2s
        xtn     v17.2s, v17.2d
        uaddw   v16.2d, v16.2d, v17.2s
        xtn     v16.2s, v16.2d
        add     v16.2s, v16.2s, \onevec\().2s
        cmeq    v17.2s, v16.2s, #0
        umull   v18.2d, v16.2s, \qvec\().2s
        ushr    v18.2d, v18.2d, #32
        xtn     \out\().2s, v18.2d
        and     v17.16b, v17.16b, \qvec\().16b
        add     \out\().2s, \out\().2s, v17.2s
.endm

.macro butterfly_ntt_vec x, y, u, tmp, mask, qvec
        add     \tmp\().4s, \x\().4s, \u\().4s
        sub     \y\().4s, \x\().4s, \u\().4s
        cmhi    \mask\().4s, \u\().4s, \x\().4s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        add     \y\().4s, \y\().4s, \mask\().4s
        cmhs    \mask\().4s, \tmp\().4s, \qvec\().4s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        sub     \x\().4s, \tmp\().4s, \mask\().4s
.endm

.macro butterfly_intt_vec x, y, diff, mask, qvec
        add     v20.4s, \x\().4s, \y\().4s
        sub     \diff\().4s, \x\().4s, \y\().4s
        cmhi    \mask\().4s, \y\().4s, \x\().4s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        add     \diff\().4s, \diff\().4s, \mask\().4s
        cmhs    \mask\().4s, v20.4s, \qvec\().4s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        sub     \x\().4s, v20.4s, \mask\().4s
.endm

.macro butterfly_ntt_vec2 x, y, u, tmp, mask, qvec
        add     \tmp\().2s, \x\().2s, \u\().2s
        sub     \y\().2s, \x\().2s, \u\().2s
        cmhi    \mask\().2s, \u\().2s, \x\().2s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        add     \y\().2s, \y\().2s, \mask\().2s
        cmhs    \mask\().2s, \tmp\().2s, \qvec\().2s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        sub     \x\().2s, \tmp\().2s, \mask\().2s
.endm

.macro butterfly_intt_vec2 x, y, diff, mask, qvec
        add     v20.2s, \x\().2s, \y\().2s
        sub     \diff\().2s, \x\().2s, \y\().2s
        cmhi    \mask\().2s, \y\().2s, \x\().2s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        add     \diff\().2s, \diff\().2s, \mask\().2s
        cmhs    \mask\().2s, v20.2s, \qvec\().2s
        and     \mask\().16b, \mask\().16b, \qvec\().16b
        sub     \x\().2s, v20.2s, \mask\().2s
.endm
.global ansa1_ntt_aarch64_first_layer_signed
.type ansa1_ntt_aarch64_first_layer_signed, %function
ansa1_ntt_aarch64_first_layer_signed:
        .cfi_startproc
        add     x2, x0, #2048
        load_q  15
        dup     v0.4s, w15             // q
        mov     w3, #1
        dup     v1.4s, w3              // one
        load_plantard_convert 4
        dup     v2.4s, w4
        lsr     x5, x4, #32
        dup     v3.4s, w5
        dup     v24.4s, w1
        lsr     x5, x1, #32
        dup     v25.4s, w5
        mov     x3, #128
1:
        ldr     q4, [x0]
        ldr     q5, [x2]
        sshr    v6.4s, v4.4s, #31
        sshr    v7.4s, v5.4s, #31
        and     v6.16b, v6.16b, v0.16b
        and     v7.16b, v7.16b, v0.16b
        add     v4.4s, v4.4s, v6.4s
        add     v5.4s, v5.4s, v7.4s
        plantard_const_vec v4, v4, v2, v3, v0, v1
        plantard_const_vec v6, v5, v24, v25, v0, v1
        butterfly_ntt_vec v4, v5, v6, v7, v21, v0
        str     q4, [x0], #16
        str     q5, [x2], #16
        subs    x3, x3, #1
        b.ne    1b
        ret
        .cfi_endproc
.size ansa1_ntt_aarch64_first_layer_signed, .-ansa1_ntt_aarch64_first_layer_signed

.global ansa1_ntt_aarch64_first_layer_nonneg
.type ansa1_ntt_aarch64_first_layer_nonneg, %function
ansa1_ntt_aarch64_first_layer_nonneg:
        .cfi_startproc
        add     x2, x0, #2048
        load_q  15
        dup     v0.4s, w15             // q
        mov     w3, #1
        dup     v1.4s, w3              // one
        load_plantard_convert 4
        dup     v2.4s, w4
        lsr     x5, x4, #32
        dup     v3.4s, w5
        dup     v24.4s, w1
        lsr     x5, x1, #32
        dup     v25.4s, w5
        mov     x3, #128
2:
        ldr     q4, [x0]
        ldr     q5, [x2]
        plantard_const_vec v4, v4, v2, v3, v0, v1
        plantard_const_vec v6, v5, v24, v25, v0, v1
        butterfly_ntt_vec v4, v5, v6, v7, v21, v0
        str     q4, [x0], #16
        str     q5, [x2], #16
        subs    x3, x3, #1
        b.ne    2b
        ret
        .cfi_endproc
.size ansa1_ntt_aarch64_first_layer_nonneg, .-ansa1_ntt_aarch64_first_layer_nonneg

.global ansa1_ntt_aarch64_layers_2_to_128
.type ansa1_ntt_aarch64_layers_2_to_128, %function
ansa1_ntt_aarch64_layers_2_to_128:
        .cfi_startproc
        stp     x19, x20, [sp, #-80]!
        .cfi_adjust_cfa_offset 80
        .cfi_rel_offset x19, 0
        .cfi_rel_offset x20, 8
        stp     x21, x22, [sp, #16]
        .cfi_rel_offset x21, 16
        .cfi_rel_offset x22, 24
        stp     x23, x24, [sp, #32]
        .cfi_rel_offset x23, 32
        .cfi_rel_offset x24, 40
        stp     x25, x26, [sp, #48]
        .cfi_rel_offset x25, 48
        .cfi_rel_offset x26, 56
        str     x27, [sp, #64]
        .cfi_rel_offset x27, 64
        save_d8_d11
        load_q  15
        dup     v0.4s, w15             // q
        mov     w21, #1
        dup     v1.4s, w21             // one
        mov     x2, #256              // len after the first layer
        mov     x3, #2                // m
8:
        mov     x4, #0                // i
        mov     x6, #0                // start
        add     x27, x1, x3, lsl #3   // root + m
9:
        ldr     x5, [x27], #8
        add     x7, x6, x2            // stop
        add     x19, x0, x6, lsl #2
        add     x20, x0, x7, lsl #2
        dup     v2.4s, w5
        lsr     x21, x5, #32
        dup     v3.4s, w21
        lsl     x26, x2, #2
        cmp     x2, #8
        b.lo    10f
23:
        ldr     q4, [x19]
        ldr     q8, [x19, #16]
        add     x25, x19, x26
        ldr     q5, [x25]
        ldr     q9, [x25, #16]
        plantard_const_vec v6, v5, v2, v3, v0, v1
        plantard_const_vec v10, v9, v2, v3, v0, v1
        butterfly_ntt_vec v4, v5, v6, v7, v21, v0
        butterfly_ntt_vec v8, v9, v10, v11, v21, v0
        str     q4, [x19]
        str     q8, [x19, #16]
        str     q5, [x25]
        str     q9, [x25, #16]
        add     x19, x19, #32
        cmp     x19, x20
        b.ne    23b
        b       24f
10:
        ldr     q4, [x19]
        ldr     q5, [x19, x26]
        plantard_const_vec v6, v5, v2, v3, v0, v1
        butterfly_ntt_vec v4, v5, v6, v7, v21, v0
        str     q4, [x19], #16
        sub     x25, x19, #16
        str     q5, [x25, x26]
        cmp     x19, x20
        b.ne    10b
24:
        add     x4, x4, #1
        add     x6, x6, x2, lsl #1
        cmp     x4, x3
        b.ne    9b
        lsr     x2, x2, #1
        lsl     x3, x3, #1
        cmp     x3, #256
        b.ne    8b
        restore_d8_d11
        ldr     x27, [sp, #64]
        ldp     x25, x26, [sp, #48]
        ldp     x23, x24, [sp, #32]
        ldp     x21, x22, [sp, #16]
        ldp     x19, x20, [sp], #80
        .cfi_restore x27
        .cfi_restore x26
        .cfi_restore x25
        .cfi_restore x24
        .cfi_restore x23
        .cfi_restore x22
        .cfi_restore x21
        .cfi_restore x20
        .cfi_restore x19
        .cfi_adjust_cfa_offset -80
        ret
        .cfi_endproc
.size ansa1_ntt_aarch64_layers_2_to_128, .-ansa1_ntt_aarch64_layers_2_to_128

.global ansa1_ntt_aarch64_layers_256_to_512
.type ansa1_ntt_aarch64_layers_256_to_512, %function
ansa1_ntt_aarch64_layers_256_to_512:
        .cfi_startproc
        save_d8_d11
        load_q  15
        dup     v0.4s, w15             // q
        mov     w3, #1
        dup     v1.4s, w3              // one
        add     x2, x1, #2048         // root + 256
        mov     x3, #128
17:
        ldp     x4, x6, [x2], #16
        dup     v2.2s, w4
        lsr     x5, x4, #32
        dup     v3.2s, w5
        dup     v24.2s, w6
        lsr     x5, x6, #32
        dup     v25.2s, w5
        ldr     d4, [x0]
        ldr     d5, [x0, #8]
        ldr     d8, [x0, #16]
        ldr     d9, [x0, #24]
        plantard_const_vec2 v6, v5, v2, v3, v0, v1
        plantard_const_vec2 v10, v9, v24, v25, v0, v1
        butterfly_ntt_vec2 v4, v5, v6, v7, v21, v0
        butterfly_ntt_vec2 v8, v9, v10, v11, v21, v0
        str     d4, [x0]
        str     d5, [x0, #8]
        str     d8, [x0, #16]
        str     d9, [x0, #24]
        add     x0, x0, #32
        subs    x3, x3, #1
        b.ne    17b

        sub     x0, x0, #4096
        add     x2, x1, #4096         // root + 512
        mov     x3, #128
18:
        load_twiddles2 2, 4, 5, 6, 7, v2, v3
        load_twiddles2 2, 8, 9, 10, 11, v24, v25
        ld2     {v4.2s, v5.2s}, [x0]
        add     x12, x0, #16
        ld2     {v8.2s, v9.2s}, [x12]
        plantard_const_vec2 v6, v5, v2, v3, v0, v1
        plantard_const_vec2 v10, v9, v24, v25, v0, v1
        butterfly_ntt_vec2 v4, v5, v6, v7, v21, v0
        butterfly_ntt_vec2 v8, v9, v10, v11, v21, v0
        st2     {v4.2s, v5.2s}, [x0], #16
        st2     {v8.2s, v9.2s}, [x0], #16
        subs    x3, x3, #1
        b.ne    18b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_ntt_aarch64_layers_256_to_512, .-ansa1_ntt_aarch64_layers_256_to_512

.global ansa1_intt_aarch64_first_layer
.type ansa1_intt_aarch64_first_layer, %function
ansa1_intt_aarch64_first_layer:
        .cfi_startproc
        mov     x2, #256
        load_q  15
        dup     v0.4s, w15             // q
        mov     w3, #1
        dup     v1.4s, w3              // one
3:
        load_twiddles2 1, 4, 5, 6, 7, v2, v3
        ld2     {v4.2s, v5.2s}, [x0]
        butterfly_intt_vec2 v4, v5, v6, v7, v0
        plantard_const_vec2 v5, v6, v2, v3, v0, v1
        st2     {v4.2s, v5.2s}, [x0], #16
        subs    x2, x2, #1
        b.ne    3b
        ret
        .cfi_endproc
.size ansa1_intt_aarch64_first_layer, .-ansa1_intt_aarch64_first_layer

.global ansa1_intt_aarch64_dual_first_layer
.type ansa1_intt_aarch64_dual_first_layer, %function
ansa1_intt_aarch64_dual_first_layer:
        .cfi_startproc
        mov     x3, #512
        load_q  15
4:
        ldp     w4, w5, [x0]
        ldp     w6, w7, [x1]
        ldr     x8, [x2], #8
        add     x9, x4, x5
        sub     x10, x4, x5
        add     x11, x6, x7
        sub     x12, x6, x7
        con_sub x9, x9, x15, x13
        con_add x10, x10, x15, x13
        con_sub x11, x11, x15, x13
        con_add x12, x12, x15, x13
        plantard_const x10, x10, x8, x15, x13
        plantard_const x12, x12, x8, x15, x13
        stp     w9, w10, [x0], #8
        stp     w11, w12, [x1], #8
        subs    x3, x3, #1
        b.ne    4b
        ret
        .cfi_endproc
.size ansa1_intt_aarch64_dual_first_layer, .-ansa1_intt_aarch64_dual_first_layer

.global ansa1_intt_aarch64_layer_len2
.type ansa1_intt_aarch64_layer_len2, %function
ansa1_intt_aarch64_layer_len2:
        .cfi_startproc
        save_d8_d11
        mov     x2, #128
        load_q  15
        dup     v0.4s, w15             // q
        mov     w3, #1
        dup     v1.4s, w3              // one
19:
        ldp     x4, x6, [x1], #16
        dup     v2.2s, w4
        lsr     x5, x4, #32
        dup     v3.2s, w5
        dup     v24.2s, w6
        lsr     x5, x6, #32
        dup     v25.2s, w5
        ldr     d4, [x0]
        ldr     d5, [x0, #8]
        ldr     d8, [x0, #16]
        ldr     d9, [x0, #24]
        butterfly_intt_vec2 v4, v5, v6, v7, v0
        plantard_const_vec2 v5, v6, v2, v3, v0, v1
        butterfly_intt_vec2 v8, v9, v10, v11, v0
        plantard_const_vec2 v9, v10, v24, v25, v0, v1
        str     d4, [x0]
        str     d5, [x0, #8]
        str     d8, [x0, #16]
        str     d9, [x0, #24]
        add     x0, x0, #32
        subs    x2, x2, #1
        b.ne    19b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_intt_aarch64_layer_len2, .-ansa1_intt_aarch64_layer_len2

.global ansa1_intt_dual_aarch64_layer_len2
.type ansa1_intt_dual_aarch64_layer_len2, %function
ansa1_intt_dual_aarch64_layer_len2:
        .cfi_startproc
        save_d8_d11
        mov     x3, #128
        load_q  15
        dup     v0.4s, w15             // q
        mov     w4, #1
        dup     v1.4s, w4              // one
20:
        ldp     x4, x6, [x2], #16
        dup     v2.2s, w4
        lsr     x5, x4, #32
        dup     v3.2s, w5
        dup     v29.2s, w6
        lsr     x5, x6, #32
        dup     v30.2s, w5
        ldr     d4, [x0]
        ldr     d5, [x0, #8]
        ldr     d8, [x0, #16]
        ldr     d9, [x0, #24]
        ldr     d21, [x1]
        ldr     d22, [x1, #8]
        ldr     d25, [x1, #16]
        ldr     d26, [x1, #24]
        butterfly_intt_vec2 v4, v5, v6, v7, v0
        plantard_const_vec2 v5, v6, v2, v3, v0, v1
        butterfly_intt_vec2 v8, v9, v10, v11, v0
        plantard_const_vec2 v9, v10, v29, v30, v0, v1
        butterfly_intt_vec2 v21, v22, v23, v24, v0
        plantard_const_vec2 v22, v23, v2, v3, v0, v1
        butterfly_intt_vec2 v25, v26, v27, v28, v0
        plantard_const_vec2 v26, v27, v29, v30, v0, v1
        str     d4, [x0]
        str     d5, [x0, #8]
        str     d8, [x0, #16]
        str     d9, [x0, #24]
        str     d21, [x1]
        str     d22, [x1, #8]
        str     d25, [x1, #16]
        str     d26, [x1, #24]
        add     x0, x0, #32
        add     x1, x1, #32
        subs    x3, x3, #1
        b.ne    20b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_intt_dual_aarch64_layer_len2, .-ansa1_intt_dual_aarch64_layer_len2

.global ansa1_intt_aarch64_layers_len4_to_256
.type ansa1_intt_aarch64_layers_len4_to_256, %function
ansa1_intt_aarch64_layers_len4_to_256:
        .cfi_startproc
        stp     x19, x20, [sp, #-80]!
        .cfi_adjust_cfa_offset 80
        .cfi_rel_offset x19, 0
        .cfi_rel_offset x20, 8
        stp     x21, x22, [sp, #16]
        .cfi_rel_offset x21, 16
        .cfi_rel_offset x22, 24
        stp     x23, x24, [sp, #32]
        .cfi_rel_offset x23, 32
        .cfi_rel_offset x24, 40
        stp     x25, x26, [sp, #48]
        .cfi_rel_offset x25, 48
        .cfi_rel_offset x26, 56
        str     x27, [sp, #64]
        .cfi_rel_offset x27, 64
        save_d8_d11
        load_q  15
        dup     v0.4s, w15             // q
        mov     w21, #1
        dup     v1.4s, w21             // one
        mov     x2, #4                // len
        mov     x3, #128              // h
11:
        mov     x4, #0                // i
        mov     x6, #0                // start
        add     x27, x1, x3, lsl #3   // root_inv + h
12:
        ldr     x5, [x27], #8
        add     x7, x6, x2            // stop
        add     x19, x0, x6, lsl #2
        add     x20, x0, x7, lsl #2
        dup     v2.4s, w5
        lsr     x21, x5, #32
        dup     v3.4s, w21
        lsl     x26, x2, #2
        cmp     x2, #8
        b.lo    13f
25:
        ldr     q4, [x19]
        ldr     q8, [x19, #16]
        add     x25, x19, x26
        ldr     q5, [x25]
        ldr     q9, [x25, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        plantard_const_vec v9, v10, v2, v3, v0, v1
        str     q4, [x19]
        str     q8, [x19, #16]
        str     q5, [x25]
        str     q9, [x25, #16]
        add     x19, x19, #32
        cmp     x19, x20
        b.ne    25b
        b       26f
13:
        ldr     q4, [x19]
        ldr     q5, [x19, x26]
        butterfly_intt_vec v4, v5, v6, v7, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        str     q4, [x19], #16
        sub     x25, x19, #16
        str     q5, [x25, x26]
        cmp     x19, x20
        b.ne    13b
26:
        add     x4, x4, #1
        add     x6, x6, x2, lsl #1
        cmp     x4, x3
        b.ne    12b
        lsl     x2, x2, #1
        lsr     x3, x3, #1
        cmp     x2, #512
        b.ne    11b
        restore_d8_d11
        ldr     x27, [sp, #64]
        ldp     x25, x26, [sp, #48]
        ldp     x23, x24, [sp, #32]
        ldp     x21, x22, [sp, #16]
        ldp     x19, x20, [sp], #80
        .cfi_restore x27
        .cfi_restore x26
        .cfi_restore x25
        .cfi_restore x24
        .cfi_restore x23
        .cfi_restore x22
        .cfi_restore x21
        .cfi_restore x20
        .cfi_restore x19
        .cfi_adjust_cfa_offset -80
        ret
        .cfi_endproc
.size ansa1_intt_aarch64_layers_len4_to_256, .-ansa1_intt_aarch64_layers_len4_to_256

.global ansa1_intt_dual_aarch64_layers_len4_to_256
.type ansa1_intt_dual_aarch64_layers_len4_to_256, %function
ansa1_intt_dual_aarch64_layers_len4_to_256:
        .cfi_startproc
        stp     x19, x20, [sp, #-112]!
        .cfi_adjust_cfa_offset 112
        .cfi_rel_offset x19, 0
        .cfi_rel_offset x20, 8
        stp     x21, x22, [sp, #16]
        .cfi_rel_offset x21, 16
        .cfi_rel_offset x22, 24
        stp     x23, x24, [sp, #32]
        .cfi_rel_offset x23, 32
        .cfi_rel_offset x24, 40
        stp     x25, x26, [sp, #48]
        .cfi_rel_offset x25, 48
        .cfi_rel_offset x26, 56
        stp     x27, x28, [sp, #64]
        .cfi_rel_offset x27, 64
        .cfi_rel_offset x28, 72
        stp     x29, x30, [sp, #80]
        .cfi_rel_offset x29, 80
        .cfi_rel_offset x30, 88
        str     x3, [sp, #96]
        save_d8_d11
        load_q  15
        dup     v0.4s, w15             // q
        mov     w22, #1
        dup     v1.4s, w22             // one
        mov     x3, x2                // root_inv base
        mov     x2, #4                // len
        mov     x4, #128              // h
14:
        mov     x5, #0                // i
        mov     x6, #0                // start
        add     x9, x3, x4, lsl #3    // root_inv + h
15:
        ldr     x7, [x9], #8
        add     x8, x6, x2            // stop
        add     x19, x0, x6, lsl #2
        add     x20, x1, x6, lsl #2
        add     x21, x0, x8, lsl #2
        dup     v2.4s, w7
        lsr     x22, x7, #32
        dup     v3.4s, w22
        lsl     x23, x2, #2
        cmp     x2, #8
        b.lo    16f
27:
        add     x25, x19, x23
        add     x26, x20, x23
        ldr     q4, [x19]
        ldr     q8, [x19, #16]
        ldr     q5, [x25]
        ldr     q9, [x25, #16]
        ldr     q21, [x20]
        ldr     q25, [x20, #16]
        ldr     q22, [x26]
        ldr     q26, [x26, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        butterfly_intt_vec v21, v22, v23, v24, v0
        butterfly_intt_vec v25, v26, v27, v28, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        plantard_const_vec v9, v10, v2, v3, v0, v1
        plantard_const_vec v22, v23, v2, v3, v0, v1
        plantard_const_vec v26, v27, v2, v3, v0, v1
        str     q4, [x19]
        str     q8, [x19, #16]
        str     q5, [x25]
        str     q9, [x25, #16]
        str     q21, [x20]
        str     q25, [x20, #16]
        str     q22, [x26]
        str     q26, [x26, #16]
        add     x19, x19, #32
        add     x20, x20, #32
        cmp     x19, x21
        b.ne    27b
        b       28f
16:
        ldr     q4, [x19]
        ldr     q5, [x19, x23]
        ldr     q21, [x20]
        ldr     q22, [x20, x23]
        butterfly_intt_vec v4, v5, v6, v7, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        butterfly_intt_vec v21, v22, v23, v24, v0
        plantard_const_vec v22, v23, v2, v3, v0, v1
        str     q4, [x19], #16
        sub     x22, x19, #16
        str     q5, [x22, x23]
        str     q21, [x20], #16
        sub     x22, x20, #16
        str     q22, [x22, x23]
        cmp     x19, x21
        b.ne    16b
28:
        add     x5, x5, #1
        add     x6, x6, x2, lsl #1
        cmp     x5, x4
        b.ne    15b
        lsl     x2, x2, #1
        lsr     x4, x4, #1
        cmp     x2, #512
        b.ne    14b
        restore_d8_d11
        ldr     x3, [sp, #96]
        ldp     x29, x30, [sp, #80]
        ldp     x27, x28, [sp, #64]
        ldp     x25, x26, [sp, #48]
        ldp     x23, x24, [sp, #32]
        ldp     x21, x22, [sp, #16]
        ldp     x19, x20, [sp], #112
        .cfi_restore x30
        .cfi_restore x29
        .cfi_restore x28
        .cfi_restore x27
        .cfi_restore x26
        .cfi_restore x25
        .cfi_restore x24
        .cfi_restore x23
        .cfi_restore x22
        .cfi_restore x21
        .cfi_restore x20
        .cfi_restore x19
        .cfi_adjust_cfa_offset -112
        ret
        .cfi_endproc
.size ansa1_intt_dual_aarch64_layers_len4_to_256, .-ansa1_intt_dual_aarch64_layers_len4_to_256

.global ansa1_intt_aarch64_last_layer
.type ansa1_intt_aarch64_last_layer, %function
ansa1_intt_aarch64_last_layer:
        .cfi_startproc
        save_d8_d11
        add     x3, x0, #2048
        mov     x4, #64
        load_q  15
        dup     v0.4s, w15             // q
        mov     w5, #1
        dup     v1.4s, w5              // one
        dup     v2.4s, w1
        lsr     x5, x1, #32
        dup     v3.4s, w5
        dup     v24.4s, w2
        lsr     x5, x2, #32
        dup     v25.4s, w5
21:
        ldr     q4, [x0]
        ldr     q8, [x0, #16]
        ldr     q5, [x3]
        ldr     q9, [x3, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v4, v4, v2, v3, v0, v1
        plantard_const_vec v5, v6, v24, v25, v0, v1
        plantard_const_vec v8, v8, v2, v3, v0, v1
        plantard_const_vec v9, v10, v24, v25, v0, v1
        str     q4, [x0]
        str     q8, [x0, #16]
        str     q5, [x3]
        str     q9, [x3, #16]
        add     x0, x0, #32
        add     x3, x3, #32
        subs    x4, x4, #1
        b.ne    21b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_intt_aarch64_last_layer, .-ansa1_intt_aarch64_last_layer

.global ansa1_intt_dual_aarch64_last_layer
.type ansa1_intt_dual_aarch64_last_layer, %function
ansa1_intt_dual_aarch64_last_layer:
        .cfi_startproc
        save_d8_d11
        add     x4, x0, #2048
        add     x5, x1, #2048
        mov     x6, #64
        load_q  15
        dup     v0.4s, w15             // q
        mov     w7, #1
        dup     v1.4s, w7              // one
        dup     v2.4s, w2
        lsr     x7, x2, #32
        dup     v3.4s, w7
        dup     v24.4s, w3
        lsr     x7, x3, #32
        dup     v25.4s, w7
22:
        ldr     q4, [x0]
        ldr     q8, [x0, #16]
        ldr     q5, [x4]
        ldr     q9, [x4, #16]
        ldr     q21, [x1]
        ldr     q26, [x1, #16]
        ldr     q22, [x5]
        ldr     q27, [x5, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v4, v4, v2, v3, v0, v1
        plantard_const_vec v5, v6, v24, v25, v0, v1
        plantard_const_vec v8, v8, v2, v3, v0, v1
        plantard_const_vec v9, v10, v24, v25, v0, v1
        butterfly_intt_vec v21, v22, v23, v30, v0
        butterfly_intt_vec v26, v27, v28, v29, v0
        plantard_const_vec v21, v21, v2, v3, v0, v1
        plantard_const_vec v22, v23, v24, v25, v0, v1
        plantard_const_vec v26, v26, v2, v3, v0, v1
        plantard_const_vec v27, v28, v24, v25, v0, v1
        str     q4, [x0]
        str     q8, [x0, #16]
        str     q5, [x4]
        str     q9, [x4, #16]
        str     q21, [x1]
        str     q26, [x1, #16]
        str     q22, [x5]
        str     q27, [x5, #16]
        add     x0, x0, #32
        add     x4, x4, #32
        add     x1, x1, #32
        add     x5, x5, #32
        subs    x6, x6, #1
        b.ne    22b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_intt_dual_aarch64_last_layer, .-ansa1_intt_dual_aarch64_last_layer

.global ansa1_intt_dual_aarch64_tail_after_first
.type ansa1_intt_dual_aarch64_tail_after_first, %function
ansa1_intt_dual_aarch64_tail_after_first:
        .cfi_startproc
        stp     x19, x20, [sp, #-144]!
        .cfi_adjust_cfa_offset 144
        .cfi_rel_offset x19, 0
        .cfi_rel_offset x20, 8
        stp     x21, x22, [sp, #16]
        .cfi_rel_offset x21, 16
        .cfi_rel_offset x22, 24
        stp     x23, x24, [sp, #32]
        .cfi_rel_offset x23, 32
        .cfi_rel_offset x24, 40
        stp     x25, x26, [sp, #48]
        .cfi_rel_offset x25, 48
        .cfi_rel_offset x26, 56
        stp     x27, x28, [sp, #64]
        .cfi_rel_offset x27, 64
        .cfi_rel_offset x28, 72
        stp     x29, x30, [sp, #80]
        .cfi_rel_offset x29, 80
        .cfi_rel_offset x30, 88
        stp     x0, x1, [sp, #96]
        stp     x2, x3, [sp, #112]
        str     x4, [sp, #128]
        save_d8_d11

        load_q  15
        dup     v0.4s, w15             // q
        mov     w4, #1
        dup     v1.4s, w4              // one

        add     x9, x2, #2048         // root_inv + 256
        mov     x10, #128
29:
        ldp     x4, x6, [x9], #16
        dup     v2.2s, w4
        lsr     x5, x4, #32
        dup     v3.2s, w5
        dup     v29.2s, w6
        lsr     x5, x6, #32
        dup     v30.2s, w5
        ldr     d4, [x0]
        ldr     d5, [x0, #8]
        ldr     d8, [x0, #16]
        ldr     d9, [x0, #24]
        ldr     d21, [x1]
        ldr     d22, [x1, #8]
        ldr     d25, [x1, #16]
        ldr     d26, [x1, #24]
        butterfly_intt_vec2 v4, v5, v6, v7, v0
        plantard_const_vec2 v5, v6, v2, v3, v0, v1
        butterfly_intt_vec2 v8, v9, v10, v11, v0
        plantard_const_vec2 v9, v10, v29, v30, v0, v1
        butterfly_intt_vec2 v21, v22, v23, v24, v0
        plantard_const_vec2 v22, v23, v2, v3, v0, v1
        butterfly_intt_vec2 v25, v26, v27, v28, v0
        plantard_const_vec2 v26, v27, v29, v30, v0, v1
        str     d4, [x0]
        str     d5, [x0, #8]
        str     d8, [x0, #16]
        str     d9, [x0, #24]
        str     d21, [x1]
        str     d22, [x1, #8]
        str     d25, [x1, #16]
        str     d26, [x1, #24]
        add     x0, x0, #32
        add     x1, x1, #32
        subs    x10, x10, #1
        b.ne    29b

        ldp     x0, x1, [sp, #128]
        ldr     x3, [sp, #144]        // root_inv base
        mov     x2, #4                // len
        mov     x4, #128              // h
30:
        mov     x5, #0                // i
        mov     x6, #0                // start
        add     x9, x3, x4, lsl #3    // root_inv + h
31:
        ldr     x7, [x9], #8
        add     x8, x6, x2            // stop
        add     x19, x0, x6, lsl #2
        add     x20, x1, x6, lsl #2
        add     x21, x0, x8, lsl #2
        dup     v2.4s, w7
        lsr     x22, x7, #32
        dup     v3.4s, w22
        lsl     x23, x2, #2
        cmp     x2, #8
        b.lo    32f
33:
        add     x25, x19, x23
        add     x26, x20, x23
        ldr     q4, [x19]
        ldr     q8, [x19, #16]
        ldr     q5, [x25]
        ldr     q9, [x25, #16]
        ldr     q21, [x20]
        ldr     q25, [x20, #16]
        ldr     q22, [x26]
        ldr     q26, [x26, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        butterfly_intt_vec v21, v22, v23, v24, v0
        butterfly_intt_vec v25, v26, v27, v28, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        plantard_const_vec v9, v10, v2, v3, v0, v1
        plantard_const_vec v22, v23, v2, v3, v0, v1
        plantard_const_vec v26, v27, v2, v3, v0, v1
        str     q4, [x19]
        str     q8, [x19, #16]
        str     q5, [x25]
        str     q9, [x25, #16]
        str     q21, [x20]
        str     q25, [x20, #16]
        str     q22, [x26]
        str     q26, [x26, #16]
        add     x19, x19, #32
        add     x20, x20, #32
        cmp     x19, x21
        b.ne    33b
        b       34f
32:
        ldr     q4, [x19]
        ldr     q5, [x19, x23]
        ldr     q21, [x20]
        ldr     q22, [x20, x23]
        butterfly_intt_vec v4, v5, v6, v7, v0
        plantard_const_vec v5, v6, v2, v3, v0, v1
        butterfly_intt_vec v21, v22, v23, v24, v0
        plantard_const_vec v22, v23, v2, v3, v0, v1
        str     q4, [x19], #16
        sub     x22, x19, #16
        str     q5, [x22, x23]
        str     q21, [x20], #16
        sub     x22, x20, #16
        str     q22, [x22, x23]
        cmp     x19, x21
        b.ne    32b
34:
        add     x5, x5, #1
        add     x6, x6, x2, lsl #1
        cmp     x5, x4
        b.ne    31b
        lsl     x2, x2, #1
        lsr     x4, x4, #1
        cmp     x2, #512
        b.ne    30b

        ldp     x0, x1, [sp, #128]
        ldr     x11, [sp, #152]       // inv_n
        ldr     x12, [sp, #160]       // root_inv[1]
        add     x4, x0, #2048
        add     x5, x1, #2048
        mov     x6, #64
        dup     v2.4s, w11
        lsr     x7, x11, #32
        dup     v3.4s, w7
        dup     v24.4s, w12
        lsr     x7, x12, #32
        dup     v25.4s, w7
35:
        ldr     q4, [x0]
        ldr     q8, [x0, #16]
        ldr     q5, [x4]
        ldr     q9, [x4, #16]
        ldr     q21, [x1]
        ldr     q26, [x1, #16]
        ldr     q22, [x5]
        ldr     q27, [x5, #16]
        butterfly_intt_vec v4, v5, v6, v7, v0
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v4, v4, v2, v3, v0, v1
        plantard_const_vec v5, v6, v24, v25, v0, v1
        plantard_const_vec v8, v8, v2, v3, v0, v1
        plantard_const_vec v9, v10, v24, v25, v0, v1
        butterfly_intt_vec v21, v22, v23, v30, v0
        butterfly_intt_vec v26, v27, v28, v29, v0
        plantard_const_vec v21, v21, v2, v3, v0, v1
        plantard_const_vec v22, v23, v24, v25, v0, v1
        plantard_const_vec v26, v26, v2, v3, v0, v1
        plantard_const_vec v27, v28, v24, v25, v0, v1
        str     q4, [x0]
        str     q8, [x0, #16]
        str     q5, [x4]
        str     q9, [x4, #16]
        str     q21, [x1]
        str     q26, [x1, #16]
        str     q22, [x5]
        str     q27, [x5, #16]
        add     x0, x0, #32
        add     x4, x4, #32
        add     x1, x1, #32
        add     x5, x5, #32
        subs    x6, x6, #1
        b.ne    35b

        restore_d8_d11
        ldp     x29, x30, [sp, #80]
        ldp     x27, x28, [sp, #64]
        ldp     x25, x26, [sp, #48]
        ldp     x23, x24, [sp, #32]
        ldp     x21, x22, [sp, #16]
        ldp     x19, x20, [sp], #144
        .cfi_restore x30
        .cfi_restore x29
        .cfi_restore x28
        .cfi_restore x27
        .cfi_restore x26
        .cfi_restore x25
        .cfi_restore x24
        .cfi_restore x23
        .cfi_restore x22
        .cfi_restore x21
        .cfi_restore x20
        .cfi_restore x19
        .cfi_adjust_cfa_offset -144
        ret
        .cfi_endproc
.size ansa1_intt_dual_aarch64_tail_after_first, .-ansa1_intt_dual_aarch64_tail_after_first

.global ansa1_ntt_mul_intt_aarch64_first_layer
.type ansa1_ntt_mul_intt_aarch64_first_layer, %function
ansa1_ntt_mul_intt_aarch64_first_layer:
        .cfi_startproc
        save_d8_d11
        mov     x4, #128
        load_q  15
        dup     v0.4s, w15             // q
        mov     w5, #1
        dup     v1.4s, w5              // one
        load_plantard_r 16
        dup     v2.4s, w16
        lsr     x5, x16, #32
        dup     v3.4s, w5
5:
        ld2     {v4.4s, v5.4s}, [x1], #32
        ld2     {v6.4s, v7.4s}, [x2], #32
        ld2     {v24.4s, v25.4s}, [x3], #32
        plantard_mul_vec v8, v4, v6, v2, v3, v0, v1
        plantard_mul_vec v9, v5, v7, v2, v3, v0, v1
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v9, v10, v24, v25, v0, v1
        st2     {v8.4s, v9.4s}, [x0], #32
        subs    x4, x4, #1
        b.ne    5b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_ntt_mul_intt_aarch64_first_layer, .-ansa1_ntt_mul_intt_aarch64_first_layer

.global ansa1_ntt_mul_intt_dual_aarch64_first_layer
.type ansa1_ntt_mul_intt_dual_aarch64_first_layer, %function
ansa1_ntt_mul_intt_dual_aarch64_first_layer:
        .cfi_startproc
        save_d8_d11
        mov     x7, #128
        load_q  15
        dup     v0.4s, w15             // q
        mov     w8, #1
        dup     v1.4s, w8              // one
        load_plantard_r 16
        dup     v2.4s, w16
        lsr     x8, x16, #32
        dup     v3.4s, w8
6:
        ld2     {v24.4s, v25.4s}, [x6], #32

        ld2     {v4.4s, v5.4s}, [x1], #32
        ld2     {v6.4s, v7.4s}, [x2], #32
        plantard_mul_vec v8, v4, v6, v2, v3, v0, v1
        plantard_mul_vec v9, v5, v7, v2, v3, v0, v1
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v9, v10, v24, v25, v0, v1
        st2     {v8.4s, v9.4s}, [x0], #32

        ld2     {v4.4s, v5.4s}, [x4], #32
        ld2     {v6.4s, v7.4s}, [x5], #32
        plantard_mul_vec v8, v4, v6, v2, v3, v0, v1
        plantard_mul_vec v9, v5, v7, v2, v3, v0, v1
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v9, v10, v24, v25, v0, v1
        st2     {v8.4s, v9.4s}, [x3], #32

        subs    x7, x7, #1
        b.ne    6b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_ntt_mul_intt_dual_aarch64_first_layer, .-ansa1_ntt_mul_intt_dual_aarch64_first_layer

.global ansa1_ntt_mul_intt_dual_shared_rhs_aarch64_first_layer
.type ansa1_ntt_mul_intt_dual_shared_rhs_aarch64_first_layer, %function
ansa1_ntt_mul_intt_dual_shared_rhs_aarch64_first_layer:
        .cfi_startproc
        save_d8_d11
        mov     x6, #128
        load_q  15
        dup     v0.4s, w15             // q
        mov     w7, #1
        dup     v1.4s, w7              // one
        load_plantard_r 16
        dup     v2.4s, w16
        lsr     x7, x16, #32
        dup     v3.4s, w7
7:
        ld2     {v24.4s, v25.4s}, [x5], #32
        ld2     {v6.4s, v7.4s}, [x2], #32

        ld2     {v4.4s, v5.4s}, [x1], #32
        plantard_mul_vec v8, v4, v6, v2, v3, v0, v1
        plantard_mul_vec v9, v5, v7, v2, v3, v0, v1
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v9, v10, v24, v25, v0, v1
        st2     {v8.4s, v9.4s}, [x0], #32

        ld2     {v4.4s, v5.4s}, [x4], #32
        plantard_mul_vec v8, v4, v6, v2, v3, v0, v1
        plantard_mul_vec v9, v5, v7, v2, v3, v0, v1
        butterfly_intt_vec v8, v9, v10, v11, v0
        plantard_const_vec v9, v10, v24, v25, v0, v1
        st2     {v8.4s, v9.4s}, [x3], #32

        subs    x6, x6, #1
        b.ne    7b
        restore_d8_d11
        ret
        .cfi_endproc
.size ansa1_ntt_mul_intt_dual_shared_rhs_aarch64_first_layer, .-ansa1_ntt_mul_intt_dual_shared_rhs_aarch64_first_layer

#endif
