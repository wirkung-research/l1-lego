/*
 * l1_lego_abi.h — Zero-FP Binary ABI Contract for l1-lego
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#ifndef WIRKUNG_L1_LEGO_ABI_H
#define WIRKUNG_L1_LEGO_ABI_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#define WIRKUNG_L1_LEGO_STATIC_ASSERT(cond, msg) static_assert((cond), msg)
#define WIRKUNG_L1_LEGO_ALIGNAS(n) alignas(n)
#else
#include <assert.h>
#define WIRKUNG_L1_LEGO_STATIC_ASSERT(cond, msg) _Static_assert((cond), msg)
#define WIRKUNG_L1_LEGO_ALIGNAS(n) __attribute__((aligned(n)))
#endif

/* Exact integer Q1.30 routing weight domain [0, 2^30 - 1] (zero IEEE-754 floats) */
#define WIRKUNG_L1_LEGO_Q30_SHIFT 30u
#define WIRKUNG_L1_LEGO_Q30_ONE   (1u << 30)
#define WIRKUNG_L1_LEGO_Q30_MAX   ((1u << 30) - 1u)

/* Dual-lock sentinel values (wildcard 0xFF never receives cross-silo 3/2 boost) */
#define WIRKUNG_L1_LEGO_DUAL_LOCK_NONE     0x00u
#define WIRKUNG_L1_LEGO_DUAL_LOCK_WILDCARD 0xFFu

/*
 * MathSig128:
 *   16 B signed int8 invariant payload (`inv_q8[16]`, 128 bits)
 *   + 16 B routing, Bloom disjointness, category/functor, and dual-lock metadata
 *   = 32 B aligned record.
 */
typedef struct WIRKUNG_L1_LEGO_ALIGNAS(32) MathSig128 {
    int8_t   inv_q8[16];
    uint64_t bloom_disjoint64;
    uint16_t categ_functors;
    uint16_t dual_lock;
    uint32_t rel_flags_tag;
} MathSig128;

WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(((MathSig128 *)0)->inv_q8) == 16u,
                              "MathSig128 invariant core is 16 B (128 bits)");
WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(MathSig128) == 32u,
                              "MathSig128 record is 32 B");
WIRKUNG_L1_LEGO_STATIC_ASSERT(offsetof(MathSig128, bloom_disjoint64) == 16u,
                              "bloom_disjoint64 offset is 16");
WIRKUNG_L1_LEGO_STATIC_ASSERT(offsetof(MathSig128, rel_flags_tag) == 28u,
                              "rel_flags_tag offset is 28");

static inline uint32_t l1_lego_pack_rel_flags(uint8_t rel_id, uint8_t stratum,
                                              uint8_t split_bucket, uint32_t family_tag20) {
    return (uint32_t)rel_id
         | (((uint32_t)(stratum & 0x3u)) << 8)
         | (((uint32_t)(split_bucket & 0x3u)) << 10)
         | (((uint32_t)(family_tag20 & 0xFFFFFu)) << 12);
}

static inline uint8_t l1_lego_dual_lock_obs(uint16_t dl) {
    return (uint8_t)(dl >> 8);
}

static inline uint8_t l1_lego_dual_lock_lemma(uint16_t dl) {
    return (uint8_t)(dl & 0xFFu);
}

static inline uint16_t l1_lego_make_dual_lock(uint8_t obs_cls, uint8_t lemma_shape) {
    return (uint16_t)(((uint16_t)obs_cls << 8) | (uint16_t)lemma_shape);
}

/* Bit-exact 64-bit Zero-FP Q1.30 Hyperbolic Mobius Addition */
static inline uint32_t l1_lego_mobius_add_q30(uint32_t c_q30, uint32_t w_q30) {
    if (c_q30 > WIRKUNG_L1_LEGO_Q30_MAX) c_q30 = WIRKUNG_L1_LEGO_Q30_MAX;
    if (w_q30 > WIRKUNG_L1_LEGO_Q30_MAX) w_q30 = WIRKUNG_L1_LEGO_Q30_MAX;
    uint64_t rem = ((uint64_t)c_q30 + (uint64_t)w_q30) << 30;
    uint64_t den = (1ULL << 60) + (uint64_t)c_q30 * (uint64_t)w_q30;
    uint32_t q = 0u;
    for (int b = 29; b >= 0; --b) {
        rem <<= 1;
        if (rem >= den) {
            rem -= den;
            q |= (1u << b);
        }
    }
    return q;
}

uint64_t l1_lego_now_ns(void);
uint32_t l1_lego_crc32_ieee(const uint8_t *data, size_t len);
void     l1_lego_sha256(const uint8_t *msg, size_t len, uint8_t out[32]);
void     l1_lego_pack_trit256(const int8_t *trits_256, uint8_t *out_52b);
int      l1_lego_unpack_trit256_u8(const uint8_t *in_52b, uint8_t out_t[256]);
void     l1_lego_repack_trit256_u8(const uint8_t in_t[256], uint8_t out_52b[52]);

#ifdef __cplusplus
}
#endif

#endif /* WIRKUNG_L1_LEGO_ABI_H */
