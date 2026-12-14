/*
 * l1_lego.h — Sovereign Clean-Room C11 Zero-FP L1-Lego Engine
 *   Species S1: Matrix384 (384 B, 6 cache lines) + LegoIndex certified Kronecker index
 *   Species S2: LegoCarrier (32,512 B < 32 KiB L1D) + Kerr Cavity delta-memory
 *   Species S3: QVECLEG1 Compositional Multi-Organ Container + Circular 2-Opt UA Placement
 *   Morphisms:  Phi_{1->2}, Phi_{2<->3}, Phi_{1->3}
 *
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#ifndef WIRKUNG_L1_LEGO_H
#define WIRKUNG_L1_LEGO_H

#include "l1_lego_abi.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Species S1: Matrix384 (384 B, 6 cache lines) + LegoIndex + Cayley
 * ============================================================================ */
typedef struct {
    uint64_t pos[16];
    uint64_t neg[16];
    uint64_t active;
    uint32_t count;
    uint32_t pad;
    uint8_t  max_abs[64];
    uint8_t  reserved[48];
} Matrix384;

WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(Matrix384) == 384u, "six cache lines");

typedef struct LegoIndex LegoIndex;

typedef struct {
    uint32_t id;
    uint32_t score;
    uint32_t address;
    uint32_t reads;
    uint32_t bounds;
    uint32_t planes[6];
} LegoHit;

typedef struct {
    uint32_t n_rows;
    uint32_t active_pixels;
    uint32_t n_matrices;
    uint32_t tree_nodes;
    uint64_t active_prefixes;
} L1LegoIndexStats;

LegoIndex *lego_index(const MathSig128 *s, uint32_t n);
void       lego_close(LegoIndex *l);
LegoHit    lego_query(const LegoIndex *l, const MathSig128 *q, uint32_t blocked, uint64_t g, uint32_t min);
LegoHit    lego_query_certified(const LegoIndex *l, const MathSig128 *q, uint32_t blocked, uint64_t g, uint32_t min);
void       lego_window(const uint64_t planes[288], const MathSig128 *q, const MathSig128 *rows, uint32_t n, uint32_t out[3]);
unsigned   lego_address(const MathSig128 *s);
void       lego_cayley(const int64_t *a, const int64_t *b, unsigned n, uint32_t mask, uint64_t out[5]);
void       l1_lego_index_stats(const LegoIndex *l, L1LegoIndexStats *out);
uint32_t   l1_lego_index_matrix_words(const LegoIndex *l, uint32_t matrix_idx, Matrix384 *out);

/* ============================================================================
 * Species S2: LegoCarrier (32,512 B L1D State Carrier) + Kerr Cavity
 * ============================================================================ */
typedef struct {
    int32_t ring_h[3][192];     /*  2,304 B (K=4 Causal Ring Conv buffer) */
    int32_t depth_z[4][16];     /*    256 B (4 Depth planes gamma_0 in {0.30, 0.68, 0.90, 0.992}) */
    int32_t polarity_rho[4][8]; /*    128 B (Z_2 Mobius-Lorentz polarity) */
    int32_t holo_re[4][16];     /*    256 B (Holographic real 4x16) */
    int32_t holo_im[4][16];     /*    256 B (Holographic imag 4x16) */
    int32_t prev_h[192];        /*    768 B (Residual carry h_{t-1}) */
    int32_t kerr_M[4][32][24];  /* 12,288 B (Kerr Cavity O(1) Delta-Memory M_t) */
} LegoLayer;

WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(LegoLayer) == 16256u, "single four-field layer");

typedef struct {
    LegoLayer layers[2];
} LegoCarrier;

WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(LegoCarrier) == 32512u, "two packed four-field layers");

uint32_t lego_carrier_step(LegoCarrier *c, const MathSig128 *sig, int64_t vel_num, int64_t vel_den,
                           int rotor_s, int rotor_t, bool mrail_hit, uint32_t q055_th, bool *wrote);
void     lego_kerr(const uint64_t *planes, unsigned words, const int64_t *history, unsigned n,
                   int64_t loss, uint32_t counts[6], int64_t *threshold, uint32_t *fired);

/* ============================================================================
 * Species S3: QVECLEG1 Compositional Multi-Organ Container + Circular 2-Opt
 * ============================================================================ */
#define WIRKUNG_L1_LEGO_VOCAB_SIZE     4096u
#define WIRKUNG_L1_LEGO_MAX_ORGANS     64u
#define WIRKUNG_L1_LEGO_U_CORE_MAX     12u   /* 12 * 32 B = 384 B L1-Lego Core U-Basis */
#define WIRKUNG_L1_LEGO_U_DICT_MAX     128u  /* max 32 B U-bricks (12 core + 116 ext) */
#define WIRKUNG_L1_LEGO_U_TILE_MAX     48u   /* 48 * 8 B = 384 B L1-Lego 8B Tile Pool */
#define WIRKUNG_L1_LEGO_G_DICT_MAX     256u  /* max 52 B G-trit bricks */
#define WIRKUNG_L1_LEGO_UA_MAX         128u  /* Usage-Attention 128-symbol ring */
#define WIRKUNG_L1_LEGO_HOT_LG_MAX     15u   /* 15 hot int16 logits + 1 escape nibble */
#define WIRKUNG_L1_LEGO_ATOM_BYTES     160u

typedef struct __attribute__((packed)) {
    uint8_t  domain_id;
    uint8_t  torus_class;
    int16_t  g_scale_q12;
    int16_t  u_scale_q12;
    int16_t  sharp_q8;
    uint32_t atom_hash;
    uint8_t  g_trit_256[52];
    uint8_t  u_bits_256[32];
    uint16_t tok_ids[16];
    int16_t  tok_lg_q8[16];
} L1LegoAtom;

WIRKUNG_L1_LEGO_STATIC_ASSERT(sizeof(L1LegoAtom) == WIRKUNG_L1_LEGO_ATOM_BYTES, "L1LegoAtom is 160 B");

typedef struct __attribute__((packed)) {
    uint8_t  magic[8];          /* "QVECLEG1" */
    uint32_t version;           /* 1 */
    uint32_t n_organs;
    uint32_t total_atoms;
    uint32_t raw_atom_bytes;
    uint32_t dict_bytes;
    uint32_t payload_bytes;
    uint32_t archive_crc32;
    uint8_t  archive_sha256[32];
    uint32_t u_core_bricks;
    uint32_t u_ext_bricks;
    uint32_t u_tile_bricks;
    uint32_t g_bricks;
    uint32_t ua_n_syms;
    uint32_t hot_lg_n;
} QvecLeg1Header;

typedef struct __attribute__((packed)) {
    uint32_t organ_id;
    uint32_t n_atoms;
    uint8_t  domain_id;
    int8_t   phase_sign;
    uint16_t gain_q8;
    uint64_t syndrome_mask;
    uint8_t  proj_idx[24];
    char     name[32];
} QvecLeg1OrganMeta;

typedef struct {
    uint32_t    active;
    uint32_t    organ_id;
    uint8_t     domain_id;
    int8_t      phase_sign;
    uint16_t    gain_q8;
    uint64_t    syndrome_mask;
    char        name[32];
    L1LegoAtom *atoms;
    uint32_t    n_atoms;
    uint32_t    atoms_cap;
    uint32_t    body_crc32;
} L1LegoOrgan;

typedef struct {
    uint8_t     proj_idx[24];
    L1LegoOrgan organs[WIRKUNG_L1_LEGO_MAX_ORGANS];
    uint64_t    total_compositions;
} L1LegoField;

typedef struct {
    uint32_t n_organs;
    uint32_t total_atoms;
    uint32_t raw_atom_bytes;
    uint32_t archive_total_bytes;
    uint32_t header_and_dir_bytes;
    uint32_t dict_bytes;
    uint32_t payload_bytes;
    uint32_t u_core_bricks;
    uint32_t u_core_bytes;
    uint32_t u_ext_bricks;
    uint32_t u_tile_bricks;
    uint32_t g_bricks;
    uint32_t ua_n_syms;
    uint32_t ua_swaps_accepted;
    uint64_t ua_energy_before;
    uint64_t ua_energy_after;
    uint64_t ub_energy_before;
    uint64_t ub_energy_after;
    uint32_t n_lernen;
    uint32_t n_validieren;
    uint32_t n_pruefen;
    uint32_t pruefen_raw_bytes;
    uint32_t pruefen_payload_bytes;
    uint32_t pruefen_amortized_dict_bytes;
    uint32_t pruefen_mdl_bytes;
    uint32_t ua_4bit_hits;
    uint32_t ua_4bit_total;
    uint32_t pruefen_ua_4bit_hits;
    uint32_t pruefen_ua_4bit_total;
    uint32_t archive_crc32;
    uint8_t  archive_sha256[32];
    uint64_t pack_ns;
} L1LegoPackReport;

typedef struct {
    uint32_t crc_ok;
    uint32_t sha256_ok;
    uint32_t organs_verified;
    uint32_t atoms_verified;
    uint32_t bit_exact_atom_diff;
    uint32_t bit_exact_byte_diff;
    uint64_t unpack_ns;
} L1LegoVerifyReport;

typedef struct {
    uint32_t ok;
    uint32_t organ_a;
    uint32_t organ_b;
    uint32_t dst_organ;
    uint64_t syn_a;
    uint64_t syn_b;
    uint64_t syn_and;
    uint32_t atoms_a;
    uint32_t atoms_b;
    uint32_t atoms_merged;
    uint32_t duplicates_filtered;
    uint64_t elapsed_ns;
} L1LegoComposeReport;

uint64_t lego_2opt_energy(uint32_t n, const uint32_t *cooc, const uint8_t *sym_to_pos, uint32_t u);
uint32_t lego_run_2opt_ua(uint32_t n, const uint32_t *cooc, uint8_t *pos_to_sym, uint8_t *sym_to_pos, uint32_t sweeps);

void l1_lego_field_init(L1LegoField *f);
void l1_lego_field_free(L1LegoField *f);
int  l1_lego_organ_attach_atoms(L1LegoField *f, uint32_t organ_id, const char *name,
                                uint8_t domain_id, uint16_t gain_q8, int8_t phase_sign,
                                uint64_t syndrome_mask, const L1LegoAtom *atoms, uint32_t n_atoms);
int  l1_lego_organ_compose(L1LegoField *f, uint32_t organ_a, uint32_t organ_b,
                           uint32_t dst_organ, const char *dst_name, L1LegoComposeReport *rep);
int  l1_lego_qvecleg1_pack_buf(const L1LegoField *f, uint64_t organ_mask,
                               uint8_t **out_buf, size_t *out_len, L1LegoPackReport *rep);
int  l1_lego_qvecleg1_unpack_verify_buf(const L1LegoField *ref_field, uint64_t organ_mask,
                                        const uint8_t *buf, size_t len,
                                        L1LegoField *dst_field, L1LegoVerifyReport *vrep);
int  l1_lego_qvecleg1_pack(const L1LegoField *f, uint64_t organ_mask, const char *out_path, L1LegoPackReport *rep);
int  l1_lego_qvecleg1_unpack_verify(const L1LegoField *ref_field, uint64_t organ_mask,
                                    const char *lego_path, L1LegoField *dst_field, L1LegoVerifyReport *vrep);

/* ============================================================================
 * Transformation Morphisms: Phi_{1->2}, Phi_{2<->3}, Phi_{1->3}
 * ============================================================================ */
typedef struct {
    uint32_t steps_executed;
    uint32_t head_parity_mismatches;
    uint32_t polarity_bound_viol;
    uint32_t kerr_writes;
    uint32_t kerr_gate_fired;
    uint64_t kerr_gate_threshold;
    uint64_t cayley_pp;
    uint64_t cayley_pm;
    uint64_t cayley_re;
    uint64_t cayley_im;
    uint32_t max_surp_q30;
    uint64_t elapsed_ns;
} L1LegoMorph12Report;

typedef struct {
    uint32_t atoms_emitted;
    uint32_t archive_bytes;
    uint32_t raw_bytes;
    uint32_t ua_swaps;
    uint64_t ua_energy_before;
    uint64_t ua_energy_after;
    uint32_t max_atom_diff;
    uint32_t max_byte_diff;
    uint32_t carrier_roundtrip_diff;
    uint32_t polarity_sign_mismatches;
    uint64_t elapsed_ns;
} L1LegoMorph23Report;

typedef struct {
    uint32_t queries_tested;
    uint32_t organs_packed;
    uint32_t atoms_packed;
    uint32_t composed_atoms;
    uint32_t retrieval_mismatches;
    uint32_t max_atom_diff;
    uint64_t ua_energy_before;
    uint64_t ua_energy_after;
    uint32_t archive_bytes;
    uint64_t elapsed_ns;
} L1LegoMorph13Report;

int l1_lego_morph_s1_to_s2(const LegoIndex *idx, const MathSig128 *sigs, uint32_t n_sigs,
                           LegoCarrier *carrier, uint32_t q055_th, L1LegoMorph12Report *rep);
int l1_lego_morph_s2_to_s3(const LegoCarrier *carrier, L1LegoField *field, uint32_t organ_id,
                           uint32_t n_atoms, uint8_t **out_buf, size_t *out_len,
                           L1LegoMorph23Report *rep);
int l1_lego_morph_s3_to_s2(const uint8_t *buf, size_t len, const L1LegoField *ref_field,
                           uint64_t organ_mask, LegoCarrier *carrier, uint32_t q055_th,
                           L1LegoMorph23Report *rep);
int l1_lego_morph_s1_to_s3(const LegoIndex *idx, const MathSig128 *sigs, uint32_t n_sigs,
                           const MathSig128 *queries, uint32_t n_queries,
                           L1LegoField *field, L1LegoMorph13Report *rep);

#ifdef __cplusplus
}
#endif

#endif /* WIRKUNG_L1_LEGO_H */
