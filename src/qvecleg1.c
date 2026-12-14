/*
 * qvecleg1.c — Species S3: QVECLEG1 Compositional Multi-Organ Container + Circular 2-Opt UA
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "l1_lego.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    uint8_t *buf;
    size_t   len;
    size_t   cap;
    uint64_t bit_buf;
    int      bit_cnt;
    uint64_t total_bits;
    int      dry_run;
} LegoBitWriter;

static void bw_init(LegoBitWriter *bw, int dry_run) {
    memset(bw, 0, sizeof(*bw));
    bw->dry_run = dry_run;
    if (!dry_run) {
        bw->cap = 65536u;
        bw->buf = (uint8_t *)malloc(bw->cap);
    }
}

static void bw_put(LegoBitWriter *bw, uint32_t val, int nbits) {
    bw->total_bits += (uint64_t)nbits;
    if (bw->dry_run || !bw->buf) return;
    uint64_t mask = (nbits == 32) ? 0xFFFFFFFFULL : ((1ULL << nbits) - 1ULL);
    bw->bit_buf |= ((uint64_t)val & mask) << bw->bit_cnt;
    bw->bit_cnt += nbits;
    while (bw->bit_cnt >= 8) {
        if (bw->len >= bw->cap) {
            bw->cap *= 2u;
            uint8_t *nb = (uint8_t *)realloc(bw->buf, bw->cap);
            if (!nb) return;
            bw->buf = nb;
        }
        bw->buf[bw->len++] = (uint8_t)(bw->bit_buf & 0xFFu);
        bw->bit_buf >>= 8;
        bw->bit_cnt -= 8;
    }
}

static void bw_flush(LegoBitWriter *bw) {
    if (bw->dry_run || !bw->buf) return;
    if (bw->bit_cnt > 0) {
        if (bw->len >= bw->cap) {
            bw->cap *= 2u;
            uint8_t *nb = (uint8_t *)realloc(bw->buf, bw->cap);
            if (!nb) return;
            bw->buf = nb;
        }
        bw->buf[bw->len++] = (uint8_t)(bw->bit_buf & 0xFFu);
        bw->bit_buf = 0ULL;
        bw->bit_cnt = 0;
    }
}

typedef struct {
    const uint8_t *buf;
    size_t         len;
    size_t         pos;
    uint64_t       bit_buf;
    int            bit_cnt;
    int            err;
} LegoBitReader;

static void br_init(LegoBitReader *br, const uint8_t *buf, size_t len) {
    memset(br, 0, sizeof(*br));
    br->buf = buf;
    br->len = len;
}

static uint32_t br_get(LegoBitReader *br, int nbits) {
    while (br->bit_cnt < nbits) {
        if (br->pos >= br->len) {
            br->err = 1;
            return 0u;
        }
        br->bit_buf |= ((uint64_t)br->buf[br->pos++]) << br->bit_cnt;
        br->bit_cnt += 8;
    }
    uint64_t mask = (nbits == 32) ? 0xFFFFFFFFULL : ((1ULL << nbits) - 1ULL);
    uint32_t v = (uint32_t)(br->bit_buf & mask);
    br->bit_buf >>= nbits;
    br->bit_cnt -= nbits;
    return v;
}

static inline uint32_t lego_rule1_split(uint32_t organ_id, uint32_t atom_idx) {
    char key[48];
    int kl = snprintf(key, sizeof(key), "org:%u:atom:%u", organ_id, atom_idx);
    return l1_lego_crc32_ieee((const uint8_t *)key, (size_t)kl) & 3u;
}

static inline uint32_t lego_u_hamming(const uint8_t a[32], const uint8_t b[32]) {
    uint64_t wa[4], wb[4];
    memcpy(wa, a, 32u);
    memcpy(wb, b, 32u);
    return (uint32_t)(__builtin_popcountll(wa[0] ^ wb[0]) + __builtin_popcountll(wa[1] ^ wb[1])
                    + __builtin_popcountll(wa[2] ^ wb[2]) + __builtin_popcountll(wa[3] ^ wb[3]));
}

static inline int32_t lego_circ_delta(int32_t p_from, int32_t p_to, int32_t n) {
    if (n <= 1) return 0;
    int32_t d = p_to - p_from;
    int32_t half = n / 2;
    if (d > half) d -= n;
    if (d < -half) d += n;
    return d;
}

typedef struct {
    uint32_t u_core_n;
    uint32_t u_dict_n;
    uint8_t  u_bricks[WIRKUNG_L1_LEGO_U_DICT_MAX][32];
    uint32_t u_tile_n;
    uint8_t  u_tiles8[WIRKUNG_L1_LEGO_U_TILE_MAX][8];
    uint32_t g_dict_n;
    uint8_t  g_bricks[WIRKUNG_L1_LEGO_G_DICT_MAX][52];
    uint8_t  g_bricks_unp[WIRKUNG_L1_LEGO_G_DICT_MAX][256];
    uint64_t g_bp0[WIRKUNG_L1_LEGO_G_DICT_MAX][4];
    uint64_t g_bp1[WIRKUNG_L1_LEGO_G_DICT_MAX][4];
    uint32_t hot_lg_n;
    int16_t  hot_lg[WIRKUNG_L1_LEGO_HOT_LG_MAX];
    uint32_t ua_n;
    uint16_t ua_pos_to_tok[WIRKUNG_L1_LEGO_UA_MAX];
    int16_t  tok_to_ua_pos[WIRKUNG_L1_LEGO_VOCAB_SIZE];
    uint8_t  ub_pos_to_id[WIRKUNG_L1_LEGO_U_DICT_MAX];
    uint8_t  ub_id_to_pos[WIRKUNG_L1_LEGO_U_DICT_MAX];
} L1LegoDict;

uint64_t lego_2opt_energy(uint32_t n, const uint32_t *cooc, const uint8_t *sym_to_pos, uint32_t u) {
    uint64_t e = 0u;
    int32_t pu = (int32_t)sym_to_pos[u];
    const uint32_t *row = cooc + (size_t)u * n;
    for (uint32_t v = 0; v < n; ++v) {
        uint32_t f = row[v];
        if (!f) continue;
        int32_t d = lego_circ_delta(pu, (int32_t)sym_to_pos[v], (int32_t)n);
        int32_t ad = d < 0 ? -d : d;
        uint64_t cost = (ad <= 7) ? 4ULL : (12ULL + (uint64_t)ad);
        e += (uint64_t)f * cost;
    }
    return e;
}

uint32_t lego_run_2opt_ua(uint32_t n, const uint32_t *cooc, uint8_t *pos_to_sym, uint8_t *sym_to_pos, uint32_t sweeps) {
    if (n < 16u || !cooc || !pos_to_sym || !sym_to_pos) return 0u;
    uint32_t swaps = 0u;
    for (uint32_t sw = 0; sw < sweeps; ++sw) {
        uint32_t iter_sw = 0u;
        for (uint32_t u = 0; u < n; ++u) {
            for (uint32_t v = u + 1u; v < n; ++v) {
                uint64_t eb = lego_2opt_energy(n, cooc, sym_to_pos, u) + lego_2opt_energy(n, cooc, sym_to_pos, v);
                uint8_t pu = sym_to_pos[u], pv = sym_to_pos[v];
                sym_to_pos[u] = pv;
                sym_to_pos[v] = pu;
                pos_to_sym[pu] = (uint8_t)v;
                pos_to_sym[pv] = (uint8_t)u;
                uint64_t ea = lego_2opt_energy(n, cooc, sym_to_pos, u) + lego_2opt_energy(n, cooc, sym_to_pos, v);
                if (ea < eb) {
                    iter_sw++;
                    swaps++;
                } else {
                    sym_to_pos[u] = pu;
                    sym_to_pos[v] = pv;
                    pos_to_sym[pu] = (uint8_t)u;
                    pos_to_sym[pv] = (uint8_t)v;
                }
            }
        }
        if (iter_sw == 0u) break;
    }
    return swaps;
}

static uint64_t total_2opt_energy(uint32_t n, const uint32_t *cooc, const uint8_t *sym_to_pos) {
    uint64_t tot = 0ULL;
    for (uint32_t u = 0; u < n; ++u) tot += lego_2opt_energy(n, cooc, sym_to_pos, u);
    return tot;
}

static uint32_t lego_u_xor_bits_cost(const uint8_t cur[32], const uint8_t base[32]) {
    uint32_t bits = 8u;
    int prev_p = -1;
    for (int b = 0; b < 32; ++b) {
        uint8_t x = (uint8_t)(cur[b] ^ base[b]);
        while (x) {
            int k = __builtin_ctz((unsigned)x);
            int p = (b << 3) | k;
            int gap = p - prev_p - 1;
            bits += (gap <= 14) ? 4u : 12u;
            prev_p = p;
            x &= (uint8_t)(x - 1u);
        }
    }
    return bits;
}

static void lego_write_u_xor(LegoBitWriter *bw, const uint8_t cur[32], const uint8_t base[32]) {
    uint8_t pos_list[256];
    uint32_t cnt = 0u;
    for (int b = 0; b < 32; ++b) {
        uint8_t x = (uint8_t)(cur[b] ^ base[b]);
        while (x) {
            int k = __builtin_ctz((unsigned)x);
            pos_list[cnt++] = (uint8_t)((b << 3) | k);
            x &= (uint8_t)(x - 1u);
        }
    }
    bw_put(bw, cnt, 8);
    int prev_p = -1;
    for (uint32_t i = 0; i < cnt; ++i) {
        int p = (int)pos_list[i];
        int gap = p - prev_p - 1;
        if (gap <= 14) bw_put(bw, (uint32_t)gap, 4);
        else {
            bw_put(bw, 15u, 4);
            bw_put(bw, (uint32_t)gap, 8);
        }
        prev_p = p;
    }
}

static void lego_read_u_xor(LegoBitReader *br, const uint8_t base[32], uint8_t out[32]) {
    memcpy(out, base, 32u);
    uint32_t cnt = br_get(br, 8);
    int prev_p = -1;
    for (uint32_t i = 0; i < cnt; ++i) {
        uint32_t nib = br_get(br, 4);
        int gap = (nib == 15u) ? (int)br_get(br, 8) : (int)nib;
        int p = prev_p + 1 + gap;
        if (p >= 0 && p < 256) out[p >> 3] ^= (uint8_t)(1u << (p & 7));
        prev_p = p;
    }
}

static uint32_t lego_g_trit_bits_cost(const uint8_t cur_t[256], const uint8_t base_t[256]) {
    uint32_t bits = 8u;
    int prev_p = -1;
    for (int i = 0; i < 256; ++i) {
        if (cur_t[i] != base_t[i]) {
            int gap = i - prev_p - 1;
            bits += ((gap <= 14) ? 4u : 12u) + 1u;
            prev_p = i;
        }
    }
    return bits;
}

static void lego_write_g_trit_delta(LegoBitWriter *bw, const uint8_t cur_t[256], const uint8_t base_t[256]) {
    uint8_t pos_list[256], step_list[256];
    uint32_t cnt = 0u;
    for (int i = 0; i < 256; ++i) {
        if (cur_t[i] != base_t[i]) {
            pos_list[cnt] = (uint8_t)i;
            uint32_t diff = ((uint32_t)cur_t[i] + 3u - (uint32_t)base_t[i]) % 3u;
            step_list[cnt] = (uint8_t)(diff == 2u ? 1u : 0u);
            cnt++;
        }
    }
    bw_put(bw, cnt, 8);
    int prev_p = -1;
    for (uint32_t i = 0; i < cnt; ++i) {
        int p = (int)pos_list[i];
        int gap = p - prev_p - 1;
        if (gap <= 14) bw_put(bw, (uint32_t)gap, 4);
        else {
            bw_put(bw, 15u, 4);
            bw_put(bw, (uint32_t)gap, 8);
        }
        bw_put(bw, (uint32_t)step_list[i], 1);
        prev_p = p;
    }
}

static void lego_read_g_trit_delta(LegoBitReader *br, const uint8_t base_t[256],
                                   uint8_t out_52b[52], uint8_t out_t[256]) {
    memcpy(out_t, base_t, 256u);
    uint32_t cnt = br_get(br, 8);
    int prev_p = -1;
    for (uint32_t i = 0; i < cnt; ++i) {
        uint32_t nib = br_get(br, 4);
        int gap = (nib == 15u) ? (int)br_get(br, 8) : (int)nib;
        uint32_t step_b = br_get(br, 1);
        int p = prev_p + 1 + gap;
        if (p >= 0 && p < 256) out_t[p] = (uint8_t)((out_t[p] + (step_b ? 2u : 1u)) % 3u);
        prev_p = p;
    }
    l1_lego_repack_trit256_u8(out_t, out_52b);
}

typedef struct {
    uint8_t  prev_dom;
    uint8_t  prev_tcls;
    int16_t  prev_sharp;
    int16_t  prev_gsc;
    int16_t  prev_usc;
    uint8_t  prev_u[32];
    uint8_t  prev_g[52];
    uint8_t  prev_gt[256];
    int      prev_gt_valid;
    int32_t  prev_ua_tok_pos;
    int32_t  prev_ua_ub_pos;
    uint32_t ua_4bit_hits;
    uint32_t ua_4bit_total;
} LegoStreamState;

static void lego_state_reset(LegoStreamState *st) {
    memset(st, 0, sizeof(*st));
    st->prev_dom = 255u;
    st->prev_tcls = 255u;
    st->prev_sharp = -1;
    st->prev_gsc = 360;
    st->prev_usc = 320;
}

static void lego_encode_atom(LegoBitWriter *bw, const L1LegoDict *dict, uint32_t g_dict_limit,
                             LegoStreamState *st, const L1LegoAtom *at) {
    uint32_t calc_hash = l1_lego_crc32_ieee(at->g_trit_256, 84u);
    int hash_canon = (at->atom_hash == calc_hash) ? 1 : 0;
    int same_meta = (at->domain_id == st->prev_dom && at->torus_class == st->prev_tcls &&
                     at->sharp_q8 == st->prev_sharp) ? 1 : 0;

    uint32_t u_mode = 3u;
    uint32_t best_u_bits = 256u + 4u;
    int best_u_brick = -1;
    int tile_hit[4] = {-1, -1, -1, -1};
    {
        uint32_t m3_bits = 0u;
        for (int q = 0; q < 4; ++q) {
            for (uint32_t ti = 0; ti < dict->u_tile_n; ++ti) {
                if (memcmp(at->u_bits_256 + q * 8, dict->u_tiles8[ti], 8u) == 0) {
                    tile_hit[q] = (int)ti;
                    break;
                }
            }
            m3_bits += (tile_hit[q] >= 0) ? 7u : 65u;
        }
        best_u_bits = m3_bits;
        u_mode = 3u;

        if (memcmp(at->u_bits_256, st->prev_u, 32u) == 0) {
            best_u_bits = 0u;
            u_mode = 0u;
        } else {
            uint32_t m1_bits = lego_u_xor_bits_cost(at->u_bits_256, st->prev_u);
            if (m1_bits < best_u_bits) {
                best_u_bits = m1_bits;
                u_mode = 1u;
            }
            for (uint32_t bi = 0; bi < dict->u_dict_n; ++bi) {
                int32_t bpos = (int32_t)dict->ub_id_to_pos[bi];
                int32_t d = lego_circ_delta(st->prev_ua_ub_pos, bpos, (int32_t)dict->u_dict_n);
                uint32_t id_bits = (d >= -7 && d <= 7) ? 4u : 11u;
                uint32_t xb = lego_u_xor_bits_cost(at->u_bits_256, dict->u_bricks[bi]);
                if (id_bits + xb < best_u_bits) {
                    best_u_bits = id_bits + xb;
                    u_mode = 2u;
                    best_u_brick = (int)bi;
                }
            }
        }
    }

    uint8_t cur_gt[256];
    int cur_gt_ok = (l1_lego_unpack_trit256_u8(at->g_trit_256, cur_gt) == 0);
    uint32_t g_mode = 3u;
    uint32_t best_g_bits = 52u * 8u;
    int best_g_brick = -1;
    int g_exact_prev = 0;
    if (memcmp(at->g_trit_256, st->prev_g, 52u) == 0) {
        g_mode = 0u;
        best_g_bits = 1u;
        g_exact_prev = 1;
    } else {
        uint32_t gd_lim = g_dict_limit < dict->g_dict_n ? g_dict_limit : dict->g_dict_n;
        for (uint32_t bi = 0; bi < gd_lim; ++bi) {
            if (memcmp(at->g_trit_256, dict->g_bricks[bi], 52u) == 0) {
                g_mode = 0u;
                best_g_bits = 9u;
                g_exact_prev = 0;
                best_g_brick = (int)bi;
                break;
            }
        }
        if (cur_gt_ok && best_g_bits > 8u) {
            if (st->prev_gt_valid) {
                uint32_t m1_bits = lego_g_trit_bits_cost(cur_gt, st->prev_gt);
                if (m1_bits < best_g_bits) {
                    best_g_bits = m1_bits;
                    g_mode = 1u;
                }
            }
            uint64_t c0[4] = {0, 0, 0, 0}, c1[4] = {0, 0, 0, 0};
            for (int k = 0; k < 256; ++k) {
                if (cur_gt[k] & 1u) c0[k >> 6] |= (1ULL << (k & 63));
                if (cur_gt[k] & 2u) c1[k >> 6] |= (1ULL << (k & 63));
            }
            for (uint32_t bi = 0; bi < gd_lim; ++bi) {
                uint32_t td = (uint32_t)(
                    __builtin_popcountll((c0[0] ^ dict->g_bp0[bi][0]) | (c1[0] ^ dict->g_bp1[bi][0])) +
                    __builtin_popcountll((c0[1] ^ dict->g_bp0[bi][1]) | (c1[1] ^ dict->g_bp1[bi][1])) +
                    __builtin_popcountll((c0[2] ^ dict->g_bp0[bi][2]) | (c1[2] ^ dict->g_bp1[bi][2])) +
                    __builtin_popcountll((c0[3] ^ dict->g_bp0[bi][3]) | (c1[3] ^ dict->g_bp1[bi][3]))
                );
                if (td * 5u + 15u >= best_g_bits) continue;
                uint32_t m2_bits = 8u + lego_g_trit_bits_cost(cur_gt, dict->g_bricks_unp[bi]);
                if (m2_bits < best_g_bits) {
                    best_g_bits = m2_bits;
                    g_mode = 2u;
                    best_g_brick = (int)bi;
                }
            }
        }
    }

    uint32_t nz = 0u, pmask = 0u;
    for (uint32_t j = 0; j < 16u; ++j) {
        if (at->tok_ids[j] != 0u || at->tok_lg_q8[j] != 0) {
            nz++;
            pmask |= (1u << j);
        }
    }
    int contig = (nz > 0u) && (pmask == ((1u << nz) - 1u));
    uint32_t tok_mode = (nz == 0u) ? 3u : ((nz == 1u && contig) ? 0u : (contig ? 1u : 2u));

    uint32_t flags = (uint32_t)(same_meta & 1)
                   | ((uint32_t)(hash_canon & 1) << 1)
                   | ((u_mode & 3u) << 2)
                   | ((g_mode & 3u) << 4)
                   | ((tok_mode & 3u) << 6);
    bw_put(bw, flags, 8);

    if (!same_meta) {
        bw_put(bw, at->domain_id, 8);
        bw_put(bw, at->torus_class, 8);
        bw_put(bw, (uint16_t)at->sharp_q8, 16);
    }
    int32_t dg = (int32_t)at->g_scale_q12 - (int32_t)st->prev_gsc;
    if (dg >= -7 && dg <= 7) {
        bw_put(bw, 1u, 1);
        bw_put(bw, (uint32_t)(dg + 7), 4);
    } else {
        bw_put(bw, 0u, 1);
        bw_put(bw, (uint16_t)at->g_scale_q12, 16);
    }

    int32_t du = (int32_t)at->u_scale_q12 - (int32_t)st->prev_usc;
    if (du >= -7 && du <= 7) {
        bw_put(bw, 1u, 1);
        bw_put(bw, (uint32_t)(du + 7), 4);
    } else {
        bw_put(bw, 0u, 1);
        bw_put(bw, (uint16_t)at->u_scale_q12, 16);
    }

    if (!hash_canon) bw_put(bw, at->atom_hash, 32);

    if (u_mode == 1u) {
        lego_write_u_xor(bw, at->u_bits_256, st->prev_u);
    } else if (u_mode == 2u) {
        int32_t bpos = (int32_t)dict->ub_id_to_pos[best_u_brick];
        int32_t d = lego_circ_delta(st->prev_ua_ub_pos, bpos, (int32_t)dict->u_dict_n);
        st->ua_4bit_total++;
        if (d >= -7 && d <= 7) {
            bw_put(bw, (uint32_t)(d + 7), 4);
            st->ua_4bit_hits++;
        } else {
            bw_put(bw, 15u, 4);
            bw_put(bw, (uint32_t)bpos, 7);
        }
        st->prev_ua_ub_pos = bpos;
        lego_write_u_xor(bw, at->u_bits_256, dict->u_bricks[best_u_brick]);
    } else if (u_mode == 3u) {
        for (int q = 0; q < 4; ++q) {
            if (tile_hit[q] >= 0) {
                bw_put(bw, 1u, 1);
                bw_put(bw, (uint32_t)tile_hit[q], 6);
            } else {
                bw_put(bw, 0u, 1);
                for (int k = 0; k < 8; ++k) bw_put(bw, at->u_bits_256[q * 8 + k], 8);
            }
        }
    }

    if (g_mode == 0u) {
        if (g_exact_prev) {
            bw_put(bw, 0u, 1);
        } else {
            bw_put(bw, 1u, 1);
            bw_put(bw, (uint32_t)best_g_brick, 8);
        }
    } else if (g_mode == 1u) {
        lego_write_g_trit_delta(bw, cur_gt, st->prev_gt);
    } else if (g_mode == 2u) {
        bw_put(bw, (uint32_t)best_g_brick, 8);
        lego_write_g_trit_delta(bw, cur_gt, dict->g_bricks_unp[best_g_brick]);
    } else {
        for (int k = 0; k < 52; ++k) bw_put(bw, at->g_trit_256[k], 8);
    }

    if (tok_mode == 1u) bw_put(bw, nz - 1u, 4);
    else if (tok_mode == 2u) bw_put(bw, pmask, 16);

    if (tok_mode != 3u) {
        int32_t anchor_pos = st->prev_ua_tok_pos;
        for (uint32_t j = 0; j < 16u; ++j) {
            if (!((pmask >> j) & 1u)) continue;
            uint16_t tid = at->tok_ids[j];
            int16_t lg = at->tok_lg_q8[j];
            int16_t up = (tid < WIRKUNG_L1_LEGO_VOCAB_SIZE) ? dict->tok_to_ua_pos[tid] : -1;
            int32_t ref_pos = (j == 0u) ? st->prev_ua_tok_pos : anchor_pos;
            st->ua_4bit_total++;
            if (up >= 0 && dict->ua_n > 0u) {
                int32_t d = lego_circ_delta(ref_pos, (int32_t)up, (int32_t)dict->ua_n);
                if (d >= -7 && d <= 7) {
                    bw_put(bw, (uint32_t)(d + 7), 4);
                    st->ua_4bit_hits++;
                } else {
                    bw_put(bw, 15u, 4);
                    bw_put(bw, 1u, 1);
                    bw_put(bw, (uint32_t)up, 7);
                }
                if (j == 0u) {
                    st->prev_ua_tok_pos = (int32_t)up;
                    anchor_pos = (int32_t)up;
                }
            } else {
                bw_put(bw, 15u, 4);
                bw_put(bw, 0u, 1);
                bw_put(bw, tid, 16);
            }
            int lidx = -1;
            for (uint32_t h = 0; h < dict->hot_lg_n; ++h) {
                if (dict->hot_lg[h] == lg) {
                    lidx = (int)h;
                    break;
                }
            }
            if (lidx >= 0) bw_put(bw, (uint32_t)lidx, 4);
            else {
                bw_put(bw, 15u, 4);
                bw_put(bw, (uint16_t)lg, 16);
            }
        }
    }

    st->prev_dom = at->domain_id;
    st->prev_tcls = at->torus_class;
    st->prev_sharp = at->sharp_q8;
    st->prev_gsc = at->g_scale_q12;
    st->prev_usc = at->u_scale_q12;
    memcpy(st->prev_u, at->u_bits_256, 32u);
    memcpy(st->prev_g, at->g_trit_256, 52u);
    if (cur_gt_ok) {
        memcpy(st->prev_gt, cur_gt, 256u);
        st->prev_gt_valid = 1;
    } else {
        st->prev_gt_valid = 0;
    }
}

static void lego_decode_atom(LegoBitReader *br, const L1LegoDict *dict, LegoStreamState *st, L1LegoAtom *out_at) {
    memset(out_at, 0, sizeof(*out_at));
    uint32_t flags = br_get(br, 8);
    int same_meta = (int)(flags & 1u);
    int hash_canon = (int)((flags >> 1) & 1u);
    uint32_t u_mode = (flags >> 2) & 3u;
    uint32_t g_mode = (flags >> 4) & 3u;
    uint32_t tok_mode = (flags >> 6) & 3u;

    if (same_meta) {
        out_at->domain_id = st->prev_dom;
        out_at->torus_class = st->prev_tcls;
        out_at->sharp_q8 = st->prev_sharp;
    } else {
        out_at->domain_id = (uint8_t)br_get(br, 8);
        out_at->torus_class = (uint8_t)br_get(br, 8);
        out_at->sharp_q8 = (int16_t)br_get(br, 16);
    }

    if (br_get(br, 1)) out_at->g_scale_q12 = (int16_t)(st->prev_gsc + ((int32_t)br_get(br, 4) - 7));
    else out_at->g_scale_q12 = (int16_t)br_get(br, 16);

    if (br_get(br, 1)) out_at->u_scale_q12 = (int16_t)(st->prev_usc + ((int32_t)br_get(br, 4) - 7));
    else out_at->u_scale_q12 = (int16_t)br_get(br, 16);

    uint32_t raw_hash = 0u;
    if (!hash_canon) raw_hash = br_get(br, 32);

    if (u_mode == 0u) {
        memcpy(out_at->u_bits_256, st->prev_u, 32u);
    } else if (u_mode == 1u) {
        lego_read_u_xor(br, st->prev_u, out_at->u_bits_256);
    } else if (u_mode == 2u) {
        uint32_t nib = br_get(br, 4);
        int32_t bpos = 0;
        if (nib < 15u) {
            int32_t d = (int32_t)nib - 7;
            bpos = (st->prev_ua_ub_pos + d) % (int32_t)dict->u_dict_n;
            if (bpos < 0) bpos += (int32_t)dict->u_dict_n;
        } else {
            bpos = (int32_t)br_get(br, 7);
        }
        st->prev_ua_ub_pos = bpos;
        uint32_t bid = dict->ub_pos_to_id[bpos];
        lego_read_u_xor(br, dict->u_bricks[bid], out_at->u_bits_256);
    } else {
        for (int q = 0; q < 4; ++q) {
            if (br_get(br, 1)) {
                uint32_t ti = br_get(br, 6);
                memcpy(out_at->u_bits_256 + q * 8, dict->u_tiles8[ti], 8u);
            } else {
                for (int k = 0; k < 8; ++k) out_at->u_bits_256[q * 8 + k] = (uint8_t)br_get(br, 8);
            }
        }
    }

    uint8_t cur_gt[256];
    int cur_gt_ok = 0;
    if (g_mode == 0u) {
        if (br_get(br, 1) == 0u) {
            memcpy(out_at->g_trit_256, st->prev_g, 52u);
        } else {
            uint32_t bi = br_get(br, 8);
            memcpy(out_at->g_trit_256, dict->g_bricks[bi], 52u);
        }
        cur_gt_ok = (l1_lego_unpack_trit256_u8(out_at->g_trit_256, cur_gt) == 0);
    } else if (g_mode == 1u) {
        lego_read_g_trit_delta(br, st->prev_gt, out_at->g_trit_256, cur_gt);
        cur_gt_ok = 1;
    } else if (g_mode == 2u) {
        uint32_t bi = br_get(br, 8);
        lego_read_g_trit_delta(br, dict->g_bricks_unp[bi], out_at->g_trit_256, cur_gt);
        cur_gt_ok = 1;
    } else {
        for (int k = 0; k < 52; ++k) out_at->g_trit_256[k] = (uint8_t)br_get(br, 8);
        cur_gt_ok = (l1_lego_unpack_trit256_u8(out_at->g_trit_256, cur_gt) == 0);
    }

    out_at->atom_hash = hash_canon ? l1_lego_crc32_ieee(out_at->g_trit_256, 84u) : raw_hash;

    uint32_t pmask = 0u;
    if (tok_mode == 0u) pmask = 1u;
    else if (tok_mode == 1u) pmask = (1u << (br_get(br, 4) + 1u)) - 1u;
    else if (tok_mode == 2u) pmask = br_get(br, 16);

    int32_t anchor_pos = st->prev_ua_tok_pos;
    for (uint32_t j = 0; j < 16u; ++j) {
        if (!((pmask >> j) & 1u)) continue;
        int32_t ref_pos = (j == 0u) ? st->prev_ua_tok_pos : anchor_pos;
        uint32_t nib = br_get(br, 4);
        uint16_t tid = 0u;
        if (nib < 15u) {
            int32_t d = (int32_t)nib - 7;
            int32_t pos = (ref_pos + d) % (int32_t)dict->ua_n;
            if (pos < 0) pos += (int32_t)dict->ua_n;
            if (j == 0u) {
                st->prev_ua_tok_pos = pos;
                anchor_pos = pos;
            }
            tid = dict->ua_pos_to_tok[pos];
        } else {
            if (br_get(br, 1)) {
                int32_t pos = (int32_t)br_get(br, 7);
                if (j == 0u) {
                    st->prev_ua_tok_pos = pos;
                    anchor_pos = pos;
                }
                tid = dict->ua_pos_to_tok[pos];
            } else {
                tid = (uint16_t)br_get(br, 16);
            }
        }
        uint32_t lnib = br_get(br, 4);
        int16_t lg = (lnib < 15u) ? dict->hot_lg[lnib] : (int16_t)br_get(br, 16);
        out_at->tok_ids[j] = tid;
        out_at->tok_lg_q8[j] = lg;
    }

    st->prev_dom = out_at->domain_id;
    st->prev_tcls = out_at->torus_class;
    st->prev_sharp = out_at->sharp_q8;
    st->prev_gsc = out_at->g_scale_q12;
    st->prev_usc = out_at->u_scale_q12;
    memcpy(st->prev_u, out_at->u_bits_256, 32u);
    memcpy(st->prev_g, out_at->g_trit_256, 52u);
    if (cur_gt_ok) {
        memcpy(st->prev_gt, cur_gt, 256u);
        st->prev_gt_valid = 1;
    } else {
        st->prev_gt_valid = 0;
    }
}

typedef struct {
    uint64_t val;
    uint32_t cnt;
} UTileCnt;

void l1_lego_field_init(L1LegoField *f) {
    if (!f) return;
    memset(f, 0, sizeof(*f));
    for (uint32_t i = 0; i < 24u; ++i) f->proj_idx[i] = (uint8_t)i;
}

void l1_lego_field_free(L1LegoField *f) {
    if (!f) return;
    for (uint32_t s = 0; s < WIRKUNG_L1_LEGO_MAX_ORGANS; ++s) {
        free(f->organs[s].atoms);
        f->organs[s].atoms = NULL;
        f->organs[s].active = 0u;
        f->organs[s].n_atoms = 0u;
        f->organs[s].atoms_cap = 0u;
    }
}

int l1_lego_organ_attach_atoms(L1LegoField *f, uint32_t organ_id, const char *name,
                               uint8_t domain_id, uint16_t gain_q8, int8_t phase_sign,
                               uint64_t syndrome_mask, const L1LegoAtom *atoms, uint32_t n_atoms) {
    if (!f || organ_id >= WIRKUNG_L1_LEGO_MAX_ORGANS || (!atoms && n_atoms > 0u)) return -1;
    L1LegoOrgan *org = &f->organs[organ_id];
    if (n_atoms > org->atoms_cap) {
        uint32_t ncap = n_atoms < 64u ? 64u : (n_atoms + 64u);
        L1LegoAtom *na = (L1LegoAtom *)realloc(org->atoms, (size_t)ncap * WIRKUNG_L1_LEGO_ATOM_BYTES);
        if (!na) return -2;
        org->atoms = na;
        org->atoms_cap = ncap;
    }
    if (n_atoms > 0u) memcpy(org->atoms, atoms, (size_t)n_atoms * WIRKUNG_L1_LEGO_ATOM_BYTES);
    org->active = 1u;
    org->organ_id = organ_id;
    org->domain_id = domain_id;
    org->gain_q8 = gain_q8 > 0u ? gain_q8 : 256u;
    org->phase_sign = phase_sign;
    org->syndrome_mask = syndrome_mask;
    org->n_atoms = n_atoms;
    org->body_crc32 = (n_atoms > 0u) ? l1_lego_crc32_ieee((const uint8_t *)org->atoms, (size_t)n_atoms * WIRKUNG_L1_LEGO_ATOM_BYTES) : 0u;
    memset(org->name, 0, sizeof(org->name));
    if (name) {
        size_t nl = strlen(name);
        if (nl >= sizeof(org->name)) nl = sizeof(org->name) - 1u;
        memcpy(org->name, name, nl);
    }
    return 0;
}

int l1_lego_organ_compose(L1LegoField *f, uint32_t organ_a, uint32_t organ_b,
                          uint32_t dst_organ, const char *dst_name, L1LegoComposeReport *rep) {
    if (!f || organ_a >= WIRKUNG_L1_LEGO_MAX_ORGANS || organ_b >= WIRKUNG_L1_LEGO_MAX_ORGANS ||
        dst_organ >= WIRKUNG_L1_LEGO_MAX_ORGANS || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    uint64_t t0 = l1_lego_now_ns();
    const L1LegoOrgan *oa = &f->organs[organ_a];
    const L1LegoOrgan *ob = &f->organs[organ_b];
    if (!oa->active || !ob->active) return -2;
    if (oa->phase_sign < 0 || ob->phase_sign < 0) return -3;

    rep->organ_a = organ_a;
    rep->organ_b = organ_b;
    rep->dst_organ = dst_organ;
    rep->syn_a = oa->syndrome_mask;
    rep->syn_b = ob->syndrome_mask;
    rep->syn_and = oa->syndrome_mask & ob->syndrome_mask;
    rep->atoms_a = oa->n_atoms;
    rep->atoms_b = ob->n_atoms;

    if (oa->syndrome_mask == 0ULL || ob->syndrome_mask == 0ULL || (oa->syndrome_mask & ob->syndrome_mask) != 0ULL) {
        rep->ok = 0u;
        rep->elapsed_ns = l1_lego_now_ns() - t0;
        return -4;
    }

    uint32_t max_m = oa->n_atoms + ob->n_atoms;
    L1LegoAtom *merged = (L1LegoAtom *)malloc((size_t)(max_m + 1u) * WIRKUNG_L1_LEGO_ATOM_BYTES);
    if (!merged) return -5;
    uint32_t m_cnt = 0u, dup_cnt = 0u;
    for (uint32_t i = 0; i < oa->n_atoms; ++i) merged[m_cnt++] = oa->atoms[i];
    for (uint32_t j = 0; j < ob->n_atoms; ++j) {
        int dup = 0;
        for (uint32_t i = 0; i < oa->n_atoms; ++i) {
            if (ob->atoms[j].atom_hash == oa->atoms[i].atom_hash &&
                memcmp(&ob->atoms[j], &oa->atoms[i], WIRKUNG_L1_LEGO_ATOM_BYTES) == 0) {
                dup = 1;
                break;
            }
        }
        if (dup) dup_cnt++;
        else merged[m_cnt++] = ob->atoms[j];
    }

    int rc = l1_lego_organ_attach_atoms(f, dst_organ, dst_name ? dst_name : "ORGAN_COMPOSED",
                                        oa->domain_id, 256u, 1, 0ULL, merged, m_cnt);
    free(merged);
    if (rc != 0) return -6;

    f->total_compositions++;
    rep->atoms_merged = m_cnt;
    rep->duplicates_filtered = dup_cnt;
    rep->ok = 1u;
    rep->elapsed_ns = l1_lego_now_ns() - t0;
    return 0;
}

int l1_lego_qvecleg1_pack_buf(const L1LegoField *f, uint64_t organ_mask,
                              uint8_t **out_buf, size_t *out_len, L1LegoPackReport *rep) {
    if (!f || !out_buf || !out_len || !rep) return -1;
    *out_buf = NULL;
    *out_len = 0u;
    memset(rep, 0, sizeof(*rep));
    uint64_t t0 = l1_lego_now_ns();

    uint32_t org_ids[WIRKUNG_L1_LEGO_MAX_ORGANS];
    uint32_t n_org = 0u, tot_atoms = 0u;
    for (uint32_t s = 0; s < WIRKUNG_L1_LEGO_MAX_ORGANS; ++s) {
        if (((organ_mask >> s) & 1ULL) && f->organs[s].active) {
            org_ids[n_org++] = s;
            tot_atoms += f->organs[s].n_atoms;
        }
    }
    if (n_org == 0u || tot_atoms == 0u) return -2;

    const L1LegoAtom **learn_ptr = (const L1LegoAtom **)malloc((size_t)tot_atoms * sizeof(void *));
    const L1LegoAtom **val_ptr   = (const L1LegoAtom **)malloc((size_t)tot_atoms * sizeof(void *));
    const L1LegoAtom **pruef_ptr = (const L1LegoAtom **)malloc((size_t)tot_atoms * sizeof(void *));
    if (!learn_ptr || !val_ptr || !pruef_ptr) {
        free(learn_ptr);
        free(val_ptr);
        free(pruef_ptr);
        return -3;
    }

    uint32_t n_l = 0u, n_v = 0u, n_p = 0u;
    for (uint32_t oi = 0; oi < n_org; ++oi) {
        const L1LegoOrgan *org = &f->organs[org_ids[oi]];
        for (uint32_t a = 0; a < org->n_atoms; ++a) {
            uint32_t sp = lego_rule1_split(org->organ_id, a);
            if (sp <= 1u) learn_ptr[n_l++] = &org->atoms[a];
            else if (sp == 2u) val_ptr[n_v++] = &org->atoms[a];
            else pruef_ptr[n_p++] = &org->atoms[a];
        }
    }

    L1LegoDict *dict = (L1LegoDict *)calloc(1, sizeof(L1LegoDict));
    if (!dict) {
        free(learn_ptr);
        free(val_ptr);
        free(pruef_ptr);
        return -4;
    }
    for (uint32_t t = 0; t < WIRKUNG_L1_LEGO_VOCAB_SIZE; ++t) dict->tok_to_ua_pos[t] = -1;

    if (n_l > 0u) {
        uint8_t *cov = (uint8_t *)calloc(n_l, 1u);
        uint32_t step_stride = (n_l > 600u) ? 2u : 1u;
        for (uint32_t b = 0; b < WIRKUNG_L1_LEGO_U_DICT_MAX; ++b) {
            int best_i = -1;
            uint32_t best_cov = 0u;
            uint32_t thr = (b < WIRKUNG_L1_LEGO_U_CORE_MAX) ? 28u : 22u;
            uint32_t min_need = (b < WIRKUNG_L1_LEGO_U_CORE_MAX) ? 2u : 3u;
            for (uint32_t i = 0; i < n_l; i += step_stride) {
                if (cov[i]) continue;
                uint32_t c = 0u;
                for (uint32_t j = 0; j < n_l; ++j) {
                    if (!cov[j] && lego_u_hamming(learn_ptr[i]->u_bits_256, learn_ptr[j]->u_bits_256) <= thr) c++;
                }
                if (c > best_cov) {
                    best_cov = c;
                    best_i = (int)i;
                }
            }
            if (best_i < 0 || best_cov < min_need) break;
            memcpy(dict->u_bricks[dict->u_dict_n], learn_ptr[best_i]->u_bits_256, 32u);
            for (uint32_t j = 0; j < n_l; ++j) {
                if (!cov[j] && lego_u_hamming(learn_ptr[best_i]->u_bits_256, learn_ptr[j]->u_bits_256) <= thr) cov[j] = 1u;
            }
            dict->u_dict_n++;
        }
        free(cov);
        dict->u_core_n = dict->u_dict_n < WIRKUNG_L1_LEGO_U_CORE_MAX ? dict->u_dict_n : WIRKUNG_L1_LEGO_U_CORE_MAX;

        UTileCnt *ut = (UTileCnt *)calloc((size_t)n_l * 4u, sizeof(UTileCnt));
        uint32_t ut_n = 0u;
        if (ut) {
            for (uint32_t i = 0; i < n_l; ++i) {
                for (int q = 0; q < 4; ++q) {
                    uint64_t v = 0ULL;
                    memcpy(&v, learn_ptr[i]->u_bits_256 + q * 8, 8u);
                    int found = -1;
                    for (uint32_t k = 0; k < ut_n; ++k) {
                        if (ut[k].val == v) {
                            found = (int)k;
                            break;
                        }
                    }
                    if (found >= 0) ut[found].cnt++;
                    else {
                        ut[ut_n].val = v;
                        ut[ut_n].cnt = 1u;
                        ut_n++;
                    }
                }
            }
            for (uint32_t ti = 0; ti < WIRKUNG_L1_LEGO_U_TILE_MAX; ++ti) {
                int best_k = -1;
                uint32_t bc = 2u;
                for (uint32_t k = 0; k < ut_n; ++k) {
                    if (ut[k].cnt > bc) {
                        bc = ut[k].cnt;
                        best_k = (int)k;
                    }
                }
                if (best_k < 0) break;
                memcpy(dict->u_tiles8[dict->u_tile_n++], &ut[best_k].val, 8u);
                ut[best_k].cnt = 0u;
            }
            free(ut);
        }

        uint8_t *gt_l = (uint8_t *)malloc((size_t)n_l * 256u);
        uint64_t *gp0 = (uint64_t *)calloc((size_t)n_l * 4u, sizeof(uint64_t));
        uint64_t *gp1 = (uint64_t *)calloc((size_t)n_l * 4u, sizeof(uint64_t));
        uint8_t *gt_ok = (uint8_t *)calloc(n_l, 1u);
        uint8_t *gcov = (uint8_t *)calloc(n_l, 1u);
        if (gt_l && gp0 && gp1 && gt_ok && gcov) {
            for (uint32_t i = 0; i < n_l; ++i) {
                uint8_t *ti = gt_l + (size_t)i * 256u;
                if (l1_lego_unpack_trit256_u8(learn_ptr[i]->g_trit_256, ti) == 0) {
                    gt_ok[i] = 1u;
                    uint64_t *p0 = gp0 + (size_t)i * 4u, *p1 = gp1 + (size_t)i * 4u;
                    for (int k = 0; k < 256; ++k) {
                        if (ti[k] & 1u) p0[k >> 6] |= (1ULL << (k & 63));
                        if (ti[k] & 2u) p1[k >> 6] |= (1ULL << (k & 63));
                    }
                }
            }
            for (uint32_t b = 0; b < WIRKUNG_L1_LEGO_G_DICT_MAX; ++b) {
                int best_i = -1;
                uint32_t best_gain = 0u;
                for (uint32_t i = 0; i < n_l; ++i) {
                    if (gcov[i] || !gt_ok[i]) continue;
                    uint32_t gain = 0u, hits = 0u;
                    const uint64_t *a0 = gp0 + (size_t)i * 4u, *a1 = gp1 + (size_t)i * 4u;
                    for (uint32_t j = 0; j < n_l; ++j) {
                        if (gcov[j] || !gt_ok[j]) continue;
                        const uint64_t *b0 = gp0 + (size_t)j * 4u, *b1 = gp1 + (size_t)j * 4u;
                        uint32_t d = (uint32_t)(
                            __builtin_popcountll((a0[0] ^ b0[0]) | (a1[0] ^ b1[0])) +
                            __builtin_popcountll((a0[1] ^ b0[1]) | (a1[1] ^ b1[1])) +
                            __builtin_popcountll((a0[2] ^ b0[2]) | (a1[2] ^ b1[2])) +
                            __builtin_popcountll((a0[3] ^ b0[3]) | (a1[3] ^ b1[3]))
                        );
                        if (d == 0u) {
                            gain += 51u;
                            hits++;
                        } else if (d <= 44u) {
                            gain += (46u - d);
                            hits++;
                        }
                    }
                    if (hits >= 2u && gain > best_gain) {
                        best_gain = gain;
                        best_i = (int)i;
                    }
                }
                if (best_i < 0 || best_gain <= 52u) break;
                memcpy(dict->g_bricks[dict->g_dict_n], learn_ptr[best_i]->g_trit_256, 52u);
                memcpy(dict->g_bricks_unp[dict->g_dict_n], gt_l + (size_t)best_i * 256u, 256u);
                memcpy(dict->g_bp0[dict->g_dict_n], gp0 + (size_t)best_i * 4u, 32u);
                memcpy(dict->g_bp1[dict->g_dict_n], gp1 + (size_t)best_i * 4u, 32u);
                const uint64_t *a0 = gp0 + (size_t)best_i * 4u, *a1 = gp1 + (size_t)best_i * 4u;
                for (uint32_t j = 0; j < n_l; ++j) {
                    if (gcov[j] || !gt_ok[j]) continue;
                    const uint64_t *b0 = gp0 + (size_t)j * 4u, *b1 = gp1 + (size_t)j * 4u;
                    uint32_t d = (uint32_t)(
                        __builtin_popcountll((a0[0] ^ b0[0]) | (a1[0] ^ b1[0])) +
                        __builtin_popcountll((a0[1] ^ b0[1]) | (a1[1] ^ b1[1])) +
                        __builtin_popcountll((a0[2] ^ b0[2]) | (a1[2] ^ b1[2])) +
                        __builtin_popcountll((a0[3] ^ b0[3]) | (a1[3] ^ b1[3]))
                    );
                    if (d <= 44u) gcov[j] = 1u;
                }
                dict->g_dict_n++;
            }
        }
        free(gt_l);
        free(gp0);
        free(gp1);
        free(gt_ok);
        free(gcov);

        uint32_t tok_freq[WIRKUNG_L1_LEGO_VOCAB_SIZE];
        memset(tok_freq, 0, sizeof(tok_freq));
        int16_t lg_vals[512];
        uint32_t lg_cnts[512];
        uint32_t lg_u = 0u;
        for (uint32_t i = 0; i < n_l; ++i) {
            const L1LegoAtom *at = learn_ptr[i];
            for (int j = 0; j < 16; ++j) {
                if (at->tok_ids[j] == 0u && at->tok_lg_q8[j] == 0) continue;
                if (at->tok_ids[j] < WIRKUNG_L1_LEGO_VOCAB_SIZE) tok_freq[at->tok_ids[j]]++;
                int16_t lv = at->tok_lg_q8[j];
                int fi = -1;
                for (uint32_t k = 0; k < lg_u; ++k) {
                    if (lg_vals[k] == lv) {
                        fi = (int)k;
                        break;
                    }
                }
                if (fi >= 0) lg_cnts[fi]++;
                else if (lg_u < 512u) {
                    lg_vals[lg_u] = lv;
                    lg_cnts[lg_u] = 1u;
                    lg_u++;
                }
            }
        }
        for (uint32_t h = 0; h < WIRKUNG_L1_LEGO_HOT_LG_MAX; ++h) {
            int bi = -1;
            uint32_t bc = 0u;
            for (uint32_t k = 0; k < lg_u; ++k) {
                if (lg_cnts[k] > bc) {
                    bc = lg_cnts[k];
                    bi = (int)k;
                }
            }
            if (bi < 0) break;
            dict->hot_lg[dict->hot_lg_n++] = lg_vals[bi];
            lg_cnts[bi] = 0u;
        }
        uint16_t ua_syms[WIRKUNG_L1_LEGO_UA_MAX];
        for (uint32_t s = 0; s < WIRKUNG_L1_LEGO_UA_MAX; ++s) {
            int bt = -1;
            uint32_t bc = 0u;
            for (uint32_t t = 0; t < WIRKUNG_L1_LEGO_VOCAB_SIZE; ++t) {
                if (tok_freq[t] > bc) {
                    bc = tok_freq[t];
                    bt = (int)t;
                }
            }
            if (bt < 0) break;
            ua_syms[dict->ua_n] = (uint16_t)bt;
            dict->tok_to_ua_pos[bt] = (int16_t)dict->ua_n;
            tok_freq[bt] = 0u;
            dict->ua_n++;
        }

        uint32_t swaps_tot = 0u;
        if (dict->ua_n >= 16u) {
            uint32_t *cooc = (uint32_t *)calloc((size_t)dict->ua_n * dict->ua_n, sizeof(uint32_t));
            if (cooc) {
                int32_t prev_p0 = -1;
                for (uint32_t i = 0; i < n_l; ++i) {
                    const L1LegoAtom *at = learn_ptr[i];
                    int32_t atom_anchor = prev_p0;
                    for (int j = 0; j < 16; ++j) {
                        if (at->tok_ids[j] == 0u && at->tok_lg_q8[j] == 0) continue;
                        uint16_t tid = at->tok_ids[j];
                        int32_t s = (tid < WIRKUNG_L1_LEGO_VOCAB_SIZE) ? (int32_t)dict->tok_to_ua_pos[tid] : -1;
                        if (s >= 0) {
                            int32_t ref_s = (j == 0) ? prev_p0 : atom_anchor;
                            if (ref_s >= 0 && ref_s != s) {
                                uint32_t w = (j == 0) ? 3u : 1u;
                                cooc[(size_t)ref_s * dict->ua_n + (size_t)s] += w;
                                cooc[(size_t)s * dict->ua_n + (size_t)ref_s] += w;
                            }
                            if (j == 0) {
                                prev_p0 = s;
                                atom_anchor = s;
                            }
                        }
                    }
                }
                uint8_t p2s[WIRKUNG_L1_LEGO_UA_MAX], s2p[WIRKUNG_L1_LEGO_UA_MAX];
                for (uint32_t i = 0; i < dict->ua_n; ++i) {
                    p2s[i] = (uint8_t)i;
                    s2p[i] = (uint8_t)i;
                }
                rep->ua_energy_before = total_2opt_energy(dict->ua_n, cooc, s2p);
                swaps_tot += lego_run_2opt_ua(dict->ua_n, cooc, p2s, s2p, 16u);
                rep->ua_energy_after = total_2opt_energy(dict->ua_n, cooc, s2p);
                for (uint32_t p = 0; p < dict->ua_n; ++p) {
                    uint16_t tid = ua_syms[p2s[p]];
                    dict->ua_pos_to_tok[p] = tid;
                    dict->tok_to_ua_pos[tid] = (int16_t)p;
                }
                free(cooc);
            }
        } else {
            for (uint32_t p = 0; p < dict->ua_n; ++p) dict->ua_pos_to_tok[p] = ua_syms[p];
        }

        for (uint32_t i = 0; i < dict->u_dict_n; ++i) {
            dict->ub_pos_to_id[i] = (uint8_t)i;
            dict->ub_id_to_pos[i] = (uint8_t)i;
        }
        if (dict->u_dict_n >= 16u) {
            uint32_t *bcooc = (uint32_t *)calloc((size_t)dict->u_dict_n * dict->u_dict_n, sizeof(uint32_t));
            if (bcooc) {
                int prev_b = -1;
                for (uint32_t i = 0; i < n_l; ++i) {
                    int bb = -1;
                    uint32_t bd = 257u;
                    for (uint32_t k = 0; k < dict->u_dict_n; ++k) {
                        uint32_t d = lego_u_hamming(learn_ptr[i]->u_bits_256, dict->u_bricks[k]);
                        if (d < bd) {
                            bd = d;
                            bb = (int)k;
                        }
                    }
                    if (bb >= 0) {
                        if (prev_b >= 0 && prev_b != bb) {
                            bcooc[(size_t)prev_b * dict->u_dict_n + (size_t)bb]++;
                            bcooc[(size_t)bb * dict->u_dict_n + (size_t)prev_b]++;
                        }
                        prev_b = bb;
                    }
                }
                rep->ub_energy_before = total_2opt_energy(dict->u_dict_n, bcooc, dict->ub_id_to_pos);
                swaps_tot += lego_run_2opt_ua(dict->u_dict_n, bcooc, dict->ub_pos_to_id, dict->ub_id_to_pos, 6u);
                rep->ub_energy_after = total_2opt_energy(dict->u_dict_n, bcooc, dict->ub_id_to_pos);
                free(bcooc);
            }
        }
        rep->ua_swaps_accepted = swaps_tot;
    }

    uint32_t best_g_lim = dict->g_dict_n;
    if (n_v > 0u && dict->g_dict_n > 0u) {
        uint32_t cands[9] = {0u, 32u, 64u, 96u, 128u, 160u, 192u, 256u, dict->g_dict_n};
        uint64_t best_val_mdl = ~0ULL;
        for (int ci = 0; ci < 9; ++ci) {
            uint32_t gl = cands[ci] < dict->g_dict_n ? cands[ci] : dict->g_dict_n;
            LegoBitWriter dw;
            bw_init(&dw, 1);
            LegoStreamState vst;
            lego_state_reset(&vst);
            for (uint32_t i = 0; i < n_v; ++i) lego_encode_atom(&dw, dict, gl, &vst, val_ptr[i]);
            uint64_t val_bytes = (dw.total_bits + 7ULL) >> 3;
            uint64_t amort_g = ((uint64_t)gl * 52ULL * (uint64_t)n_v) / (uint64_t)tot_atoms;
            uint64_t mdl = val_bytes + amort_g;
            if (mdl < best_val_mdl) {
                best_val_mdl = mdl;
                best_g_lim = gl;
            }
        }
        dict->g_dict_n = best_g_lim;
    }

    uint32_t dict_sz = dict->u_dict_n * 32u
                     + dict->u_tile_n * 8u
                     + dict->g_dict_n * 52u
                     + dict->hot_lg_n * 2u
                     + dict->ua_n * 2u
                     + dict->u_dict_n;
    uint8_t *dict_blob = (uint8_t *)malloc(dict_sz + 1u);
    if (!dict_blob) {
        free(dict);
        free(learn_ptr);
        free(val_ptr);
        free(pruef_ptr);
        return -5;
    }
    size_t dp = 0u;
    if (dict->u_dict_n > 0u) {
        memcpy(dict_blob + dp, dict->u_bricks, dict->u_dict_n * 32u);
        dp += dict->u_dict_n * 32u;
    }
    if (dict->u_tile_n > 0u) {
        memcpy(dict_blob + dp, dict->u_tiles8, dict->u_tile_n * 8u);
        dp += dict->u_tile_n * 8u;
    }
    if (dict->g_dict_n > 0u) {
        memcpy(dict_blob + dp, dict->g_bricks, dict->g_dict_n * 52u);
        dp += dict->g_dict_n * 52u;
    }
    if (dict->hot_lg_n > 0u) {
        memcpy(dict_blob + dp, dict->hot_lg, dict->hot_lg_n * 2u);
        dp += dict->hot_lg_n * 2u;
    }
    if (dict->ua_n > 0u) {
        memcpy(dict_blob + dp, dict->ua_pos_to_tok, dict->ua_n * 2u);
        dp += dict->ua_n * 2u;
    }
    if (dict->u_dict_n > 0u) {
        memcpy(dict_blob + dp, dict->ub_pos_to_id, dict->u_dict_n);
        dp += dict->u_dict_n;
    }

    LegoBitWriter pw;
    bw_init(&pw, 1);
    LegoStreamState pst;
    lego_state_reset(&pst);
    for (uint32_t i = 0; i < n_p; ++i) lego_encode_atom(&pw, dict, dict->g_dict_n, &pst, pruef_ptr[i]);
    uint32_t pruef_pay_b = (uint32_t)((pw.total_bits + 7ULL) >> 3);
    uint32_t pruef_amort = (uint32_t)(((uint64_t)dict_sz * (uint64_t)n_p + (uint64_t)tot_atoms - 1ULL) / (uint64_t)tot_atoms);

    LegoBitWriter bw;
    bw_init(&bw, 0);
    if (!bw.buf) {
        free(dict_blob);
        free(dict);
        free(learn_ptr);
        free(val_ptr);
        free(pruef_ptr);
        return -6;
    }
    LegoStreamState full_st;
    lego_state_reset(&full_st);
    for (uint32_t oi = 0; oi < n_org; ++oi) {
        const L1LegoOrgan *org = &f->organs[org_ids[oi]];
        for (uint32_t a = 0; a < org->n_atoms; ++a) {
            lego_encode_atom(&bw, dict, dict->g_dict_n, &full_st, &org->atoms[a]);
        }
    }
    bw_flush(&bw);

    size_t dir_sz = (size_t)n_org * sizeof(QvecLeg1OrganMeta);
    size_t body_sz = dir_sz + (size_t)dict_sz + bw.len;
    size_t tot_sz = sizeof(QvecLeg1Header) + body_sz;
    uint8_t *archive = (uint8_t *)malloc(tot_sz);
    if (!archive) {
        free(bw.buf);
        free(dict_blob);
        free(dict);
        free(learn_ptr);
        free(val_ptr);
        free(pruef_ptr);
        return -7;
    }
    uint8_t *body = archive + sizeof(QvecLeg1Header);

    QvecLeg1OrganMeta *dir = (QvecLeg1OrganMeta *)body;
    for (uint32_t oi = 0; oi < n_org; ++oi) {
        const L1LegoOrgan *org = &f->organs[org_ids[oi]];
        memset(&dir[oi], 0, sizeof(dir[oi]));
        dir[oi].organ_id = org->organ_id;
        dir[oi].n_atoms = org->n_atoms;
        dir[oi].domain_id = org->domain_id;
        dir[oi].phase_sign = org->phase_sign;
        dir[oi].gain_q8 = org->gain_q8;
        dir[oi].syndrome_mask = org->syndrome_mask;
        memcpy(dir[oi].proj_idx, f->proj_idx, 24u);
        memcpy(dir[oi].name, org->name, 32u);
    }
    memcpy(body + dir_sz, dict_blob, dict_sz);
    memcpy(body + dir_sz + dict_sz, bw.buf, bw.len);

    QvecLeg1Header hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "QVECLEG1", 8u);
    hdr.version = 1u;
    hdr.n_organs = n_org;
    hdr.total_atoms = tot_atoms;
    hdr.raw_atom_bytes = tot_atoms * WIRKUNG_L1_LEGO_ATOM_BYTES;
    hdr.dict_bytes = dict_sz;
    hdr.payload_bytes = (uint32_t)bw.len;
    hdr.archive_crc32 = l1_lego_crc32_ieee(body, body_sz);
    l1_lego_sha256(body, body_sz, hdr.archive_sha256);
    hdr.u_core_bricks = dict->u_core_n;
    hdr.u_ext_bricks = dict->u_dict_n - dict->u_core_n;
    hdr.u_tile_bricks = dict->u_tile_n;
    hdr.g_bricks = dict->g_dict_n;
    hdr.ua_n_syms = dict->ua_n;
    hdr.hot_lg_n = dict->hot_lg_n;
    memcpy(archive, &hdr, sizeof(hdr));

    *out_buf = archive;
    *out_len = tot_sz;

    rep->n_organs = n_org;
    rep->total_atoms = tot_atoms;
    rep->raw_atom_bytes = hdr.raw_atom_bytes;
    rep->archive_total_bytes = (uint32_t)tot_sz;
    rep->header_and_dir_bytes = (uint32_t)(sizeof(hdr) + dir_sz);
    rep->dict_bytes = dict_sz;
    rep->payload_bytes = (uint32_t)bw.len;
    rep->u_core_bricks = dict->u_core_n;
    rep->u_core_bytes = dict->u_core_n * 32u;
    rep->u_ext_bricks = dict->u_dict_n - dict->u_core_n;
    rep->u_tile_bricks = dict->u_tile_n;
    rep->g_bricks = dict->g_dict_n;
    rep->ua_n_syms = dict->ua_n;
    rep->n_lernen = n_l;
    rep->n_validieren = n_v;
    rep->n_pruefen = n_p;
    rep->pruefen_raw_bytes = n_p * WIRKUNG_L1_LEGO_ATOM_BYTES;
    rep->pruefen_payload_bytes = pruef_pay_b;
    rep->pruefen_amortized_dict_bytes = pruef_amort;
    rep->pruefen_mdl_bytes = pruef_pay_b + pruef_amort;
    rep->ua_4bit_hits = full_st.ua_4bit_hits;
    rep->ua_4bit_total = full_st.ua_4bit_total;
    rep->pruefen_ua_4bit_hits = pst.ua_4bit_hits;
    rep->pruefen_ua_4bit_total = pst.ua_4bit_total;
    rep->archive_crc32 = hdr.archive_crc32;
    memcpy(rep->archive_sha256, hdr.archive_sha256, 32u);
    rep->pack_ns = l1_lego_now_ns() - t0;

    free(bw.buf);
    free(dict_blob);
    free(dict);
    free(learn_ptr);
    free(val_ptr);
    free(pruef_ptr);
    return 0;
}

int l1_lego_qvecleg1_unpack_verify_buf(const L1LegoField *ref_field, uint64_t organ_mask,
                                       const uint8_t *buf, size_t len,
                                       L1LegoField *dst_field, L1LegoVerifyReport *vrep) {
    if (!buf || !vrep) return -1;
    memset(vrep, 0, sizeof(*vrep));
    uint64_t t0 = l1_lego_now_ns();
    if (len < sizeof(QvecLeg1Header)) return -3;

    QvecLeg1Header hdr;
    memcpy(&hdr, buf, sizeof(hdr));
    if (memcmp(hdr.magic, "QVECLEG1", 8u) != 0 || hdr.version != 1u) return -6;

    const uint8_t *body = buf + sizeof(hdr);
    size_t body_sz = len - sizeof(hdr);
    uint32_t crc = l1_lego_crc32_ieee(body, body_sz);
    uint8_t sha[32];
    l1_lego_sha256(body, body_sz, sha);
    vrep->crc_ok = (crc == hdr.archive_crc32) ? 1u : 0u;
    vrep->sha256_ok = (memcmp(sha, hdr.archive_sha256, 32u) == 0) ? 1u : 0u;
    if (!vrep->crc_ok || !vrep->sha256_ok) return -7;

    size_t dir_sz = (size_t)hdr.n_organs * sizeof(QvecLeg1OrganMeta);
    if (dir_sz + (size_t)hdr.dict_bytes + (size_t)hdr.payload_bytes > body_sz) return -8;
    const QvecLeg1OrganMeta *dir = (const QvecLeg1OrganMeta *)body;
    const uint8_t *dict_blob = body + dir_sz;
    const uint8_t *pay_blob = dict_blob + hdr.dict_bytes;

    L1LegoDict *dict = (L1LegoDict *)calloc(1, sizeof(L1LegoDict));
    if (!dict) return -9;
    dict->u_core_n = hdr.u_core_bricks;
    dict->u_dict_n = hdr.u_core_bricks + hdr.u_ext_bricks;
    dict->u_tile_n = hdr.u_tile_bricks;
    dict->g_dict_n = hdr.g_bricks;
    dict->ua_n = hdr.ua_n_syms;
    dict->hot_lg_n = hdr.hot_lg_n;
    size_t dp = 0u;
    if (dict->u_dict_n > 0u) {
        memcpy(dict->u_bricks, dict_blob + dp, dict->u_dict_n * 32u);
        dp += dict->u_dict_n * 32u;
    }
    if (dict->u_tile_n > 0u) {
        memcpy(dict->u_tiles8, dict_blob + dp, dict->u_tile_n * 8u);
        dp += dict->u_tile_n * 8u;
    }
    if (dict->g_dict_n > 0u) {
        memcpy(dict->g_bricks, dict_blob + dp, dict->g_dict_n * 52u);
        dp += dict->g_dict_n * 52u;
        for (uint32_t b = 0; b < dict->g_dict_n; ++b) {
            (void)l1_lego_unpack_trit256_u8(dict->g_bricks[b], dict->g_bricks_unp[b]);
        }
    }
    if (dict->hot_lg_n > 0u) {
        memcpy(dict->hot_lg, dict_blob + dp, dict->hot_lg_n * 2u);
        dp += dict->hot_lg_n * 2u;
    }
    if (dict->ua_n > 0u) {
        memcpy(dict->ua_pos_to_tok, dict_blob + dp, dict->ua_n * 2u);
        dp += dict->ua_n * 2u;
    }
    if (dict->u_dict_n > 0u) {
        memcpy(dict->ub_pos_to_id, dict_blob + dp, dict->u_dict_n);
        dp += dict->u_dict_n;
    }

    LegoBitReader br;
    br_init(&br, pay_blob, hdr.payload_bytes);
    LegoStreamState st;
    lego_state_reset(&st);

    for (uint32_t oi = 0; oi < hdr.n_organs; ++oi) {
        QvecLeg1OrganMeta m;
        memcpy(&m, &dir[oi], sizeof(m));
        L1LegoAtom *rec = (L1LegoAtom *)malloc((size_t)(m.n_atoms + 1u) * WIRKUNG_L1_LEGO_ATOM_BYTES);
        if (!rec) {
            free(dict);
            return -10;
        }
        for (uint32_t a = 0; a < m.n_atoms; ++a) {
            lego_decode_atom(&br, dict, &st, &rec[a]);
            vrep->atoms_verified++;
            if (ref_field && m.organ_id < WIRKUNG_L1_LEGO_MAX_ORGANS && ((organ_mask >> m.organ_id) & 1ULL) &&
                ref_field->organs[m.organ_id].active && a < ref_field->organs[m.organ_id].n_atoms) {
                const uint8_t *ra = (const uint8_t *)&ref_field->organs[m.organ_id].atoms[a];
                const uint8_t *da = (const uint8_t *)&rec[a];
                if (memcmp(ra, da, WIRKUNG_L1_LEGO_ATOM_BYTES) != 0) {
                    vrep->bit_exact_atom_diff++;
                    for (uint32_t k = 0; k < WIRKUNG_L1_LEGO_ATOM_BYTES; ++k) {
                        if (ra[k] != da[k]) vrep->bit_exact_byte_diff++;
                    }
                }
            }
        }
        if (dst_field && m.organ_id < WIRKUNG_L1_LEGO_MAX_ORGANS) {
            char nm[33];
            memcpy(nm, m.name, 32u);
            nm[32] = '\0';
            (void)l1_lego_organ_attach_atoms(dst_field, m.organ_id, nm, m.domain_id, m.gain_q8,
                                             m.phase_sign, m.syndrome_mask, rec, m.n_atoms);
        }
        vrep->organs_verified++;
        free(rec);
    }

    vrep->unpack_ns = l1_lego_now_ns() - t0;
    free(dict);
    return br.err ? -11 : 0;
}

int l1_lego_qvecleg1_pack(const L1LegoField *f, uint64_t organ_mask, const char *out_path, L1LegoPackReport *rep) {
    if (!out_path) return -1;
    uint8_t *buf = NULL;
    size_t len = 0u;
    int rc = l1_lego_qvecleg1_pack_buf(f, organ_mask, &buf, &len, rep);
    if (rc != 0) return rc;
    FILE *fp = fopen(out_path, "wb");
    if (!fp) {
        free(buf);
        return -8;
    }
    size_t wr = fwrite(buf, 1, len, fp);
    fclose(fp);
    free(buf);
    return (wr == len) ? 0 : -9;
}

int l1_lego_qvecleg1_unpack_verify(const L1LegoField *ref_field, uint64_t organ_mask,
                                   const char *lego_path, L1LegoField *dst_field, L1LegoVerifyReport *vrep) {
    if (!lego_path) return -1;
    FILE *fp = fopen(lego_path, "rb");
    if (!fp) return -2;
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz < (long)sizeof(QvecLeg1Header)) {
        fclose(fp);
        return -3;
    }
    uint8_t *buf = (uint8_t *)malloc((size_t)sz);
    if (!buf) {
        fclose(fp);
        return -4;
    }
    size_t rd = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    if (rd != (size_t)sz) {
        free(buf);
        return -5;
    }
    int rc = l1_lego_qvecleg1_unpack_verify_buf(ref_field, organ_mask, buf, (size_t)sz, dst_field, vrep);
    free(buf);
    return rc;
}
