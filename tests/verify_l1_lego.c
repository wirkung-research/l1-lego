/*
 * verify_l1_lego.c — Exhaustive Zero-FP Verification Suite for l1-lego
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "l1_lego.h"

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

static uint32_t ref_score_hit(int dot, bool cat, bool rel, bool dual) {
    uint64_t v = (uint64_t)dot << 14;
    uint32_t cap = WIRKUNG_L1_LEGO_Q30_MAX;
    if (v > cap) v = cap;
    if (cat) {
        v += v >> 3;
        if (v > cap) v = cap;
    }
    if (rel) {
        v += v >> 4;
        if (v > cap) v = cap;
    }
    if (dual) {
        v += v >> 1;
        if (v > cap) v = cap;
    }
    return (uint32_t)v;
}

static LegoHit exhaustive_ground_truth(const MathSig128 *rows, uint32_t n, const MathSig128 *q,
                                       uint32_t blocked, uint64_t g, uint32_t min) {
    LegoHit best = {.id = UINT32_MAX};
    uint32_t obs = l1_lego_dual_lock_obs(q->dual_lock);
    uint32_t rel = q->rel_flags_tag & 255u;
    for (uint32_t id = 0; id < n; ++id) {
        const MathSig128 *s = &rows[id];
        if (((blocked >> ((s->rel_flags_tag >> 10) & 3u)) & 1u) || (s->bloom_disjoint64 & g)) continue;
        int d = 0;
        for (unsigned k = 0; k < 16; ++k) d += s->inv_q8[k] * q->inv_q8[k];
        if (d <= 0 || (uint32_t)d <= min) continue;
        uint32_t w = ref_score_hit(d, (s->categ_functors & q->categ_functors) != 0,
                                   rel && rel == (s->rel_flags_tag & 255u),
                                   obs && obs != 255u && obs == l1_lego_dual_lock_lemma(s->dual_lock));
        if (w > best.score || (w == best.score && id < best.id)) {
            best.score = w;
            best.id = id;
            best.address = lego_address(s);
        }
    }
    return best;
}

static void fill_sig(MathSig128 *s, uint64_t *rng, uint32_t idx) {
    memset(s, 0, sizeof(*s));
    for (int k = 0; k < 16; ++k) {
        int32_t v = (int32_t)(xorshift64(rng) % 61ULL) - 30;
        if (k < 4 && (idx & (1u << k))) v = (v < 0) ? -v : v;
        s->inv_q8[k] = (int8_t)v;
    }
    s->bloom_disjoint64 = (1ULL << (idx & 63u)) | (1ULL << ((idx * 7u + 3u) & 63u));
    s->categ_functors = (uint16_t)(1u << (idx & 7u));
    s->dual_lock = l1_lego_make_dual_lock((uint8_t)(1u + (idx & 3u)), (uint8_t)(1u + ((idx >> 2) & 3u)));
    s->rel_flags_tag = l1_lego_pack_rel_flags((uint8_t)(1u + (idx % 5u)), 1u, (uint8_t)(idx & 3u), idx);
}

int main(void) {
    printf("=== l1-lego Zero-FP Verification Suite ===\n");

    /* 0. Exact C11 Struct Sizes */
    printf("[STRUCTS] sizeof(MathSig128)=%zu B (inv_q8=%zu B) | sizeof(Matrix384)=%zu B\n",
           sizeof(MathSig128), sizeof(((MathSig128 *)0)->inv_q8), sizeof(Matrix384));
    printf("[STRUCTS] sizeof(LegoLayer)=%zu B | sizeof(LegoCarrier)=%zu B (L1D=32768 B, margin=%zu B)\n",
           sizeof(LegoLayer), sizeof(LegoCarrier), (size_t)(32768u - sizeof(LegoCarrier)));
    printf("[STRUCTS] sizeof(L1LegoAtom)=%zu B | sizeof(QvecLeg1Header)=%zu B | sizeof(QvecLeg1OrganMeta)=%zu B\n",
           sizeof(L1LegoAtom), sizeof(QvecLeg1Header), sizeof(QvecLeg1OrganMeta));

    assert(sizeof(MathSig128) == 32u);
    assert(sizeof(((MathSig128 *)0)->inv_q8) == 16u);
    assert(sizeof(Matrix384) == 384u);
    assert(sizeof(LegoLayer) == 16256u);
    assert(sizeof(LegoCarrier) == 32512u);
    assert(sizeof(LegoCarrier) < 32768u);
    assert(sizeof(L1LegoAtom) == 160u);

    /* 1. Species S1: Matrix384 + LegoIndex + Certified Retrieval + Cayley + Window */
    const uint32_t N_SIGS = 2048u;
    const uint32_t N_QUERIES = 256u;
    MathSig128 *sigs = (MathSig128 *)aligned_alloc(32, N_SIGS * sizeof(MathSig128));
    MathSig128 *queries = (MathSig128 *)aligned_alloc(32, N_QUERIES * sizeof(MathSig128));
    assert(sigs && queries);

    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    for (uint32_t i = 0; i < N_SIGS; ++i) fill_sig(&sigs[i], &rng, i);
    for (uint32_t i = 0; i < N_QUERIES; ++i) {
        fill_sig(&queries[i], &rng, i + 777u);
        queries[i].bloom_disjoint64 &= ~sigs[i].bloom_disjoint64;
    }

    uint64_t t_idx0 = l1_lego_now_ns();
    LegoIndex *idx = lego_index(sigs, N_SIGS);
    uint64_t dt_idx = l1_lego_now_ns() - t_idx0;
    assert(idx != NULL);

    L1LegoIndexStats ist;
    l1_lego_index_stats(idx, &ist);
    assert(ist.n_rows == N_SIGS && ist.active_pixels > 0u && ist.n_matrices > 0u);

    uint32_t s1_hits = 0u, s1_fn_q = 0u, s1_fn_cert = 0u;
    uint64_t total_reads_q = 0ULL, total_reads_cert = 0ULL;
    uint64_t t_q0 = l1_lego_now_ns();
    for (uint32_t i = 0; i < N_QUERIES; ++i) {
        uint32_t blocked = (i & 3u) ? (1u << 3) : 0u;
        uint64_t guard = (i & 1u) ? (1ULL << (i & 63u)) : 0ULL;
        LegoHit gt = exhaustive_ground_truth(sigs, N_SIGS, &queries[i], blocked, guard, 0u);
        LegoHit h1 = lego_query(idx, &queries[i], blocked, guard, 0u);
        LegoHit h2 = lego_query_certified(idx, &queries[i], blocked, guard, 0u);
        total_reads_q += h1.reads;
        total_reads_cert += h2.reads;
        if (gt.id != UINT32_MAX) {
            s1_hits++;
            if (h1.id != gt.id || h1.score != gt.score || h1.address != gt.address) s1_fn_q++;
            if (h2.id != gt.id || h2.score != gt.score || h2.address != gt.address) s1_fn_cert++;
        } else {
            if (h1.id != UINT32_MAX) s1_fn_q++;
            if (h2.id != UINT32_MAX) s1_fn_cert++;
        }
    }
    uint64_t dt_q = l1_lego_now_ns() - t_q0;
    assert(s1_hits > 0u && s1_fn_q == 0u && s1_fn_cert == 0u);

    uint64_t win_planes[288];
    memset(win_planes, 0xFF, sizeof(win_planes));
    uint32_t win_out[3] = {0};
    lego_window(win_planes, &queries[0], sigs, N_SIGS, win_out);
    assert(win_out[1] > 0u);

    int64_t cay_a[8] = {12, -25, 33, -7, 19, -41, 8, 5};
    int64_t cay_b[8] = {64, 64, 64, 64, 64, 64, 64, 64};
    uint64_t cay_out[5] = {0};
    lego_cayley(cay_a, cay_b, 8u, 0x2Au, cay_out);
    assert(cay_out[0] > 0u && cay_out[1] > 0u && cay_out[2] > 0u);

    uint64_t avg_rq_x10 = (total_reads_q * 10ULL) / N_QUERIES;
    uint64_t avg_rc_x10 = (total_reads_cert * 10ULL) / N_QUERIES;
    printf("[PASS S1] Matrix384(%zu B, mats=%u, pixels=%u) | N=%u Q=%u hits=%u | recall_q=100%% recall_cert=100%% (fn=%u/%u) | avg_reads=%llu.%llu/%llu.%llu | idx=%llu us | q=%llu ns/q\n",
           sizeof(Matrix384), ist.n_matrices, ist.active_pixels, N_SIGS, N_QUERIES, s1_hits,
           s1_fn_q, s1_fn_cert,
           (unsigned long long)(avg_rq_x10 / 10ULL), (unsigned long long)(avg_rq_x10 % 10ULL),
           (unsigned long long)(avg_rc_x10 / 10ULL), (unsigned long long)(avg_rc_x10 % 10ULL),
           (unsigned long long)(dt_idx / 1000ULL),
           (unsigned long long)(dt_q / N_QUERIES));

    /* 2. Species S2: LegoCarrier (32,512 B L1D) + Kerr Cavity */
    LegoCarrier *carrier = (LegoCarrier *)aligned_alloc(64, sizeof(LegoCarrier));
    assert(carrier != NULL);
    memset(carrier, 0, sizeof(*carrier));

    const uint32_t N_STEPS = 1024u;
    uint32_t kerr_writes = 0u, max_surp = 0u;
    uint32_t q055_th = WIRKUNG_L1_LEGO_Q30_ONE >> 2;
    int64_t step_hist[128];
    uint64_t t_s2 = l1_lego_now_ns();
    for (uint32_t stp = 0; stp < N_STEPS; ++stp) {
        const MathSig128 *s = &sigs[stp % N_SIGS];
        int64_t v_num = (int64_t)((int32_t)(stp % 97u) - 48);
        bool wrote = false;
        uint32_t surp = lego_carrier_step(carrier, s, v_num, 128, 3 + (int)(stp & 3u),
                                          1 + (int)((stp >> 2) & 3u), (stp & 15u) == 0u, q055_th, &wrote);
        if (wrote) kerr_writes++;
        if (surp > max_surp) max_surp = surp;
        step_hist[stp & 127u] = (int64_t)surp;
    }
    uint64_t dt_s2 = l1_lego_now_ns() - t_s2;

    uint64_t nz_kerr = 0ULL;
    for (int lay = 0; lay < 2; ++lay) {
        for (int h = 0; h < 4; ++h) {
            for (int r = 0; r < 32; ++r) {
                for (int j = 0; j < 24; ++j) {
                    if (carrier->layers[lay].kerr_M[h][r][j] != 0) nz_kerr++;
                }
            }
        }
    }
    uint64_t k_planes[6] = {0xFFFFFFFF0000FFFFULL, 0xFFFF0000FFFFFFFFULL, 0xFF00FF00FF00FF00ULL,
                            0xF0F0F0F0F0F0F0F0ULL, 0xCCCCCCCCCCCCCCCCULL, 0xAAAAAAAAAAAAAAAAULL};
    uint32_t k_counts[6] = {0};
    int64_t k_thr = 0;
    uint32_t k_fired = 0u;
    lego_kerr(k_planes, 1u, step_hist, 128u, (int64_t)max_surp, k_counts, &k_thr, &k_fired);
    assert(kerr_writes > 0u && nz_kerr > 0ULL && k_fired == 1u);

    uint64_t l1d_pct_x100 = (10000ULL * (uint64_t)sizeof(LegoCarrier)) / 32768ULL;
    printf("[PASS S2] LegoCarrier=%zu B (%llu.%02llu%% of 32KiB L1D) | steps=%u kerr_writes=%u nz_kerr_cells=%llu max_surp_q30=%u kerr_thr=%lld fired=%u | %llu ns/step\n",
           sizeof(LegoCarrier), (unsigned long long)(l1d_pct_x100 / 100ULL), (unsigned long long)(l1d_pct_x100 % 100ULL),
           N_STEPS, kerr_writes, (unsigned long long)nz_kerr, max_surp,
           (long long)k_thr, k_fired, (unsigned long long)(dt_s2 / N_STEPS));

    /* 3. Species S3: QVECLEG1 Multi-Organ + Compositional Stitching + Circular 2-Opt */
    L1LegoField field;
    l1_lego_field_init(&field);

    const uint32_t ORG_ATOMS = 256u;
    L1LegoAtom *org0 = (L1LegoAtom *)calloc(ORG_ATOMS, sizeof(L1LegoAtom));
    L1LegoAtom *org1 = (L1LegoAtom *)calloc(ORG_ATOMS, sizeof(L1LegoAtom));
    assert(org0 && org1);

    /* Structured recurring U/G motifs + strongly skewed co-occurring token blocks */
    uint8_t base_u[4][32];
    uint8_t base_g[4][52];
    for (int m = 0; m < 4; ++m) {
        for (int b = 0; b < 32; ++b) base_u[m][b] = (uint8_t)(0x5Au ^ (m * 37 + b * 3));
        int8_t trits[256];
        for (int k = 0; k < 256; ++k) trits[k] = (int8_t)(((k + m * 5) % 3) - 1);
        l1_lego_pack_trit256(trits, base_g[m]);
    }
    for (uint32_t a = 0; a < ORG_ATOMS; ++a) {
        L1LegoAtom *A = &org0[a];
        uint32_t m = a & 3u;
        A->domain_id = (uint8_t)m;
        A->torus_class = (uint8_t)(a & 7u);
        A->g_scale_q12 = (int16_t)(360 + (a & 3u) * 2);
        A->u_scale_q12 = (int16_t)(320 + (a & 3u));
        A->sharp_q8 = 256;
        memcpy(A->u_bits_256, base_u[m], 32u);
        A->u_bits_256[a & 31u] ^= (uint8_t)(1u << (a & 7u));
        memcpy(A->g_trit_256, base_g[m], 52u);
        uint32_t grp = (a / 4u) & 3u;
        uint16_t t0 = (uint16_t)(40u + grp * 16u + (a & 3u));
        A->tok_ids[0] = t0;
        A->tok_ids[1] = (uint16_t)(40u + grp * 16u + ((a + 1u) & 3u) + 8u);
        A->tok_ids[2] = (uint16_t)(40u + grp * 16u + ((a + 2u) & 3u) + 12u);
        A->tok_lg_q8[0] = (int16_t)(128 + grp * 16u);
        A->tok_lg_q8[1] = 96;
        A->tok_lg_q8[2] = 64;
        A->atom_hash = l1_lego_crc32_ieee(A->g_trit_256, 84u);

        org1[a] = *A;
        if (a >= 32u) {
            org1[a].u_bits_256[0] ^= 0x11u;
            org1[a].tok_ids[0] = (uint16_t)(104u + grp * 16u + (a & 3u));
            org1[a].atom_hash = l1_lego_crc32_ieee(org1[a].g_trit_256, 84u);
        }
    }

    assert(l1_lego_organ_attach_atoms(&field, 0u, "HOT_ORG_0", 0u, 256u, 1, 0x000FULL, org0, ORG_ATOMS) == 0);
    assert(l1_lego_organ_attach_atoms(&field, 1u, "HOT_ORG_1", 1u, 256u, 1, 0x00F0ULL, org1, ORG_ATOMS) == 0);
    free(org0);
    free(org1);

    L1LegoComposeReport crep;
    assert(l1_lego_organ_compose(&field, 0u, 1u, 2u, "HOT_COMPOSED", &crep) == 0);
    assert(crep.ok == 1u && crep.syn_and == 0ULL && crep.duplicates_filtered == 32u &&
           crep.atoms_merged == (2u * ORG_ATOMS - 32u));

    /* Direct standalone 2-opt circular placement test */
    const uint32_t UA_N = 32u;
    uint32_t *cooc = (uint32_t *)calloc((size_t)UA_N * UA_N, sizeof(uint32_t));
    uint8_t p2s[32], s2p[32];
    assert(cooc != NULL);
    for (uint32_t i = 0; i < UA_N; ++i) {
        p2s[i] = (uint8_t)i;
        s2p[i] = (uint8_t)i;
        uint32_t mate = (i + 16u) % UA_N;
        cooc[(size_t)i * UA_N + mate] += 50u;
        cooc[(size_t)mate * UA_N + i] += 50u;
    }
    uint64_t e_before = 0ULL, e_after = 0ULL;
    for (uint32_t u = 0; u < UA_N; ++u) e_before += lego_2opt_energy(UA_N, cooc, s2p, u);
    uint32_t sw_2opt = lego_run_2opt_ua(UA_N, cooc, p2s, s2p, 16u);
    for (uint32_t u = 0; u < UA_N; ++u) e_after += lego_2opt_energy(UA_N, cooc, s2p, u);
    free(cooc);
    assert(sw_2opt > 0u && e_after < e_before);

    /* Pack & verify QVECLEG1 across all 3 organs */
    uint8_t *qvec_buf = NULL;
    size_t qvec_len = 0u;
    L1LegoPackReport prep;
    assert(l1_lego_qvecleg1_pack_buf(&field, 0x7ULL, &qvec_buf, &qvec_len, &prep) == 0);
    assert(prep.ua_energy_after < prep.ua_energy_before);
    assert(prep.pruefen_mdl_bytes < prep.pruefen_raw_bytes);

    L1LegoField decoded;
    l1_lego_field_init(&decoded);
    L1LegoVerifyReport vrep;
    assert(l1_lego_qvecleg1_unpack_verify_buf(&field, 0x7ULL, qvec_buf, qvec_len, &decoded, &vrep) == 0);
    assert(vrep.crc_ok == 1u && vrep.sha256_ok == 1u);
    assert(vrep.bit_exact_atom_diff == 0u && vrep.bit_exact_byte_diff == 0u);
    assert(vrep.atoms_verified == prep.total_atoms);
    free(qvec_buf);
    l1_lego_field_free(&decoded);

    printf("[PASS S3] QVECLEG1: raw=%u B -> archive=%u B (dict=%u B, pay=%u B, u_core=%u B) | compose=%u+%u->%u (dups=%u) | 2opt_stand: %llu->%llu (sw=%u) | 2opt_ua: %llu->%llu | pruef_mdl=%u/%u B | atom_diff=%u\n",
           prep.raw_atom_bytes, prep.archive_total_bytes, prep.dict_bytes, prep.payload_bytes,
           prep.u_core_bytes, crep.atoms_a, crep.atoms_b, crep.atoms_merged, crep.duplicates_filtered,
           (unsigned long long)e_before, (unsigned long long)e_after, sw_2opt,
           (unsigned long long)prep.ua_energy_before, (unsigned long long)prep.ua_energy_after,
           prep.pruefen_mdl_bytes, prep.pruefen_raw_bytes, vrep.bit_exact_atom_diff);

    /* 4. Morphisms Phi_{1->2}, Phi_{2<->3}, Phi_{1->3} */
    memset(carrier, 0, sizeof(*carrier));
    L1LegoMorph12Report m12;
    assert(l1_lego_morph_s1_to_s2(idx, sigs, 64u, carrier, q055_th, &m12) == 0);
    assert(m12.steps_executed == 64u && m12.head_parity_mismatches == 0u &&
           m12.polarity_bound_viol == 0u && m12.kerr_writes > 0u && m12.kerr_gate_fired == 1u);
    printf("[PASS MORPH 1->2] steps=%u head_mismatch=%u pol_viol=%u kerr_writes=%u fired=%u cayley_pp=%llu\n",
           m12.steps_executed, m12.head_parity_mismatches, m12.polarity_bound_viol,
           m12.kerr_writes, m12.kerr_gate_fired, (unsigned long long)m12.cayley_pp);

    L1LegoField f23;
    l1_lego_field_init(&f23);
    uint8_t *m23_buf = NULL;
    size_t m23_len = 0u;
    L1LegoMorph23Report m23;
    assert(l1_lego_morph_s2_to_s3(carrier, &f23, 0u, 128u, &m23_buf, &m23_len, &m23) == 0);
    assert(l1_lego_morph_s3_to_s2(m23_buf, m23_len, &f23, 1ULL, carrier, q055_th, &m23) == 0);
    assert(m23.max_atom_diff == 0u && m23.max_byte_diff == 0u &&
           m23.carrier_roundtrip_diff == 0u && m23.polarity_sign_mismatches == 0u);
    printf("[PASS MORPH 2<->3] atoms=%u raw=%u B -> qvec=%u B | 2opt=%llu->%llu (sw=%u) | atom_diff=%u roundtrip_diff=%u\n",
           m23.atoms_emitted, m23.raw_bytes, m23.archive_bytes,
           (unsigned long long)m23.ua_energy_before, (unsigned long long)m23.ua_energy_after,
           m23.ua_swaps, m23.max_atom_diff, m23.carrier_roundtrip_diff);
    free(m23_buf);
    l1_lego_field_free(&f23);

    L1LegoField f13;
    l1_lego_field_init(&f13);
    L1LegoMorph13Report m13;
    assert(l1_lego_morph_s1_to_s3(idx, sigs, N_SIGS, queries, 64u, &f13, &m13) == 0);
    assert(m13.retrieval_mismatches == 0u && m13.max_atom_diff == 0u && m13.composed_atoms > 0u);
    printf("[PASS MORPH 1->3] queries=%u organs=%u atoms=%u composed=%u | retr_mismatch=%u atom_diff=%u | archive=%u B\n",
           m13.queries_tested, m13.organs_packed, m13.atoms_packed, m13.composed_atoms,
           m13.retrieval_mismatches, m13.max_atom_diff, m13.archive_bytes);
    l1_lego_field_free(&f13);

    l1_lego_field_free(&field);
    free(carrier);
    lego_close(idx);
    free(sigs);
    free(queries);

    printf("=== ALL L1-LEGO TESTS PASSED ===\n");
    return 0;
}
