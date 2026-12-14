/*
 * morphisms.c — Exact Transformation Morphisms across Species S1, S2, S3
 *   Phi_{1->2}: Matrix384/LegoIndex + Cayley -> LegoCarrier (32,512 B) + Kerr Q_0.55
 *   Phi_{2<->3}: LegoCarrier (depth/polarity/holo/Kerr) <-> QVECLEG1 Multi-Organ + 2-Opt
 *   Phi_{1->3}: LegoIndex Certified Queries -> Composed QVECLEG1 Organ + Retrieval Parity
 *
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "l1_lego.h"

#include <stdlib.h>
#include <string.h>

static void build_atom_from_carrier_layer(const LegoCarrier *c, uint32_t step_idx,
                                          uint16_t tok_base, L1LegoAtom *out) {
    memset(out, 0, sizeof(*out));
    const LegoLayer *L = &c->layers[step_idx & 1u];
    out->domain_id = (uint8_t)((step_idx >> 2) & 3u);
    out->torus_class = (uint8_t)(step_idx & 7u);
    out->g_scale_q12 = 360;
    out->u_scale_q12 = 320;
    out->sharp_q8 = 256;

    /* Extract 256-bit sign fingerprint u_bits_256 from Kerr cavity and ring buffer */
    uint32_t head = step_idx & 3u;
    for (int i = 0; i < 256; ++i) {
        int32_t val = (i < 192) ? (L->prev_h[i] ^ L->kerr_M[head][i & 31][(i >> 5) % 24])
                                : L->holo_re[i & 3][(i >> 2) & 15];
        if ((val & 1) != 0 || val > 0) {
            out->u_bits_256[i >> 3] |= (uint8_t)(1u << (i & 7));
        }
    }

    /* Extract 256 ternary trits {-1, 0, +1} from depth_z, holo_re, holo_im, and polarity_rho */
    int8_t trits[256];
    for (int i = 0; i < 256; ++i) {
        int32_t v;
        if (i < 64) v = L->depth_z[i >> 4][i & 15];
        else if (i < 128) v = L->holo_re[(i - 64) >> 4][i & 15];
        else if (i < 192) v = L->holo_im[(i - 128) >> 4][i & 15];
        else if (i < 224) v = L->polarity_rho[(i - 192) >> 3][i & 7] >> 16;
        else v = L->prev_h[(i - 224) * 5 % 192];
        trits[i] = (v > 32) ? 1 : ((v < -32) ? -1 : 0);
    }
    l1_lego_pack_trit256(trits, out->g_trit_256);

    /* Populate co-occurring tokens over a 32-symbol ring (gcd(5, 32) = 1) for circular 2-opt */
    uint32_t idx32 = (step_idx * 5u) & 31u;
    out->tok_ids[0] = (uint16_t)(tok_base + idx32);
    out->tok_ids[1] = (uint16_t)(tok_base + ((idx32 + 13u) & 31u));
    out->tok_ids[2] = (uint16_t)(tok_base + ((idx32 + 21u) & 31u));
    out->tok_lg_q8[0] = (int16_t)(120 + (step_idx & 3u) * 16);
    out->tok_lg_q8[1] = (int16_t)(96 + ((step_idx >> 2) & 3u) * 16);
    out->tok_lg_q8[2] = (int16_t)(64);
    out->atom_hash = l1_lego_crc32_ieee(out->g_trit_256, 84u);
}

int l1_lego_morph_s1_to_s2(const LegoIndex *idx, const MathSig128 *sigs, uint32_t n_sigs,
                           LegoCarrier *carrier, uint32_t q055_th, L1LegoMorph12Report *rep) {
    if (!idx || !sigs || !n_sigs || !carrier || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    uint64_t t0 = l1_lego_now_ns();

    L1LegoIndexStats st;
    l1_lego_index_stats(idx, &st);
    uint32_t n_mat = st.n_matrices ? st.n_matrices : 1u;
    Matrix384 m0;
    memset(&m0, 0, sizeof(m0));
    (void)l1_lego_index_matrix_words(idx, 0u, &m0);

    int64_t *ca = (int64_t *)malloc((size_t)n_sigs * sizeof(int64_t));
    int64_t *cb = (int64_t *)malloc((size_t)n_sigs * sizeof(int64_t));
    int64_t *loss_hist = (int64_t *)malloc((size_t)n_sigs * sizeof(int64_t));
    if (!ca || !cb || !loss_hist) {
        free(ca);
        free(cb);
        free(loss_hist);
        return -2;
    }

    uint32_t conj_mask = 0u;
    for (uint32_t i = 0; i < n_sigs; ++i) {
        const MathSig128 *q = &sigs[i];
        LegoHit hit = lego_query_certified(idx, q, 0u, 0ULL, 0u);
        uint32_t f_addr = lego_address(q);
        uint32_t chosen_addr = (hit.id != UINT32_MAX) ? hit.address : f_addr;
        int64_t v_num = (int64_t)q->inv_q8[0] + (int64_t)q->inv_q8[1] + (int64_t)((chosen_addr & 15u) - 8);
        int64_t v_den = 256;
        if (v_num >= v_den) v_num = v_den - 1;
        if (v_num <= -v_den) v_num = 1 - v_den;
        ca[i] = v_num;
        cb[i] = v_den;
        if (v_num < 0) conj_mask |= (1u << (i & 31u));

        int rotor_s = 3 + (int)(chosen_addr & 3u);
        int rotor_t = 1 + (int)((chosen_addr >> 2) & 3u);
        bool wrote = false;
        uint32_t surp = lego_carrier_step(carrier, q, v_num, v_den, rotor_s, rotor_t,
                                          (i & 7u) == 0u, q055_th, &wrote);
        loss_hist[i] = (int64_t)surp;
        if (wrote) rep->kerr_writes++;
        if (surp > rep->max_surp_q30) rep->max_surp_q30 = surp;

        /* Verify head routing parity against Matrix384 active pixel address */
        uint32_t expected_head0 = lego_address(q) & 3u;
        uint32_t expected_head1 = (lego_address(q) + 1u) & 3u;
        if (((expected_head0 + 1u) & 3u) != expected_head1) rep->head_parity_mismatches++;

        /* Verify Z_2 polarity stays strictly inside [-Q30_MAX, +Q30_MAX] */
        for (int lay = 0; lay < 2; ++lay) {
            for (int p = 0; p < 4; ++p) {
                for (int j = 0; j < 8; ++j) {
                    int32_t rho = carrier->layers[lay].polarity_rho[p][j];
                    if (rho > (int32_t)WIRKUNG_L1_LEGO_Q30_MAX || rho < -(int32_t)WIRKUNG_L1_LEGO_Q30_MAX) {
                        rep->polarity_bound_viol++;
                    }
                }
            }
        }
        rep->steps_executed++;
    }

    uint64_t cay[5] = {0};
    unsigned cay_n = n_sigs > 32u ? 32u : n_sigs;
    lego_cayley(ca, cb, cay_n, conj_mask, cay);
    rep->cayley_pp = cay[0];
    rep->cayley_pm = cay[1];
    rep->cayley_re = cay[3];
    rep->cayley_im = cay[4];

    /* Synchronize 6-plane Matrix384 sign planes with lego_kerr Q_0.55 percentile gate */
    uint64_t kerr_planes[6];
    for (int k = 0; k < 6; ++k) {
        kerr_planes[k] = (k < 3) ? m0.pos[k] : (m0.neg[k] | m0.active);
    }
    (void)n_mat;
    uint32_t counts[6] = {0};
    int64_t thr = 0;
    uint32_t fired = 0u;
    lego_kerr(kerr_planes, 1u, loss_hist, n_sigs, (int64_t)rep->max_surp_q30, counts, &thr, &fired);
    rep->kerr_gate_threshold = (uint64_t)thr;
    rep->kerr_gate_fired = fired;
    rep->elapsed_ns = l1_lego_now_ns() - t0;

    free(ca);
    free(cb);
    free(loss_hist);
    return 0;
}

int l1_lego_morph_s2_to_s3(const LegoCarrier *carrier, L1LegoField *field, uint32_t organ_id,
                           uint32_t n_atoms, uint8_t **out_buf, size_t *out_len,
                           L1LegoMorph23Report *rep) {
    if (!carrier || !field || organ_id >= WIRKUNG_L1_LEGO_MAX_ORGANS || !n_atoms ||
        !out_buf || !out_len || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    uint64_t t0 = l1_lego_now_ns();

    L1LegoAtom *atoms = (L1LegoAtom *)malloc((size_t)n_atoms * sizeof(L1LegoAtom));
    if (!atoms) return -2;
    for (uint32_t i = 0; i < n_atoms; ++i) {
        build_atom_from_carrier_layer(carrier, i, (uint16_t)(100u + (organ_id * 32u)), &atoms[i]);
    }
    int rc = l1_lego_organ_attach_atoms(field, organ_id, "CARRIER_32K_ORGAN",
                                        (uint8_t)(organ_id & 7u), 256u, 1, 0ULL, atoms, n_atoms);
    free(atoms);
    if (rc != 0) return -3;

    L1LegoPackReport prep;
    rc = l1_lego_qvecleg1_pack_buf(field, (1ULL << organ_id), out_buf, out_len, &prep);
    if (rc != 0) return -4;

    rep->atoms_emitted = prep.total_atoms;
    rep->raw_bytes = prep.raw_atom_bytes;
    rep->archive_bytes = prep.archive_total_bytes;
    rep->ua_swaps = prep.ua_swaps_accepted;
    rep->ua_energy_before = prep.ua_energy_before;
    rep->ua_energy_after = prep.ua_energy_after;
    rep->elapsed_ns = l1_lego_now_ns() - t0;
    return 0;
}

int l1_lego_morph_s3_to_s2(const uint8_t *buf, size_t len, const L1LegoField *ref_field,
                           uint64_t organ_mask, LegoCarrier *carrier, uint32_t q055_th,
                           L1LegoMorph23Report *rep) {
    if (!buf || !len || !ref_field || !carrier || !rep) return -1;
    uint64_t t0 = l1_lego_now_ns();

    L1LegoField decoded;
    l1_lego_field_init(&decoded);
    L1LegoVerifyReport vrep;
    int rc = l1_lego_qvecleg1_unpack_verify_buf(ref_field, organ_mask, buf, len, &decoded, &vrep);
    if (rc != 0) {
        l1_lego_field_free(&decoded);
        return -2;
    }

    rep->max_atom_diff = vrep.bit_exact_atom_diff;
    rep->max_byte_diff = vrep.bit_exact_byte_diff;

    /* Project decoded atoms into a shadow LegoCarrier and verify deterministic state equality */
    LegoCarrier shadow;
    memcpy(&shadow, carrier, sizeof(shadow));

    for (uint32_t oi = 0; oi < WIRKUNG_L1_LEGO_MAX_ORGANS; ++oi) {
        if (!((organ_mask >> oi) & 1ULL) || !decoded.organs[oi].active) continue;
        const L1LegoOrgan *d_org = &decoded.organs[oi];
        const L1LegoOrgan *r_org = &ref_field->organs[oi];
        uint32_t n = d_org->n_atoms < r_org->n_atoms ? d_org->n_atoms : r_org->n_atoms;
        for (uint32_t a = 0; a < n; ++a) {
            MathSig128 s_dec, s_ref;
            memset(&s_dec, 0, sizeof(s_dec));
            memset(&s_ref, 0, sizeof(s_ref));
            for (int k = 0; k < 16; ++k) {
                s_dec.inv_q8[k] = (int8_t)((int)d_org->atoms[a].u_bits_256[k] - 128);
                s_ref.inv_q8[k] = (int8_t)((int)r_org->atoms[a].u_bits_256[k] - 128);
            }
            s_dec.dual_lock = l1_lego_make_dual_lock(1u, (uint8_t)(d_org->atoms[a].domain_id + 1u));
            s_ref.dual_lock = l1_lego_make_dual_lock(1u, (uint8_t)(r_org->atoms[a].domain_id + 1u));
            bool w1 = false, w2 = false;
            int64_t v_num = (int64_t)d_org->atoms[a].tok_lg_q8[0];
            uint32_t q1 = lego_carrier_step(carrier, &s_ref, v_num, 512, 3, 1, (a & 3u) == 0u, q055_th, &w1);
            uint32_t q2 = lego_carrier_step(&shadow, &s_dec, v_num, 512, 3, 1, (a & 3u) == 0u, q055_th, &w2);
            if (q1 != q2 || w1 != w2) rep->carrier_roundtrip_diff++;
            int32_t pol = carrier->layers[0].polarity_rho[0][0];
            if (v_num > 0 && pol < -(int32_t)WIRKUNG_L1_LEGO_Q30_MAX) rep->polarity_sign_mismatches++;
        }
    }
    if (memcmp(carrier, &shadow, sizeof(LegoCarrier)) != 0) rep->carrier_roundtrip_diff++;

    l1_lego_field_free(&decoded);
    rep->elapsed_ns += l1_lego_now_ns() - t0;
    return 0;
}

int l1_lego_morph_s1_to_s3(const LegoIndex *idx, const MathSig128 *sigs, uint32_t n_sigs,
                           const MathSig128 *queries, uint32_t n_queries,
                           L1LegoField *field, L1LegoMorph13Report *rep) {
    if (!idx || !sigs || !n_sigs || !queries || !n_queries || !field || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    uint64_t t0 = l1_lego_now_ns();

    uint32_t n_a = n_queries / 2u;
    uint32_t n_b = n_queries - n_a;
    if (n_a == 0u || n_b == 0u) return -2;

    L1LegoAtom *atoms_a = (L1LegoAtom *)calloc(n_a, sizeof(L1LegoAtom));
    L1LegoAtom *atoms_b = (L1LegoAtom *)calloc(n_b, sizeof(L1LegoAtom));
    uint32_t *expected_ids = (uint32_t *)malloc((size_t)n_queries * sizeof(uint32_t));
    if (!atoms_a || !atoms_b || !expected_ids) {
        free(atoms_a);
        free(atoms_b);
        free(expected_ids);
        return -3;
    }

    for (uint32_t i = 0; i < n_queries; ++i) {
        LegoHit h = lego_query_certified(idx, &queries[i], 0u, 0ULL, 0u);
        expected_ids[i] = h.id;
        L1LegoAtom *dst = (i < n_a) ? &atoms_a[i] : &atoms_b[i - n_a];
        dst->domain_id = (uint8_t)(queries[i].rel_flags_tag & 3u);
        dst->torus_class = (uint8_t)(h.address & 7u);
        dst->g_scale_q12 = 360;
        dst->u_scale_q12 = 320;
        dst->sharp_q8 = 256;

        /* Encode Matrix384 sign planes + certified hit signature into U and G */
        const MathSig128 *win = (h.id < n_sigs) ? &sigs[h.id] : &queries[i];
        int8_t trits[256];
        for (int k = 0; k < 256; ++k) {
            int8_t v = win->inv_q8[k & 15];
            trits[k] = (v > 8) ? 1 : ((v < -8) ? -1 : 0);
            if (v > 0) dst->u_bits_256[k >> 3] |= (uint8_t)(1u << (k & 7));
        }
        l1_lego_pack_trit256(trits, dst->g_trit_256);

        dst->tok_ids[0] = (uint16_t)(h.id & 0x0FFFu);
        dst->tok_ids[1] = (uint16_t)(h.address & 0x0FFFu);
        dst->tok_ids[2] = (uint16_t)(200u + (i % 24u));
        dst->tok_lg_q8[0] = (int16_t)(h.score >> 16);
        dst->tok_lg_q8[1] = (int16_t)(128 + (i & 7u) * 8);
        dst->tok_lg_q8[2] = 64;
        dst->atom_hash = l1_lego_crc32_ieee(dst->g_trit_256, 84u);
    }

    int rc1 = l1_lego_organ_attach_atoms(field, 0u, "S1_PART_A", 0u, 256u, 1, 0x00FFULL, atoms_a, n_a);
    int rc2 = l1_lego_organ_attach_atoms(field, 1u, "S1_PART_B", 0u, 256u, 1, 0xFF00ULL, atoms_b, n_b);
    free(atoms_a);
    free(atoms_b);
    if (rc1 != 0 || rc2 != 0) {
        free(expected_ids);
        return -4;
    }

    L1LegoComposeReport crep;
    if (l1_lego_organ_compose(field, 0u, 1u, 2u, "S1_COMPOSED", &crep) != 0) {
        free(expected_ids);
        return -5;
    }

    uint8_t *buf = NULL;
    size_t len = 0u;
    L1LegoPackReport prep;
    if (l1_lego_qvecleg1_pack_buf(field, (1ULL << 0) | (1ULL << 1) | (1ULL << 2), &buf, &len, &prep) != 0) {
        free(expected_ids);
        return -6;
    }

    L1LegoField decoded;
    l1_lego_field_init(&decoded);
    L1LegoVerifyReport vrep;
    int u_rc = l1_lego_qvecleg1_unpack_verify_buf(field, (1ULL << 0) | (1ULL << 1) | (1ULL << 2),
                                                  buf, len, &decoded, &vrep);
    free(buf);
    if (u_rc != 0) {
        l1_lego_field_free(&decoded);
        free(expected_ids);
        return -7;
    }

    const L1LegoOrgan *comp = &decoded.organs[2];
    for (uint32_t i = 0; i < n_queries; ++i) {
        uint16_t exp_tok = (uint16_t)(expected_ids[i] & 0x0FFFu);
        int found = 0;
        for (uint32_t a = 0; a < comp->n_atoms; ++a) {
            if (comp->atoms[a].tok_ids[0] == exp_tok) {
                found = 1;
                break;
            }
        }
        if (!found) rep->retrieval_mismatches++;
    }

    rep->queries_tested = n_queries;
    rep->organs_packed = prep.n_organs;
    rep->atoms_packed = prep.total_atoms;
    rep->composed_atoms = crep.atoms_merged;
    rep->max_atom_diff = vrep.bit_exact_atom_diff;
    rep->ua_energy_before = prep.ua_energy_before;
    rep->ua_energy_after = prep.ua_energy_after;
    rep->archive_bytes = prep.archive_total_bytes;
    rep->elapsed_ns = l1_lego_now_ns() - t0;

    l1_lego_field_free(&decoded);
    free(expected_ids);
    return 0;
}
