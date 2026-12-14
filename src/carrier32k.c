/*
 * carrier32k.c — Species S2: LegoCarrier (32,512 B L1D State Carrier) + Kerr Cavity
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "l1_lego.h"

#include <stdlib.h>
#include <string.h>

typedef struct {
    uint64_t p, m;
} LegoPair;

typedef struct {
    int64_t re, im;
} LegoZi;

static LegoPair from_rat(int64_t a, int64_t b) {
    if (b <= 0) b = 1;
    if (a >= b) a = b - 1;
    if (a <= -b) a = 1 - b;
    return (LegoPair){(uint64_t)(b + a), (uint64_t)(b - a)};
}

static int32_t polarity(LegoPair p) {
    uint64_t d = p.p > p.m ? p.p - p.m : p.m - p.p;
    int32_t v = (int32_t)((d << 30) / (p.p + p.m));
    if (v > (int32_t)WIRKUNG_L1_LEGO_Q30_MAX) v = (int32_t)WIRKUNG_L1_LEGO_Q30_MAX;
    return p.p < p.m ? -v : v;
}

static LegoPair compose_pair(LegoPair a, LegoPair b) {
    uint64_t p = a.p * b.p, m = a.m * b.m, mx = p > m ? p : m;
    if (mx >= (1u << 31)) {
        unsigned sh = 33u - (unsigned)__builtin_clzll(mx);
        p >>= sh;
        m >>= sh;
        if (!p) p = 1;
        if (!m) m = 1;
    }
    return (LegoPair){p, m};
}

uint32_t lego_carrier_step(LegoCarrier *c, const MathSig128 *sig, int64_t vel_num, int64_t vel_den,
                           int rotor_s, int rotor_t, bool mrail_hit, uint32_t q055_th, bool *wrote) {
    unsigned addr_f = lego_address(sig);
    /* 4 Depth plane decay factors gamma_0 in {0.30, 0.68, 0.90, 0.992} in Q16 */
    static const int32_t kGammaQ16[4] = {19661, 44564, 58982, 65012};
    LegoPair v_in = from_rat(vel_num, vel_den);
    int32_t pol_in_q30 = polarity(v_in);
    LegoZi z_k = (LegoZi){
        (int64_t)rotor_s * rotor_s - (int64_t)rotor_t * rotor_t,
        2 * (int64_t)rotor_s * rotor_t
    };

    /* Build 192-coord input vector from MathSig128 (last 16 coords carry invariant tail) */
    int32_t x192[192];
    for (int i = 0; i < 192; ++i) {
        x192[i] = (int32_t)(sig->inv_q8[i & 15]) * 16 + ((i >= 176) ? (mrail_hit ? 64 : 16) : 0);
    }

    uint32_t surp_q30 = 0u;
    bool wrote_any = false;
    const int32_t mrail_gain = 4;

    for (int lay = 0; lay < 2; ++lay) {
        LegoLayer *L = c->layers + lay;

        /* 1. K=4 Causal Ring Conv: h_conv = (x + ring[0] + ring[1] + ring[2]) >> 2 */
        int32_t h_cur[192];
        for (int i = 0; i < 192; ++i) {
            int64_t sum = (int64_t)(x192[i]) + L->ring_h[0][i] + L->ring_h[1][i] + L->ring_h[2][i];
            h_cur[i] = (int32_t)(sum >> 2);
            L->ring_h[2][i] = L->ring_h[1][i];
            L->ring_h[1][i] = L->ring_h[0][i];
            L->ring_h[0][i] = x192[i];
            L->prev_h[i] = h_cur[i];
        }

        /* 2. Field 1 (Depth z[4][16]) + Field 2 (Z_2 Polarity rho[4][8]) + Field 3 (Holo re/im [4][16]) */
        for (int p = 0; p < 4; ++p) {
            int32_t g = kGammaQ16[p];
            int32_t om = 65536 - g;
            for (int j = 0; j < 16; ++j) {
                int64_t nz = ((int64_t)(g) * L->depth_z[p][j] + (int64_t)(om) * h_cur[p * 16 + j]) >> 16;
                L->depth_z[p][j] = (int32_t)(nz);
                int64_t u_drv = (int64_t)(h_cur[64 + p * 16 + j]) + (mrail_hit ? 4 : 1);
                L->holo_re[p][j] =
                    (int32_t)(((int64_t)(L->holo_re[p][j]) * 15) / 16 + ((u_drv * z_k.re) >> 4));
                L->holo_im[p][j] =
                    (int32_t)(((int64_t)(L->holo_im[p][j]) * 15) / 16 + ((u_drv * z_k.im) >> 4));
            }
            for (int j = 0; j < 8; ++j) {
                LegoPair cur_p = from_rat(L->polarity_rho[p][j] >> 15, 32768);
                LegoPair nxt_p = compose_pair(cur_p, v_in);
                int32_t np = polarity(nxt_p);
                L->polarity_rho[p][j] = (np + pol_in_q30) >> 1;
            }
        }

        /* 3. Field 4: Kerr Cavity O(1) Delta-Memory kerr_M[4][32][24] with Q_0.55 surprise gate */
        const uint32_t head = (addr_f + (uint32_t)(lay)) & 3u;
        int32_t k_vec[32], v_vec[24], err[24];
        for (int r = 0; r < 32; ++r) k_vec[r] = h_cur[(r * 3) % 192] >> 4;
        for (int j = 0; j < 24; ++j) v_vec[j] = h_cur[(j * 5 + 17) % 192];

        uint64_t err_e2 = 0ULL, val_e2 = 1ULL;
        for (int j = 0; j < 24; ++j) {
            int64_t pred = 0;
            for (int r = 0; r < 32; ++r) {
                pred += (int64_t)(k_vec[r]) * (int64_t)(L->kerr_M[head][r][j]);
            }
            int32_t v_hat = (int32_t)(pred >> 10);
            err[j] = v_vec[j] - v_hat;
            err_e2 += (uint64_t)((int64_t)(err[j]) * err[j]);
            val_e2 += (uint64_t)((int64_t)(v_vec[j]) * v_vec[j]);
        }
        __uint128_t s64 = ((__uint128_t)err_e2 << 30) / val_e2;
        uint32_t ls_q30 = (s64 > WIRKUNG_L1_LEGO_Q30_MAX) ? WIRKUNG_L1_LEGO_Q30_MAX : (uint32_t)(s64);
        if (ls_q30 > surp_q30) surp_q30 = ls_q30;

        bool do_write = (ls_q30 >= q055_th) || mrail_hit;
        if (do_write) {
            wrote_any = true;
            int32_t gain = mrail_hit ? mrail_gain : 1;
            for (int r = 0; r < 32; ++r) {
                for (int j = 0; j < 24; ++j) {
                    int64_t upd = ((int64_t)(L->kerr_M[head][r][j]) * 15) / 16 +
                                  ((int64_t)(gain) * k_vec[r] * err[j]) / 256;
                    if (upd > 1000000) upd = 1000000;
                    if (upd < -1000000) upd = -1000000;
                    L->kerr_M[head][r][j] = (int32_t)(upd);
                }
            }
        }
        /* Feed layer 0 output into layer 1 */
        for (int i = 0; i < 192; ++i) x192[i] = h_cur[i];
    }

    if (wrote) *wrote = wrote_any;
    return surp_q30;
}

static int loss_order(const void *a, const void *b) {
    int64_t x = *(const int64_t *)a, y = *(const int64_t *)b;
    return (x > y) - (x < y);
}

void lego_kerr(const uint64_t *planes, unsigned words, const int64_t *history, unsigned n,
               int64_t loss, uint32_t counts[6], int64_t *threshold, uint32_t *fired) {
    memset(counts, 0, 6 * sizeof *counts);
    for (unsigned i = 0; i < words; i++) {
        uint64_t bits = UINT64_MAX;
        for (unsigned p = 0; p < 6; p++) {
            bits &= planes[p * words + i];
            counts[p] += (uint32_t)__builtin_popcountll(bits);
        }
    }
    if (!history || !n) {
        *threshold = 0;
        *fired = 1;
        return;
    }
    if (n > 128) {
        history += n - 128;
        n = 128;
    }
    int64_t sorted[128];
    memcpy(sorted, history, n * sizeof *sorted);
    qsort(sorted, n, sizeof *sorted, loss_order);
    *threshold = sorted[55 * (n - 1) / 100];
    *fired = (uint32_t)(loss >= *threshold);
}
