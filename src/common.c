/*
 * common.c — Zero-FP Integer Utilities (Time, CRC32, SHA-256, Ternary Packing)
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#define _POSIX_C_SOURCE 200809L
#include "l1_lego_abi.h"

#include <string.h>
#include <time.h>

uint64_t l1_lego_now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

uint32_t l1_lego_crc32_ieee(const uint8_t *data, size_t len) {
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) {
        crc ^= (uint32_t)data[i];
        for (int b = 0; b < 8; ++b) {
            uint32_t mask = (uint32_t)(-(int32_t)(crc & 1u));
            crc = (crc >> 1) ^ (0xEDB88320u & mask);
        }
    }
    return ~crc;
}

static inline uint32_t sha_rotr(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
}

void l1_lego_sha256(const uint8_t *msg, size_t len, uint8_t out[32]) {
    static const uint32_t K[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
        0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
        0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
        0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
        0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
        0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
        0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
        0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
    };
    uint32_t H[8] = {
        0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
        0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
    };
    size_t n_blocks = (len + 9u + 63u) / 64u;
    uint8_t blk[64];
    for (size_t b = 0; b < n_blocks; ++b) {
        size_t off = b * 64u;
        memset(blk, 0, 64u);
        if (off < len) {
            size_t avail = len - off;
            if (avail > 64u) avail = 64u;
            memcpy(blk, msg + off, avail);
            if (avail < 64u) blk[avail] = 0x80u;
        } else if (off == len) {
            blk[0] = 0x80u;
        }
        if (b + 1u == n_blocks) {
            uint64_t bit_len = (uint64_t)len * 8ULL;
            for (int k = 0; k < 8; ++k) blk[56 + k] = (uint8_t)(bit_len >> (56 - 8 * k));
        }
        uint32_t W[64];
        for (int i = 0; i < 16; ++i) {
            W[i] = ((uint32_t)blk[i * 4] << 24) | ((uint32_t)blk[i * 4 + 1] << 16) |
                   ((uint32_t)blk[i * 4 + 2] << 8) | (uint32_t)blk[i * 4 + 3];
        }
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = sha_rotr(W[i - 15], 7) ^ sha_rotr(W[i - 15], 18) ^ (W[i - 15] >> 3);
            uint32_t s1 = sha_rotr(W[i - 2], 17) ^ sha_rotr(W[i - 2], 19) ^ (W[i - 2] >> 10);
            W[i] = W[i - 16] + s0 + W[i - 7] + s1;
        }
        uint32_t a = H[0], bb = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = sha_rotr(e, 6) ^ sha_rotr(e, 11) ^ sha_rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t t1 = h + S1 + ch + K[i] + W[i];
            uint32_t S0 = sha_rotr(a, 2) ^ sha_rotr(a, 13) ^ sha_rotr(a, 22);
            uint32_t maj = (a & bb) ^ (a & c) ^ (bb & c);
            uint32_t t2 = S0 + maj;
            h = g; g = f; f = e; e = d + t1; d = c; c = bb; bb = a; a = t1 + t2;
        }
        H[0] += a; H[1] += bb; H[2] += c; H[3] += d;
        H[4] += e; H[5] += f;  H[6] += g; H[7] += h;
    }
    for (int i = 0; i < 8; ++i) {
        out[i * 4]     = (uint8_t)(H[i] >> 24);
        out[i * 4 + 1] = (uint8_t)(H[i] >> 16);
        out[i * 4 + 2] = (uint8_t)(H[i] >> 8);
        out[i * 4 + 3] = (uint8_t)(H[i]);
    }
}

void l1_lego_pack_trit256(const int8_t *trits_256, uint8_t *out_52b) {
    for (int b = 0; b < 51; ++b) {
        int base = b * 5;
        uint32_t v = 0, mult = 1;
        for (int k = 0; k < 5; ++k) {
            int t = (int)trits_256[base + k];
            uint32_t d = (t < 0) ? 0u : ((t == 0) ? 1u : 2u);
            v += d * mult;
            mult *= 3u;
        }
        out_52b[b] = (uint8_t)v;
    }
    int t255 = (int)trits_256[255];
    out_52b[51] = (uint8_t)((t255 < 0) ? 0u : ((t255 == 0) ? 1u : 2u));
}

int l1_lego_unpack_trit256_u8(const uint8_t *in_52b, uint8_t out_t[256]) {
    for (int b = 0; b < 51; ++b) {
        uint32_t v = (uint32_t)in_52b[b];
        if (v >= 243u) return -1;
        int base = b * 5;
        for (int k = 0; k < 5; ++k) {
            out_t[base + k] = (uint8_t)(v % 3u);
            v /= 3u;
        }
    }
    if (in_52b[51] >= 3u) return -1;
    out_t[255] = in_52b[51];
    return 0;
}

void l1_lego_repack_trit256_u8(const uint8_t in_t[256], uint8_t out_52b[52]) {
    for (int b = 0; b < 51; ++b) {
        int base = b * 5;
        uint32_t v = 0, mult = 1;
        for (int k = 0; k < 5; ++k) {
            v += (uint32_t)(in_t[base + k] % 3u) * mult;
            mult *= 3u;
        }
        out_52b[b] = (uint8_t)v;
    }
    out_52b[51] = (uint8_t)(in_t[255] % 3u);
}
