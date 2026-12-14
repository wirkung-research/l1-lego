/*
 * matrix384.c — Species S1: Matrix384 (6 cache lines) + LegoIndex + Cayley
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#define _POSIX_C_SOURCE 200809L
#define _ISOC11_SOURCE
#include "l1_lego.h"

#include <limits.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int8_t   lo[16];
    int8_t   hi[16];
    uint32_t first;
    uint32_t count;
    uint32_t left;
    uint32_t right;
    uint32_t lowest;
    uint32_t relations;
    uint32_t buckets;
    uint16_t categories;
    uint16_t lemmas;
    uint64_t shared_bloom;
} Bounds;

typedef struct {
    unsigned f;
    unsigned root;
} Pixel;

/* The 12-bit Kronecker address is a product of two 6-bit coordinates. */
enum { LEGO_RADIX = 64 };

WIRKUNG_L1_LEGO_STATIC_ASSERT(WIRKUNG_L1_LEGO_Q30_MAX <= INT32_MAX, "signed proxy score bound");

struct LegoIndex {
    const MathSig128 *s;
    uint32_t          n;
    uint32_t          active;
    uint32_t          used;
    uint32_t          cap;
    uint32_t         *ids;
    Bounds           *tree;
    Pixel            *pixels;
    Matrix384        *matrix;
    uint64_t          active_prefixes;
    struct {
        Bounds   bound;
        uint32_t first_pixel;
        uint32_t end_pixel;
    } prefixes[LEGO_RADIX];
};

unsigned lego_address(const MathSig128 *s) {
    unsigned f = 0;
    for (unsigned i = 0; i < 10; i++) {
        if (s->inv_q8[i] > 0) f |= 1u << i;
    }
    if (l1_lego_dual_lock_lemma(s->dual_lock)) f |= 1024u;
    if (s->inv_q8[13] > 24 || s->inv_q8[14] > 24 || s->inv_q8[15] > 24) f |= 2048u;
    return f;
}

static uint32_t bound_node(LegoIndex *l, uint32_t first, uint32_t count) {
    uint32_t root = l->used++;
    Bounds *b = &l->tree[root];
    b->first = first;
    b->count = count;
    b->lowest = UINT32_MAX;
    b->shared_bloom = UINT64_MAX;
    for (unsigned k = 0; k < 16; k++) {
        b->lo[k] = 127;
        b->hi[k] = -128;
    }
    for (uint32_t i = first; i < first + count; i++) {
        uint32_t id = l->ids[i];
        const MathSig128 *s = &l->s[id];
        if (id < b->lowest) b->lowest = id;
        b->categories |= s->categ_functors;
        b->relations |= 1u << (s->rel_flags_tag & 31);
        b->buckets |= 1u << ((s->rel_flags_tag >> 10) & 3);
        b->shared_bloom &= s->bloom_disjoint64;
        unsigned lem = l1_lego_dual_lock_lemma(s->dual_lock);
        if (lem < 16) b->lemmas |= 1u << lem;
        for (unsigned k = 0; k < 16; k++) {
            if (s->inv_q8[k] < b->lo[k]) b->lo[k] = s->inv_q8[k];
            if (s->inv_q8[k] > b->hi[k]) b->hi[k] = s->inv_q8[k];
        }
    }
    if (count <= 4) return root;
    unsigned axis = 0;
    for (unsigned k = 1; k < 16; k++) {
        if (b->hi[k] - b->lo[k] > b->hi[axis] - b->lo[axis]) axis = k;
    }
    if (b->hi[axis] == b->lo[axis]) return root;
    int pivot = b->lo[axis] + (b->hi[axis] - b->lo[axis]) / 2;
    uint32_t cut = first;
    for (uint32_t i = first; i < first + count; i++) {
        uint32_t id = l->ids[i];
        if (l->s[id].inv_q8[axis] <= pivot) {
            l->ids[i] = l->ids[cut];
            l->ids[cut++] = id;
        }
    }
    b->left = bound_node(l, first, cut - first);
    b->right = bound_node(l, cut, first + count - cut);
    return root;
}

static void merge_bounds(Bounds *dst, const Bounds *src) {
    if (!dst->count) {
        *dst = *src;
        dst->count = 0;
    }
    dst->count += src->count;
    if (src->lowest < dst->lowest) dst->lowest = src->lowest;
    dst->categories |= src->categories;
    dst->relations |= src->relations;
    dst->buckets |= src->buckets;
    dst->lemmas |= src->lemmas;
    dst->shared_bloom &= src->shared_bloom;
    for (unsigned k = 0; k < 16; k++) {
        if (src->lo[k] < dst->lo[k]) dst->lo[k] = src->lo[k];
        if (src->hi[k] > dst->hi[k]) dst->hi[k] = src->hi[k];
    }
}

void lego_close(LegoIndex *l) {
    if (l) {
        free(l->tree);
        free(l->pixels);
        free(l->ids);
        free(l->matrix);
        free(l);
    }
}

LegoIndex *lego_index(const MathSig128 *s, uint32_t n) {
    if (!s || !n || n > UINT32_MAX / 2) return NULL;
    LegoIndex *l = calloc(1, sizeof *l);
    if (!l) return NULL;
    l->s = s;
    l->n = n;
    l->ids = malloc((size_t)n * sizeof *l->ids);
    l->tree = calloc(2 * (size_t)n, sizeof *l->tree);
    unsigned counts[4096] = {0}, starts[4096], cursor[4096], offset = 0;
    for (unsigned i = 0; i < n; i++) counts[lego_address(s + i)]++;
    for (unsigned f = 0; f < 4096; f++) {
        starts[f] = cursor[f] = offset;
        offset += counts[f];
        l->active += counts[f] != 0;
    }
    l->pixels = calloc(l->active ? l->active : 1u, sizeof *l->pixels);
    size_t n_mat = (l->active + 63u) / 64u;
    if (n_mat == 0u) n_mat = 1u;
    size_t bytes = n_mat * sizeof(Matrix384);
    l->matrix = aligned_alloc(64, bytes);
    if (!l->tree || !l->ids || !l->pixels || !l->matrix) {
        lego_close(l);
        return NULL;
    }
    memset(l->matrix, 0, bytes);
    for (unsigned i = 0; i < n; i++) l->ids[cursor[lego_address(s + i)]++] = i;
    unsigned i = 0;
    for (unsigned f = 0; f < 4096; f++) {
        if (counts[f]) {
            unsigned root = bound_node(l, starts[f], counts[f]);
            l->pixels[i] = (Pixel){f, root};
            const Bounds *b = l->tree + root;
            unsigned high = f / LEGO_RADIX;
            l->active_prefixes |= UINT64_C(1) << high;
            if (!l->prefixes[high].bound.count) l->prefixes[high].first_pixel = i;
            merge_bounds(&l->prefixes[high].bound, b);
            l->prefixes[high].end_pixel = i + 1;
            Matrix384 *m = l->matrix + i / 64;
            unsigned j = i % 64;
            uint64_t bit = UINT64_C(1) << j;
            m->active |= bit;
            m->count++;
            for (unsigned k = 0; k < 16; k++) {
                if (b->hi[k] > 0) m->pos[k] |= bit;
                if (b->lo[k] < 0) m->neg[k] |= bit;
                unsigned mx = abs(b->lo[k]) > abs(b->hi[k]) ? (unsigned)abs(b->lo[k]) : (unsigned)abs(b->hi[k]);
                if (mx > m->max_abs[j]) m->max_abs[j] = (uint8_t)mx;
            }
            i++;
        }
    }
    return l;
}

static uint32_t score_hit(int dot, bool cat, bool rel, bool dual) {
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

typedef struct {
    const LegoIndex  *l;
    const MathSig128 *q;
    uint64_t          guard;
    uint32_t          blocked;
    uint32_t          threshold;
    uint32_t          obs;
    uint32_t          rel;
} Search;

static uint32_t upper(const Search *t, const Bounds *b, LegoHit *h) {
    h->bounds++;
    if (!(b->buckets & ~t->blocked) || (b->shared_bloom & t->guard)) return 0;
    int d = 0;
    for (unsigned k = 0; k < 16; k++) {
        int v = t->q->inv_q8[k];
        d += v * (v < 0 ? b->lo[k] : b->hi[k]);
    }
    if (d <= 0 || (uint32_t)d <= t->threshold) return 0;
    return score_hit(d, (b->categories & t->q->categ_functors) != 0,
                     t->rel && (b->relations & (1u << (t->rel & 31))),
                     t->obs && t->obs != 255 && (t->obs >= 16 || (b->lemmas & (1u << t->obs))));
}

static bool possible(uint32_t bound, const Bounds *b, const LegoHit *h) {
    return bound && (bound > h->score || (bound == h->score && b->lowest < h->id));
}

static void scan_leaf(const Search *t, const Bounds *b, LegoHit *h) {
    for (unsigned i = 0; i < b->count; i++) {
        unsigned id = t->l->ids[b->first + i];
        const MathSig128 *s = t->l->s + id;
        h->reads++;
        if (((t->blocked >> ((s->rel_flags_tag >> 10) & 3)) & 1) || (s->bloom_disjoint64 & t->guard)) continue;
        int d = 0;
        for (unsigned k = 0; k < 16; k++) d += s->inv_q8[k] * t->q->inv_q8[k];
        if (d <= 0 || (uint32_t)d <= t->threshold) continue;
        uint32_t w = score_hit(d, (s->categ_functors & t->q->categ_functors) != 0,
                               t->rel && t->rel == (s->rel_flags_tag & 255),
                               t->obs && t->obs != 255 && t->obs == l1_lego_dual_lock_lemma(s->dual_lock));
        if (w > h->score || (w == h->score && id < h->id)) {
            h->score = w;
            h->id = id;
            h->address = lego_address(s);
        }
    }
}

static bool competitive(uint32_t upper_score, const LegoHit *hit) {
    return upper_score != 0 && upper_score >= hit->score;
}

static void descend(const Search *t, const Bounds *b, LegoHit *h, bool strict) {
    if (b->right) {
        const Bounds *x = t->l->tree + b->left, *y = t->l->tree + b->right;
        uint32_t a = upper(t, x, h), c = upper(t, y, h);
        if (c > a) {
            const Bounds *tmp = x;
            x = y;
            y = tmp;
            uint32_t sw = a;
            a = c;
            c = sw;
        }
        if (strict ? competitive(a, h) : possible(a, x, h)) descend(t, x, h, strict);
        if (strict ? competitive(c, h) : possible(c, y, h)) descend(t, y, h, strict);
        return;
    }
    scan_leaf(t, b, h);
}

LegoHit lego_query(const LegoIndex *l, const MathSig128 *q, uint32_t blocked, uint64_t g, uint32_t min) {
    Search t = {l, q, g, blocked, min, l1_lego_dual_lock_obs(q->dual_lock), q->rel_flags_tag & 255};
    LegoHit h = {.id = UINT32_MAX};
    for (unsigned base = 0; base < l->active; base += 64) {
        const Matrix384 *m = l->matrix + base / 64;
        uint64_t mask = 0;
        uint32_t ub[64] = {0};
        for (unsigned k = 0; k < 16; k++) {
            if (q->inv_q8[k] > 0) mask |= m->pos[k];
            else if (q->inv_q8[k] < 0) mask |= m->neg[k];
        }
        /* Six cumulative transmission plates filtering candidate pixel blocks. */
        uint64_t plates[6] = {m->active, mask, 0, 0, 0, 0};
        for (uint64_t a = mask; a; a &= a - 1) {
            unsigned j = (unsigned)__builtin_ctzll(a);
            uint64_t bit = UINT64_C(1) << j;
            const Bounds *b = l->tree + l->pixels[base + j].root;
            if (!(b->buckets & ~blocked)) continue;
            plates[2] |= bit;
            if (b->shared_bloom & g) continue;
            plates[3] |= bit;
            ub[j] = upper(&t, b, &h);
            if (!ub[j]) continue;
            plates[4] |= bit;
            if (possible(ub[j], b, &h)) plates[5] |= bit;
        }
        mask = plates[5];
        for (unsigned k = 0; k < 6; k++) h.planes[k] += (uint32_t)__builtin_popcountll(plates[k]);
        while (mask) {
            unsigned best = (unsigned)__builtin_ctzll(mask);
            for (uint64_t a = mask; a; a &= a - 1) {
                unsigned k = (unsigned)__builtin_ctzll(a);
                if (ub[k] > ub[best]) best = k;
            }
            const Bounds *b = l->tree + l->pixels[base + best].root;
            if (possible(ub[best], b, &h)) descend(&t, b, &h, false);
            mask &= ~(UINT64_C(1) << best);
        }
    }
    return h;
}

typedef struct {
    const Bounds *block;
    int32_t       upper;
    uint32_t      prefix;
} ProxyLevel;

static bool higher(ProxyLevel a, ProxyLevel b) {
    return a.upper > b.upper || (a.upper == b.upper && a.block->lowest < b.block->lowest);
}

enum { PROXY_QUEUE_CAPACITY = 1024 };

typedef struct {
    ProxyLevel item[PROXY_QUEUE_CAPACITY];
    unsigned   count;
} ProxyQueue;

static void enqueue(const Search *t, LegoHit *h, ProxyQueue *q, const Bounds *b, uint32_t prefix) {
    if (!b->count) return;
    int32_t ub = (int32_t)upper(t, b, h);
    if (!competitive((uint32_t)ub, h)) return;
    if (q->count == PROXY_QUEUE_CAPACITY) {
        descend(t, b, h, true);
        return;
    }
    ProxyLevel elem = {b, ub, prefix};
    unsigned i = q->count++;
    while (i && higher(elem, q->item[(i - 1) / 2])) {
        q->item[i] = q->item[(i - 1) / 2];
        i = (i - 1) / 2;
    }
    q->item[i] = elem;
}

static ProxyLevel dequeue(ProxyQueue *q) {
    ProxyLevel best = q->item[0], last = q->item[--q->count];
    unsigned i = 0;
    for (unsigned child = 1; child < q->count; child = 2 * i + 1) {
        if (child + 1 < q->count && higher(q->item[child + 1], q->item[child])) child++;
        if (!higher(q->item[child], last)) break;
        q->item[i] = q->item[child];
        i = child;
    }
    q->item[i] = last;
    return best;
}

LegoHit lego_query_certified(const LegoIndex *l, const MathSig128 *q, uint32_t blocked, uint64_t g, uint32_t min) {
    Search t = {l, q, g, blocked, min, l1_lego_dual_lock_obs(q->dual_lock), q->rel_flags_tag & 255};
    LegoHit h = {.id = UINT32_MAX};
    ProxyQueue heap;
    heap.count = 0;
    for (uint64_t bits = l->active_prefixes; bits; bits &= bits - 1) {
        unsigned i = (unsigned)__builtin_ctzll(bits);
        enqueue(&t, &h, &heap, &l->prefixes[i].bound, i);
    }
    while (heap.count) {
        ProxyLevel x = dequeue(&heap);
        const Bounds *b = x.block;
        if (!competitive((uint32_t)x.upper, &h)) break;
        if (x.prefix < LEGO_RADIX) {
            for (unsigned i = l->prefixes[x.prefix].first_pixel; i < l->prefixes[x.prefix].end_pixel; i++) {
                enqueue(&t, &h, &heap, l->tree + l->pixels[i].root, LEGO_RADIX);
            }
        } else if (b->right) {
            enqueue(&t, &h, &heap, l->tree + b->left, LEGO_RADIX);
            enqueue(&t, &h, &heap, l->tree + b->right, LEGO_RADIX);
        } else {
            scan_leaf(&t, b, &h);
        }
    }
    return h;
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a ? a : 1;
}

static void normalize_pair(uint64_t *a, uint64_t *b) {
    uint64_t d = gcd_u64(*a, *b);
    *a /= d;
    *b /= d;
    while (*a >= (1u << 30) || *b >= (1u << 30)) {
        *a >>= 1;
        *b >>= 1;
        if (!*a) *a = 1;
        if (!*b) *b = 1;
    }
}

static uint64_t residue_mod_p(int64_t x) {
    int64_t r = x % 998244353;
    return (uint64_t)(r < 0 ? r + 998244353 : r);
}

void lego_cayley(const int64_t *a, const int64_t *b, unsigned n, uint32_t mask, uint64_t out[5]) {
    const uint64_t p = 998244353;
    uint64_t pp = 1, pm = 1, re = 1, im = 0;
    for (unsigned i = 0; i < n; i++) {
        uint64_t s = residue_mod_p(b[i]), t = residue_mod_p(a[i]);
        uint64_t r = (s * s % p + p - t * t % p) % p, y = 2 * s * t % p;
        bool conj = ((mask >> (i & 31)) & 1) != 0;
        if (conj && y) y = p - y;
        uint64_t nr = (re * r % p + p - im * y % p) % p;
        im = (re * y + im * r) % p;
        re = nr;
        if (b[i] > 0) {
            int64_t lim = b[i] - 1, x = a[i] > lim ? lim : (a[i] < -lim ? -lim : a[i]);
            uint64_t u = (uint64_t)b[i] + (uint64_t)x, v = (uint64_t)b[i] - (uint64_t)x;
            normalize_pair(&u, &v);
            pp *= conj ? v : u;
            pm *= conj ? u : v;
            normalize_pair(&pp, &pm);
        }
    }
    out[0] = pp;
    out[1] = pm;
    out[2] = (uint64_t)(((__uint128_t)4 * pp * pm << 30) / ((pp + pm) * (pp + pm)));
    out[3] = re;
    out[4] = im;
}

void lego_window(const uint64_t planes[288], const MathSig128 *q, const MathSig128 *rows, uint32_t n, uint32_t out[3]) {
    uint32_t f = lego_address(q), buckets[] = {f, UINT32_MAX}, bit = f % 3072u;
    uint64_t all[48];
    for (unsigned i = 0; i < 48; i++) {
        all[i] = UINT64_MAX;
        for (unsigned k = 0; k < 6; k++) all[i] &= planes[k * 48 + i];
    }
    if (!(all[bit / 64] & (UINT64_C(1) << (bit % 64)))) {
        for (unsigned i = 0; i < 48; i++) {
            if (all[i]) {
                buckets[1] = i * 64 + (unsigned)__builtin_ctzll(all[i]);
                break;
            }
        }
    }
    uint32_t best = 0, reads = 0, addr = f;
    for (unsigned j = 0; j < 2 && buckets[j] != UINT32_MAX; j++) {
        uint32_t low = (uint64_t)buckets[j] * n / 4096u, high = (uint64_t)(buckets[j] + 1u) * n / 4096u;
        if (high <= low) {
            low = buckets[j] % n;
            high = low + 1u;
        }
        for (uint32_t i = low; i < high; i++) {
            const MathSig128 *s = rows + i;
            int dot = 0;
            for (unsigned k = 0; k < 16; k++) dot += q->inv_q8[k] * s->inv_q8[k];
            unsigned obs = l1_lego_dual_lock_obs(q->dual_lock), rel = q->rel_flags_tag & 255;
            uint32_t w = dot <= 0 ? 0
                                  : score_hit(dot, (q->categ_functors & s->categ_functors) != 0,
                                              rel && rel == (s->rel_flags_tag & 255),
                                              obs && obs != 255 && obs == l1_lego_dual_lock_lemma(s->dual_lock));
            reads++;
            if (w > best) {
                best = w;
                addr = lego_address(s);
            }
        }
    }
    out[0] = addr;
    out[1] = reads;
    out[2] = (uint32_t)((uint64_t)(n - (reads > n ? n : reads)) * 10000ULL / n);
}

void l1_lego_index_stats(const LegoIndex *l, L1LegoIndexStats *out) {
    if (!l || !out) return;
    out->n_rows = l->n;
    out->active_pixels = l->active;
    out->n_matrices = (l->active + 63u) / 64u;
    out->tree_nodes = l->used;
    out->active_prefixes = l->active_prefixes;
}

uint32_t l1_lego_index_matrix_words(const LegoIndex *l, uint32_t matrix_idx, Matrix384 *out) {
    if (!l || !out) return 0u;
    uint32_t n_mat = (l->active + 63u) / 64u;
    if (matrix_idx >= n_mat) return 0u;
    *out = l->matrix[matrix_idx];
    return 1u;
}
