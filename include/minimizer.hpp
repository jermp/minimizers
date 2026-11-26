#pragma once

#include <type_traits>

#include "common.hpp"
#include "window_min.hpp"

namespace smm {

/*
    Streaming minimizer iterators over a 2-bit packed bits::bit_vector.

    Usage:
        bits::bit_vector seq;                       // 2-bit packed bases
        parameters params(k, m);
        mod_minimizer_iterator<true> it(seq, num_bases, params);
        for (uint64_t j = 0; j != num_bases - k + 1; ++j) {
            minimizer_info info = it.next();        // minimizer of the j-th kmer
        }

    The bool template parameter selects the engine: true = batched
    (two-pass blocks, branchless), false = re-scan (SSHash-style).

    Each next() consumes exactly one base from the stream (the constructor
    consumes the first k - 1), so iterating costs O(1) amortized per base;
    the minimizer *value* is re-extracted from the stream only when the
    sampled position changes.
*/

/* Reads bases sequentially from the packed stream, one 64-bit word load
   every 32 bases. */
struct base_reader {
    base_reader() {}
    base_reader(bits::bit_vector const& bv)
        : m_words(bv.data().data()), m_idx(0), m_buf(0), m_avail(0) {}

    inline uint64_t next() {
        if (m_avail == 0) {
            m_buf = m_words[m_idx++];
            m_avail = 32;
        }
        const uint64_t b = m_buf & 3;
        m_buf >>= 2;
        m_avail -= 1;
        return b;
    }

private:
    uint64_t const* m_words = nullptr;
    uint64_t m_idx, m_buf, m_avail;
};

/* Recompute the key of the qmer at a given position (for re-scans). */
struct qmer_key_at {
    bits::bit_vector const* bv = nullptr;
    uint64_t q = 0;
    hasher64 H;
    inline uint64_t operator()(uint64_t pos) const {
        return make_key(H.hash(extract(*bv, pos, q)));
    }
};

struct oc_key_at {
    bits::bit_vector const* bv = nullptr;
    uint64_t t = 0;
    hasher64 H;
    uint8_t const* prio_ring = nullptr;
    uint64_t ring_mask = 0;
    inline uint64_t operator()(uint64_t pos) const {
        return make_key_oc(H.hash(extract(*bv, pos, t)), prio_ring[pos & ring_mask]);
    }
};

/*
    Shared machinery for the single-level schemes (random, mod): roll a
    qmer register over the stream and keep a window minimum of the qmer
    keys over W consecutive positions.
*/
template <bool Batched>
struct qmer_window {
    using engine_type = std::conditional_t<Batched, window_min_batched,  //
                                           window_min_rescan<qmer_key_at>>;

    qmer_window() {}

    qmer_window(bits::bit_vector const& bv, uint64_t q, uint64_t W, uint64_t seed)
        : m_reader(bv), m_H(seed), m_q(q), m_i(0), m_qmer(0), m_shift(2 * (q - 1))  //
    {
        if constexpr (Batched) {
            m_eng = engine_type(W);
        } else {
            m_eng = engine_type(W, qmer_key_at{&bv, q, m_H});
        }
    }

    inline void consume_base() {
        const uint64_t b = m_reader.next();
        m_qmer = (m_qmer >> 2) | (b << m_shift);
        m_i += 1;
        if (m_i >= m_q) m_eng.push(make_key(m_H.hash(m_qmer)), m_i - m_q);
    }

    inline uint64_t min_pos() const { return m_eng.min_pos(); }

private:
    base_reader m_reader;
    hasher64 m_H;
    uint64_t m_q, m_i, m_qmer, m_shift;
    engine_type m_eng;
};

/* Classic random minimizer: baseline. */
template <bool Batched>
struct random_minimizer_iterator {
    random_minimizer_iterator(bits::bit_vector const& bv, uint64_t num_bases,
                              parameters const& params)
        : m_bv(&bv)
        , m_params(params)
        , m_win(bv, params.m, params.w, params.seed)
        , m_kmer_index(0)
        , m_last_pos(uint64_t(-1))
        , m_value(0)  //
    {
        assert(num_bases >= params.k);
        (void)num_bases;
        for (uint64_t i = 0; i + 1 != params.k; ++i) m_win.consume_base();
    }

    inline minimizer_info next() {
        m_win.consume_base();
        const uint64_t pos = m_win.min_pos();
        if (pos != m_last_pos) {
            m_last_pos = pos;
            m_value = extract(*m_bv, pos, m_params.m);
        }
        const uint64_t j = m_kmer_index++;
        return minimizer_info(m_value, pos, pos - j);
    }

private:
    bits::bit_vector const* m_bv;
    parameters m_params;
    qmer_window<Batched> m_win;
    uint64_t m_kmer_index, m_last_pos, m_value;
};

/* Mod-minimizer: window min over tmers, then position p mod w. */
template <bool Batched>
struct mod_minimizer_iterator {
    mod_minimizer_iterator(bits::bit_vector const& bv, uint64_t num_bases,
                           parameters const& params)
        : m_bv(&bv)
        , m_params(params)
        , m_win(bv, params.t, params.k - params.t + 1, params.seed)
        , m_kmer_index(0)
        , m_last_pos(uint64_t(-1))
        , m_value(0)  //
    {
        assert(num_bases >= params.k);
        (void)num_bases;
        for (uint64_t i = 0; i + 1 != params.k; ++i) m_win.consume_base();
    }

    inline minimizer_info next() {
        m_win.consume_base();
        const uint64_t j = m_kmer_index++;
        const uint64_t p = m_win.min_pos() - j;        // tmer argmin, relative to the window
        const uint64_t pos = j + m_params.mod_w(p);    // sampled mmer, absolute
        if (pos != m_last_pos) {
            m_last_pos = pos;
            m_value = extract(*m_bv, pos, m_params.m);
        }
        return minimizer_info(m_value, pos, pos - j);
    }

private:
    bits::bit_vector const* m_bv;
    parameters m_params;
    qmer_window<Batched> m_win;
    uint64_t m_kmer_index, m_last_pos, m_value;
};

/*
    Open-closed mod-minimizer: tmers are keyed by (syncmer priority, hash);
    the priority of a tmer needs the position of its minimum smer, which a
    second (inner) window-min engine computes with window t - s + 1.
*/
template <bool Batched>
struct oc_mod_minimizer_iterator {
    using inner_engine_type = std::conditional_t<Batched, window_min_batched,  //
                                                 window_min_rescan<qmer_key_at>>;
    using outer_engine_type = std::conditional_t<Batched, window_min_batched,  //
                                                 window_min_rescan<oc_key_at>>;

    oc_mod_minimizer_iterator(bits::bit_vector const& bv, uint64_t num_bases,
                              parameters const& params)
        : m_bv(&bv)
        , m_params(params)
        , m_reader(bv)
        , m_Hs(params.seed)
        , m_Ht(params.seed + 1)
        , m_i(0)
        , m_smer(0)
        , m_tmer(0)
        , m_shift_s(2 * (params.s - 1))
        , m_shift_t(2 * (params.t - 1))
        , m_kmer_index(0)
        , m_last_pos(uint64_t(-1))
        , m_value(0)
        , m_skip_inner(params.t == params.s)  //
    {
        assert(num_bases >= params.k);
        (void)num_bases;

        const uint64_t W_in = params.t - params.s + 1;
        const uint64_t W_out = params.k - params.t + 1;

        /* priority of a tmer as a function of the position of its minimum
           smer: open syncmer -> 0, closed -> 1, otherwise 2 (as in the
           reference: priorities {kmer: 2, closed: 1, open: 0}) */
        const uint64_t offset = (params.t - params.s) / 2;
        m_prio_table.resize(W_in, 2);
        if (offset == 0 or offset == W_in - 1) {
            m_prio_table[offset] = 0;
            if (m_prio_table[0] == 2) m_prio_table[0] = 1;
            if (m_prio_table[W_in - 1] == 2) m_prio_table[W_in - 1] = 1;
        } else {
            m_prio_table[offset] = 0;
            m_prio_table[0] = 1;
            m_prio_table[W_in - 1] = 1;
        }

        if constexpr (Batched) {
            m_inner = inner_engine_type(W_in);
            m_outer = outer_engine_type(W_out);
        } else {
            m_ring_mask = 1;
            while (m_ring_mask < W_out) m_ring_mask <<= 1;
            m_prio_ring.resize(m_ring_mask);
            m_ring_mask -= 1;
            m_inner = inner_engine_type(W_in, qmer_key_at{&bv, params.s, m_Hs});
            m_outer = outer_engine_type(
                W_out, oc_key_at{&bv, params.t, m_Ht, m_prio_ring.data(), m_ring_mask});
        }

        for (uint64_t i = 0; i + 1 != params.k; ++i) consume_base();
    }

    /* The engines' key_at functors point into m_prio_ring: not movable. */
    oc_mod_minimizer_iterator(oc_mod_minimizer_iterator const&) = delete;
    oc_mod_minimizer_iterator& operator=(oc_mod_minimizer_iterator const&) = delete;

    inline minimizer_info next() {
        consume_base();
        const uint64_t j = m_kmer_index++;
        const uint64_t p = m_outer.min_pos() - j;
        const uint64_t pos = j + m_params.mod_w(p);
        if (pos != m_last_pos) {
            m_last_pos = pos;
            m_value = extract(*m_bv, pos, m_params.m);
        }
        return minimizer_info(m_value, pos, pos - j);
    }

private:
    bits::bit_vector const* m_bv;
    parameters m_params;
    base_reader m_reader;
    hasher64 m_Hs, m_Ht;
    uint64_t m_i, m_smer, m_tmer, m_shift_s, m_shift_t;
    uint64_t m_kmer_index, m_last_pos, m_value;
    bool m_skip_inner;  // t == s: every tmer is an open syncmer (priority 0)
    uint64_t m_ring_mask = 0;
    std::vector<uint8_t> m_prio_table;
    std::vector<uint8_t> m_prio_ring;  // only used by the re-scan engine
    inner_engine_type m_inner;
    outer_engine_type m_outer;

    inline void consume_base() {
        const uint64_t b = m_reader.next();
        m_tmer = (m_tmer >> 2) | (b << m_shift_t);
        m_i += 1;
        uint64_t prio = 0;
        if (!m_skip_inner) {  // loop-invariant branch: perfectly predicted
            m_smer = (m_smer >> 2) | (b << m_shift_s);
            if (m_i >= m_params.s) m_inner.push(make_key(m_Hs.hash(m_smer)), m_i - m_params.s);
            if (m_i >= m_params.t) {
                /* inner window [q, q + t - s] is exactly the smers of the
                   tmer at q = m_i - t */
                const uint64_t rel = m_inner.min_pos() - (m_i - m_params.t);
                prio = m_prio_table[rel];
            }
        }
        if (m_i >= m_params.t) {
            const uint64_t q = m_i - m_params.t;  // position of the just-completed tmer
            if constexpr (!Batched) m_prio_ring[q & m_ring_mask] = prio;
            m_outer.push(make_key_oc(m_Ht.hash(m_tmer), prio), q);
        }
    }
};

/* ---------------- single-kmer computation ----------------

   Given one 2-bit packed kmer (first base in the two least significant
   bits), compute its minimizer. KmerInt is uint64_t (k <= 32) or
   __uint128_t (k <= 63). `position` of the returned minimizer_info is the
   position inside the kmer. Same truncated-key semantics as the
   iterators, so results agree with them.                                  */

template <typename KmerInt>
inline uint64_t kmer_bits_at(KmerInt kmer, uint64_t pos, uint64_t q) {
    return static_cast<uint64_t>(kmer >> (2 * pos)) & mask2(q);
}

/*
    The single-kmer loops are branchless: the position is packed in the low
    16 bits of the key, so one std::min per qmer both compares and selects,
    and the leftmost position wins on equal hashes. No data-dependent
    branches, hence no mispredictions.
*/
template <typename KmerInt>
minimizer_info compute_minimizer_random(KmerInt kmer, parameters const& P, hasher64 const& H) {
    assert(2 * P.k <= 8 * sizeof(KmerInt));
    const uint64_t mask = mask2(P.m);
    uint64_t best = key_invalid;
    KmerInt x = kmer;
    for (uint64_t i = 0; i != P.w; ++i) {
        best = std::min(best, make_key(H.hash(static_cast<uint64_t>(x) & mask)) | i);
        x >>= 2;
    }
    const uint64_t pos = best & key_offset_mask;
    return minimizer_info(kmer_bits_at(kmer, pos, P.m), pos, pos);
}

template <typename KmerInt>
minimizer_info compute_minimizer_mod(KmerInt kmer, parameters const& P, hasher64 const& H) {
    assert(2 * P.k <= 8 * sizeof(KmerInt));
    const uint64_t mask = mask2(P.t);
    uint64_t best = key_invalid;
    KmerInt x = kmer;
    for (uint64_t i = 0; i != P.k - P.t + 1; ++i) {
        best = std::min(best, make_key(H.hash(static_cast<uint64_t>(x) & mask)) | i);
        x >>= 2;
    }
    const uint64_t pos = P.mod_w(best & key_offset_mask);
    return minimizer_info(kmer_bits_at(kmer, pos, P.m), pos, pos);
}

template <typename KmerInt>
minimizer_info compute_minimizer_oc_mod(KmerInt kmer, parameters const& P,  //
                                        hasher64 const& Hs, hasher64 const& Ht) {
    assert(2 * P.k <= 8 * sizeof(KmerInt));
    assert(P.k <= 63);

    const uint64_t nS = P.k - P.s + 1;   // number of smers
    const uint64_t nT = P.k - P.t + 1;   // number of tmers
    const uint64_t W_in = P.t - P.s + 1; // smers per tmer
    const uint64_t offset = (P.t - P.s) / 2;

    /* 1. keys of all smers, with the position packed in the low bits */
    uint64_t skeys[64];
    {
        const uint64_t mask = mask2(P.s);
        KmerInt x = kmer;
        for (uint64_t u = 0; u != nS; ++u) {
            skeys[u] = make_key(Hs.hash(static_cast<uint64_t>(x) & mask)) | u;
            x >>= 2;
        }
    }

    /* 2. window minimum over all the W_in-long windows of smer keys with
          the two-pass block trick (blocks of W_in; window = suffix of one
          block + prefix of the next), entirely branchless */
    uint64_t suf[64];
    {
        uint64_t acc = key_invalid;
        uint64_t cnt = (nS - 1) % W_in + 1;  // length of the last (partial) block
        for (uint64_t i = nS; i-- > 0;) {
            if (cnt == 0) {  // i is the last position of a block
                acc = key_invalid;
                cnt = W_in;
            }
            acc = std::min(skeys[i], acc);
            suf[i] = acc;
            cnt -= 1;
        }
    }

    /* priority as a function of the position of the minimum smer */
    uint8_t prio_table[64];
    for (uint64_t rel = 0; rel != W_in; ++rel) {
        prio_table[rel] = rel == offset ? 0 : (rel == 0 or rel == W_in - 1) ? 1 : 2;
    }

    /* 3. combine each tmer's priority with its hash; keep the best key */
    const uint64_t tmask = mask2(P.t);
    uint64_t best = key_invalid;
    uint64_t pre = key_invalid;
    uint64_t cnt = W_in - 1;  // positions until the end of the current block of `pre`
    KmerInt x = kmer;
    for (uint64_t q = 0; q != nT; ++q) {
        const uint64_t e = q + W_in - 1;  // last smer of the tmer at q
        pre = std::min(pre, skeys[e]);
        /* select on hash bits only, preferring the earlier block (leftmost);
           data-dependent and unpredictable: select with masks, no branch */
        const uint64_t sel = -uint64_t((suf[q] | key_offset_mask) <= (pre | key_offset_mask));
        const uint64_t in_pos = ((suf[q] & sel) | (pre & ~sel)) & key_offset_mask;
        const uint64_t prio = prio_table[in_pos - q];
        best = std::min(best, make_key_oc(Ht.hash(static_cast<uint64_t>(x) & tmask), prio) | q);
        x >>= 2;
        if (cnt == 0) {  // e is the last position of a block: reset the prefix
            pre = key_invalid;
            cnt = W_in;
        }
        cnt -= 1;
    }

    const uint64_t pos = P.mod_w(best & key_offset_mask);
    return minimizer_info(kmer_bits_at(kmer, pos, P.m), pos, pos);
}

/* Extract the 2-bit packed kmer at base position pos from the stream. */
template <typename KmerInt>
KmerInt extract_kmer(bits::bit_vector const& bv, uint64_t pos, uint64_t k) {
    if constexpr (sizeof(KmerInt) > 8) {
        if (2 * k > 64) {
            KmerInt lo = KmerInt(bv.get_bits(2 * pos, 64));
            KmerInt hi = KmerInt(bv.get_bits(2 * pos + 64, 2 * k - 64));
            return lo | (hi << 64);
        }
    }
    assert(2 * k <= 64);
    return KmerInt(bv.get_bits(2 * pos, 2 * k));
}

}  // namespace smm
