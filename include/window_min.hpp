#pragma once

#include <vector>
#include <algorithm>

#include "common.hpp"

namespace smm {

/*
    Sliding-window minimum engines over a stream of 64-bit keys, one key
    per position, positions consecutive from 0. After the push for
    position p >= W - 1, the engine exposes the minimum key over the
    window [p - W + 1, p] and its (leftmost) position.

    Two engines:

    - window_min_batched: two-pass block ("Gil-Werman") algorithm. Keys
      are buffered in blocks of W; each output is min(suffix-min of the
      previous block, running prefix-min of the current block). Worst-case
      O(1) per key -- one store, one prefix min, one select -- plus a
      suffix-min pass amortized over the block; no data-dependent
      branches, hence no mispredictions, whatever the input.

    - window_min_rescan: the "re-scan" method used by SSHash: keep the
      current minimum; when it falls out of the window, re-scan the whole
      window, recomputing keys from the underlying 2-bit stream through
      the KeyAt functor. Amortized O(1) per key with tiny state, but with
      data-dependent branches.

    Both use the same truncated-key comparison (see common.hpp), so they
    produce identical outputs.
*/

struct window_min_batched {
    static constexpr uint64_t offset_mask = (uint64_t(1) << key_offset_bits) - 1;

    window_min_batched() {}

    window_min_batched(const uint64_t W)
        : m_W(W)
        , m_j(0)
        , m_block_base(0)
        , m_P(key_invalid)
        , m_min_key(key_invalid)
        , m_min_pos(0)
        , m_cur(W)
        , m_suf(W + 1, key_invalid)  //
    {
        assert(W >= 1 and W < offset_mask);
    }

    /* Key must have its low 16 bits zero (make_key / make_key_oc). */
    inline void push(uint64_t key) {
        key |= m_j;
        m_cur[m_j] = key;
        if (key < m_P) m_P = key; /* strictly-less is enough: keys differ in the offset bits */
        const uint64_t a = m_suf[m_j + 1];
        /* Select on the hash bits only (offsets of the two blocks are not
           comparable), preferring the earlier block on ties: leftmost.
           Ties are common when qmers are short (e.g. only 256 distinct
           4mers), so this matters. The outcome is data-dependent and
           unpredictable, so select with masks, never with a branch. */
        const uint64_t sel = -uint64_t((a | offset_mask) <= (m_P | offset_mask));
        m_min_key = (a & sel) | (m_P & ~sel);
        const uint64_t pos_prev = (m_block_base - m_W) + (a & offset_mask);
        const uint64_t pos_cur = m_block_base + (m_P & offset_mask);
        m_min_pos = (pos_prev & sel) | (pos_cur & ~sel);
        m_j += 1;
        if (m_j == m_W) { /* block complete: suffix-min pass */
            uint64_t acc = key_invalid;
            for (uint64_t i = m_W; i-- > 0;) {
                /* std::min returns the first argument on ties: leftmost */
                acc = std::min(m_cur[i], acc);
                m_suf[i] = acc;
            }
            m_block_base += m_W;
            m_j = 0;
            m_P = key_invalid;
        }
    }

    inline void push(uint64_t key, uint64_t /* pos */) { push(key); }

    inline uint64_t min_key() const { return m_min_key; }
    inline uint64_t min_pos() const { return m_min_pos; }

private:
    uint64_t m_W;
    uint64_t m_j;          // index in the current block
    uint64_t m_block_base; // absolute position of the start of the current block
    uint64_t m_P;          // running prefix-min of the current block (offset-packed)
    uint64_t m_min_key;
    uint64_t m_min_pos;
    std::vector<uint64_t> m_cur; // keys of the current block
    std::vector<uint64_t> m_suf; // suffix-mins of the previous block; m_suf[W] = sentinel
};

template <typename KeyAt>
struct window_min_rescan {
    window_min_rescan() {}

    window_min_rescan(const uint64_t W, KeyAt key_at)
        : m_W(W), m_min_key(key_invalid), m_min_pos(0), m_key_at(key_at)  //
    {
        assert(W >= 1);
        m_min_pos = uint64_t(-1);  // force a re-scan on the first push
    }

    inline void push(const uint64_t key, const uint64_t pos) {
        const uint64_t start = pos >= m_W - 1 ? pos - m_W + 1 : 0;
        if (m_min_pos + 1 < start + 1) {  // min left the window (m_min_pos == -1 at start)
            /* re-scan left to right with strict '<', so the leftmost min wins */
            m_min_key = key_invalid;
            m_min_pos = pos;
            for (uint64_t i = start; i != pos; ++i) {
                const uint64_t k = m_key_at(i);
                if (k < m_min_key) {
                    m_min_key = k;
                    m_min_pos = i;
                }
            }
            if (key < m_min_key) {
                m_min_key = key;
                m_min_pos = pos;
            }
        } else if (key < m_min_key) {
            m_min_key = key;
            m_min_pos = pos;
        }
    }

    inline uint64_t min_key() const { return m_min_key; }
    inline uint64_t min_pos() const { return m_min_pos; }

private:
    uint64_t m_W;
    uint64_t m_min_key;
    uint64_t m_min_pos;
    KeyAt m_key_at;
};

}  // namespace smm
