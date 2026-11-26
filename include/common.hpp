#pragma once

#include <cstdint>
#include <cassert>
#include <string>
#include <random>
#include <stdexcept>

#include "bit_vector.hpp"  // bits::bit_vector
#include "../external/fastmod.h"

namespace smm {

/*
    Notation (as in SSHash): a kmer has length k; its minimizer is an mmer,
    i.e., one of the w = k - m + 1 mmers of the kmer. (The literature on
    sampling schemes writes (w,k) for what is here (w,m).)

    Schemes (translated from github.com/jermp/minimizers, forward strand):

    - random ("M"):  the mmer of minimum hash, leftmost on ties.

    - mod ("mod-M"): let t = r + ((m - r) mod w), r = 4. Let p be the
      position in [0, k - t + 1) of the minimum-hash tmer of the kmer.
      The minimizer is the mmer at position p mod w.

    - open-closed mod ("mod-OC"): same t, but tmers are compared by the
      pair (priority, hash): priority 0 if the tmer is an open syncmer
      (its minimum smer, s = 4, is at position (t - s) / 2), else 1 if it
      is a closed syncmer (minimum smer at position 0 or t - s), else 2.

    When t = m (which happens whenever m - r < w), mod reduces to the
    random minimizer, and mod-OC to the open-closed minimizer: the same
    code covers both regimes.
*/

struct parameters {
    uint64_t k;  // kmer length
    uint64_t m;  // minimizer length
    uint64_t w;  // number of mmers in a kmer = k - m + 1
    uint64_t r;  // lower bound for t (default 4)
    uint64_t s;  // smer length inside tmers, for open-closed (default 4)
    uint64_t t;  // tmer length = r + ((m - r) mod w)
    uint64_t seed;
    uint64_t M_w;  // fastmod magic for mod w

    parameters(uint64_t k_, uint64_t m_, uint64_t seed_ = 1234567890,  //
               uint64_t r_ = 4, uint64_t s_ = 4)                       //
    {
        k = k_;
        m = m_;
        seed = seed_;
        r = r_;
        s = s_;
        if (m == 0 or m > k) throw std::runtime_error("m must be in [1, k]");
        if (m > 32) throw std::runtime_error("m must be <= 32");
        if (k >= (uint64_t(1) << 15)) throw std::runtime_error("k must be < 2^15");
        if (m <= r) r = s = m;  // degenerate: t = m, open-closed over whole mmers
        w = k - m + 1;
        t = r + ((m - r) % w);
        assert(t >= r and t <= m);
        if (s > t) s = t;
        M_w = fastmod::computeM_u32(static_cast<uint32_t>(w));
    }

    inline uint64_t mod_w(uint64_t p) const {
        return fastmod::fastmod_u32(static_cast<uint32_t>(p), M_w, static_cast<uint32_t>(w));
    }
};

struct minimizer_info {
    minimizer_info() : value(-1), position(-1), pos_in_kmer(-1) {}
    minimizer_info(uint64_t value, uint64_t position, uint64_t pos_in_kmer)
        : value(value), position(position), pos_in_kmer(pos_in_kmer) {}
    uint64_t value;        // the 2-bit packed mmer
    uint64_t position;     // absolute position of the mmer in the sequence
    uint64_t pos_in_kmer;  // position - (index of the kmer)
    bool operator==(minimizer_info const& o) const {
        return value == o.value and position == o.position and pos_in_kmer == o.pos_in_kmer;
    }
};

/*
    Multiply-xor mixer, as used by SSHash for mmers: cheap (1 imul + 1 xor)
    and with well-mixed high bits, which are the ones that drive
    comparisons between keys (see key packing below).
*/
struct hasher64 {
    hasher64() : m_magic(0x9e3779b97f4a7c15ULL) {}
    explicit hasher64(uint64_t seed) {
        /* splitmix64 of the seed */
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        m_magic = z ^ (z >> 31);
    }
    inline uint64_t hash(uint64_t x) const { return (x * 0x517cc1b727220a95ULL) ^ m_magic; }

private:
    uint64_t m_magic;
};

/*
    Key packing. All engines compare 64-bit keys:

      [ hash (high 48 bits) | position-in-block (low 16 bits) ]

    and, for the open-closed scheme,

      [ priority (2 bits) | hash (46 bits) | position-in-block (16 bits) ].

    The low 16 bits are owned by the batched engine (they make min() return
    the leftmost position on equal hashes); key makers must leave them zero.
    Comparing truncated hashes changes a selection only when two windowed
    hashes collide on 48 (46) bits, which has no measurable effect on
    density; the rescan engine uses the same truncation so that both
    engines compute identical results.
*/
constexpr uint64_t key_offset_bits = 16;
constexpr uint64_t key_offset_mask = (uint64_t(1) << key_offset_bits) - 1;
constexpr uint64_t key_invalid = uint64_t(-1);

inline uint64_t make_key(uint64_t hash) { return hash & ~((uint64_t(1) << key_offset_bits) - 1); }

inline uint64_t make_key_oc(uint64_t hash, uint64_t priority) {
    assert(priority < 4);
    return (priority << 62) | (((hash >> 18) << key_offset_bits));
}

/* ---------------- 2-bit encoding (same mapping as SSHash default) -------

   A -> 00, C -> 01, T -> 10, G -> 11, i.e., (c >> 1) & 3.
   Base at position i of the sequence occupies bits [2i, 2i + 2) of the
   bit vector; hence the mmer at position i, read with its first base in
   the two least significant bits, is get_bits(2i, 2m).                   */

inline uint64_t char_to_uint(char c) { return (c >> 1) & 3; }

/* Mask selecting the low 2q bits, q in [1, 32]. */
inline uint64_t mask2(uint64_t q) {
    return q == 32 ? uint64_t(-1) : (uint64_t(1) << (2 * q)) - 1;
}
inline char uint_to_char(uint64_t x) { return "ACTG"[x]; }

inline void pack_sequence(char const* chars, uint64_t n, bits::bit_vector& bv) {
    bits::bit_vector::builder builder;
    builder.reserve(2 * n);
    uint64_t word = 0;
    uint64_t len = 0;
    for (uint64_t i = 0; i != n; ++i) {
        word |= char_to_uint(chars[i]) << len;
        len += 2;
        if (len == 64) {
            builder.append_bits(word, 64);
            word = 0;
            len = 0;
        }
    }
    if (len) builder.append_bits(word, len);
    builder.build(bv);
}

inline void pack_sequence(std::string const& seq, bits::bit_vector& bv) {
    pack_sequence(seq.data(), seq.size(), bv);
}

/* Extract the 2-bit packed qmer (q <= 32 bases) at base position pos. */
inline uint64_t extract(bits::bit_vector const& bv, uint64_t pos, uint64_t q) {
    return bv.get_bits(2 * pos, 2 * q);
}

inline std::string random_dna(uint64_t n, uint64_t seed = 17) {
    std::mt19937_64 rng(seed);
    std::string s;
    s.resize(n);
    static const char alphabet[4] = {'A', 'C', 'G', 'T'};
    uint64_t buf = 0;
    uint64_t avail = 0;
    for (uint64_t i = 0; i != n; ++i) {
        if (avail == 0) {
            buf = rng();
            avail = 32;
        }
        s[i] = alphabet[buf & 3];
        buf >>= 2;
        avail -= 1;
    }
    return s;
}

}  // namespace smm
