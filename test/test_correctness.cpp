#include <iostream>
#include <vector>

#include "include/minimizer.hpp"

using namespace smm;

/* ---- brute-force references, straight from the definitions ---- */

minimizer_info brute_random(bits::bit_vector const& bv, uint64_t j, parameters const& P,
                            hasher64 const& H) {
    uint64_t min_key = key_invalid, min_pos = 0;
    for (uint64_t i = 0; i != P.w; ++i) {
        const uint64_t key = make_key(H.hash(extract(bv, j + i, P.m)));
        if (key < min_key) {
            min_key = key;
            min_pos = i;
        }
    }
    return minimizer_info(extract(bv, j + min_pos, P.m), j + min_pos, min_pos);
}

minimizer_info brute_mod(bits::bit_vector const& bv, uint64_t j, parameters const& P,
                         hasher64 const& H) {
    uint64_t min_key = key_invalid, min_pos = 0;
    for (uint64_t i = 0; i != P.k - P.t + 1; ++i) {
        const uint64_t key = make_key(H.hash(extract(bv, j + i, P.t)));
        if (key < min_key) {
            min_key = key;
            min_pos = i;
        }
    }
    const uint64_t p = min_pos % P.w;
    return minimizer_info(extract(bv, j + p, P.m), j + p, p);
}

minimizer_info brute_oc_mod(bits::bit_vector const& bv, uint64_t j, parameters const& P,
                            hasher64 const& Hs, hasher64 const& Ht) {
    const uint64_t W_in = P.t - P.s + 1;
    const uint64_t offset = (P.t - P.s) / 2;
    uint64_t best_key = key_invalid, best_pos = 0;
    for (uint64_t i = 0; i != P.k - P.t + 1; ++i) {
        /* position of the min smer inside the tmer at j + i */
        uint64_t in_key = key_invalid, rel = 0;
        for (uint64_t u = 0; u != W_in; ++u) {
            const uint64_t key = make_key(Hs.hash(extract(bv, j + i + u, P.s)));
            if (key < in_key) {
                in_key = key;
                rel = u;
            }
        }
        uint64_t prio = 2;
        if (rel == offset) prio = 0;
        if ((rel == 0 or rel == W_in - 1) and prio == 2) prio = 1;
        const uint64_t key = make_key_oc(Ht.hash(extract(bv, j + i, P.t)), prio);
        if (key < best_key) {
            best_key = key;
            best_pos = i;
        }
    }
    const uint64_t p = best_pos % P.w;
    return minimizer_info(extract(bv, j + p, P.m), j + p, p);
}

static uint64_t num_checks = 0;

template <typename Iterator, typename Brute>
void check_iterator(char const* name, bits::bit_vector const& bv, uint64_t n,
                    parameters const& P, Brute brute) {
    Iterator it(bv, n, P);
    for (uint64_t j = 0; j != n - P.k + 1; ++j) {
        minimizer_info got = it.next();
        minimizer_info exp = brute(j);
        if (!(got == exp)) {
            std::cerr << "FAIL [" << name << "] k=" << P.k << " m=" << P.m << " t=" << P.t
                      << " kmer=" << j << ": got (v=" << got.value << ",p=" << got.position
                      << ",pk=" << got.pos_in_kmer << ") expected (v=" << exp.value
                      << ",p=" << exp.position << ",pk=" << exp.pos_in_kmer << ")" << std::endl;
            std::exit(1);
        }
        num_checks += 1;
    }
}

template <typename KmerInt>
void check_single(bits::bit_vector const& bv, uint64_t n, parameters const& P) {
    hasher64 H(P.seed), Hs(P.seed), Ht(P.seed + 1);
    for (uint64_t j = 0; j != n - P.k + 1; ++j) {
        KmerInt kmer = extract_kmer<KmerInt>(bv, j, P.k);
        {
            minimizer_info got = compute_minimizer_random(kmer, P, H);
            minimizer_info exp = brute_random(bv, j, P, H);
            if (got.value != exp.value or got.pos_in_kmer != exp.pos_in_kmer) {
                std::cerr << "FAIL [single-random] k=" << P.k << " m=" << P.m << " kmer=" << j
                          << std::endl;
                std::exit(1);
            }
        }
        {
            minimizer_info got = compute_minimizer_mod(kmer, P, H);
            minimizer_info exp = brute_mod(bv, j, P, H);
            if (got.value != exp.value or got.pos_in_kmer != exp.pos_in_kmer) {
                std::cerr << "FAIL [single-mod] k=" << P.k << " m=" << P.m << " kmer=" << j
                          << std::endl;
                std::exit(1);
            }
        }
        {
            minimizer_info got = compute_minimizer_oc_mod(kmer, P, Hs, Ht);
            minimizer_info exp = brute_oc_mod(bv, j, P, Hs, Ht);
            if (got.value != exp.value or got.pos_in_kmer != exp.pos_in_kmer) {
                std::cerr << "FAIL [single-oc] k=" << P.k << " m=" << P.m << " t=" << P.t
                          << " s=" << P.s << " kmer=" << j << std::endl;
                std::exit(1);
            }
        }
        num_checks += 3;
    }
}

void run(uint64_t k, uint64_t m, uint64_t n, uint64_t seq_seed) {
    parameters P(k, m);
    std::string seq = random_dna(n, seq_seed);
    bits::bit_vector bv;
    pack_sequence(seq, bv);
    hasher64 H(P.seed), Hs(P.seed), Ht(P.seed + 1);

    auto br = [&](uint64_t j) { return brute_random(bv, j, P, H); };
    auto bm = [&](uint64_t j) { return brute_mod(bv, j, P, H); };
    auto bo = [&](uint64_t j) { return brute_oc_mod(bv, j, P, Hs, Ht); };

    check_iterator<random_minimizer_iterator<true>>("random/batched", bv, n, P, br);
    check_iterator<random_minimizer_iterator<false>>("random/rescan", bv, n, P, br);
    check_iterator<mod_minimizer_iterator<true>>("mod/batched", bv, n, P, bm);
    check_iterator<mod_minimizer_iterator<false>>("mod/rescan", bv, n, P, bm);
    check_iterator<oc_mod_minimizer_iterator<true>>("oc/batched", bv, n, P, bo);
    check_iterator<oc_mod_minimizer_iterator<false>>("oc/rescan", bv, n, P, bo);

    if (k <= 32) check_single<uint64_t>(bv, n, P);
    if (k <= 63) check_single<__uint128_t>(bv, n, P);

    std::cout << "ok: k=" << k << " m=" << m << " (w=" << P.w << ", t=" << P.t << ", s=" << P.s
              << ", mod " << (P.t != P.m ? "active" : "inactive") << ")" << std::endl;
}

int main() {
    const uint64_t n = 5000;
    uint64_t seq_seed = 42;
    /* (k, m) grid: mod active and inactive, degenerate m <= r, m = k,
       m = 32 (register boundary), k > 63 (streaming only), even/odd t - s */
    run(31, 15, n, seq_seed++);  // t = m: mod == random
    run(31, 19, n, seq_seed++);  // t = 6
    run(31, 20, n, seq_seed++);  // t = 8
    run(31, 21, n, seq_seed++);  // t = 10
    run(31, 27, n, seq_seed++);  // t = 7
    run(31, 31, n, seq_seed++);  // w = 1
    run(31, 4, n, seq_seed++);   // degenerate: r = s = m
    run(31, 5, n, seq_seed++);   // t = m = 5, W_in = 2
    run(31, 6, n, seq_seed++);   // t = m = 6, W_in = 3
    run(63, 31, n, seq_seed++);  // t = m: mod == random
    run(63, 32, n, seq_seed++);  // m at register boundary
    run(55, 30, n, seq_seed++);  // t = 4
    run(47, 26, n, seq_seed++);  // t = 4
    run(21, 11, n, seq_seed++);
    run(13, 7, n, seq_seed++);
    run(101, 21, n, seq_seed++);  // streaming only (k > 63)
    run(59, 32, n, seq_seed++);   // t = r = 4 (extreme mod)
    run(49, 27, n, seq_seed++);   // t = 4

    std::cout << "ALL GOOD (" << num_checks << " checks)" << std::endl;
    return 0;
}
