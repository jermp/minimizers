#include <iostream>
#include <iomanip>
#include <chrono>
#include <vector>
#include <cstring>

#include "include/minimizer.hpp"

using namespace smm;
typedef std::chrono::steady_clock clock_type;

template <typename T>
static inline void do_not_optimize_away(T&& v) {
    asm volatile("" : "+r"(v));
}

struct stream_result {
    double ns_per_kmer;
    double density;
    double avg_superkmer_len;
    bool forward;
    uint64_t checksum;
};

template <typename Iterator>
stream_result bench_stream(bits::bit_vector const& bv, uint64_t n, parameters const& P,
                           uint64_t num_runs) {
    const uint64_t num_kmers = n - P.k + 1;
    stream_result res;
    res.ns_per_kmer = 1e30;
    for (uint64_t run = 0; run != num_runs; ++run) {
        uint64_t acc = 0, changes = 0, prev = uint64_t(-1);
        bool forward = true;
        auto start = clock_type::now();
        Iterator it(bv, n, P);
        for (uint64_t j = 0; j != num_kmers; ++j) {
            minimizer_info info = it.next();
            acc ^= info.position + info.value;
            changes += info.position != prev;
            forward &= !(info.position + 1 < prev + 1);  // position >= prev (prev = -1 at start)
            prev = info.position;
        }
        auto stop = clock_type::now();
        double elapsed_ns =
            std::chrono::duration_cast<std::chrono::nanoseconds>(stop - start).count();
        do_not_optimize_away(acc);
        if (elapsed_ns / num_kmers < res.ns_per_kmer) res.ns_per_kmer = elapsed_ns / num_kmers;
        res.density = static_cast<double>(changes) / num_kmers;
        res.avg_superkmer_len = static_cast<double>(num_kmers) / changes;
        res.forward = forward;
        res.checksum = acc;
    }
    return res;
}

static void print_stream_row(std::string const& name, parameters const& P,
                             stream_result const& r) {
    std::cout << "  " << std::left << std::setw(14) << name  //
              << " t=" << std::setw(3) << P.t                //
              << std::right << std::fixed << std::setprecision(2) << std::setw(8)
              << r.ns_per_kmer << " ns/kmer" << std::setw(9) << 1000.0 / r.ns_per_kmer
              << " M/s   density=" << std::setprecision(5) << r.density
              << "  (1/w=" << std::setprecision(5) << 1.0 / P.w << ")"
              << "  avg-spkm-len=" << std::setprecision(2) << r.avg_superkmer_len
              << (r.forward ? "" : "  [NOT FORWARD]") << std::endl;
}

template <typename KmerInt>
void bench_single(bits::bit_vector const& bv, uint64_t n, parameters const& P,
                  uint64_t num_queries, uint64_t num_runs) {
    /* extract kmers from pseudo-random positions */
    std::vector<KmerInt> kmers;
    kmers.reserve(num_queries);
    std::mt19937_64 rng(11);
    for (uint64_t i = 0; i != num_queries; ++i) {
        kmers.push_back(extract_kmer<KmerInt>(bv, rng() % (n - P.k + 1), P.k));
    }
    hasher64 H(P.seed), Hs(P.seed), Ht(P.seed + 1);

    auto timeit = [&](auto&& f) {
        double best = 1e30;
        for (uint64_t run = 0; run != num_runs; ++run) {
            uint64_t acc = 0;
            auto start = clock_type::now();
            for (auto const& kmer : kmers) acc ^= f(kmer);
            auto stop = clock_type::now();
            double ns = std::chrono::duration_cast<std::chrono::nanoseconds>(stop - start).count();
            do_not_optimize_away(acc);
            best = std::min(best, ns / num_queries);
        }
        return best;
    };

    double t_random = timeit([&](KmerInt kmer) {
        auto info = compute_minimizer_random(kmer, P, H);
        return info.value + info.pos_in_kmer;
    });
    double t_mod = timeit([&](KmerInt kmer) {
        auto info = compute_minimizer_mod(kmer, P, H);
        return info.value + info.pos_in_kmer;
    });
    double t_oc = timeit([&](KmerInt kmer) {
        auto info = compute_minimizer_oc_mod(kmer, P, Hs, Ht);
        return info.value + info.pos_in_kmer;
    });

    std::cout << "  single kmer (" << (sizeof(KmerInt) == 8 ? "uint64" : "uint128")
              << "): " << std::fixed << std::setprecision(2)       //
              << "random " << t_random << " ns/kmer,  "            //
              << "mod " << t_mod << " ns/kmer,  "                  //
              << "open-closed mod " << t_oc << " ns/kmer" << std::endl;
}

void run_config(bits::bit_vector const& bv, uint64_t n, uint64_t k, uint64_t m,
                uint64_t num_queries, uint64_t num_runs) {
    parameters P(k, m);
    std::cout << "k=" << k << " m=" << m << " (w=" << P.w << ", t=" << P.t << ", s=" << P.s
              << ", mod " << (P.t != P.m ? "ACTIVE" : "inactive (t=m)") << ")" << std::endl;

    std::cout << " streaming (batched engine):" << std::endl;
    print_stream_row("random", P, bench_stream<random_minimizer_iterator<true>>(bv, n, P, num_runs));
    print_stream_row("mod", P, bench_stream<mod_minimizer_iterator<true>>(bv, n, P, num_runs));
    print_stream_row("oc-mod", P, bench_stream<oc_mod_minimizer_iterator<true>>(bv, n, P, num_runs));

    std::cout << " streaming (re-scan engine):" << std::endl;
    print_stream_row("random", P,
                     bench_stream<random_minimizer_iterator<false>>(bv, n, P, num_runs));
    print_stream_row("mod", P, bench_stream<mod_minimizer_iterator<false>>(bv, n, P, num_runs));
    print_stream_row("oc-mod", P,
                     bench_stream<oc_mod_minimizer_iterator<false>>(bv, n, P, num_runs));

    if (k <= 32) {
        bench_single<uint64_t>(bv, n, P, num_queries, num_runs);
    } else if (k <= 63) {
        bench_single<__uint128_t>(bv, n, P, num_queries, num_runs);
    }
    std::cout << std::endl;
}

int main(int argc, char** argv) {
    uint64_t n = 50'000'000;
    uint64_t num_queries = 2'000'000;
    uint64_t num_runs = 3;
    uint64_t k = 0, m = 0;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "-n") and i + 1 < argc) n = std::stoull(argv[++i]);
        else if (!strcmp(argv[i], "-k") and i + 1 < argc) k = std::stoull(argv[++i]);
        else if (!strcmp(argv[i], "-m") and i + 1 < argc) m = std::stoull(argv[++i]);
        else if (!strcmp(argv[i], "-q") and i + 1 < argc) num_queries = std::stoull(argv[++i]);
        else if (!strcmp(argv[i], "-r") and i + 1 < argc) num_runs = std::stoull(argv[++i]);
        else {
            std::cerr << "usage: " << argv[0] << " [-n num_bases] [-k k -m m] [-q num_queries]"
                      << " [-r num_runs]" << std::endl;
            return 1;
        }
    }

    std::cout << "generating " << n << " random bases..." << std::endl;
    std::string seq = random_dna(n);
    bits::bit_vector bv;
    pack_sequence(seq, bv);
    { std::string().swap(seq); }
    std::cout << "2-bit packed stream: " << bv.num_bits() / 8 / 1000000.0 << " MB" << std::endl
              << std::endl;

    if (k != 0) {
        run_config(bv, n, k, m, num_queries, num_runs);
        return 0;
    }

    /* default grid: typical SSHash configurations; mod is active when
       2m >= k + r + 1 */
    /* m must fit in 64 bits (m <= 32), hence mod is active only when
       2m >= k + r + 1, i.e., k <= 59 */
    for (auto [kk, mm] : {std::pair<uint64_t, uint64_t>{31, 15},
                          {31, 19}, {31, 21}, {47, 26}, {55, 30}, {63, 31}}) {
        run_config(bv, n, kk, mm, num_queries, num_runs);
    }
    return 0;
}
