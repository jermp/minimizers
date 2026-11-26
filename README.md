# Streaming mod-minimizers over 2-bit packed streams

Efficient, streaming computation of **mod-minimizers** and **open-closed
mod-minimizers** directly over 2-bit packed DNA streams (a
[`bits::bit_vector`](https://github.com/jermp/bits) holding the packed
bases), in the (k, m) notation of [SSHash](https://github.com/jermp/sshash):
a kmer of length k has one minimizer, an mmer, among its w = k - m + 1
mmers. The schemes are those of
[jermp/minimizers](https://github.com/jermp/minimizers) (there written in
(w, k) notation), restated here in (k, m):

- **random** (`M`): the mmer of minimum hash (the classic random
  minimizer; the baseline).
- **mod** (`mod-M`): let t = r + ((m - r) mod w), with r = 4. Let p be
  the position of the minimum-hash **tmer** of the kmer (p in
  [0, k - t + 1)). The minimizer is the mmer at position **p mod w**.
- **open-closed mod** (`mod-OC`): same t, but tmers are compared by the
  pair (priority, hash), where the priority is 0 if the tmer is an open
  syncmer (its minimum smer, s = 4, is at the middle position
  (t - s) / 2), 1 if it is a closed syncmer (minimum smer at either end),
  and 2 otherwise.

When t = m — which happens whenever m - r < w, in particular for typical
"small m" configurations like (k, m) = (31, 15) — mod reduces exactly to
the random minimizer and mod-OC to the open-closed minimizer, so the same
code covers all regimes. The mod schemes lower the density (fraction of
sampled positions) whenever 2m >= k + r + 1; the open-closed priority
lowers it in every regime. Lower density = longer super-kmers = smaller
minimizer-based indexes.

All schemes are **forward** (sampled positions never move backwards) and
are computed here on the forward strand, like the reference
implementation; densities match the reference within statistical noise
(see below).

## What is here

```
include/common.hpp      parameters (k, m -> w, t, s), 2-bit packing, hashing, key packing
include/window_min.hpp  two sliding-window-minimum engines (batched, re-scan)
include/minimizer.hpp   streaming iterators + single-kmer computation
test/                   exhaustive comparison against brute-force definitions
bench/                  throughput / latency / density benchmark
```

### Streaming iterators

```c++
#include "include/minimizer.hpp"

bits::bit_vector seq;             // 2-bit packed bases (smm::pack_sequence)
smm::parameters params(k, m);     // w, t, s derived
smm::mod_minimizer_iterator<true> it(seq, num_bases, params);
for (uint64_t j = 0; j != num_bases - k + 1; ++j) {
    smm::minimizer_info info = it.next();   // minimizer of the j-th kmer:
    // info.value, info.position (absolute), info.pos_in_kmer
}
```

`random_minimizer_iterator`, `mod_minimizer_iterator` and
`oc_mod_minimizer_iterator` share the same interface. Each `next()`
consumes exactly one base from the packed stream (the constructor consumes
the first k - 1), reading one 64-bit word per 32 bases, so a whole
sequence is processed in a single left-to-right pass with O(w) working
memory and O(1) amortized time per kmer, whatever the scheme.

The `bool` template parameter selects the window-minimum engine:

- **batched** (`<true>`): a two-pass block algorithm (compute suffix-mins
  of the previous block of w keys and a running prefix-min of the current
  one; a window minimum is one select between the two). The position is
  packed into the low 16 bits of each 64-bit key, so a single `min` both
  compares hashes and breaks ties leftmost, and the per-key work is a few
  ALU ops with **no data-dependent branches** — mispredictions do not
  exist, whatever the input. This is the fastest engine.
- **re-scan** (`<false>`): the method used by SSHash's
  `minimizer_iterator`: keep the current minimum and re-scan the window
  (re-extracting tmers from the packed stream) only when it expires.
  Small state, but data-dependent branches.

Both engines produce identical results (same truncated-key comparison,
same leftmost tie-breaking), as the tests verify.

The open-closed iterator runs **two** engines in lockstep over the same
base feed: an inner one (window t - s + 1) that locates the minimum smer
of each tmer — hence its syncmer priority, via a lookup table — and an
outer one (window k - t + 1) over keys
`priority (2 bits) | tmer hash (46 bits) | position (16 bits)`.

### Single-kmer computation

For isolated lookups (SSHash's non-streaming query path):

```c++
auto info = smm::compute_minimizer_random(kmer, params, H);     // kmer: uint64_t (k <= 32)
auto info = smm::compute_minimizer_mod(kmer, params, H);        //       __uint128_t (k <= 63)
auto info = smm::compute_minimizer_oc_mod(kmer, params, Hs, Ht);
```

These are branchless as well: positions ride in the low bits of the keys,
so the scan is a chain of `min`s, and the open-closed inner minima are
computed with the same two-pass block trick on a stack array.

## Correctness

`test_correctness` checks every iterator (both engines) and every
single-kmer function against brute-force implementations of the
definitions, over random sequences and 18 (k, m) configurations covering:
t = m and t < m, the degenerate m <= r, m = k (w = 1), m = 32 (register
boundary), k > 63 (streaming only), and t = r. About 1M checks.

Densities also reproduce the reference implementation
([jermp/minimizers](https://github.com/jermp/minimizers), murmurhash2 on
plain characters — so only distributions, not individual choices, can
match) on 10M random bases, e.g.:

| scheme | (w, k) ref = (k, m) here | reference | this project |
|:--|:--|--:|--:|
| M      | (11, 21) = (31, 21) | 0.16661 | 0.16610 |
| mod-M  | (11, 21) = (31, 21) | 0.13048 | 0.12991 |
| mod-OC | (11, 21) = (31, 21) | 0.12274 | 0.12289 |
| mod-M  | (13, 19) = (31, 19) | 0.11099 | 0.11117 |
| mod-OC | (13, 19) = (31, 19) | 0.10878 | 0.10899 |
| OC     | (17, 15) = (31, 15) | 0.09066 | 0.09073 |

## Performance

`./bench` on 50M random bases (one core, `-march=native`; full output in
`results/`). ns per kmer, streaming:

| (k, m) | t | random (batched) | mod (batched) | oc-mod (batched) | random (re-scan) | mod (re-scan) | oc-mod (re-scan) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| (31, 15) | 15 | 6.6 | 7.1 | 13.2 | 8.0 | 9.0 | 15.9 |
| (31, 19) | 6  | 6.4 | 7.0 | 11.8 | 9.3 | 7.9 | 19.7 |
| (31, 21) | 10 | 6.8 | 6.8 | 12.7 | 8.5 | 7.9 | 17.1 |
| (47, 26) | 4  | 5.6 | 6.3 | 7.1 | 7.3 | 6.9 | 8.7 |
| (55, 30) | 4  | 5.4 | 6.1 | 6.7 | 7.3 | 6.6 | 8.2 |
| (63, 31) | 31 | 5.2 | 6.7 | 11.4 | 6.5 | 8.3 | 14.2 |

Highlights:

- **The mod-minimizer streams at the same speed as the classic random
  minimizer** (~6-7 ns/kmer, 140-190M kmers/s) — it is the same engine
  over tmers plus one `fastmod` per kmer — while lowering density by
  20-25% when active (e.g. 0.0660 vs 0.0862 at (47, 26): average
  super-kmer length 15.2 vs 11.6).
- The open-closed mod-minimizer costs ~1.8-2x the random minimizer
  (two engines, two hashes per base) when s < t, and the same as mod
  when t = s (every tmer is then an open syncmer and the inner engine is
  skipped). It gives the lowest density of all in most configurations,
  including where mod is inactive (0.0464 vs 0.0588 at (63, 31)).
- **Which engine wins is platform-dependent.** On this x86 machine the
  batched engine is 15-35% faster for the single-level schemes and up to
  ~45% faster for open-closed. On an Apple M4 (`results/
  bench_random50M_M4.txt`) the ranking flips for random/mod: the re-scan
  engine reaches 2.8-3.4 ns/kmer (up to ~350M kmers/s) vs 3.9-5.4 for
  batched, because the M4's very wide core and branch predictor absorb
  the re-scan's data-dependent branches, which then does the least
  average work (one hash + one compare per base); for open-closed with
  s < t the batched engine still wins there (~8.0 vs 8.4-10.1 ns).
  Benchmark on the target machine and pick the engine via the template
  parameter; the two are interchangeable and produce identical output.
- On the M4, streaming mod is even slightly *faster* than random (e.g.
  2.98 vs 3.23 ns/kmer at (31, 19)): its lower density means the sampled
  position changes less often, so the minimizer value is re-extracted
  more rarely.
- For reference, the implementation in jermp/minimizers (byte strings,
  stateful streaming) computes the same schemes at ~47 ns/window on this
  machine: ~4-7x slower than these iterators, which also read the
  packed representation SSHash already stores.

Single kmer, ns per kmer (branchless loops):

| (k, m) | random | mod | oc-mod |
|:--|--:|--:|--:|
| (31, 19), uint64  | 13.8 | 27.4 | 109.6 |
| (31, 21), uint64  | 9.5  | 20.2 | 84.7 |
| (47, 26), uint128 | 24.6 | 52.8 | 168.5 |
| (63, 31), uint128 | 35.8 | 35.8 | 191.1 |

(mod hashes k - t + 1 >= w tmers, hence the gap vs random when t is
small; oc-mod additionally hashes all k - s + 1 smers.)

## Building

```
git clone --recursive <this project>   # external/bits is a git clone
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j
./test_correctness
./bench                 # defaults: 50M bases, the grid above
./bench -k 31 -m 21 -n 100000000
```

(If `external/bits` is missing:
`git clone --recursive https://github.com/jermp/bits.git external/bits`.)

## Notes for SSHash integration

- `minimizer_info` mirrors SSHash's (value, position, pos_in_kmer); the
  iterators consume the same 2-bit packed representation as
  `sshash::bit_vector` strings, so a `minimizer_iterator`-style adapter
  only needs to feed bases in order.
- m <= 32 keeps minimizer values in 64 bits (as in SSHash). With that
  constraint, mod is *active* (t < m) only when k <= 2m - r - 1 (e.g.
  k = 31 with m >= 18, k = 47 with m >= 26, up to k = 59 with m = 32);
  otherwise it falls back to the random minimizer, and mod-OC to the
  open-closed minimizer, which still improves density.
- These schemes are defined on the forward strand, like the reference
  implementation. SSHash's canonical (mirror-equivariant) minimizers need
  a symmetric treatment of the two strands; extending mod/open-closed
  sampling to that setting is a separate (research) question and is out
  of scope here.
- The sampled position changes only at super-kmer boundaries, so
  construction/streaming queries can detect super-kmer breaks exactly as
  they do today (compare `info.position`).
