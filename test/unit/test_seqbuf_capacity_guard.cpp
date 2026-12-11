// test/unit/test_seqbuf_capacity_guard.cpp
//
// Regression test for silent int32 truncation of seqBuf* offsets.
//
// The extension buffers (seqBufLeftRef/Qer, seqBufRightRef/Qer) grow by
// doubling as a read block accumulates per-seed spans. The offsets into those
// buffers are handed to the SW kernels through SeqPair.idr/.idq, which are
// int32_t (src/bandedSWA.h). The accumulators feeding them
// (leftRefOffset/leftQerOffset, bwamem.cpp) are int64_t.
//
// Once a buffer doubles past INT32_MAX the narrowing assignment silently
// produces a negative index, and `seqBufLeftRef + sp.idr` then reads and
// writes outside the allocation. Long reads reach this: the ref buffer starts
// at BATCH_SIZE * SEEDS_PER_READ * MAX_SEQ_LEN_REF and a HiFi/ONT block needs
// far more span per seed than the 256-byte-per-seed model assumes.
//
// seqbuf_grow_capacity() (extension) and seqbuf_grow_capacity_to() (mate
// rescue staging) are the choke points: neither reports a capacity that cannot
// be addressed by an int32 offset.

#include "doctest/doctest.h"
#include "../../src/bwamem.h"
#include "../../src/bandedSWA.h"
#include "../../src/kswv.h"
#include "../../src/macro.h"

#include <cstdint>

TEST_SUITE("unit/seqbuf_capacity_guard") {

TEST_CASE("seqbuf_grow_capacity: ordinary growth doubles") {
    CHECK(seqbuf_grow_capacity(1024) == 2048);
    CHECK(seqbuf_grow_capacity(131072000LL) == 262144000LL);  // initial ref buf
}

TEST_CASE("seqbuf_grow_capacity: refuses growth past the int32 offset range") {
    // Largest capacity that still leaves every in-range offset representable.
    const int64_t kMax = (int64_t)INT32_MAX;

    // Doubling from just under half the range is still fine.
    CHECK(seqbuf_grow_capacity(kMax / 4) == kMax / 4 * 2);

    // Doubling past INT32_MAX must be refused, not silently returned.
    CHECK(seqbuf_grow_capacity((int64_t)1 << 30) == SEQBUF_CAPACITY_OVERFLOW);
    CHECK(seqbuf_grow_capacity(kMax) == SEQBUF_CAPACITY_OVERFLOW);
}

TEST_CASE("seqbuf_grow_capacity: SeqPair offset fields are the constraint") {
    // The guard exists because these fields are 32-bit. If they are ever
    // widened, the guard threshold must be revisited (and this test updated)
    // rather than left silently over-restrictive.
    SeqPair sp;
    CHECK(sizeof(sp.idr) == 4);
    CHECK(sizeof(sp.idq) == 4);
}

TEST_CASE("seqbuf_grow_capacity: the overflow is reachable from real sizes") {
    // Documents reachability rather than asserting a policy: starting from the
    // shipped initial ref-buffer size, count doublings until the guard trips.
    // This is what a long-read block actually walks through.
    int64_t cap = (int64_t)BATCH_SIZE * SEEDS_PER_READ * MAX_SEQ_LEN_REF;
    int doublings = 0;
    while (cap != SEQBUF_CAPACITY_OVERFLOW) {
        cap = seqbuf_grow_capacity(cap);
        ++doublings;
        REQUIRE(doublings < 64);  // must terminate
    }
    // Reached in a handful of doublings -- not a theoretical concern.
    CHECK(doublings <= 6);
}

TEST_CASE("seqbuf_grow_capacity_to: grows to the need, stopping at INT32_MAX") {
    const int64_t kMax = (int64_t)INT32_MAX;
    CHECK(seqbuf_grow_capacity_to(1024, 1025) == 2048);
    CHECK(seqbuf_grow_capacity_to(1024, 5000) == 8192);       // several doublings in one call
    CHECK(seqbuf_grow_capacity_to(1024, 1024) == 1024);       // already enough
    // The step seqbuf_grow_capacity refuses (from 2^30) stops at INT32_MAX instead.
    CHECK(seqbuf_grow_capacity((int64_t)1 << 30) == SEQBUF_CAPACITY_OVERFLOW);
    CHECK(seqbuf_grow_capacity_to((int64_t)1 << 30, ((int64_t)1 << 30) + 1) == kMax);
    CHECK(seqbuf_grow_capacity_to(kMax / 2 + 1, kMax) == kMax);
    CHECK(seqbuf_grow_capacity_to(kMax, kMax) == kMax);
    // Only a need no int32 offset can address is refused.
    CHECK(seqbuf_grow_capacity_to(kMax, kMax + 1) == SEQBUF_CAPACITY_OVERFLOW);
    CHECK(seqbuf_grow_capacity_to((int64_t)1 << 24, (int64_t)1 << 40) == SEQBUF_CAPACITY_OVERFLOW);
}

TEST_CASE("seqbuf_grow_capacity_to: a non-positive capacity doubles from 1") {
    // 0 * 2 is 0, so without the floor the doubling loop never reaches `need`.
    CHECK(seqbuf_grow_capacity_to(0, 100) == 128);
    CHECK(seqbuf_grow_capacity_to(-5, 3) == 4);
    CHECK(seqbuf_grow_capacity_to(0, 1) == 1);
}

TEST_CASE("seqbuf_grow_capacity_to: a rescue round at the largest long-window budget fits") {
    // Replays mem_matesw_batch_pre's staging of one rescue round without allocating: windows of
    // KSWV_MAX_LEN1 rows are admitted while the staged bytes, counting the window, stay within the
    // largest BWA3_RESCUE_LONG_STAGE_MB; the round's other windows then stage another 1 GiB, all
    // the rescue windows of a round could use before long windows were batched. Each window grows
    // the buffer the way the call site does. With growth that stops at 2^30 (seqbuf_grow_capacity)
    // the short windows hit SEQBUF_CAPACITY_OVERFLOW, the fatal abort, about 1 MiB in.
    const int64_t budget = (int64_t)RESCUE_LONG_STAGE_MB_MAX << 20;
    const int64_t long_len = KSWV_MAX_LEN1, short_len = 1000;
    int64_t cap = (int64_t)BATCH_SIZE * AVG_SEEDS_PER_READ * MAX_SEQ_LEN_REF;  // fastmap.cpp's start
    int64_t staged = 0, n_long = 0, overflows = 0;
    auto stage = [&](int64_t len) {
        if (staged + len >= cap) {
            const int64_t grown = seqbuf_grow_capacity_to(cap, staged + len + 1);
            if (grown == SEQBUF_CAPACITY_OVERFLOW) { ++overflows; return false; }
            cap = grown;
        }
        staged += len;
        return true;
    };
    while (staged + long_len <= budget && stage(long_len)) ++n_long;
    CHECK(n_long == budget / long_len);
    const int64_t long_end = staged;
    while (staged - long_end < ((int64_t)1 << 30) && stage(short_len)) {}
    CHECK(overflows == 0);
    CHECK(staged - long_end >= ((int64_t)1 << 30));
    CHECK(staged < cap);                    // every window ends inside the buffer...
    CHECK(cap <= (int64_t)INT32_MAX);       // ...so every offset fits SeqPair's int32 idr
    CHECK(cap > ((int64_t)1 << 30));
}

TEST_CASE("seqbuf_grow_capacity_to: an out-of-line call takes every branch") {
    // The cases above pass constants, which an optimizing build may fold at compile time. Calling
    // through a volatile function pointer keeps each call, and each of its branches, at run time.
    int64_t (*volatile grow_to)(int64_t, int64_t) = seqbuf_grow_capacity_to;
    const int64_t kMax = (int64_t)INT32_MAX;
    CHECK(grow_to(kMax, kMax + 1) == SEQBUF_CAPACITY_OVERFLOW);   // need past INT32_MAX
    CHECK(grow_to(0, 3) == 4);                                     // floor at 1, then doubling
    CHECK(grow_to(64, 64) == 64);                                  // already enough
    CHECK(grow_to((int64_t)1 << 30, kMax) == kMax);                // last step stops at INT32_MAX
}

}  // TEST_SUITE
