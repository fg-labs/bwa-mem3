/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
   LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
   OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
   WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
*************************************************************************************/

#include "fm_index_writer.h"
#include "FMI_search.h"   // CP_OCC, CP_BLOCK_SIZE, CP_SHIFT, CP_MASK, DUMMY_CHAR
#include "blockbwt.h"
#include "io_utils.h"     // pwrite_all, pwrite_all_status
#include "utils.h"        // err_fatal

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <string>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

// Streaming writes can terminate through err_fatal, so scoped cleanup alone
// cannot reclaim the unique output temporary. Builds are serial per process.
static std::string streaming_temp_path;
static void cleanup_streaming_temp()
{
    if (!streaming_temp_path.empty()) unlink(streaming_temp_path.c_str());
    streaming_temp_path.clear();
}

// A small ring buffer that accumulates writes to one output region. When
// `fill` reaches `cap`, the whole ring is pwritten at `cursor` and `cursor`
// advances. This amortises the syscall cost across many small appends.
// Rings run inside an OpenMP region, where err_fatal must not be called: the
// first failure of any ring goes to the shared `status` (pwrite_all_status's
// return), later writes are skipped, and the caller reports it after the region.
struct Ring {
    int      fd;
    uint8_t* buf;
    size_t   cap;      // bytes
    size_t   fill;     // bytes used
    off_t    cursor;   // next file offset to write
    std::atomic<int>* status;
};

static inline void ring_write(Ring& r, const void* src, size_t n) {
    if (r.status->load(std::memory_order_relaxed) == 0) {
        int none = 0;
        const int rc = pwrite_all_status(r.fd, src, n, r.cursor);
        if (rc != 0) r.status->compare_exchange_strong(none, rc);
    }
    r.cursor += (off_t)n;
}

static inline void ring_flush(Ring& r) {
    if (r.fill == 0) return;
    ring_write(r, r.buf, r.fill);
    r.fill = 0;
}

static inline void ring_append(Ring& r, const void* src, size_t n) {
    if (r.fill + n <= r.cap) {
        memcpy(r.buf + r.fill, src, n);
        r.fill += n;
        return;
    }
    ring_flush(r);
    if (n >= r.cap) {
        ring_write(r, src, n);
        return;
    }
    memcpy(r.buf + r.fill, src, n);
    r.fill += n;
}

// Build a CP_OCC entry from a 64-byte BWT window (may be padded with
// DUMMY_CHAR for a partial final block) and a snapshot of cumulative counts
// taken at the start of the block. Bit 63-j of one_hot_bwt_str[c] is 1 iff
// bwt_block[j] == c. Equivalent to the older "<<= 1; += 1" formulation but
// without the 256-cycle serial shift chain.
static inline CP_OCC make_cp_occ(const uint8_t bwt_block[CP_BLOCK_SIZE],
                                 const int64_t cp_count_snap[4]) {
    CP_OCC cpo;
    cpo.cp_count[0]        = cp_count_snap[0];
    cpo.cp_count[1]        = cp_count_snap[1];
    cpo.cp_count[2]        = cp_count_snap[2];
    cpo.cp_count[3]        = cp_count_snap[3];
    cpo.one_hot_bwt_str[0] = 0;
    cpo.one_hot_bwt_str[1] = 0;
    cpo.one_hot_bwt_str[2] = 0;
    cpo.one_hot_bwt_str[3] = 0;
    for (int j = 0; j < CP_BLOCK_SIZE; ++j) {
        uint8_t c = bwt_block[j];
        if (c < 4) cpo.one_hot_bwt_str[c] |= (uint64_t)1 << (63 - j);
    }
    return cpo;
}

// Fetch BWT byte for SA row i in bwa's alphabet (A=0..T=3, sentinel=4),
// given SA[i] = pos and the libsais-alphabet input buffer (0=$, 1..4=ACGT).
// pos == 0 means the full-text suffix; its predecessor is the GSA
// terminator at buf[N] (value 0, which maps to bwa's sentinel).
static inline uint8_t bwt_byte(int64_t pos, int64_t N, const uint8_t* buf) {
    int64_t src = (pos == 0) ? N : pos - 1;
    uint8_t c   = buf[src];
    return (c == 0) ? 4 : (uint8_t)(c - 1);
}

// Where the writer reads a BWT row: a libsais suffix array over its text, a
// finished blockbwt, or a BWT in another layout. base() is the row's BWT base
// (A=0..T=3, sentinel=4); sa() is its suffix, asked for sampled rows only.
// planes() gives the one_hot_bwt_str of the block of 64 rows at `row` at once,
// or returns false.
template <typename SaIdx>
struct SaRows {
    const uint8_t* buf;
    const SaIdx*   suf;
    int64_t        N;
    uint8_t base(int64_t row) const { return bwt_byte((int64_t)suf[row], N, buf); }
    int64_t sa(int64_t row) const   { return (int64_t)suf[row]; }
    bool planes(int64_t, uint64_t*) const { return false; }
};

// The even bits of x, packed into its low half.
static inline uint64_t even_bits(uint64_t x) {
    x &= 0x5555555555555555ULL;
    x = (x | x >> 1) & 0x3333333333333333ULL;
    x = (x | x >> 2) & 0x0F0F0F0F0F0F0F0FULL;
    x = (x | x >> 4) & 0x00FF00FF00FF00FFULL;
    x = (x | x >> 8) & 0x0000FFFF0000FFFFULL;
    return (x | x >> 16) & 0xFFFFFFFFULL;
}

struct BlockRows {
    const blockbwt_t* b;
    uint8_t base(int64_t row) const {
        if ((uint64_t)row == b->primary) return 4;
        return (uint8_t)(b->bwt[row >> 5] >> ((row & 31) << 1) & 3);
    }
    int64_t sa(int64_t row) const   { return (int64_t)b->ssa[row >> b->sa_bit]; }
    bool planes(int64_t row, uint64_t hot[4]) const {
        const uint64_t r = (uint64_t)row;
        if (r + 64 > b->len || b->primary / 64 == r / 64) return false;
        uint64_t lo = 0, hi = 0;
        for (uint64_t i = r >> 5; i < (r >> 5) + 2; ++i) {
            uint64_t x = __builtin_bswap64(b->bwt[i]);  // the first base goes to the top
            x = (x >> 4 & 0x0F0F0F0F0F0F0F0FULL) | (x & 0x0F0F0F0F0F0F0F0FULL) << 4;
            x = (x >> 2 & 0x3333333333333333ULL) | (x & 0x3333333333333333ULL) << 2;
            lo = lo << 32 | even_bits(x);
            hi = hi << 32 | even_bits(x >> 1);
        }
        hot[0] = ~lo & ~hi, hot[1] = lo & ~hi, hot[2] = ~lo & hi, hot[3] = lo & hi;
        return true;
    }
};

// A BWT in another layout, read through its owner, with finished samples.
struct SampledRows {
    const BwtRows&  bwt;
    const uint8_t*  hi;
    const uint32_t* lo;
    int             sa_compx;
    uint8_t base(int64_t row) const { return bwt.base(row); }
    int64_t sa(int64_t row) const   { return fmi_join_sa(hi[row >> sa_compx], lo[row >> sa_compx]); }
    bool planes(int64_t row, uint64_t hot[4]) const {
        uint64_t w[2];
        if (!bwt.bases64(row, w)) return false;
        const uint64_t l = even_bits(w[0]) << 32 | even_bits(w[1]);
        const uint64_t h = even_bits(w[0] >> 1) << 32 | even_bits(w[1] >> 1);
        hot[0] = ~l & ~h, hot[1] = l & ~h, hot[2] = ~l & h, hot[3] = l & h;
        return true;
    }
};

// Pass 1: count BWT bytes in stripe [s, e) and locate the sentinel row.
template <typename Rows>
static void count_stripe(int64_t s, int64_t e,
                         const Rows& rows,
                         int64_t out_count[5],
                         int64_t& out_local_sentinel)
{
    int64_t cnt[5] = {0, 0, 0, 0, 0};
    int64_t local_sentinel = -1;
    for (int64_t i = s; i < e; ++i) {
        uint64_t hot[4];
        if (i % CP_BLOCK_SIZE == 0 && i + CP_BLOCK_SIZE <= e && rows.planes(i, hot)) {
            for (int k = 0; k < 4; ++k) cnt[k] += __builtin_popcountll(hot[k]);
            i += CP_BLOCK_SIZE - 1;
            continue;
        }
        uint8_t b = rows.base(i);
        ++cnt[b];
        if (b == 4) local_sentinel = i;
    }
    for (int k = 0; k < 5; ++k) out_count[k] = cnt[k];
    out_local_sentinel = local_sentinel;
}

// Pass 2: emit cp_occ blocks and SA samples for stripe [s, e). `s` is
// always CP_BLOCK_SIZE-aligned (by stripe_start construction); `e` equals
// ref_seq_len only in the last stripe and may leave a partial block.
// `running_init` is the cumulative base count at row s from pass 1's
// prefix sum. Ring buffers pwrite into disjoint file ranges.
//
// Structure: outer loop over full 64-row blocks, inner branchless 64-row
// inner loop + a single cp_occ emit per block. The per-block snap of
// running counts + per-8-row sample emit are hoisted out of the inner
// loop so it has no per-row branches. Partial final block handled after.
template <typename Rows>
static void emit_stripe(int64_t s, int64_t e,
                        const Rows& rows,
                        int fd,
                        off_t off_cp, off_t off_msb, off_t off_lsw,
                        const int64_t running_init[4],
                        int64_t sa_mask,
                        std::atomic<int>& write_status)
{
    constexpr size_t kSampleRingSamples = 1 << 17;  // each flush is one pwrite
    constexpr size_t kCpOccRingEntries  = 1 << 14;
    std::vector<uint8_t> cp_occ_buf(kCpOccRingEntries * sizeof(CP_OCC));
    std::vector<uint8_t> sa_ms_buf(kSampleRingSamples * sizeof(int8_t));
    std::vector<uint8_t> sa_ls_buf(kSampleRingSamples * sizeof(uint32_t));
    Ring cp_occ_ring = { fd, cp_occ_buf.data(), cp_occ_buf.size(), 0, off_cp,  &write_status };
    Ring sa_ms_ring  = { fd, sa_ms_buf.data(),  sa_ms_buf.size(),  0, off_msb, &write_status };
    Ring sa_ls_ring  = { fd, sa_ls_buf.data(),  sa_ls_buf.size(),  0, off_lsw, &write_status };

    // running[5]: bases A/C/G/T occurrence-count accumulators ([0..3]) plus
    // a trailing sentinel-bucket ([4]) that absorbs the b==4 increment from
    // the inner loop's `running[b]++`. The sentinel slot is never read --
    // cp_count_snap only copies [0..3] -- but keeping it lets the hot inner
    // loop stay branchless (no `if (b < 4)` guard before the increment).
    int64_t running[5] = { running_init[0], running_init[1],
                           running_init[2], running_init[3], 0 };

    // One SA sample, split into its two on-disk fields. Forced inline: clang
    // otherwise calls it out of line from the per-row loops below.
    auto emit_sample = [&](int64_t pos) __attribute__((always_inline)) {
        int8_t   ms = (int8_t)(((uint64_t)pos >> 32) & 0xFF);
        uint32_t ls = (uint32_t)(pos & 0xFFFFFFFFULL);
        ring_append(sa_ms_ring, &ms, sizeof(ms));
        ring_append(sa_ls_ring, &ls, sizeof(ls));
    };

    // Full blocks: s is CP_BLOCK_SIZE-aligned, so blk_start is too, and
    // since CP_BLOCK_SIZE (64) is a multiple of every supported SA sample
    // period (1<<sa_compx) the global (i & sa_mask) check reduces to a
    // block-local (j & ...) check.
    int64_t full_end = s + ((e - s) / CP_BLOCK_SIZE) * CP_BLOCK_SIZE;
    uint8_t bwt_block[CP_BLOCK_SIZE];

    for (int64_t blk_start = s; blk_start < full_end; blk_start += CP_BLOCK_SIZE) {
        int64_t cp_count_snap[4] = { running[0], running[1], running[2], running[3] };
        CP_OCC fast;
        if (rows.planes(blk_start, fast.one_hot_bwt_str)) {
            for (int k = 0; k < 4; ++k) {
                fast.cp_count[k] = running[k];
                running[k] += __builtin_popcountll(fast.one_hot_bwt_str[k]);
            }
            for (int64_t j = 0; j < CP_BLOCK_SIZE; j += sa_mask + 1)
                emit_sample(rows.sa(blk_start + j));
            ring_append(cp_occ_ring, &fast, sizeof(CP_OCC));
            continue;
        }
        for (int j = 0; j < CP_BLOCK_SIZE; ++j) {
            uint8_t b = rows.base(blk_start + j);
            bwt_block[j] = b;
            running[b]++;
            if ((j & sa_mask) == 0) emit_sample(rows.sa(blk_start + j));
        }
        CP_OCC cpo = make_cp_occ(bwt_block, cp_count_snap);
        ring_append(cp_occ_ring, &cpo, sizeof(CP_OCC));
    }

    // Partial final block (last stripe only, when ref_seq_len isn't a
    // multiple of CP_BLOCK_SIZE).
    if (full_end < e) {
        int64_t cp_count_snap[4] = { running[0], running[1], running[2], running[3] };
        int remaining = (int)(e - full_end);
        for (int j = 0; j < remaining; ++j) {
            uint8_t b = rows.base(full_end + j);
            bwt_block[j] = b;
            running[b]++;
            if ((j & sa_mask) == 0) emit_sample(rows.sa(full_end + j));
        }
        for (int k = remaining; k < CP_BLOCK_SIZE; ++k)
            bwt_block[k] = DUMMY_CHAR;
        CP_OCC cpo = make_cp_occ(bwt_block, cp_count_snap);
        ring_append(cp_occ_ring, &cpo, sizeof(CP_OCC));
    }

    ring_flush(cp_occ_ring);
    ring_flush(sa_ms_ring);
    ring_flush(sa_ls_ring);
}

// Type-specialised driver: pass 1 counting + pass 2 emit over the supplied
// SA element type. The public entry point erases the type via sa_is_64bit.
// Returns nothing: every failure path inside calls err_fatal and terminates
// the process, so a recoverable-error int rc would be a misleading contract.
template <typename Rows>
static void write_fm_index_streaming_typed(int fd,
                                           const Rows& rows,
                                           int64_t ref_seq_len,
                                           off_t off_cp_occ,
                                           off_t off_ms_byte,
                                           off_t off_ls_word,
                                           off_t off_sent,
                                           const int64_t count[5],
                                           int64_t* out_sentinel_index,
                                           int sa_compx,
                                           int T)
{
    const int64_t sa_mask = (1LL << sa_compx) - 1;

    std::vector<int64_t> stripe_start(T + 1, 0);
    for (int t = 0; t <= T; ++t) {
        int64_t pos = (ref_seq_len * (int64_t)t) / T;
        pos -= pos % CP_BLOCK_SIZE;
        stripe_start[t] = pos;
    }
    stripe_start[T] = ref_seq_len;

    // count_stripe / emit_stripe rely on stripe_start being monotonically
    // non-decreasing so adjacent stripes index disjoint half-open ranges.
    // The integer-arithmetic + CP_BLOCK_SIZE-rounding step above preserves
    // monotonicity, but stripe_start[T] is overwritten with the unrounded
    // ref_seq_len; assert the invariant rather than letting a future
    // regression silently produce a corrupt FM index.
    for (int t = 0; t < T; ++t) {
        if (stripe_start[t] > stripe_start[t + 1])
            err_fatal("write_fm_index_streaming",
                      "stripe_start non-monotonic: stripe_start[%d]=%lld > stripe_start[%d]=%lld "
                      "(ref_seq_len=%lld, CP_BLOCK_SIZE=%lld, T=%d)",
                      t, (long long)stripe_start[t],
                      t + 1, (long long)stripe_start[t + 1],
                      (long long)ref_seq_len, (long long)CP_BLOCK_SIZE, T);
    }

    // Pass 1: per-stripe BWT-base histograms + local sentinel.
    std::vector<std::array<int64_t, 5>> stripe_counts(T);
    std::vector<int64_t> stripe_sentinel(T, -1);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(T) schedule(static)
#endif
    for (int t = 0; t < T; ++t) {
        int64_t local_sentinel = -1;
        count_stripe(stripe_start[t], stripe_start[t + 1],
                            rows,
                            stripe_counts[t].data(), local_sentinel);
        stripe_sentinel[t] = local_sentinel;
    }

    // Reduce sentinel + prefix-sum running counts at stripe starts.
    int64_t sentinel_index = -1;
    for (int t = 0; t < T; ++t) {
        if (stripe_sentinel[t] < 0) continue;
        if (sentinel_index >= 0)
            err_fatal("write_fm_index_streaming",
                      "multiple sentinels in BWT (at %lld and %lld)",
                      (long long)sentinel_index, (long long)stripe_sentinel[t]);
        sentinel_index = stripe_sentinel[t];
    }
    if (sentinel_index < 0)
        err_fatal("write_fm_index_streaming", "BWT has no sentinel");

    // Belt-and-braces: count_stripe records only the last sentinel per
    // stripe, so two sentinels within the same stripe would be silently
    // collapsed. The cross-stripe reduce above only catches duplicates
    // that fall in different stripes. Sum the per-stripe sentinel
    // histograms to enforce the global "exactly one sentinel" invariant.
    int64_t total_sentinels = 0;
    for (int t = 0; t < T; ++t) total_sentinels += stripe_counts[t][4];
    if (total_sentinels != 1)
        err_fatal("write_fm_index_streaming",
                  "BWT has %lld sentinels, expected 1",
                  (long long)total_sentinels);

    std::vector<std::array<int64_t, 4>> stripe_running_start(T);
    {
        int64_t acc[4] = {0, 0, 0, 0};
        for (int t = 0; t < T; ++t) {
            for (int k = 0; k < 4; ++k) stripe_running_start[t][k] = acc[k];
            for (int k = 0; k < 4; ++k) acc[k] += stripe_counts[t][k];
        }
    }

    // Pass 2: per-stripe emit to disjoint file ranges.
    std::atomic<int> write_status{0};
#ifdef _OPENMP
    #pragma omp parallel for num_threads(T) schedule(static)
#endif
    for (int t = 0; t < T; ++t) {
        int64_t s = stripe_start[t];
        int64_t e = stripe_start[t + 1];
        if (s >= e) continue;

        int64_t first_block_idx  = s >> CP_SHIFT;
        int64_t first_sample_idx = s >> sa_compx;
        off_t off_cp  = off_cp_occ  + (off_t)first_block_idx  * (off_t)sizeof(CP_OCC);
        off_t off_msb = off_ms_byte + (off_t)first_sample_idx * (off_t)sizeof(int8_t);
        off_t off_lsw = off_ls_word + (off_t)first_sample_idx * (off_t)sizeof(uint32_t);

        emit_stripe(s, e, rows,
                           fd, off_cp, off_msb, off_lsw,
                           stripe_running_start[t].data(), sa_mask, write_status);
    }
    if (const int rc = write_status)
        err_fatal("write_fm_index", "writing '%s' failed: %s", streaming_temp_path.c_str(),
                  rc > 0 ? strerror(rc) : "no bytes written");

    pwrite_all(fd, &ref_seq_len,     sizeof(int64_t),     0,               "ref_seq_len");
    pwrite_all(fd, count,            5 * sizeof(int64_t), sizeof(int64_t), "count[5]");
    pwrite_all(fd, &sentinel_index,  sizeof(int64_t),     off_sent,        "sentinel_index");

    // Trailing field, appended after sentinel_index rather than folded into
    // the fixed header, so every offset above (cp_occ/SA-sample/sentinel)
    // stays unchanged whether or not a reader looks at the tail. Absent on
    // indexes built before this field existed; the loader treats a missing
    // tail as the legacy default (SA_COMPX == 3).
    int64_t sa_compx_i64 = sa_compx;
    pwrite_all(fd, &sa_compx_i64,    sizeof(int64_t),
               off_sent + (off_t)sizeof(int64_t), "sa_compx");

    *out_sentinel_index = sentinel_index;
}

Bwt2bitLayout fmi_bwt2bit_layout(int64_t ref_seq_len, int sa_compx)
{
    Bwt2bitLayout L;
    L.cp_occ_count     = (ref_seq_len >> CP_SHIFT) + 1;
    L.sa_sample_count  = (ref_seq_len >> sa_compx) + 1;
    L.off_cp_occ       = FMI_BWT2BIT_HDR_BYTES;
    L.off_ms_byte      = L.off_cp_occ   + L.cp_occ_count    * (int64_t)sizeof(CP_OCC);
    L.off_ls_word      = L.off_ms_byte  + L.sa_sample_count * (int64_t)sizeof(int8_t);
    L.off_sentinel     = L.off_ls_word  + L.sa_sample_count * (int64_t)sizeof(uint32_t);
    L.off_sa_compx_tag = L.off_sentinel + (int64_t)sizeof(int64_t);
    L.total_bytes      = L.off_sa_compx_tag + (int64_t)sizeof(int64_t);
    return L;
}

template <typename Rows>
static void write_fm_index_rows(const char* out_path,
                              const Rows& rows,
                              int64_t pac_len,
                              const int64_t count[5],
                              int64_t* out_sentinel_index,
                              int sa_compx,
                              int num_threads,
                              int publish_mode = -1)   // -1: 0644 less the umask
{
    const int64_t ref_seq_len = pac_len + 1;
    // sa_ms_byte is stored as int8_t (top byte of a 40-bit SA value), so
    // SA values >= 2^39 would silently sign-extend on load and corrupt the
    // index. Reject up front rather than producing a broken .bwt.2bit.64.
    if (ref_seq_len > ((int64_t)1 << 39))
        err_fatal(__func__,
                  "ref_seq_len=%lld exceeds on-disk SA-sample range (~5.5e11)",
                  (long long)ref_seq_len);

    // emit_stripe's per-block sample check reduces a global (i & sa_mask)
    // test to a block-local (j & sa_mask) test, which is only valid when
    // every CP_BLOCK_SIZE-aligned block start also lands on a sample-period
    // boundary -- i.e. when the sample period (1<<sa_compx) divides
    // CP_BLOCK_SIZE (64). Reject anything outside that range rather than
    // silently emitting samples at the wrong global rows.
    if (sa_compx < 0 || sa_compx > CP_SHIFT)
        err_fatal(__func__,
                  "sa_compx=%d out of supported range [0, %d]",
                  sa_compx, CP_SHIFT);

    // Single source of truth for the on-disk section offsets (see
    // fmi_bwt2bit_layout / Bwt2bitLayout in fm_index_writer.h).
    const Bwt2bitLayout L = fmi_bwt2bit_layout(ref_seq_len, sa_compx);
    const off_t off_cp_occ  = (off_t)L.off_cp_occ;
    const off_t off_ms_byte = (off_t)L.off_ms_byte;
    const off_t off_ls_word = (off_t)L.off_ls_word;
    const off_t off_sent    = (off_t)L.off_sentinel;
    const off_t total_bytes = (off_t)L.total_bytes;

    // Never open predictable temporary names: even a single writer must not
    // truncate an unrelated file or follow an attacker-controlled symlink.
    std::string pattern = std::string(out_path) + ".XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end());
    name.push_back('\0');
    int fd = mkstemp(name.data());
    if (fd < 0) err_fatal(__func__, "mkstemp('%s'): %s", pattern.c_str(), strerror(errno));
    const std::string tmp_path(name.data());
    streaming_temp_path = tmp_path;
    static bool registered = false;
    if (!registered) { std::atexit(cleanup_streaming_temp); registered = true; }
    // Unless the caller gives a mode, that of a plain create(0644), umask included.
    mode_t mask = umask(0);
    umask(mask);
    if (fchmod(fd, publish_mode >= 0 ? (mode_t)publish_mode : (mode_t)(0644 & ~mask)) != 0)
        err_fatal(__func__, "fchmod('%s'): %s", tmp_path.c_str(), strerror(errno));
    if (ftruncate(fd, total_bytes) != 0)
        err_fatal(__func__, "ftruncate('%s', %lld): %s",
                  tmp_path.c_str(), (long long)total_bytes, strerror(errno));

    // For tiny references (full_blocks < 2 * T), per-stripe ring buffers
    // and OMP pool spin-up don't amortise, so we silently scale T down,
    // collapsing to 1 when full_blocks < 2. Callers asking for many
    // threads on a sub-CP_BLOCK_SIZE input may therefore see only one
    // stripe in the streaming writer's logs — that is intentional.
    int T = num_threads > 0 ? num_threads : 1;
    if (T > 1) {
        int64_t full_blocks = ref_seq_len / CP_BLOCK_SIZE;
        if (full_blocks < T * 2) T = (int)std::max<int64_t>(1, full_blocks / 2);
    }

    write_fm_index_streaming_typed(
        fd, rows, ref_seq_len, off_cp_occ, off_ms_byte, off_ls_word, off_sent,
        count, out_sentinel_index, sa_compx, T);

    if (close(fd) != 0)
        err_fatal(__func__, "close('%s'): %s", tmp_path.c_str(), strerror(errno));
    // Atomic publish: rename(2) is atomic on the same filesystem, so a
    // concurrent reader sees either the previous good index or the new
    // one, never a partial.
    if (rename(tmp_path.c_str(), out_path) != 0)
        err_fatal(__func__, "rename('%s' -> '%s'): %s",
                  tmp_path.c_str(), out_path, strerror(errno));
    streaming_temp_path.clear();
}

void write_fm_index_streaming(const char* out_path,
                              const uint8_t* buf,
                              const void* sa,
                              bool sa_is_64bit,
                              int64_t pac_len,
                              const int64_t count[5],
                              int64_t* out_sentinel_index,
                              int sa_compx,
                              int num_threads)
{
    if (sa_is_64bit)
        write_fm_index_rows(out_path, SaRows<int64_t>{buf, (const int64_t*)sa, pac_len},
                            pac_len, count, out_sentinel_index, sa_compx, num_threads);
    else
        write_fm_index_rows(out_path, SaRows<int32_t>{buf, (const int32_t*)sa, pac_len},
                            pac_len, count, out_sentinel_index, sa_compx, num_threads);
}

void write_fm_index_blockbwt(const char* out_path, const blockbwt_t* b,
                             int64_t* out_sentinel_index, int num_threads)
{
    write_fm_index_rows(out_path, BlockRows{b}, (int64_t)b->len,
                        b->acc, out_sentinel_index, b->sa_bit, num_threads);
}

void write_fm_index_sampled(const char* out_path, const BwtRows& bwt, int64_t pac_len,
                            const int64_t count[5], const uint8_t* sa_hi, const uint32_t* sa_lo,
                            int sa_compx, int num_threads, int publish_mode)
{
    int64_t sentinel_index;
    write_fm_index_rows(out_path, SampledRows{bwt, sa_hi, sa_lo, sa_compx}, pac_len,
                        count, &sentinel_index, sa_compx, num_threads, publish_mode);
}

void rewrite_fm_index_resampled_sa(const char* out_path,
                                   int64_t ref_seq_len,
                                   const int64_t count[5],
                                   const CP_OCC* cp_occ,
                                   int64_t cp_occ_size,
                                   const int8_t* sa_ms_byte,
                                   const uint32_t* sa_ls_word,
                                   int64_t sa_sample_cnt,
                                   int64_t sentinel_index,
                                   int sa_compx)
{
    // Same [0, CP_SHIFT] range write_fm_index_streaming enforces: the loader's
    // per-block sample check is only valid when 1<<sa_compx divides
    // CP_BLOCK_SIZE (64).
    if (sa_compx < 0 || sa_compx > CP_SHIFT)
        err_fatal(__func__, "sa_compx=%d out of supported range [0, %d]",
                  sa_compx, CP_SHIFT);

    // Byte layout is identical to write_fm_index_streaming; only the SA-sample
    // section size (and therefore the sentinel/tag offsets) changes with
    // sa_compx. cp_occ is copied through verbatim -- it does not depend on the
    // SA sample rate. Offsets come from the shared layout helper so the writer,
    // resampler, and reader can never disagree on the format.
    const Bwt2bitLayout L = fmi_bwt2bit_layout(ref_seq_len, sa_compx);
    const off_t off_cp_occ  = (off_t)L.off_cp_occ;
    const off_t off_ms_byte = (off_t)L.off_ms_byte;
    const off_t off_ls_word = (off_t)L.off_ls_word;
    const off_t off_sent    = (off_t)L.off_sentinel;
    const off_t total_bytes = (off_t)L.total_bytes;

    // Write to a UNIQUE same-directory temp and rename on success: a mid-write
    // failure never leaves a partial index at the canonical path, and readers see
    // an atomic old-or-new switch. Unlike a fixed "<out>.tmp", a unique mkstemp
    // name means two concurrent re-sa runs on the same index cannot share a temp
    // inode (one renaming it out from under the other's open fd would publish
    // mixed section data).
    std::string tmp_path = std::string(out_path) + ".XXXXXX";
    std::vector<char> tmpl(tmp_path.c_str(), tmp_path.c_str() + tmp_path.size() + 1);
    int fd = mkstemp(tmpl.data());
    if (fd < 0)
        err_fatal(__func__, "mkstemp('%s'): %s", tmpl.data(), strerror(errno));
    tmp_path = tmpl.data();
    // mkstemp creates the file 0600. re-sa rewrites an EXISTING index in place,
    // so preserve the destination's current permission bits rather than forcing
    // 0644 -- otherwise resampling a deliberately private index would silently
    // widen it to world-readable after the rename (CWE-732). Fall back to a
    // freshly-built index's 0644 only if the destination cannot be stat'd.
    mode_t publish_mode = 0644;
    struct stat dst_st;
    if (stat(out_path, &dst_st) == 0)
        publish_mode = dst_st.st_mode & 07777;
    if (fchmod(fd, publish_mode) != 0) {
        unlink(tmp_path.c_str());
        err_fatal(__func__, "fchmod('%s'): %s", tmp_path.c_str(), strerror(errno));
    }
    if (ftruncate(fd, total_bytes) != 0) {
        unlink(tmp_path.c_str());
        err_fatal(__func__, "ftruncate('%s', %lld): %s",
                  tmp_path.c_str(), (long long)total_bytes, strerror(errno));
    }

    // The fatal pwrite_all() would err_fatal() on the first failed section write,
    // leaving the unique mkstemp temp behind. Route
    // every write through pwrite_all_status() and a single cleanup path that
    // unlinks the temp before reporting, so a reachable failure (e.g. ENOSPC)
    // does not orphan a partial temp next to the index. (unlink-then-err_fatal
    // mirrors the ftruncate/fchmod cleanup above; err_fatal exits, so the fd is
    // reclaimed by the OS without an explicit close.)
    auto write_section = [&](const void* src, size_t len, off_t off, const char* what) {
        int rc = pwrite_all_status(fd, src, len, off);
        if (rc == 0) return;
        unlink(tmp_path.c_str());
        if (rc < 0) err_fatal(__func__, "pwrite(%s) returned 0", what);
        err_fatal(__func__, "pwrite(%s) failed: %s", what, strerror(rc));
    };
    write_section(&ref_seq_len, sizeof(int64_t), 0, "ref_seq_len");
    write_section(count, 5 * sizeof(int64_t), sizeof(int64_t), "count[5]");
    write_section(cp_occ, (size_t)cp_occ_size * sizeof(CP_OCC), off_cp_occ, "cp_occ");
    write_section(sa_ms_byte, (size_t)sa_sample_cnt * sizeof(int8_t),  off_ms_byte, "sa_ms_byte");
    write_section(sa_ls_word, (size_t)sa_sample_cnt * sizeof(uint32_t), off_ls_word, "sa_ls_word");
    write_section(&sentinel_index, sizeof(int64_t), off_sent, "sentinel_index");
    int64_t sa_compx_i64 = sa_compx;
    write_section(&sa_compx_i64, sizeof(int64_t),
                  off_sent + (off_t)sizeof(int64_t), "sa_compx");

    if (close(fd) != 0) {
        unlink(tmp_path.c_str());
        err_fatal(__func__, "close('%s'): %s", tmp_path.c_str(), strerror(errno));
    }
    if (rename(tmp_path.c_str(), out_path) != 0) {
        unlink(tmp_path.c_str());
        err_fatal(__func__, "rename('%s' -> '%s'): %s",
                  tmp_path.c_str(), out_path, strerror(errno));
    }
}
