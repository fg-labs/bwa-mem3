/* Round-trip check: pack the phix index into a self-describing buffer via
 * bwa_shm_pack_from_disk, then verify each section's bytes match what the
 * normal disk loader produces. Run via test/shm_pack_round_trip_test.sh,
 * which builds the phix index first.
 *
 * Calls bwa_shm_destroy before and after the orphan check. That drops every
 * registered staged index this user can unlink, plus /bwactl and /bwactl_lock,
 * on this host (unregistered /bwaidx-* objects are left alone). So the test
 * first reads the registry and fails, dropping nothing, if it lists any index
 * other than the fixture. An index staged concurrently after that check can
 * still be dropped; run it where nothing else stages an index.
 *
 * Usage: shm_pack_round_trip_test <prefix>
 *   <prefix> is the path passed to `bwa-mem3 index`, e.g. test/fixtures/phix.fa
 */

#include "bwa_shm.h"
#include "FMI_search.h"
#include "bntseq.h"
#include "utils.h"
#include "framework/scoped_env.h"
#include "framework/shm_registry_guard.h"
#include "framework/stderr_capture.h"
#include "bwa.h"
#include "framework/temp_dir.h"

#include <cerrno>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <new>
#include <unistd.h>
#include <vector>

#define CHECK(cond) do { \
    if (!(cond)) { \
        std::fprintf(stderr, "CHECK failed at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
        std::fflush(stderr); \
        std::abort(); \
    } \
} while (0)

#define CHECK_EQ(a, b) do { \
    auto _a = (a); auto _b = (b); \
    if (_a != _b) { \
        std::fprintf(stderr, "CHECK_EQ failed at %s:%d: %s (=%lld) != %s (=%lld)\n", \
                     __FILE__, __LINE__, #a, (long long)_a, #b, (long long)_b); \
        std::fflush(stderr); \
        std::abort(); \
    } \
} while (0)

/* Allocation failure on demand (check_densify_oom): while g_new_fail_at > 0,
 * operator new on the thread that set it counts its calls (g_new_count), and
 * the g_new_fail_at-th throws std::bad_alloc (LONG_MAX: only count). Other
 * threads are never failed. */
static thread_local long g_new_fail_at = 0, g_new_count = 0;
void *operator new(std::size_t n) {
    if (g_new_fail_at > 0 && ++g_new_count == g_new_fail_at) throw std::bad_alloc();
    if (void *p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void *operator new[](std::size_t n) { return operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }

/* The .bwt.2bit.64 header before CP_OCC: reference_seq_len + count[5]. */
static const int64_t BWT_2BIT_HEADER_BYTES = (int64_t)sizeof(int64_t) * 6;

/* The raw one-byte-per-sample SA high parts of <prefix>.bwt.2bit.64, which follow
 * the header and CP_OCC. */
static std::vector<uint8_t> read_disk_sa_ms(const char *prefix, int64_t cp_occ_bytes, int64_t n) {
    const std::string path = std::string(prefix) + ".bwt.2bit.64";
    FILE *f = std::fopen(path.c_str(), "rb");
    CHECK(f != NULL);
    CHECK_EQ(fseeko(f, (off_t)(BWT_2BIT_HEADER_BYTES + cp_occ_bytes), SEEK_SET), 0);
    std::vector<uint8_t> v((size_t)n);
    CHECK_EQ(std::fread(v.data(), 1, v.size(), f), v.size());
    std::fclose(f);
    return v;
}

/* Overwrite SA high-part byte i of <prefix>.bwt.2bit.64 in place. */
static void poke_disk_sa_ms(const char *prefix, int64_t cp_occ_bytes, int64_t i, uint8_t b) {
    const std::string path = std::string(prefix) + ".bwt.2bit.64";
    FILE *f = std::fopen(path.c_str(), "r+b");
    CHECK(f != NULL);
    CHECK_EQ(fseeko(f, (off_t)(BWT_2BIT_HEADER_BYTES + cp_occ_bytes + i), SEEK_SET), 0);
    CHECK_EQ(std::fwrite(&b, 1, 1, f), (size_t)1);
    CHECK_EQ(std::fclose(f), 0);
}

/* Sample i of a packed SA_MS array, decoded independently of FMI_search's accessor. */
static int64_t packed_at(const uint8_t *sec, int log2, int64_t i) {
    const int bits = 1 << log2;
    const int64_t per_word = 64 / bits;
    uint64_t w;
    std::memcpy(&w, sec + (size_t)(i / per_word) * sizeof(uint64_t), sizeof(w));
    return (int64_t)((w >> ((i % per_word) * bits)) & ((1ull << bits) - 1));
}

static void copy_file(const std::string &from, const std::string &to) {
    FILE *in = std::fopen(from.c_str(), "rb");
    CHECK(in != NULL);
    FILE *out = std::fopen(to.c_str(), "wb");
    CHECK(out != NULL);
    char b[1 << 16];
    size_t r;
    while ((r = std::fread(b, 1, sizeof(b), in)) > 0) CHECK_EQ(std::fwrite(b, 1, r, out), r);
    std::fclose(in);
    CHECK_EQ(std::fclose(out), 0);
}

/* Registry lookup uses only the basename, so a different directory containing
 * phix.fa is not an independent disk oracle. Give each copy a run-unique name. */
static std::string copy_disk_index(const char *prefix, const bwa_tests::TempDir &dir) {
    const std::string &path = dir.path();
    const std::string copy = dir.file(path.substr(path.rfind('/') + 1) + ".fa");
    for (const char *ext : {".amb", ".ann", ".bwt.2bit.64", ".pac"})
        copy_file(std::string(prefix) + ext, copy + ext);
    const std::string alt = std::string(prefix) + ".alt";
    struct stat st;
    if (stat(alt.c_str(), &st) == 0) copy_file(alt, copy + ".alt");
    else CHECK_EQ(errno, ENOENT);
    return copy;
}

// Generate an ALT-bearing index from the supplied fixture without changing it.
// Copying the oracle must preserve ALT metadata, not just the four core files.
static bool check_alt_oracle(const char *prefix) {
    const bwa_tests::TempDir source_dir("alt_source"), oracle_dir("alt_oracle");
    const std::string source = copy_disk_index(prefix, source_dir);
    bntseq_t *bns = bns_restore(source.c_str());
    CHECK(bns != NULL && bns->n_seqs > 0);
    const std::string name = bns->anns[0].name;
    bns_destroy(bns);
    FILE *alt = std::fopen((source + ".alt").c_str(), "w");
    CHECK(alt != NULL);
    CHECK(std::fprintf(alt, "%s\n", name.c_str()) > 0);
    CHECK_EQ(std::fclose(alt), 0);
    const std::string oracle = copy_disk_index(source.c_str(), oracle_dir);
    CHECK(source.substr(source.rfind('/') + 1) != oracle.substr(oracle.rfind('/') + 1));
    uint8_t *packed = NULL;
    uint64_t len = 0, off = 0, size = 0;
    CHECK_EQ(bwa_shm_pack_from_disk(source.c_str(), &packed, &len), 0);
    CHECK_EQ(bwa_shm_section_find(packed, BWA_SHM_SEC_BNS_ANNS, &off, &size), 0);
    const auto *anns = (const bntann1_t *)(packed + off);
    bns = bns_restore(oracle.c_str());
    CHECK(bns != NULL);
    const bool parity = anns[0].is_alt == 1 && bns->anns[0].is_alt == 1;
    bns_destroy(bns);
    std::free(packed);
    if (!parity) {
        std::fprintf(stderr, "disk oracle did not preserve the generated ALT annotation\n");
        return false;
    }
    // Negative control: without the optional sidecar the same contig is primary.
    CHECK_EQ(unlink((oracle + ".alt").c_str()), 0);
    bns = bns_restore(oracle.c_str());
    CHECK(bns != NULL && bns->anns[0].is_alt == 0);
    bns_destroy(bns);
    std::printf("shm_pack_round_trip_test: ALT oracle parity and negative control OK\n");
    return true;
}

// Compact packing must reject an under-aligned buffer before writing anything;
// default packing must continue to accept natural alignment.
static bool check_pack_alignment(const char *prefix) {
    for (const bool compact : {false, true}) {
        bwa_shm_layout_t layout;
        CHECK_EQ(bwa_shm_compute(prefix, &layout, false, -1, 2, compact), 0);
        uint8_t *storage = NULL;
        CHECK_EQ(posix_memalign((void **)&storage, 64, layout.total_size + 32), 0);
        CHECK(storage != NULL);
        std::memset(storage, 0xa5, (size_t)layout.total_size + 32);
        if (compact) {
            bwa_tests::StderrCapture cap;
            if (bwa_shm_pack_into(&layout, storage + 16) != -1) {
                std::fprintf(stdout, "compact pack accepted a destination 16 modulo 32\n");
                std::free(storage);
                bwa_shm_layout_free(&layout);
                return false;
            }
            CHECK(cap.text().find("aligned") != std::string::npos);
            for (uint64_t i = 0; i < layout.total_size + 32; ++i) CHECK_EQ(storage[i], 0xa5);
        } else {
            CHECK_EQ(bwa_shm_pack_into(&layout, storage + 8), 0);
            CHECK_EQ(bwa_shm_segment_compact(storage + 8), 0);
        }
        CHECK_EQ(bwa_shm_pack_into(&layout, storage), 0);
        CHECK_EQ(bwa_shm_segment_compact(storage), (int)compact);
        std::free(storage);
        bwa_shm_layout_free(&layout);
    }
    std::printf("shm_pack_round_trip_test: compact alignment guard and default natural alignment OK\n");
    return true;
}

// Swap the sentinel and one ordinary row in a scratch index: compact packing
// must reject corrupt records even though exactly one row is still base-less.
static void check_compact_corrupt_pack(const std::string &tprefix, int64_t sent,
                                       int64_t reference_seq_len) {
    const int64_t row = sent >= CP_BLOCK_SIZE ? 0 : CP_BLOCK_SIZE;
    CHECK(row < reference_seq_len);
    auto edit_planes = [&](int64_t r, bool set_a) {
        const std::string path = tprefix + ".bwt.2bit.64";
        FILE *f = std::fopen(path.c_str(), "r+b");
        CHECK(f != NULL);
        const off_t at = (off_t)BWT_2BIT_HEADER_BYTES + (off_t)(r >> CP_SHIFT) * (off_t)sizeof(CP_OCC)
                       + (off_t)offsetof(CP_OCC, one_hot_bwt_str);
        uint64_t oh[4];
        CHECK_EQ(fseeko(f, at, SEEK_SET), 0);
        CHECK_EQ(std::fread(oh, sizeof oh, 1, f), (size_t)1);
        const uint64_t bit = 1ULL << (CP_BLOCK_SIZE - 1 - (r & (CP_BLOCK_SIZE - 1)));
        for (int c = 0; c < 4; ++c) oh[c] &= ~bit;
        if (set_a) oh[0] |= bit;
        CHECK_EQ(fseeko(f, at, SEEK_SET), 0);
        CHECK_EQ(std::fwrite(oh, sizeof oh, 1, f), (size_t)1);
        CHECK_EQ(std::fclose(f), 0);
    };
    edit_planes(row, /*set_a=*/false);
    edit_planes(sent, /*set_a=*/true);

    bwa_shm_layout_t bl;
    CHECK_EQ(bwa_shm_compute(tprefix.c_str(), &bl, false, -1, 2, /*compact=*/true), 0);
    uint8_t *bbuf = NULL;
    CHECK_EQ(posix_memalign((void **)&bbuf, 64, bl.total_size), 0);
    CHECK(bbuf != NULL);
    std::memset(bbuf, 0, (size_t)bl.total_size);
    {
        bwa_tests::StderrCapture cap;
        CHECK(bwa_shm_pack_into(&bl, bbuf) != 0);
        CHECK(cap.text().find("a checkpoint is not one-hot or out of range") != std::string::npos);
    }
    std::free(bbuf);
    bwa_shm_layout_free(&bl);
}

/* `shm -u` out of memory. Every allocation a densifying pack makes (the densify
 * pass's worker lists among them) is made to throw in turn, each in a forked
 * child: the pack must return -1 with the header unpublished, and leave the
 * stager's buffer to the stager, which releases it once on its rollback. The
 * densify view borrows the buffer's checkpoints, so a view whose destructor
 * frees them hands the allocator an address inside this mmap'd buffer (the
 * child then dies on the allocator's abort). At least one failure must land
 * while the view exists: its constructor has run ("Entering FMI_search" on
 * stderr) and the SA_LS section is not yet written. Afterwards a pack into the same buffer still succeeds with the same
 * bytes. Staged without a seed jump table (BWA3_BWTSEED_JUMP=0), so no
 * allocation follows the header. */
static void check_densify_oom(const char *prefix, int target_sa_compx) {
    bwa_shm_layout_t l;
    {
        const bwa_tests::ScopedEnv no_jump("BWA3_BWTSEED_JUMP", "0");
        bwa_tests::QuietStderr q;
        CHECK_EQ(bwa_shm_compute(prefix, &l, /*bns_only=*/false, target_sa_compx, /*n_threads=*/1), 0);
    }
    CHECK(l.sa_compx < l.disk_sa_compx);
    const size_t len = (size_t)l.total_size;
    uint8_t *buf = (uint8_t *)mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
    CHECK(buf != MAP_FAILED);
    const auto pack = [&](long fail_at) {
        std::memset(buf, 0, len);
        bwa_tests::QuietStderr q;
        g_new_count = 0;
        g_new_fail_at = fail_at;
        const int r = bwa_shm_pack_into(&l, buf);
        g_new_fail_at = 0;
        return r;
    };
    CHECK_EQ(pack(LONG_MAX), 0);   /* counts the pack's allocations */
    const long n_new = g_new_count;
    CHECK(n_new > 0);
    const std::vector<uint8_t> want(buf, buf + len);
    uint64_t cp_off = 0, cp_sz = 0, ls_off = 0, ls_sz = 0;
    CHECK_EQ(bwa_shm_section_find(buf, BWA_SHM_SEC_FMI_CP_OCC, &cp_off, &cp_sz), 0);
    CHECK_EQ(bwa_shm_section_find(buf, BWA_SHM_SEC_FMI_SA_LS, &ls_off, &ls_sz), 0);
    const std::vector<uint8_t> zero_ls((size_t)ls_sz, 0);
    CHECK(std::memcmp(want.data() + ls_off, zero_ls.data(), (size_t)ls_sz) != 0);
    int bad = 0, in_densify = 0;
    for (long k = 1; k <= n_new; ++k) {
        std::fflush(NULL);
        const pid_t pid = fork();
        CHECK(pid >= 0);
        if (pid == 0) {
            std::memset(buf, 0, len);
            int rc;
            std::string err;
            {
                bwa_tests::StderrCapture cap;
                g_new_count = 0;
                g_new_fail_at = k;
                rc = bwa_shm_pack_into(&l, buf);
                g_new_fail_at = 0;
                err = cap.text();
            }
            const bool published = ((const bwa_shm_header_t *)buf)->magic == BWA_SHM_MAGIC;
            const bool mapped = msync(buf, len, MS_ASYNC) == 0;
            const bool inside = mapped && err.find("Entering FMI_search") != std::string::npos &&
                                std::memcmp(buf + cp_off, want.data() + cp_off, (size_t)cp_sz) == 0 &&
                                std::memcmp(buf + ls_off, zero_ls.data(), (size_t)ls_sz) == 0;
            _exit(rc != -1 ? 1 : published ? 2 : !mapped ? 3 : inside ? 0 : 4);
        }
        int status = 0;
        CHECK_EQ(waitpid(pid, &status, 0), pid);
        const int code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
        if (code == 0) ++in_densify;
        if (code == 0 || code == 4) continue;
        ++bad;
        std::fprintf(stderr, "operator new #%ld of %ld threw: %s\n", k, n_new,
                     code == -1 ? "the pack crashed (the densify view released the stager's buffer?)"
                     : code == 1 ? "the pack did not return -1"
                     : code == 2 ? "the pack published the header"
                     : code == 3 ? "the pack unmapped the stager's buffer"
                     : "the child failed");
    }
    CHECK_EQ(bad, 0);
    CHECK(in_densify > 0);
    CHECK_EQ(pack(LONG_MAX), 0);
    CHECK_EQ(std::memcmp(buf, want.data(), len), 0);
    CHECK_EQ(munmap(buf, len), 0);
    bwa_shm_layout_free(&l);
    std::printf("shm_pack_round_trip_test: densify out of memory OK (%ld allocations, %d while the "
                "densify view existed; each failed the pack and left the buffer to the stager)\n", n_new, in_densify);
}

int main(int argc, char *argv[]) {
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s <prefix>\n", argv[0]);
        return 2;
    }
    const char *prefix = argv[1];
    unsetenv("BWA3_BWTSEED_JUMP");   /* the seed jump table checks use the default depth */
    if (!check_alt_oracle(prefix) || !check_pack_alignment(prefix)) return 1;

    /* 1. Pack from disk. */
    uint8_t *buf = NULL;
    uint64_t buf_len = 0;
    CHECK_EQ(bwa_shm_pack_from_disk(prefix, &buf, &buf_len), 0);
    CHECK(buf != NULL);
    CHECK(buf_len > sizeof(bwa_shm_header_t));

    /* 2. Header sanity. */
    bwa_shm_header_t hdr;
    std::memcpy(&hdr, buf, sizeof(hdr));
    CHECK_EQ(hdr.magic,      BWA_SHM_MAGIC);
    CHECK_EQ(hdr.version,    BWA_SHM_VERSION);
    CHECK_EQ(hdr.n_sections, 11u);   /* 10 + SEED_JUMP */
    CHECK_EQ(hdr.total_size, buf_len);

    /* 3. Independently load the same index from disk for comparison. */
    const bwa_tests::TempDir disk_dir("shm_oracle");
    const std::string disk_prefix = copy_disk_index(prefix, disk_dir);
    FMI_search ref(disk_prefix.c_str());
    ref.load_index();

    /* 4. Walk sections and compare. */
    auto section = [&](uint32_t kind, uint64_t *off, uint64_t *sz) {
        CHECK_EQ(bwa_shm_section_find(buf, kind, off, sz), 0);
    };

    uint64_t off = 0, sz = 0;

    /* FMI scalars: 8 (refseq_len) + 40 (count[5]) + 8 (sentinel_index)
     * + 8 (sa_compx) = 64. */
    section(BWA_SHM_SEC_FMI_SCALARS, &off, &sz);
    CHECK_EQ(sz, 64ull);
    int64_t got_refseq = 0, got_count[5] = {0}, got_sentinel = 0, got_sa_compx = 0;
    std::memcpy(&got_refseq,   buf + off,            sizeof(int64_t));
    std::memcpy(got_count,     buf + off + 8,        sizeof(int64_t) * 5);
    std::memcpy(&got_sentinel, buf + off + 8 + 40,   sizeof(int64_t));
    std::memcpy(&got_sa_compx, buf + off + 8 + 40 + 8, sizeof(int64_t));
    CHECK_EQ(got_refseq,   ref.reference_seq_len);
    CHECK_EQ(got_sentinel, ref.sentinel_index);
    CHECK_EQ(got_sa_compx, ref.sa_compx);
    for (int i = 0; i < 5; ++i) CHECK_EQ(got_count[i], ref.count_data()[i]);

    /* CP_OCC. */
    section(BWA_SHM_SEC_FMI_CP_OCC, &off, &sz);
    CHECK_EQ((int64_t)sz, ref.cp_occ_size_bytes());
    CHECK_EQ(std::memcmp(buf + off, ref.cp_occ_data(), (size_t)sz), 0);

    /* SA_MS. */
    section(BWA_SHM_SEC_FMI_SA_MS, &off, &sz);
    CHECK_EQ((int64_t)sz, ref.sa_hi_size_bytes());
    CHECK_EQ(std::memcmp(buf + off, ref.sa_hi_data(), (size_t)sz), 0);
    /* Oracle: the loader and the stager share sa_hi_pack, so also check both packed
     * arrays against the raw bytes on disk. */
    const int hi_log2 = FMI_search::sa_hi_log2_for(ref.reference_seq_len);
    {
        const int64_t n = ref.sa_sample_count();
        const std::vector<uint8_t> raw = read_disk_sa_ms(prefix, ref.cp_occ_size_bytes(), n);
        for (int64_t i = 0; i < n; ++i) {
            CHECK_EQ(packed_at((const uint8_t *)ref.sa_hi_data(), hi_log2, i), (int64_t)raw[(size_t)i]);
            CHECK_EQ(packed_at(buf + off, hi_log2, i), (int64_t)raw[(size_t)i]);
        }
    }

    /* SA_LS. */
    section(BWA_SHM_SEC_FMI_SA_LS, &off, &sz);
    CHECK_EQ((int64_t)sz, ref.sa_ls_word_size_bytes());
    CHECK_EQ(std::memcmp(buf + off, ref.sa_ls_word_data(), (size_t)sz), 0);

    /* BNS struct. The packed copy contains the SAME bntseq_t bytes as the
     * loaded version, including its (now-zero) fp_pac/fp_dict and its
     * pointer fields. We don't compare the bytes byte-for-byte because the
     * pointer fields will differ (the loader points anns/ambs into freshly-
     * malloc'd memory, while the packed copy serializes them as offsets in
     * the segment, but the bns struct itself was memcpy'd before that
     * patching). Just check size and a couple of stable scalars. */
    section(BWA_SHM_SEC_BNS_STRUCT, &off, &sz);
    CHECK_EQ(sz, sizeof(bntseq_t));
    bntseq_t got_bns;
    std::memcpy(&got_bns, buf + off, sizeof(got_bns));
    CHECK_EQ(got_bns.l_pac,    ref.idx->bns->l_pac);
    CHECK_EQ(got_bns.n_seqs,   ref.idx->bns->n_seqs);
    CHECK_EQ(got_bns.n_holes,  ref.idx->bns->n_holes);
    CHECK_EQ(got_bns.seed,     ref.idx->bns->seed);
    /* pos2rid_bucket is derived and process-private: the packer must stage a
     * NULL, not the writer's heap address. The attach path rebuilds it locally.
     * Assert the source table was actually built first — otherwise a loader
     * regression that stopped building it would satisfy the NULL check
     * vacuously and this test would stop guarding the packer at all. */
    CHECK(ref.idx->bns->pos2rid_bucket != NULL);
    CHECK(got_bns.pos2rid_bucket == NULL);

    /* AMBS — direct byte compare. */
    section(BWA_SHM_SEC_BNS_AMBS, &off, &sz);
    CHECK_EQ((int64_t)sz, (int64_t)ref.idx->bns->n_holes * (int64_t)sizeof(bntamb1_t));
    CHECK_EQ(std::memcmp(buf + off, ref.idx->bns->ambs, (size_t)sz), 0);

    /* ANNS — byte compare of the struct array. The pointers inside (name/anno)
     * will differ because the loader's anns point at heap strings while the
     * packed anns are direct memcpy of the loader's anns (still pointing at
     * loader heap). Compare scalar fields only. */
    section(BWA_SHM_SEC_BNS_ANNS, &off, &sz);
    CHECK_EQ((int64_t)sz, (int64_t)ref.idx->bns->n_seqs * (int64_t)sizeof(bntann1_t));
    const bntann1_t *got_anns = (const bntann1_t *)(buf + off);
    for (int i = 0; i < ref.idx->bns->n_seqs; ++i) {
        CHECK_EQ(got_anns[i].offset,   ref.idx->bns->anns[i].offset);
        CHECK_EQ(got_anns[i].len,      ref.idx->bns->anns[i].len);
        CHECK_EQ(got_anns[i].n_ambs,   ref.idx->bns->anns[i].n_ambs);
        CHECK_EQ(got_anns[i].gi,       ref.idx->bns->anns[i].gi);
        CHECK_EQ(got_anns[i].is_alt,   ref.idx->bns->anns[i].is_alt);
    }

    /* NAMES — concatenated name\0 anno\0 strings. */
    section(BWA_SHM_SEC_BNS_NAMES, &off, &sz);
    {
        const char *p = (const char *)(buf + off);
        const char *end = p + sz;
        for (int i = 0; i < ref.idx->bns->n_seqs; ++i) {
            CHECK(p < end);
            CHECK_EQ(std::strcmp(p, ref.idx->bns->anns[i].name), 0);
            p += std::strlen(p) + 1;
            CHECK(p < end);
            CHECK_EQ(std::strcmp(p, ref.idx->bns->anns[i].anno), 0);
            p += std::strlen(p) + 1;
        }
        CHECK(p == end);
    }

    /* PAC. */
    section(BWA_SHM_SEC_PAC, &off, &sz);
    CHECK_EQ((int64_t)sz, (int64_t)(ref.idx->bns->l_pac / 4 + 1));
    CHECK_EQ(std::memcmp(buf + off, ref.idx->pac, (size_t)sz), 0);

    /* REF_STRING (.0123) is NEVER staged: the section slot is present (so
     * n_sections stays 11) but always zero length. `mem` pac-fetches the
     * original reference from `.pac` on demand, so the unpacked `.0123` is
     * neither staged nor required on disk. */
    section(BWA_SHM_SEC_REF_STRING, &off, &sz);
    CHECK_EQ(sz, 0ull);

    /* SEED_JUMP: filled (tag set) after the header, at the default depth, and
     * entry for entry the table a disk load builds. */
    int ref_jd = 0;
    bool ref_jshm = true;
    const void *ref_jump = ref.seed_jump_table_for_test(&ref_jd, &ref_jshm);
    CHECK(ref_jump != NULL);
    CHECK(!ref_jshm);
    CHECK_EQ(ref_jd, FMI_search::seed_jump_depth_wanted(ref.reference_seq_len));
    const uint64_t jump_bytes = (uint64_t)FMI_search::seed_jump_shm_section_bytes(ref_jd)
                              - sizeof(bwa_shm_seed_jump_meta_t);
    auto check_jump = [&](const uint8_t *seg, const char *what) {
        uint64_t joff = 0, jsz = 0;
        CHECK_EQ(bwa_shm_section_find(seg, BWA_SHM_SEC_SEED_JUMP, &joff, &jsz), 0);
        CHECK_EQ(jsz, (uint64_t)FMI_search::seed_jump_shm_section_bytes(ref_jd));
        CHECK_EQ(joff % 64, 0ull);
        bwa_shm_seed_jump_meta_t meta;
        std::memcpy(&meta, seg + joff, sizeof meta);
        CHECK_EQ(meta.tag, BWA_SHM_SEED_JUMP_TAG);
        CHECK_EQ(meta.depth, (int64_t)ref_jd);
        CHECK_EQ(meta.entry_bytes, (int64_t)16);
        CHECK_EQ(meta.n_entries * 16, (int64_t)jump_bytes);
        CHECK_EQ(meta.reference_seq_len, ref.reference_seq_len);
        CHECK_EQ(std::memcmp(seg + joff + sizeof meta, ref_jump, (size_t)jump_bytes), 0);
        std::printf("shm_pack_round_trip_test: %s seed jump table (depth %d) OK\n", what, ref_jd);
    };
    check_jump(buf, "default");

    /* The compact layout (`shm --compact-occ`): a segment whose header records
     * the compact checkpoint layout and whose FMI_CP_PLANES section is what a
     * compact disk load holds, with the count form (and, when wide, the span
     * bases) beside it, and every other section as the default segment's. Run
     * twice: the default count form, and span-relative counts forced on 512-row
     * spans (FMI_search::set_cp_layout_for_test), so the span bases and the
     * wide flag carry real values. Each segment is then attached as `mem` would
     * attach it (load_index_from_shm) and every row resolved through it. */
    CHECK_EQ(hdr.cp_layout, (uint16_t)BWA_SHM_CP_LAYOUT_DEFAULT);
    CHECK_EQ(bwa_shm_segment_compact(buf), 0);
    for (int forced = 0; forced < 2; ++forced) {
        if (forced) FMI_search::set_cp_layout_for_test(9, true);
        const int shift = forced ? 9 : 32;
        FMI_search cref(disk_prefix.c_str());
        cref.set_compact_occ(true);
        cref.load_index();
        CHECK(cref.compact_occ());

        bwa_shm_layout_t cl;
        CHECK_EQ(bwa_shm_compute(prefix, &cl, /*bns_only=*/false, /*target_sa_compx=*/-1,
                                 /*n_threads=*/2, /*compact=*/true), 0);
        const uint64_t clen = cl.total_size;
        uint8_t *cbuf = NULL;
        CHECK_EQ(posix_memalign((void **)&cbuf, 64, clen), 0);
        CHECK(cbuf != NULL);
        CHECK_EQ(bwa_shm_pack_into(&cl, cbuf), 0);
        bwa_shm_layout_free(&cl);

        bwa_shm_header_t chdr;
        std::memcpy(&chdr, cbuf, sizeof(chdr));
        CHECK_EQ(chdr.magic,      BWA_SHM_MAGIC);
        CHECK_EQ(chdr.version,    BWA_SHM_VERSION);
        CHECK_EQ(chdr.cp_layout,  (uint16_t)BWA_SHM_CP_LAYOUT_COMPACT);
        CHECK_EQ(chdr.n_sections, 13u);   /* 12 + SEED_JUMP */
        CHECK_EQ(bwa_shm_segment_compact(cbuf), 1);
        uint64_t coff = 0, csz = 0;
        CHECK(bwa_shm_section_find(cbuf, BWA_SHM_SEC_FMI_CP_OCC, &coff, &csz) != 0);

        CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_FMI_CP_PLANES, &coff, &csz), 0);
        CHECK_EQ((int64_t)csz, cref.cp_occ_size_bytes());
        CHECK_EQ(std::memcmp(cbuf + coff, cref.cp_occ_data(), (size_t)csz), 0);
        const uint64_t planes_off = coff;

        CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_FMI_CP_LAYOUT, &coff, &csz), 0);
        CHECK_EQ(csz, (uint64_t)BWA_SHM_FMI_CP_LAYOUT_BYTES);
        int64_t lay[2];
        std::memcpy(lay, cbuf + coff, sizeof lay);
        CHECK_EQ(lay[0], (int64_t)shift);
        CHECK_EQ(lay[1], (int64_t)forced);

        /* Span bases, held only when wide (phiX's counts are narrow): the file's
         * full counts at each span's first block. */
        CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_FMI_CP_BASE, &coff, &csz), 0);
        const int64_t n_spans = forced ? (ref.reference_seq_len >> shift) + 1 : 0;
        CHECK_EQ(csz, (uint64_t)n_spans * 4 * sizeof(int64_t));
        const CP_OCC *file_cp = (const CP_OCC *)ref.cp_occ_data();
        for (int64_t sp = 0; sp < n_spans; ++sp)
            CHECK_EQ(std::memcmp(cbuf + coff + sp * 4 * sizeof(int64_t),
                                 file_cp[sp << (shift - CP_SHIFT)].cp_count, 4 * sizeof(int64_t)), 0);
        if (forced) {
            CHECK(n_spans > 1);
            CHECK(cref.cp_count_base_data() != NULL);
            CHECK_EQ(std::memcmp(cbuf + coff, cref.cp_count_base_data(), (size_t)csz), 0);
        } else {
            CHECK(cref.cp_count_base_data() == NULL);
        }

        /* The jump table's intervals do not depend on the checkpoint layout. */
        check_jump(cbuf, "compact");

        /* Everything else is the default segment's. */
        const uint32_t same[] = { BWA_SHM_SEC_FMI_SCALARS, BWA_SHM_SEC_FMI_SA_MS, BWA_SHM_SEC_FMI_SA_LS,
                                  BWA_SHM_SEC_BNS_AMBS, BWA_SHM_SEC_BNS_NAMES, BWA_SHM_SEC_PAC };
        for (uint32_t kind : same) {
            uint64_t doff = 0, dsz = 0;
            section(kind, &doff, &dsz);
            CHECK_EQ(bwa_shm_section_find(cbuf, kind, &coff, &csz), 0);
            CHECK_EQ(csz, dsz);
            CHECK_EQ(std::memcmp(cbuf + coff, buf + doff, (size_t)csz), 0);
        }
        {
            uint64_t doff = 0, dsz = 0;
            section(BWA_SHM_SEC_BNS_STRUCT, &doff, &dsz);
            CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_BNS_STRUCT, &coff, &csz), 0);
            CHECK_EQ(csz, dsz);
            CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_BNS_ANNS, &coff, &csz), 0);
            section(BWA_SHM_SEC_BNS_ANNS, &doff, &dsz);
            CHECK_EQ(csz, dsz);
            CHECK_EQ(bwa_shm_section_find(cbuf, BWA_SHM_SEC_REF_STRING, &coff, &csz), 0);
            CHECK_EQ(csz, 0ull);
        }

        /* Attach it as `mem` would (the object unmaps the mapping): the compact
         * state is the compact disk load's, and every row resolves to the
         * default disk load's coordinate (the LF-walk reads the planes, and the
         * span bases when wide). */
        {
            void *m = mmap(NULL, (size_t)clen, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            CHECK(m != MAP_FAILED);
            std::memcpy(m, cbuf, (size_t)clen);
            FMI_search a(prefix);
            a.set_compact_occ(true);
            a.load_index_from_shm((uint8_t *)m, (size_t)clen, (size_t)clen);
            CHECK(a.compact_occ());
            CHECK_EQ((const uint8_t *)a.cp_occ_data(), (const uint8_t *)m + planes_off);
            if (forced) {
                CHECK(a.cp_count_base_data() != NULL);
                CHECK_EQ(std::memcmp(a.cp_count_base_data(), cref.cp_count_base_data(),
                                     (size_t)n_spans * 4 * sizeof(int64_t)), 0);
            } else {
                CHECK(a.cp_count_base_data() == NULL);
            }
            for (int64_t row = 0; row < ref.reference_seq_len; ++row)
                CHECK_EQ(a.get_sa_entry_compressed(row, 0), ref.get_sa_entry_compressed(row, 0));
        }
        /* A compact segment the attach must refuse (it exits, as for any malformed
         * segment): a layout of another span size or count form than it can use, a
         * span-base section of the wrong size, no FMI_CP_PLANES, or a compact
         * segment attached by an index set to the default layout. */
        if (forced) {
            enum Bad { SHIFT_LOW, SHIFT_HIGH, WIDE_2, BASE_SIZE, NO_PLANES, DEFAULT_SET };
            const struct { Bad bad; const char *msg; } bads[] = {
                {SHIFT_LOW, "FMI_CP_LAYOUT"}, {SHIFT_HIGH, "FMI_CP_LAYOUT"}, {WIDE_2, "FMI_CP_LAYOUT"},
                {BASE_SIZE, "FMI_CP_BASE"}, {NO_PLANES, "FMI_CP_PLANES"},
                {DEFAULT_SET, "load_index_from_shm: the segment holds the compact"} };
            const bwa_tests::TempDir errdir("cp_attach_bad");
            const std::string err_path = errdir.file("load.err");
            for (const auto &b : bads) {
                std::fflush(NULL);
                const pid_t pid = fork();
                CHECK(pid >= 0);
                if (pid == 0) {
                    const int efd = open(err_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
                    if (efd < 0 || dup2(efd, STDERR_FILENO) < 0) _exit(3);
                    void *m = mmap(NULL, (size_t)clen, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
                    if (m == MAP_FAILED) _exit(3);
                    uint8_t *seg = (uint8_t *)m;
                    std::memcpy(seg, cbuf, (size_t)clen);
                    bwa_shm_section_t *table = (bwa_shm_section_t *)(seg + sizeof(bwa_shm_header_t));
                    uint64_t o = 0, z = 0;
                    if (bwa_shm_section_find(seg, BWA_SHM_SEC_FMI_CP_LAYOUT, &o, &z) != 0) _exit(3);
                    int64_t bl[2];
                    std::memcpy(bl, seg + o, sizeof bl);
                    if (b.bad == SHIFT_LOW) bl[0] = CP_SHIFT - 1;
                    if (b.bad == SHIFT_HIGH) bl[0] = 33;
                    if (b.bad == WIDE_2) bl[1] = 2;
                    std::memcpy(seg + o, bl, sizeof bl);
                    for (uint32_t i = 0; i < chdr.n_sections; ++i) {
                        if (b.bad == BASE_SIZE && table[i].kind == BWA_SHM_SEC_FMI_CP_BASE) table[i].size -= 32;
                        if (b.bad == NO_PLANES && table[i].kind == BWA_SHM_SEC_FMI_CP_PLANES) table[i].kind = 99;
                    }
                    FMI_search x(prefix);
                    x.set_compact_occ(b.bad != DEFAULT_SET);
                    x.load_index_from_shm(seg, (size_t)clen, (size_t)clen);
                    _exit(0);   /* attached a bad segment: the parent fails the test */
                }
                int status = 0;
                CHECK_EQ(waitpid(pid, &status, 0), pid);
                CHECK(WIFEXITED(status) && WEXITSTATUS(status) != 0 && WEXITSTATUS(status) != 3);
                FILE *ef = std::fopen(err_path.c_str(), "r");
                CHECK(ef != NULL);
                std::string err;
                char eb[4096];
                size_t r;
                while ((r = std::fread(eb, 1, sizeof(eb), ef)) > 0) err.append(eb, r);
                std::fclose(ef);
                CHECK(err.find(b.msg) != std::string::npos);
            }
        }
        std::free(cbuf);
        if (forced) FMI_search::set_cp_layout_for_test(0, false);
    }
    /* `shm -u` densifies against the file's records, which a compact segment
     * does not hold: the combination is refused, whatever the -u value (a
     * densifying one, and one at the disk rate, which would be a no-op). */
    {
        bwa_shm_layout_t ul;
        if (ref.sa_compx > 0)
            CHECK(bwa_shm_compute(prefix, &ul, false, (int)ref.sa_compx - 1, 1, /*compact=*/true) != 0);
        CHECK(bwa_shm_compute(prefix, &ul, false, (int)ref.sa_compx, 1, /*compact=*/true) != 0);
    }
    /* A corrupt index that a compact disk load refuses is refused by the compact
     * stage too: one row's base cleared and the sentinel row given one, so the
     * records still hold exactly one base-less row, but not the sentinel's. Only
     * the check against sentinel_index (made after the conversion on both
     * paths) catches it; the planes would read the cleared row as A. */
    {
        const bwa_tests::TempDir tdir("cp_sentinel");
        const std::string dir = tdir.path();
        const std::string tprefix = copy_disk_index(prefix, tdir);
        check_compact_corrupt_pack(tprefix, ref.sentinel_index, ref.reference_seq_len);

        const std::string err_path = dir + "/load.err";
        std::fflush(NULL);
        const pid_t pid = fork();
        CHECK(pid >= 0);
        if (pid == 0) {
            const int efd = open(err_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
            if (efd < 0 || dup2(efd, STDERR_FILENO) < 0) _exit(3);
            FMI_search c(tprefix.c_str());
            c.set_compact_occ(true);
            c.load_index();
            _exit(0);   /* loaded a corrupt index: the parent fails the test */
        }
        int status = 0;
        CHECK_EQ(waitpid(pid, &status, 0), pid);
        CHECK(!(WIFEXITED(status) && WEXITSTATUS(status) == 0));
        FILE *ef = std::fopen(err_path.c_str(), "r");
        CHECK(ef != NULL);
        std::string err;
        char eb[4096];
        size_t r;
        while ((r = std::fread(eb, 1, sizeof(eb), ef)) > 0) err.append(eb, r);
        std::fclose(ef);
        CHECK(err.find("a checkpoint is not one-hot or out of range") != std::string::npos);
    }
    std::printf("shm_pack_round_trip_test: compact layout OK\n");

    /* Cleanup. */
    std::free(buf);
    const size_t ref_jump_bytes = (size_t)jump_bytes;
    uint8_t *ref_jump_copy = (uint8_t *)std::malloc(ref_jump_bytes);
    CHECK(ref_jump_copy != NULL);
    std::memcpy(ref_jump_copy, ref_jump, ref_jump_bytes);

    /* Chunked loads and corrupt high parts, on a scratch copy of the index. phiX needs
     * 1 bit per sample, so its high parts are all zero: set every third one to 1 (in
     * range) so a misplaced sample shows, and lower the read chunk to 128 samples so
     * the loader and the stager both cross many chunk boundaries. The staged segment is
     * then attached (load_index_from_shm) and read back through the resolver. Then set
     * one byte in a later chunk to a value that does not fit in 1 bit (2, and the
     * sign-bit bytes 0x80 and 0xff): the stager, with and without densify, must fail and
     * the disk loader must exit with an error. */
    {
        CHECK_EQ(hi_log2, 0);
        /* Removed with its files when the block ends, whether or not a check failed. */
        const bwa_tests::TempDir tdir("sa_hi_chunk");
        const std::string &dir = tdir.path();
        /* A basename unique to this run: shm segments are keyed by the index basename, so a
         * staged phix.fa must not be attached in place of this modified copy. */
        const std::string tprefix = dir + "/" + dir.substr(dir.rfind('/') + 1) + ".fa";
        static const char *const exts[] = {".amb", ".ann", ".bwt.2bit.64", ".pac"};
        for (const char *e : exts) copy_file(std::string(prefix) + e, tprefix + e);

        const int64_t n = ref.sa_sample_count();
        const int64_t cp_bytes = ref.cp_occ_size_bytes();
        const int64_t chunk = 128;
        CHECK(n > 4 * chunk);
        for (int64_t i = 0; i < n; i += 3) poke_disk_sa_ms(tprefix.c_str(), cp_bytes, i, 1);
        const std::vector<uint8_t> raw = read_disk_sa_ms(tprefix.c_str(), cp_bytes, n);
        FMI_search::set_sa_hi_read_chunk(chunk);

        FMI_search t(tprefix.c_str());
        t.load_index();
        const uint8_t *loaded = (const uint8_t *)t.sa_hi_data();
        for (int64_t i = 0; i < n; ++i) CHECK_EQ(packed_at(loaded, hi_log2, i), (int64_t)raw[(size_t)i]);
        uint8_t *tbuf = NULL;
        uint64_t tlen = 0, toff = 0, tsz = 0;
        CHECK_EQ(bwa_shm_pack_from_disk(tprefix.c_str(), &tbuf, &tlen), 0);
        CHECK_EQ(bwa_shm_section_find(tbuf, BWA_SHM_SEC_FMI_SA_MS, &toff, &tsz), 0);
        CHECK_EQ((int64_t)tsz, t.sa_hi_size_bytes());
        CHECK_EQ(std::memcmp(tbuf + toff, loaded, (size_t)tsz), 0);
        for (int64_t i = 0; i < n; ++i)
            CHECK_EQ(packed_at(tbuf + toff, hi_log2, i), (int64_t)raw[(size_t)i]);
        {
            /* Attach a copy of the staged index as `mem` would (the object unmaps it) and
             * resolve every sampled row: each must match the disk loader's coordinate. */
            void *m = mmap(NULL, (size_t)tlen, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            CHECK(m != MAP_FAILED);
            std::memcpy(m, tbuf, (size_t)tlen);
            FMI_search a(tprefix.c_str());
            a.load_index_from_shm((uint8_t *)m, (size_t)tlen, (size_t)tlen);
            CHECK_EQ((const uint8_t *)a.sa_hi_data(), (const uint8_t *)m + toff);
            for (int64_t i = 0; i < n; ++i) {
                const int64_t row = i << t.sa_compx;
                CHECK_EQ(a.get_sa_entry_compressed(row, 0), t.get_sa_entry_compressed(row, 0));
                CHECK_EQ(a.get_sa_entry_compressed(row, 0) >> 32, (int64_t)raw[(size_t)i]);
            }
        }
        std::free(tbuf);

        const int64_t bad_at = 2 * chunk + 45;
        const std::string err_path = dir + "/load.err";
        for (int b : {2, 0x80, 0xff}) {
            std::printf("shm_pack_round_trip_test: corrupt high byte 0x%02x\n", b);
            std::fflush(stdout);
            poke_disk_sa_ms(tprefix.c_str(), cp_bytes, bad_at, (uint8_t)b);
            tbuf = NULL;
            CHECK(bwa_shm_pack_from_disk(tprefix.c_str(), &tbuf, &tlen) != 0);
            CHECK(tbuf == NULL);
            /* The densify path (`shm -u`) rejects it as well, by returning an error. */
            bwa_shm_layout_t dl;
            CHECK_EQ(bwa_shm_compute(tprefix.c_str(), &dl, /*bns_only=*/false,
                                     (int)t.sa_compx - 1, /*n_threads=*/2), 0);
            CHECK(dl.sa_compx < dl.disk_sa_compx);
            uint8_t *dbuf2 = (uint8_t *)std::calloc(1, dl.total_size);
            CHECK(dbuf2 != NULL);
            CHECK(bwa_shm_pack_into(&dl, dbuf2) != 0);
            std::free(dbuf2);
            bwa_shm_layout_free(&dl);
            std::fflush(NULL);
            const pid_t pid = fork();
            CHECK(pid >= 0);
            if (pid == 0) {
                /* dup2, not freopen: a reopened stderr may be fully buffered, and the
                 * loader's fatal error aborts without flushing it. */
                const int efd = open(err_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
                if (efd < 0 || dup2(efd, STDERR_FILENO) < 0) _exit(3);
                FMI_search c(tprefix.c_str());
                c.load_index();
                _exit(0);   /* loaded a corrupt index: the parent fails the test */
            }
            int status = 0;
            CHECK_EQ(waitpid(pid, &status, 0), pid);
            CHECK(!(WIFEXITED(status) && WEXITSTATUS(status) == 0));
            FILE *ef = std::fopen(err_path.c_str(), "r");
            CHECK(ef != NULL);
            std::string err;
            char eb[4096];
            size_t r;
            while ((r = std::fread(eb, 1, sizeof(eb), ef)) > 0) err.append(eb, r);
            std::fclose(ef);
            CHECK(err.find("SA sample high part out of range") != std::string::npos);
        }
        FMI_search::set_sa_hi_read_chunk((int64_t)1 << 20);   /* the default */
        std::printf("shm_pack_round_trip_test: chunked load and corrupt high part OK\n");
    }

    /* Densify parity (only when an oracle prefix is given): pack THIS index
     * densified via the `shm -u` path to the oracle's rate, and confirm the
     * staged SA sample arrays are byte-identical to the oracle -- an index
     * physically built at that denser rate (index -u), an INDEPENDENT SA
     * construction, not a self-consistency check. This is the only automated
     * coverage of the shm densify path (bwa_shm_compute sizing +
     * bwa_shm_pack_into's densify branch feeding densify_sa_into). */
    if (argc >= 3) {
        const bwa_tests::TempDir oracle_dir("sa_oracle");
        const std::string oracle_prefix = copy_disk_index(argv[2], oracle_dir);
        FMI_search oracle(oracle_prefix.c_str());
        oracle.load_index();
        CHECK(oracle.sa_compx < ref.sa_compx);   /* oracle must be strictly denser */

        bwa_shm_layout_t layout;
        CHECK_EQ(bwa_shm_compute(prefix, &layout, /*bns_only=*/false,
                                 (int)oracle.sa_compx, /*n_threads=*/1), 0);
        CHECK_EQ(layout.sa_compx, oracle.sa_compx);         /* densify actually took */
        CHECK(layout.sa_compx < layout.disk_sa_compx);
        uint8_t *dbuf = (uint8_t *)std::malloc(layout.total_size);
        CHECK(dbuf != NULL);
        CHECK_EQ(bwa_shm_pack_into(&layout, dbuf), 0);
        bwa_shm_layout_free(&layout);

        uint64_t doff = 0, dsz = 0;
        CHECK_EQ(bwa_shm_section_find(dbuf, BWA_SHM_SEC_FMI_SA_MS, &doff, &dsz), 0);
        CHECK_EQ((int64_t)dsz, oracle.sa_hi_size_bytes());
        CHECK_EQ(std::memcmp(dbuf + doff, oracle.sa_hi_data(), (size_t)dsz), 0);
        CHECK_EQ(bwa_shm_section_find(dbuf, BWA_SHM_SEC_FMI_SA_LS, &doff, &dsz), 0);
        CHECK_EQ((int64_t)dsz, oracle.sa_ls_word_size_bytes());
        CHECK_EQ(std::memcmp(dbuf + doff, oracle.sa_ls_word_data(), (size_t)dsz), 0);
        std::free(dbuf);
        std::printf("shm_pack_round_trip_test: densify parity OK "
                    "(shm -u staged 1/%d == index -u %lld)\n",
                    1 << (int)oracle.sa_compx, (long long)oracle.sa_compx);
        check_densify_oom(prefix, (int)oracle.sa_compx);
    }

    /* A complete-looking segment without a registry entry is not a successful
     * stage. Preserve it rather than adopting it or replacing a live mapping.
     * (A segment whose magic is still 0 is an interrupted stage; the stager
     * reclaims that one, which test/shm_stage_test.cpp covers.) */
    const char *base = std::strrchr(prefix, '/');
    base = base ? base + 1 : prefix;
    char segment[256];
    CHECK(std::snprintf(segment, sizeof(segment), "%s%s", BWA_SHM_IDX_PREFIX, base)
          < (int)sizeof(segment));
    if (!bwa_tests::shm_registry_holds_only(BWA_SHM_CTL_NAME, base)) {
        std::fprintf(stderr, "shm_pack_round_trip_test: FAIL: the shm registry %s lists an "
                     "index other than %s, or could not be read; refusing to run "
                     "bwa_shm_destroy, which would drop every staged index. Run "
                     "`bwa-mem3 shm -l` to inspect it and `bwa-mem3 shm -d` to clear it, "
                     "or use another host, then rerun.\n", BWA_SHM_CTL_NAME, base);
        return 1;
    }
    CHECK_EQ(bwa_shm_destroy(), 0);
    const int fd = shm_open(segment, O_CREAT | O_RDWR | O_EXCL, 0600);
    CHECK(fd >= 0);
    bwa_shm_header_t orphan_hdr;
    std::memset(&orphan_hdr, 0, sizeof(orphan_hdr));
    orphan_hdr.magic      = BWA_SHM_MAGIC;
    orphan_hdr.version    = BWA_SHM_VERSION;
    orphan_hdr.total_size = sizeof(orphan_hdr);
    std::memcpy(&orphan_hdr.reserved[2], "unregistered", sizeof("unregistered"));
    char marker[sizeof(orphan_hdr)];
    std::memcpy(marker, &orphan_hdr, sizeof(marker));
    CHECK_EQ(ftruncate(fd, sizeof(marker)), 0);
    void *orphan = mmap(NULL, sizeof(marker), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    CHECK(orphan != MAP_FAILED);
    std::memcpy(orphan, marker, sizeof(marker));
    const int stage_rc = bwa_shm_stage(prefix);
    char saved[sizeof(marker)] = {};
    std::memcpy(saved, orphan, sizeof(saved));
    CHECK_EQ(munmap(orphan, sizeof(marker)), 0);
    CHECK_EQ(close(fd), 0);
    /* Reopen by name and read the bytes back: a regression that replaced the
     * orphan with a new object of the same name must not pass. Check the size
     * before mapping so a shorter replacement fails instead of faulting; use
     * >= because macOS rounds a shm object's size up to the page size. */
    const int preserved_fd = shm_open(segment, O_RDONLY, 0);
    bool preserved = preserved_fd >= 0;
    char reopened[sizeof(marker)] = {};
    if (preserved) {
        struct stat st;
        preserved = fstat(preserved_fd, &st) == 0 && st.st_size >= (off_t)sizeof(marker);
        if (preserved) {
            void *view = mmap(NULL, sizeof(marker), PROT_READ, MAP_SHARED, preserved_fd, 0);
            preserved = view != MAP_FAILED;
            if (preserved) {
                std::memcpy(reopened, view, sizeof(reopened));
                CHECK_EQ(munmap(view, sizeof(marker)), 0);
            }
        }
        CHECK_EQ(close(preserved_fd), 0);
    }
    CHECK_EQ(shm_unlink(segment), 0);
    CHECK_EQ(bwa_shm_destroy(), 0);
    CHECK(stage_rc != 0);
    CHECK(preserved);
    CHECK_EQ(std::memcmp(saved, marker, sizeof(marker)), 0);
    CHECK_EQ(std::memcmp(reopened, marker, sizeof(marker)), 0);

    // A distinct, deliberately nonmatching disk index has the staged fixture's basename. It is
    // built before the fixture is staged, so a failed write cannot leave the fixture registered;
    // the allow_shm=false checks below run after staging, against a live basename collision.
    // Neither accidental shared PAC nor shared checkpoint bytes may satisfy this oracle.
    bwa_tests::TempDir collide_dir{"shm_disk_source"};
    const char *leaf = std::strrchr(prefix, '/'); leaf = leaf ? leaf + 1 : prefix;
    const std::string collide_prefix = collide_dir.file(leaf);
    const std::string disk_sequence = "ACGTTGCAAGTCCTAGGATCCGTAACGTAGCTAGCA";
    collide_dir.write(leaf, ">different\n" + disk_sequence + "\n");
    CHECK_EQ(bwa_idx_build(collide_prefix.c_str(), collide_prefix.c_str(), 0, 3), 0);
    std::vector<uint8_t> expected_pac(disk_sequence.size() / 4 + 1, 0);
    for (size_t i = 0; i < disk_sequence.size(); ++i)
        expected_pac[i / 4] |= (uint8_t)std::string("ACGT").find(disk_sequence[i]) << ((3 - i % 4) * 2);
    // Read checkpoint bytes directly: another loader could reproduce the same hybrid bug.
    FILE *disk_bwt = std::fopen((collide_prefix + ".bwt.2bit.64").c_str(), "rb");
    CHECK(disk_bwt != NULL);
    int64_t disk_len = 0, disk_counts[5] = {};
    CHECK_EQ(std::fread(&disk_len, sizeof(disk_len), 1, disk_bwt), 1u);
    CHECK_EQ(disk_len, (int64_t)(2 * disk_sequence.size() + 1));
    CHECK_EQ(std::fread(disk_counts, sizeof(int64_t), 5, disk_bwt), 5u);
    const size_t checkpoint_bytes = ((disk_len >> CP_SHIFT) + 1) * sizeof(CP_OCC);
    std::vector<uint8_t> expected_checkpoints(checkpoint_bytes);
    CHECK_EQ(std::fread(expected_checkpoints.data(), 1, checkpoint_bytes, disk_bwt), checkpoint_bytes);
    // Then the SA samples (n one-byte high parts, then n 32-bit low words), the sentinel row and,
    // in the tagged format, the sa_compx tag: n is the one count whose layout fits the rest of
    // the file (5 * n + 8 or 5 * n + 16 bytes; 5 divides at most one of them).
    std::vector<uint8_t> disk_tail;
    for (int c; (c = std::fgetc(disk_bwt)) != EOF;) disk_tail.push_back((uint8_t)c);
    CHECK_EQ(std::fclose(disk_bwt), 0);
    CHECK(disk_tail.size() >= 8);
    const size_t tail_extra = (disk_tail.size() - 8) % 5 == 0 ? 8 : 16;
    CHECK(disk_tail.size() >= tail_extra);
    CHECK_EQ((disk_tail.size() - tail_extra) % 5, 0u);
    const size_t disk_samples = (disk_tail.size() - tail_extra) / 5;
    CHECK(disk_samples > 0);
    const uint8_t *expected_sa_ms = disk_tail.data();
    const uint8_t *expected_sa_ls = expected_sa_ms + disk_samples;
    int64_t disk_sentinel = 0;
    std::memcpy(&disk_sentinel, expected_sa_ls + 4 * disk_samples, sizeof(disk_sentinel));

    /* Registered restaging still succeeds, attaches, and is removed by -d. */
    CHECK_EQ(bwa_shm_stage(prefix), 0);
    CHECK_EQ(bwa_shm_test(prefix), 1);
    CHECK_EQ(bwa_shm_stage(prefix), 0);
    size_t attached_len = 0, map_len = 0;
    uint8_t *attached = bwa_shm_attach(prefix, &attached_len, &map_len);
    CHECK(attached != NULL);
    CHECK(attached_len > sizeof(bwa_shm_header_t));
    /* The mapping is the whole POSIX object, whatever size the platform gave it. */
    const int staged_fd = shm_open(segment, O_RDONLY, 0);
    CHECK(staged_fd >= 0);
    struct stat staged_st;
    CHECK_EQ(fstat(staged_fd, &staged_st), 0);
    CHECK_EQ(close(staged_fd), 0);
    CHECK_EQ(map_len, (size_t)staged_st.st_size);
    CHECK(map_len >= attached_len);
    bwa_shm_detach(attached, map_len);

    /* An attached load uses the staged seed jump table: at the default depth,
     * at a shallower one (its first levels), and not when the section is
     * unfilled (tag 0), where it builds the same table itself. */
    /* A staged table is read in place only from a huge-page segment; on 4 KB
     * pages (or where that cannot be told) it is copied into private memory. */
    auto attached_jump = [&](const char *env_depth, int want_depth, bool from_section) {
        if (env_depth) setenv("BWA3_BWTSEED_JUMP", env_depth, 1);
        {
            FMI_search att(prefix);
            att.load_index();
            CHECK(att.shm_attached_base() != NULL);
            int d = 0, attach_pmd = -2;
            bool from_shm = false, staged = false;
            const void *t = att.seed_jump_table_for_test(&d, &from_shm, &staged, &attach_pmd);
            CHECK(t != NULL);
            CHECK_EQ(d, want_depth);
            CHECK_EQ(staged, from_section);   /* taken from the section, not built */
            const bool want_shm = from_section && attach_pmd == 1;
            CHECK_EQ(from_shm, want_shm);
            const size_t n = (size_t)(FMI_search::seed_jump_shm_section_bytes(d)
                                      - (int64_t)sizeof(bwa_shm_seed_jump_meta_t));
            CHECK_EQ(std::memcmp(t, ref_jump_copy, n), 0);
        }
        if (env_depth) unsetenv("BWA3_BWTSEED_JUMP");
    };
    attached_jump(NULL, ref_jd, true);
    CHECK(ref_jd > 2);   /* a shallower depth exists (phiX: 5) */
    const std::string shallower = std::to_string(ref_jd - 1);
    attached_jump(shallower.c_str(), ref_jd - 1, true);
    {
        const int sfd = shm_open(segment, O_RDWR, 0);
        CHECK(sfd >= 0);
        size_t slen = 0, smap = 0;
        uint8_t *seg = bwa_shm_attach(prefix, &slen, &smap);
        CHECK(seg != NULL);
        uint64_t joff = 0, jsz = 0;
        CHECK_EQ(bwa_shm_section_find(seg, BWA_SHM_SEC_SEED_JUMP, &joff, &jsz), 0);
        bwa_shm_detach(seg, smap);
        uint8_t *rw = (uint8_t *)mmap(NULL, smap, PROT_READ | PROT_WRITE, MAP_SHARED, sfd, 0);
        CHECK(rw != MAP_FAILED);
        uint64_t tag = 0;
        std::memcpy(&tag, rw + joff, sizeof tag);
        CHECK_EQ(tag, BWA_SHM_SEED_JUMP_TAG);
        std::memset(rw + joff, 0, sizeof tag);
        attached_jump(NULL, ref_jd, false);
        std::memcpy(rw + joff, &tag, sizeof tag);
        CHECK_EQ(munmap(rw, smap), 0);
        CHECK_EQ(close(sfd), 0);
    }
    attached_jump(NULL, ref_jd, true);
    std::free(ref_jump_copy);
    std::printf("shm_pack_round_trip_test: attached seed jump table OK\n");

    /* The allow_shm=false checks run in a child: a failed CHECK aborts it, and this process
     * still destroys the staged fixture (the basename collision stays live until the child
     * ends) before failing. */
    std::fflush(nullptr);
    const pid_t checker = fork();
    if (checker == 0) {
        {
            FMI_search shared(prefix);
            shared.load_index(/*load_pac=*/true, /*n_threads=*/1, /*build_seed_jump=*/false);
            CHECK(shared.shm_attached_base() != NULL);
        }
        for (int load_pac = 0; load_pac <= 1; ++load_pac) {
            // Private temporary indexes must use their own disk bytes even when
            // another index with the same basename is staged on this host.
            FMI_search disk(collide_prefix.c_str());
            disk.load_index(load_pac, /*n_threads=*/1, /*build_seed_jump=*/false,
                            BWAMEM_HUGETLB_OFF, /*allow_shm=*/false);
            CHECK(disk.shm_attached_base() == NULL);
            CHECK((disk.idx->pac != NULL) == load_pac);
            CHECK_EQ(disk.reference_seq_len, disk_len);
            CHECK_EQ(disk.cp_occ_size_bytes(), (int64_t)checkpoint_bytes);
            CHECK_EQ(std::memcmp(disk.cp_occ_data(), expected_checkpoints.data(), checkpoint_bytes), 0);
            for (int i = 0; i < 5; ++i) CHECK_EQ(disk.count_data()[i], disk_counts[i] + 1);
            // The SA samples too: a hybrid load could take them from the staged index.
            CHECK_EQ(disk.sentinel_index, disk_sentinel);
            CHECK_EQ(disk.sa_sample_count(), (int64_t)disk_samples);
            const int disk_hi_log2 = FMI_search::sa_hi_log2_for(disk.reference_seq_len);
            for (size_t i = 0; i < disk_samples; ++i)
                CHECK_EQ(packed_at((const uint8_t *)disk.sa_hi_data(), disk_hi_log2, (int64_t)i),
                         (int64_t)expected_sa_ms[i]);
            CHECK_EQ(std::memcmp(disk.sa_ls_word_data(), expected_sa_ls, 4 * disk_samples), 0);
            CHECK_EQ(disk.idx->bns->n_seqs, 1);
            CHECK(std::strcmp(disk.idx->bns->anns[0].name, "different") == 0);
            if (load_pac) CHECK_EQ(std::memcmp(disk.idx->pac, expected_pac.data(), expected_pac.size()), 0);
        }
        std::fflush(nullptr);
        _exit(0);
    }
    int checker_status = 0;
    pid_t waited = -1;
    if (checker > 0)
        do waited = waitpid(checker, &checker_status, 0); while (waited < 0 && errno == EINTR);
    CHECK_EQ(bwa_shm_destroy(), 0);
    CHECK(checker > 0);
    CHECK_EQ(waited, checker);
    CHECK(WIFEXITED(checker_status));
    CHECK_EQ(WEXITSTATUS(checker_status), 0);
    errno = 0;
    const int leftover_fd = shm_open(segment, O_RDONLY, 0);
    const int leftover_errno = errno;
    if (leftover_fd >= 0) close(leftover_fd);
    CHECK(leftover_fd < 0);
    CHECK_EQ(leftover_errno, ENOENT);
    CHECK_EQ(bwa_shm_test(prefix), 0);

    std::printf("shm_pack_round_trip_test: OK\n");
    return 0;
}
