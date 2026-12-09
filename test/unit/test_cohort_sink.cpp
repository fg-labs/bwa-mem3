// test/unit/test_cohort_sink.cpp
//
// The cohort sink (src/cohort_sink.h): a write-only FILE whose text is kept in
// memory and handed over, a batch at a time, by cohort_sink_cut.
//
// The oracle is independent of the code under test: every byte written is also
// appended to a std::string, and each cut must equal the bytes written between
// it and the cut before, read straight from the buffers of the text it returns.

#include "doctest/doctest.h"
#include "../../src/cohort_sink.h"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {

// The text a cut returned, from its buffers; checks that none is empty or
// longer than the sink's buffer size.
std::string flatten(const text_chunks_t &t, size_t chunk_bytes)
{
    std::string s;
    size_t n_bad = 0;
    for (size_t i = 0; i < t.n_chunks(); ++i) {
        const text_chunks_t::chunk_t &c = t.chunk(i);
        n_bad += c.len == 0 || c.len > chunk_bytes;
        s.append(c.data, c.len);
    }
    CHECK(n_bad == 0);
    CHECK(s.size() == t.size());
    return s;
}

enum buffering_t { BUF_DEFAULT, BUF_1M, BUF_SMALL, BUF_LINE, BUF_NONE };

const char *buffering_name(buffering_t b)
{
    switch (b) {
    case BUF_DEFAULT: return "stdio default";
    case BUF_1M:      return "1 MiB setvbuf";
    case BUF_SMALL:   return "4 KiB setvbuf";
    case BUF_LINE:    return "4 KiB line-buffered setvbuf";
    default:          return "unbuffered";
    }
}

// glibc and macOS report a short count from the sink at the stdio call that
// passed the bytes on (the stream's error flag, fflush == EOF). musl does not:
// a short count from a cookie stream's write sets no error there, and only
// fclose and the cut report the failure. Elsewhere only those are checked.
#if defined(__GLIBC__) || defined(__APPLE__)
const bool k_stdio_reports_short_write = true;
#else
const bool k_stdio_reports_short_write = false;
#endif

// Write random amounts with fwrite and fputs, cutting at random points, and
// check every cut against the bytes written since the one before. `big` is the
// largest single write (some writes are larger than the stdio buffer and the
// sink's buffers, so they go around the one and across the other). Some bytes
// are newlines, which flush a line-buffered stream from inside the write. After
// the last cut the stream is closed with bytes still buffered; a cut after
// fclose must hold them, and the sink no longer gives out the stream.
void run_random_cuts(buffering_t buffering, size_t chunk_bytes, size_t n_writes, size_t big, uint32_t seed)
{
    const std::string mode = buffering_name(buffering);
    CAPTURE(mode);
    CAPTURE(chunk_bytes);
    CAPTURE(seed);
    std::mt19937 rng(seed);
    cohort_sink_t *s = cohort_sink_new(chunk_bytes);
    REQUIRE(s != NULL);
    FILE *fp = cohort_sink_stream(s);
    REQUIRE(fp != NULL);
    CHECK(fileno(fp) == -1);
    std::vector<char> vbuf;
    if (buffering == BUF_1M || buffering == BUF_SMALL || buffering == BUF_LINE) {
        vbuf.resize(buffering == BUF_1M ? (1u << 20) : 4096u);
        REQUIRE(setvbuf(fp, vbuf.data(), buffering == BUF_LINE ? _IOLBF : _IOFBF, vbuf.size()) == 0);
    } else if (buffering == BUF_NONE) {
        REQUIRE(setvbuf(fp, NULL, _IONBF, 0) == 0);
    }

    std::string written;
    size_t last_cut = 0, n_nonempty_cuts = 0;
    text_chunks_t out;
    REQUIRE(out.append_copy("stale", 5));   // a cut replaces what `out` held
    for (size_t w = 0; w < n_writes; ++w) {
        const size_t len = (rng() % 16 == 0) ? 1 + rng() % big : rng() % 300;
        std::string piece(len, '\0');
        for (char &c : piece) c = rng() % 50 == 0 ? '\n' : (char)('!' + rng() % 90);   // no NUL
        if (rng() % 2) {
            REQUIRE(fwrite(piece.data(), 1, piece.size(), fp) == piece.size());
        } else {
            REQUIRE(fputs(piece.c_str(), fp) >= 0);
        }
        written += piece;
        if (rng() % 8 == 0) {
            REQUIRE(cohort_sink_cut(s, &out) == 0);
            CHECK(flatten(out, chunk_bytes) == written.substr(last_cut));
            n_nonempty_cuts += out.size() > 0;
            last_cut = written.size();
        }
    }
    CHECK(n_nonempty_cuts >= 2);   // the loop cut mid-stream, not only at the end

    // Bytes still in the stdio buffer at fclose go to the sink.
    REQUIRE(fputs("tail\n", fp) >= 0);
    written += "tail\n";
    REQUIRE(fclose(fp) == 0);
    CHECK(cohort_sink_stream(s) == NULL);
    REQUIRE(cohort_sink_cut(s, &out) == 0);
    CHECK(flatten(out, chunk_bytes) == written.substr(last_cut));
    REQUIRE(cohort_sink_cut(s, &out) == 0);
    CHECK(out.size() == 0);
    cohort_sink_free(s);
}

// Lets every allocation the sink makes succeed again when a case ends, also
// when a check in it fails.
struct faults_off {
    faults_off() { reset(); }
    ~faults_off() { reset(); }
    static void reset()
    {
        for (int i = 0; i < COHORT_SINK_N_SITES; ++i) cohort_sink_test_fail_after((cohort_sink_site_t)i, -1);
    }
};

} // namespace

TEST_SUITE("unit/cohort_sink")
{
    const buffering_t k_modes[] = {BUF_DEFAULT, BUF_1M, BUF_SMALL, BUF_LINE, BUF_NONE};

    TEST_CASE("each cut holds exactly the bytes written since the cut before, through any stdio buffer")
    {
        uint32_t seed = 1;
        for (buffering_t b : k_modes)
            run_random_cuts(b, 7, 200, 2000, seed++);   // writes cross many sink buffers
    }

    TEST_CASE("each cut holds exactly the bytes written since the cut before, with 4 KiB sink buffers")
    {
        uint32_t seed = 11;
        for (buffering_t b : k_modes)
            run_random_cuts(b, 4096, 300, 20000, seed++);   // writes larger than the 4 KiB setvbuf buffer
    }

    TEST_CASE("writes larger than the stdio buffer and the sink's buffers come through whole")
    {
        // 1 MiB sink buffers behind a 1 MiB full stdio buffer; writes up to
        // 1.5 MiB go around the stdio buffer and across a sink buffer.
        run_random_cuts(BUF_1M, 1u << 20, 60, (3u << 20) / 2, 101);
        run_random_cuts(BUF_DEFAULT, 1u << 20, 60, (3u << 20) / 2, 102);
    }

    TEST_CASE("one-byte sink buffers")
    {
        run_random_cuts(BUF_DEFAULT, 1, 80, 600, 201);
        run_random_cuts(BUF_NONE, 1, 80, 600, 202);
    }

    TEST_CASE("the default buffer size")
    {
        run_random_cuts(BUF_1M, COHORT_SINK_CHUNK_DEFAULT, 200, 4000, 301);
    }

    TEST_CASE("a cut with nothing written is empty")
    {
        cohort_sink_t *s = cohort_sink_new(64);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        text_chunks_t out;
        REQUIRE(out.append_copy("stale", 5));
        REQUIRE(cohort_sink_cut(s, &out) == 0);
        CHECK(out.size() == 0);
        CHECK(out.n_chunks() == 0);

        REQUIRE(fputs("abc", fp) >= 0);
        REQUIRE(cohort_sink_cut(s, &out) == 0);
        CHECK(flatten(out, 64) == "abc");
        REQUIRE(cohort_sink_cut(s, &out) == 0);   // straight after a cut
        CHECK(out.size() == 0);
        CHECK(out.n_chunks() == 0);
        CHECK(fflush(fp) == 0);
        REQUIRE(cohort_sink_cut(s, &out) == 0);   // a flush with nothing buffered
        CHECK(out.size() == 0);
        REQUIRE(fclose(fp) == 0);
        CHECK(cohort_sink_stream(s) == NULL);     // not the freed FILE
        REQUIRE(cohort_sink_cut(s, &out) == 0);   // after fclose
        CHECK(out.size() == 0);
        cohort_sink_free(s);
    }

    TEST_CASE("a failed buffer allocation fails the unbuffered write, and every later write and cut")
    {
        // Two 16-byte buffers, then failure: a 100-byte write is taken in part.
        faults_off guard;
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, 2);
        cohort_sink_t *s = cohort_sink_new(16);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(setvbuf(fp, NULL, _IONBF, 0) == 0);
        const std::string piece(100, 'x');
        errno = 0;
        const size_t n = fwrite(piece.data(), 1, piece.size(), fp);
        const int e = errno;
        CHECK(n < piece.size());
        CHECK(e == ENOMEM);
        if (k_stdio_reports_short_write) CHECK(ferror(fp) != 0);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 3);   // the third one failed

        text_chunks_t out;
        REQUIRE(out.append_copy("stale", 5));
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        CHECK(out.size() == 0);   // the 32 bytes taken are not handed over with a hole after them
        CHECK(out.n_chunks() == 0);

        // Later writes fail even with memory to spare: their bytes would follow the hole.
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, -1);
        clearerr(fp);
        CHECK(fwrite("y", 1, 1, fp) == 0);
        if (k_stdio_reports_short_write) CHECK(ferror(fp) != 0);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 0);
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        CHECK(out.size() == 0);
        CHECK(fclose(fp) == EOF);
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        cohort_sink_free(s);
    }

    TEST_CASE("a failed buffer allocation behind a stdio buffer fails fflush and fclose")
    {
        // No buffer at all: the first byte the sink is given cannot be stored.
        faults_off guard;
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, 0);
        cohort_sink_t *s = cohort_sink_new(64);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(fputs("buffered by stdio\n", fp) >= 0);   // not yet passed to the sink
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 0);
        errno = 0;
        const int flushed = fflush(fp);   // passes the bytes to the sink on every C library
        const int e = errno;
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 1);
        if (k_stdio_reports_short_write) {
            CHECK(flushed == EOF);
            CHECK(e == ENOMEM);
            CHECK(ferror(fp) != 0);
        }
        text_chunks_t out;
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        CHECK(out.size() == 0);
        CHECK(fclose(fp) == EOF);
        cohort_sink_free(s);

        // The failure shows first at fclose, which flushes the last bytes.
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, 0);
        s = cohort_sink_new(64);
        REQUIRE(s != NULL);
        fp = cohort_sink_stream(s);
        REQUIRE(fputs("buffered by stdio\n", fp) >= 0);
        CHECK(fclose(fp) == EOF);
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        cohort_sink_free(s);
    }

    TEST_CASE("no room to list a full buffer fails the write, and the buffer is freed once")
    {
        // The first full 16-byte buffer is listed, the second cannot be: a
        // 100-byte write is taken in part, and the unlisted buffer stays the
        // sink's until the cut frees it (a double free or a leak shows under
        // the sanitizers).
        faults_off guard;
        cohort_sink_test_fail_after(COHORT_SINK_SITE_LIST, 1);
        cohort_sink_t *s = cohort_sink_new(16);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(setvbuf(fp, NULL, _IONBF, 0) == 0);
        const std::string piece(100, 'x');
        errno = 0;
        const size_t n = fwrite(piece.data(), 1, piece.size(), fp);
        const int e = errno;
        CHECK(n < piece.size());
        CHECK(e == ENOMEM);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_LIST) == 2);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_LIST, -1);
        CHECK(fwrite("y", 1, 1, fp) == 0);   // later writes fail with room to spare
        text_chunks_t out;
        REQUIRE(out.append_copy("stale", 5));
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        CHECK(out.size() == 0);
        CHECK(out.n_chunks() == 0);
        CHECK(fclose(fp) == EOF);
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        cohort_sink_free(s);
    }

    TEST_CASE("no room to list a cut's last buffer fails that cut, and every later write and cut")
    {
        faults_off guard;
        cohort_sink_t *s = cohort_sink_new(64);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(fputs("abc", fp) >= 0);
        text_chunks_t out;
        REQUIRE(cohort_sink_cut(s, &out) == 0);
        CHECK(flatten(out, 64) == "abc");

        REQUIRE(fputs("def", fp) >= 0);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_LIST, 0);
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);   // not "def" without its buffer, nor ""
        CHECK(out.size() == 0);
        CHECK(out.n_chunks() == 0);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_LIST, -1);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, -1);
        REQUIRE(fputs("g", fp) >= 0);
        const int flushed = fflush(fp);
        if (k_stdio_reports_short_write) CHECK(flushed == EOF);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 0);   // "g" would follow the lost bytes
        CHECK(cohort_sink_cut(s, &out) == ENOMEM);
        CHECK(fclose(fp) == EOF);
        cohort_sink_free(s);
    }

    TEST_CASE("a cut whose shrink fails hands over the buffer at its full size")
    {
        faults_off guard;
        cohort_sink_t *s = cohort_sink_new(64);
        REQUIRE(s != NULL);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(fputs("ten bytes!", fp) >= 0);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_SHRINK, 0);
        text_chunks_t out;
        REQUIRE(cohort_sink_cut(s, &out) == 0);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_SHRINK) == 1);
        CHECK(flatten(out, 64) == "ten bytes!");
        cohort_sink_test_fail_after(COHORT_SINK_SITE_SHRINK, -1);
        REQUIRE(fputs("more", fp) >= 0);   // the sink goes on as before
        REQUIRE(fclose(fp) == 0);
        REQUIRE(cohort_sink_cut(s, &out) == 0);
        CHECK(flatten(out, 64) == "more");
        cohort_sink_free(s);
    }

    TEST_CASE("freeing a sink whose stream is open closes it, with its text uncut")
    {
        faults_off guard;
        const int open_before = cohort_sink_test_open_streams();
        cohort_sink_t *s = cohort_sink_new(8);
        REQUIRE(s != NULL);
        CHECK(cohort_sink_test_open_streams() == open_before + 1);
        FILE *fp = cohort_sink_stream(s);
        REQUIRE(fputs("written and never cut, across several buffers\n", fp) >= 0);
        REQUIRE(fflush(fp) == 0);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_CHUNK, -1);   // restart the count
        REQUIRE(fputs("still in the stdio buffer\n", fp) >= 0);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) == 0);   // still in stdio's buffer
        // Must not leave the FILE open and pointing at freed memory: closing it
        // flushes the buffered bytes into the sink before the sink is freed.
        cohort_sink_free(s);
        CHECK(cohort_sink_test_open_streams() == open_before);   // closed, not only flushed
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_CHUNK) > 0);
    }

    TEST_CASE("cuts on another thread while one thread writes lose and repeat no byte")
    {
        // The writer's stream is unbuffered, so every write reaches the sink's
        // buffers while the other thread cuts. A cut must hold the stream's lock
        // from its flush to the handover; otherwise a write that lands in between
        // races with the handover of the buffers it is filling, and the cuts
        // lose or repeat bytes or the process crashes. One-byte sink buffers make
        // each cut hand over (and free) many buffers, which widens that window.
        // A race shows only on some interleavings, so rounds repeat for ~40 ms.
        // Halfway through, the writer waits for a cut, so every round cuts while
        // the stream is being written: at least half the text is handed over
        // before the writer finishes.
        const size_t k_chunk = 1;
        const auto t_end = std::chrono::steady_clock::now() + std::chrono::milliseconds(40);
        size_t n_rounds = 0;
        uint32_t seed = 401;
        do {
            CAPTURE(n_rounds);
            cohort_sink_t *s = cohort_sink_new(k_chunk);
            REQUIRE(s != NULL);
            FILE *fp = cohort_sink_stream(s);
            REQUIRE(setvbuf(fp, NULL, _IONBF, 0) == 0);
            std::string written;
            std::mt19937 rng(seed++);
            while (written.size() < 50000) written += (char)('!' + rng() % 90);
            std::atomic<bool> halfway(false), cut_seen(false), done(false);
            size_t n_short = 0;
            std::thread writer([&] {
                std::mt19937 wr(seed);
                for (size_t at = 0; at < written.size();) {
                    if (at >= written.size() / 2 && !halfway.load()) {
                        halfway = true;
                        while (!cut_seen.load()) std::this_thread::yield();
                    }
                    const size_t len = std::min<size_t>(1 + wr() % 8, written.size() - at);
                    n_short += fwrite(written.data() + at, 1, len, fp) != len;
                    at += len;
                }
                done = true;
            });
            std::string got;
            text_chunks_t out;
            size_t n_bad = 0;
            while (!done.load()) {
                const bool after_halfway = halfway.load();
                n_bad += cohort_sink_cut(s, &out) != 0;
                got += flatten(out, k_chunk);
                if (after_halfway) cut_seen = true;
            }
            const size_t got_while_writing = got.size();
            writer.join();
            REQUIRE(fclose(fp) == 0);
            REQUIRE(cohort_sink_cut(s, &out) == 0);
            got += flatten(out, k_chunk);
            cohort_sink_free(s);
            REQUIRE(n_short == 0);
            REQUIRE(n_bad == 0);
            REQUIRE(got == written);
            CHECK(got_while_writing >= written.size() / 2);
            ++n_rounds;
        } while (n_rounds < 2 || std::chrono::steady_clock::now() < t_end);
    }

    TEST_CASE("a sink is refused with zero-byte buffers, or when it or its stream cannot be made")
    {
        faults_off guard;
        errno = 0;
        CHECK(cohort_sink_new(0) == NULL);
        CHECK(errno == EINVAL);

        const int open_before = cohort_sink_test_open_streams();
        cohort_sink_test_fail_after(COHORT_SINK_SITE_SINK, 0);
        errno = 0;
        CHECK(cohort_sink_new(64) == NULL);
        CHECK(errno == ENOMEM);
        cohort_sink_test_fail_after(COHORT_SINK_SITE_SINK, -1);

        // The stream's open fails and sets no errno: the sink reports ENOMEM,
        // not a stale errno from an earlier call.
        cohort_sink_test_fail_after(COHORT_SINK_SITE_STREAM, 0);
        errno = EBADF;
        CHECK(cohort_sink_new(64) == NULL);
        CHECK(errno == ENOMEM);
        CHECK(cohort_sink_test_attempts(COHORT_SINK_SITE_STREAM) == 1);
        CHECK(cohort_sink_test_open_streams() == open_before);
        cohort_sink_free(NULL);
    }
}
