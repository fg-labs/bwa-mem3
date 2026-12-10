// test/unit/test_meth_text_buffer.cpp — meth_bam_writer_set_text_buffer is applied.
//
// The --meth SAM text writer takes the BWA_MEM3_OUT_BUFFER size as its htslib
// output buffer. The regression scripts check that the output bytes do not change
// with the size, which a buffer that is never applied also passes. Here the file
// on disk shows it: with a 1 MiB buffer, records totalling a few hundred KiB
// stay buffered until close (the header is flushed as it is written); with a
// 64 KiB one, less than 64 KiB but
// more than htslib's own buffer (the file's st_blksize, 4 KiB on most local file
// systems) is still unwritten before close, so the size given is the one used.

// htslib headers first: they share the KSTRING_H include guard with
// bwa-mem3's kstring.h.
#include "htslib/kstring.h"
#include "htslib/sam.h"

#include "doctest/doctest.h"
#include "mem_record_fixture.h"
#include "temp_dir.h"

#include "meth_bam.h"

#include <sys/stat.h>

#include <cstdint>
#include <string>

namespace {

long long file_size(const std::string &path) {
    struct stat st;
    REQUIRE(stat(path.c_str(), &st) == 0);
    return (long long)st.st_size;
}

long long file_blksize(const std::string &path) {
    struct stat st;
    REQUIRE(stat(path.c_str(), &st) == 0);
    return (long long)st.st_blksize;
}

// Writes n unmapped 150-base records to w and returns their SAM text bytes, about
// 330 each.
long long write_records(meth_bam_writer_t *w, int n) {
    const std::string bases(150, 'A');
    const std::string qual(150, 30);
    bam1_t *b = bam_init1();
    REQUIRE(b != NULL);
    long long bytes = 0;
    for (int i = 0; i < n; ++i) {
        const std::string name = "read" + std::to_string(i);
        REQUIRE(bam_set1(b, name.size(), name.c_str(), BAM_FUNMAP, -1, -1, 0, 0, NULL, -1, -1, 0,
                         bases.size(), bases.c_str(), qual.c_str(), 0) >= 0);
        REQUIRE(meth_bam_writer_write(w, b) == 0);
        bytes += (long long)(name.size() + bases.size() * 2 + 16);
    }
    bam_destroy1(b);
    return bytes;
}

}  // namespace

TEST_CASE("meth_bam_writer_set_text_buffer: SAM text is held in the buffer it sets"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::RecordRef ref;
    bwa_tests::TempDir dir;
    const long kMid = 65536;
    for (const long buffer : {0L, kMid, 1L << 20}) {
        CAPTURE(buffer);
        const std::string path = dir.file("out" + std::to_string(buffer) + ".sam");
        meth_bam_writer_t *w = meth_bam_writer_open(path.c_str(), &ref.bns, NULL, NULL, NULL, NULL,
                                                    /*bam*/ 0, 0, 0);
        REQUIRE(w != NULL);
        meth_bam_writer_set_text_buffer(w, buffer);
        const long long header = file_size(path);  // sam_hdr_write flushes it
        const long long text = write_records(w, 1000);
        REQUIRE(text > 300000);
        const long long before_close = file_size(path);
        const long long blk = file_blksize(path);
        REQUIRE(meth_bam_writer_close(w) == 0);
        const long long total = file_size(path);
        CHECK(total >= header + text);
        const long long unwritten = total - before_close;
        CAPTURE(blk); CAPTURE(header); CAPTURE(total); CAPTURE(before_close);
        if (buffer == 0) {
            // htslib's own buffer, written as it fills (a check of the test itself)
            if (blk < text / 2) CHECK(unwritten <= blk);
        } else if (buffer == kMid) {
            CHECK(unwritten <= kMid);                    // not a larger buffer
            if (blk < kMid / 2) CHECK(unwritten > blk);  // not htslib's own
        } else {
            CHECK(before_close == header);  // every record in the 1 MiB buffer
        }
    }
}
