// test/framework/cigar_band_trace.h
//
// BandTrace: observes which band bwa_gen_cigar3 / bwa_gen_cigar4 ran the global DP at, from their
// -v 4 trace, so a unit test can tell the no-DP path (no trace) from a DP at a given band.

#ifndef BWA_TESTS_CIGAR_BAND_TRACE_H
#define BWA_TESTS_CIGAR_BAND_TRACE_H

#include <fcntl.h>
#include <sys/types.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <string>

#include "doctest/doctest.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include "bwa.h"   // bwa_verbose

namespace bwa_tests {

// Captures bwa_gen_cigar3's (or bwa_gen_cigar4's) -v 4 trace: band(fn) runs fn with bwa_verbose
// at 4 and stderr redirected to one already-unlinked temporary file (anon_temp_fd, under TMPDIR),
// and returns the band from its "* Global bandwidth: <w>" line, or -1 when it printed none
// (no DP ran). It fails the test, rather than return -1, when the trace was lost: stderr did not
// flush, the file could not be read back, or the DP ran but skipped its dump ("* Global alignment
// dump skipped"). A guard restores stderr and bwa_verbose even if fn throws.
class BandTrace {
  public:
    BandTrace()
    {
        fd_ = anon_temp_fd("cert_band_trace");
        REQUIRE(fd_ >= 0);
    }
    ~BandTrace() { if (fd_ >= 0) close(fd_); }

    template <class F>
    int band(F fn)
    {
        REQUIRE(ftruncate(fd_, 0) == 0);
        REQUIRE(lseek(fd_, 0, SEEK_SET) == 0);   // the redirected stderr shares this offset
        fflush(stderr);
        {
            Redirect r(fd_);
            fn();
            REQUIRE(fflush(stderr) == 0);
        }
        std::string out;
        char buf[4096];
        ssize_t got;
        for (off_t off = 0; (got = pread(fd_, buf, sizeof buf, off)) > 0; off += got) out.append(buf, (size_t) got);
        REQUIRE(got == 0);   // stopped at the end of the trace, not on a read error
        REQUIRE(out.find("* Global alignment dump skipped") == std::string::npos);
        int band = -1;
        const std::string key = "* Global bandwidth: ";
        const size_t at = out.find(key);
        if (at != std::string::npos) band = atoi(out.c_str() + at + key.size());
        return band;
    }

  private:
    struct Redirect {   // stderr -> fd and bwa_verbose 4 for its lifetime
        StderrRedirect redirect;
        int saved_verbose;
        explicit Redirect(int fd) : redirect(fd), saved_verbose(bwa_verbose) { bwa_verbose = 4; }
        ~Redirect() { bwa_verbose = saved_verbose; }
    };
    int fd_ = -1;
};

}  // namespace bwa_tests

#endif  // BWA_TESTS_CIGAR_BAND_TRACE_H
