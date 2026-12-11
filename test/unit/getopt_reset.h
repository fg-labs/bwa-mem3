// A full getopt reset for unit tests that parse an argv in-process more than once (bwa_index,
// main_aln and the like, each called many times from one test binary).
//
// `optind = 1` alone is not a full reset on glibc: getopt keeps its own state between calls,
// including a pointer (`__nextchar`) into the previous argv when that parse ended on a flag without
// an argument. The tests free each argv once the call returns, so the next parse can resume from
// that stale pointer and read freed memory as a cluster of short options. glibc (and musl)
// reinitialize all of their state only when optind is 0. BSD and macOS keep the same pointer as a
// static `place`, which is cleared by `optreset = 1` together with `optind = 1`.
#ifndef BWA_MEM3_TEST_GETOPT_RESET_H
#define BWA_MEM3_TEST_GETOPT_RESET_H

#include <getopt.h>
#include <unistd.h>

namespace bwa_tests {

inline void reset_getopt()
{
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
    optind = 1;
#else
    optind = 0;
#endif
}

} // namespace bwa_tests

#endif // BWA_MEM3_TEST_GETOPT_RESET_H
