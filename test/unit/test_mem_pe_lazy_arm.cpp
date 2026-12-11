// Unit tests for the lazy rescue score2 chunk bracket (mem_pe_lazy_begin / mem_pe_lazy_flush).
//
// mem_matesw_batch_pre plans a banded rescue parent lazily (score2 left pending) only while the
// thread is armed, i.e. between mem_pe_lazy_begin and mem_pe_lazy_flush. worker_sam is the only
// caller that brackets a chunk that way, so an external driver of the public pre / batch / post
// (or resolve) sequence never sees a pending csub and never needs a lazy object.

#include "doctest/doctest.h"

#include "alt_lift.h"
#include "bwamem.h"
#include "rescue_band.h"

#include <cstdlib>
#include <thread>

namespace {

struct Opt {
    mem_opt_t *o = mem_opt_init();
    ~Opt() { free(o); }
    Opt() = default;
    Opt(const Opt &) = delete;
    Opt &operator=(const Opt &) = delete;
};

void flush_empty(mem_pe_lazy_t *lz, const mem_opt_t *opt)
{
    /* Nothing deferred: the flush only disarms (no buffer is read). */
    mem_pe_lazy_flush(lz, opt, NULL, NULL, NULL, NULL, 0, NULL, 0, 0, 0);
}

} // namespace

TEST_SUITE_BEGIN("unit/rescue_lazy");

TEST_CASE("mem_pe_lazy_begin: a thread is armed only inside a begun chunk")
{
    Opt opt;
    if (!mem_pe_lazy_on(opt.o)) {
        MESSAGE("skipped: lazy score2 is off in this environment (BWA3_RESCUE_LAZY=0)");
        return;
    }
    CHECK_FALSE(mem_pe_lazy_armed());
    mem_pe_lazy_t *lz = mem_pe_lazy_begin(opt.o);
    REQUIRE(lz != NULL);
    CHECK(mem_pe_lazy_armed());
    /* Per thread: another thread is not armed by this one's chunk. */
    bool other = true;
    std::thread([&] { other = mem_pe_lazy_armed(); }).join();
    CHECK_FALSE(other);
    flush_empty(lz, opt.o);
    CHECK_FALSE(mem_pe_lazy_armed());
    /* A second chunk on the same thread begins cleanly after the flush. */
    lz = mem_pe_lazy_begin(opt.o);
    REQUIRE(lz != NULL);
    CHECK(mem_pe_lazy_armed());
    flush_empty(lz, opt.o);
    CHECK_FALSE(mem_pe_lazy_armed());
}

// rb_lazy_s2_ok: lazy score2 is off at an insertion gap open of 0 and unchanged at any other gap
// open, a deletion open of 0 included. Before ksw_align2 was made exact at o_ins 0 (#883,
// test_ksw_open0_lazy_f.cpp) lazy score2 there aborted in mem_pe_lazy_score2_one ("ksw_align2
// disagrees with the banded result") where the score differed, and changed csub (MAPQ, XS) where
// only score2 did; the gate stays until lazy score2 at o_ins 0 is validated on its own.
TEST_CASE("mem_pe_lazy_on is off at insertion gap open 0")
{
    CHECK_FALSE(rb_lazy_s2_ok(0));
    CHECK(rb_lazy_s2_ok(1));
    Opt opt;   // the defaults, -O 6,6
    if (!mem_pe_lazy_on(opt.o)) {
        MESSAGE("skipped: lazy score2 is off in this environment (BWA3_RESCUE_LAZY=0)");
        return;
    }
    opt.o->o_ins = 0;
    CHECK_FALSE(mem_pe_lazy_on(opt.o));
    mem_pe_lazy_t *lz = mem_pe_lazy_begin(opt.o);
    CHECK(lz == NULL);
    if (lz) flush_empty(lz, opt.o);   // disarm, so a failure here does not leak into later cases
    opt.o->o_ins = 6;
    opt.o->o_del = 0;
    CHECK(mem_pe_lazy_on(opt.o));
}

TEST_CASE("mem_pe_lazy_begin: --meth never arms")
{
    Opt opt;
    opt.o->meth_mode = 1;
    CHECK_FALSE(mem_pe_lazy_on(opt.o));
    CHECK(mem_pe_lazy_begin(opt.o) == NULL);
    CHECK_FALSE(mem_pe_lazy_armed());
}

// The trace-on branch needs BWAMEM3_ALT_PROJECT_TRACE set before the process first reads it (a
// cached static), so the alttrace leg of rescue_lazy_identity.sh covers it; this case runs with
// the trace off, as the unit binary always does.
TEST_CASE("mem_pe_lazy_begin: --alt-project arms lazy with its developer trace off")
{
    Opt plain;
    if (!mem_pe_lazy_on(plain.o)) {
        MESSAGE("skipped: lazy score2 is off in this environment (BWA3_RESCUE_LAZY=0)");
        return;
    }
    if (mem_alt_trace_on()) {
        MESSAGE("skipped: BWAMEM3_ALT_PROJECT_TRACE is set, which keeps --alt-project eager");
        return;
    }
    Opt opt;
    opt.o->alt_lift = reinterpret_cast<const struct alt_lift_t *>(&opt);   // only tested for NULL
    CHECK(mem_pe_lazy_on(opt.o));
    mem_pe_lazy_t *lz = mem_pe_lazy_begin(opt.o);
    CHECK(lz != NULL);
    if (lz) flush_empty(lz, opt.o);
    CHECK_FALSE(mem_pe_lazy_armed());
}

TEST_CASE("mem_alt_primary_demoted_unmark: undoes this thread's count and the total")
{
    const long g0 = mem_alt_primary_demoted(), t0 = mem_alt_primary_demoted_thread();
    mem_alt_primary_demoted_unmark(0);
    CHECK(mem_alt_primary_demoted() == g0);
    mem_alt_primary_demoted_unmark(-2);   // as if two records were counted
    CHECK(mem_alt_primary_demoted() == g0 + 2);
    CHECK(mem_alt_primary_demoted_thread() == t0 + 2);
    mem_alt_primary_demoted_unmark(2);    // and then discarded
    CHECK(mem_alt_primary_demoted() == g0);
    CHECK(mem_alt_primary_demoted_thread() == t0);
}

TEST_CASE("mem_csub: a pending read is noted outside the quiet guard and not inside it")
{
    mem_alnreg_t r{};
    r.csub = MEM_CSUB_PENDING(7);
    size_t n0 = 0;
    mem_pe_lazy_noted(&n0);
    CHECK(mem_csub(&r) == -1);
    size_t n1 = 0;
    const int32_t *noted = mem_pe_lazy_noted(&n1);
    REQUIRE(n1 == n0 + 1);
    CHECK(noted[n1 - 1] == 7);
    {
        const mem_csub_quiet_scope quiet;
        CHECK(mem_csub(&r) == -1);
    }
    size_t n2 = 0;
    mem_pe_lazy_noted(&n2);
    CHECK(n2 == n1);
    /* Clear what this test noted, as the chunk's flush would. */
    Opt opt;
    if (mem_pe_lazy_on(opt.o)) {
        mem_pe_lazy_t *lz = mem_pe_lazy_begin(opt.o);
        mem_pe_lazy_flush(lz, opt.o, NULL, NULL, NULL, NULL, 0, NULL, 0, 0, 0);
        size_t n3 = 1;
        mem_pe_lazy_noted(&n3);
        CHECK(n3 == 0);
    }
}

TEST_SUITE_END();
