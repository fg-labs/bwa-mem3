#!/usr/bin/env bash
# test/regression/rescue_prune_identity.sh
#
# Exact mate-rescue pruning (src/rescue_prune.h, wired in mem_matesw_batch_pre /
# _post), the banded rescue DP built on it (src/rescue_band.h) and the skipped
# or incremental post-rescue dedup (mem_matesw_batch_post) must leave the
# alignment output byte-identical to the full-window rescue with every dedup
# run. Every leg is the SAME binary; only the escape hatches differ:
#
#   REF_ENV (below): every BWA3_RESCUE_* shortcut off
#                        -> every rescue window computed in full by kswv with its
#                           original cell and its original forms (USQADD and
#                           ROWPAIR off on NEON and the x86 FScan bodies that have
#                           them, LAZYQE off on NEON), and every post-rescue dedup
#                           run in full (reference; every other leg runs the defaults)
#   BWA3_RESCUE_PRUNE=0 BWA3_RESCUE_BAND=0
#                        -> as the reference, but a dedup proven to be a no-op is
#                           skipped and a one-record insert done in O(n)
#   BWA3_RESCUE_BAND=0   -> proven failures dropped (B1), windows narrowed to a
#                           proven hull (B2), N windows kept whole; kswv on the hull
#   default              -> as above, plus the banded DP where the cost model picks it,
#                           and the banded start recovery (pass 1) of every eligible job
#   BWA3_RESCUE_BAND_COST=100000000
#                        -> the cost gate opened: every B2 hull that can be banded is,
#                           so the banded kernel runs whatever the cost model says
#   BWA3_RESCUE_PRUNE_MAX_HITS=1 (single), BWA3_RESCUE_BAND_COST=1 (declined)
#                        -> aarch64 one-band routing (BWA3_RESCUE_BAND_SINGLE): at a
#                           hit gate of 1 most windows stay whole and the N-free ones
#                           run as one band; at a cost gate of 1 every hull is declined
#                           and runs as one band. single0 is the declined leg with the
#                           routing off. On aarch64 the [RESCUE_BAND] counters must show
#                           single_full > 0 (single), single_declined > 0 (declined) and
#                           both 0 (single0); elsewhere the legs run kswv and only the
#                           output is compared
#   tandem.fa, -I 400,50,600,200, BWA3_RESCUE_PRUNE_MAX_HITS=1
#                        -> several overlapping whole windows per mate, whose shared rows
#                           aarch64 aligns once: its linked (windows shortened) and
#                           linked_qe (query end recovered by a second band) must be > 0
#
# The unit tests pin the filter's decisions against ksw_align2; this pins the
# plumbing around them, which no unit test reaches: the not-enqueued sentinel
# taking the ordinary failing-rescue path, the hull offset recorded in _pre and
# applied to the result in _post, and the mate staged from the filter's copy.
#
# The fixture is built programmatically (no committed test data): a generated
# reference, a bank of concordant FR pairs to seed the insert-size distribution
# (bwa refuses mate rescue until it can estimate one), and rescue pairs whose
# mate is made unseedable by spaced mismatches, so it only places via SW mate
# rescue -- some near the rescue threshold (narrowed windows), some unrelated to
# the reference (proven failures), and some with an N (full windows); anchors in a
# block present four times and in an exact block present three times (one rescue
# per copy on the same mate, which is what exercises the dedup shortcuts); and
# 300 bp mates, long enough for the 16-bit
# kswv kernels (every 150 bp mate takes the 8-bit ones). It runs at -t 1 and -t 4.
#
# With RESCUE_TIERS set (a list of x86 tiers, e.g. "avx2 avx512bw"), the
# reference and default legs are also run under BWAMEM3_FORCE_TIER for each
# listed tier the host has, and must equal the unforced reference: the kswv
# rescue kernels differ per tier, so this is where each tier's 8- and 16-bit
# kernels are checked end to end. A listed tier above the host is reported SKIP:,
# the host's own tier is labelled as such (forcing it changes nothing), a force
# the dispatcher ignores fails, and a list that leaves nothing to force fails.
#
# The dedup shortcuts and the 16-bit kernels run on every architecture, so
# BWA3_RESCUE_PRUNE_STATS=1 must show skipped dedups, one-record inserts and
# 16-bit rescue jobs everywhere, and must show that each leg's switches took
# effect (nothing filtered or deduplicated early in the reference, nothing
# filtered in the dedup leg, nothing banded in the hull leg). Pruning and
# banding run wherever the build has a SIMD filter and band kernel: aarch64
# (NEON) and x86 builds whose SIMD floor is avx2 or avx512bw, at the fixture's
# default -k 19 (src/bwamem_pair.cpp rescue_prune_on, rescue_prune_runs,
# rescue_band_enabled). There, the stats must show proven failures, narrowed
# windows (among them 16-bit jobs', which are pruned but never banded), fewer
# rows kept than examined and (with the gate opened) banded
# parents, or the identity would be vacuous; in a build without them (an x86
# floor below avx2) the pruning legs take the same path and their non-vacuity
# check is reported as skipped. A reference and a default leg at -k 25 must
# match too: the SIMD filters run at any threshold, but at the AVX-512BW kswv
# tier x86 prunes nothing there (its cost gate, rescue_prune_cost_ok) while it
# still bands pass 1, so the stats must show banded pass-1 jobs, and filtered
# jobs on every other tier and none at AVX-512BW. --fast (which sets no
# --rescue-kmer, so it keeps pruning), --fast -m 2 (whose rescue-round cap binds
# on this fixture, so its output must differ from --fast's) and --fast --meth
# must match their references and filter jobs wherever the SIMD filter runs
# (--fast --meth as the --meth legs below). Four scorings other than the
# default must match the reference at the same scoring too. -B 6, -x intractg
# and -O 8 -E 2 the SIMD filters take, so their stats must show filtered jobs
# and narrowed windows wherever they run, and a leg with every bandable hull
# banded must match as well and show banded parents. -B 3 the lemma refuses,
# so it must filter no job. The band kernels take all four, so each must band
# pass 1. -B 6 and -x intractg admit 7- and 8-mers, so the SIMD filter must
# decide jobs with K-mers longer than 5 there (kmer_jobs), and on no leg whose
# scoring admits only 5; and -B 6 under the K cap BWA3_RESCUE_PRUNE_KMAX at 3, 5
# and 99 (clamped to 5, 5 and 8) must match its reference too, with longer
# K-mers only at 99. The same pairs as bisulfite reads, under --meth-scoring
# genomic (the default) and collapsed at -B 4 and at -B 6 (whose 7-mers --meth
# uses on converted copies), the collapsed scoring at its own -B 2 and
# --meth=taps at the collapsed scoring, must match their references too:
# filtered jobs at the -B 4 and -B 6 legs, on aarch64 and on x86 alike (x86
# --meth pruning, BWA3_RESCUE_PRUNE_METH_X86, admits converted copies only by
# default, and none on AMD Zen 5 at the AVX-512BW tier, and this
# script exports it as 2 for every leg), with proven
# failures and narrowed windows over those legs, and none at the -B 2 collapsed
# ones (refused); and banded pass-1 jobs exactly where a leg does not prune
# (on aarch64 --meth bands with the group's matrix only where it does not
# prune on converted copies; on x86 pass 1 bands there too). The unconverted pairs, as mostly unconverted TAPS reads,
# under --meth=taps (whose default scoring is neutral) and --meth=taps
# --meth-scoring genomic must match too: the filter runs under the exact
# relation there, so filtered jobs, narrowed windows, banded pass-1 jobs and,
# with every bandable hull banded, banded parents (pass 0 under the relation,
# with the 64-lane band at the AVX-512BW tier). So must --meth=taps on the
# converted pairs (the relation's conversion cells), --meth=taps -B 6, whose
# 7-mers the relation uses (kmer_jobs), and --meth=taps --meth-scoring
# collapsed -B 4 with no filtered job: the lemma admits it, and only the
# relation's matrix guard keeps it off. Every --meth leg that prunes runs again
# with BWA3_RESCUE_PRUNE_METH_X86=0, which must match its reference too and, on
# x86, filter nothing and band pass 1 (x86's unpruned --meth path; aarch64
# ignores the knob), with it empty (unset: the host default, which must act as
# 0 or as 1 does), and at 1, where on
# x86 the converted-copy legs filter and the relation's legs do not. The --meth levers at their other values must match the
# same references: on EM-seq BWA3_RESCUE_BAND_METH=2 (banded parents), 0 and
# 1 (filtered, nothing banded) and 3 (pass 1 banded, no parent), BWA3_RESCUE_PRUNE_REL=2 (narrowed windows),
# BWA3_RESCUE_REPEAT=0 (no job answered from a repeat) and
# BWA3_RESCUE_PRUNE_MAX_HITS=100000, on TAPS BWA3_RESCUE_BAND_METH=0 (filtered
# but nothing banded), 2 (banded parents) and BWA3_RESCUE_PRUNE_REL=0 (nothing
# filtered). --meth at -k 25 (EM-seq and TAPS) must match its reference with
# filtered jobs at every SIMD tier, the AVX-512BW one included: the AVX-512BW
# seed-length gate applies only without --meth. With RESCUE_TIERS, the --meth
# EM-seq and TAPS default legs (TAPS also with every bandable hull banded) run
# under each forced tier too. At the AVX-512BW tier the TAPS leg with every
# bandable hull banded and the EM-seq BAND_METH=2 leg also run with
# BWA3_RESCUE_BAND_512 at 0, 82 and 100000000 (a 64-lane group wherever more
# than 32 jobs are left), which must match their references and, at 100000000,
# run 64-lane groups (groups512 in the [RESCUE_BAND] line). The input classes
# the fixture here lacks (mates up to 1024 bp, contig ends, ALT contigs, OT and
# OB repeat copies, overlapping mates) are rescue_prune_meth_identity.sh's.
# On x86 the default leg at -t 4 is also run with the filter's wider stages
# forced to other masks (BWA3_RESCUE_PRUNE_WIDE: 0, 768 and, where the 512-bit
# stages can run, 775 and 787, plus 787 under BWAMEM3_FORCE_TIER=avx2) and must
# equal the host's mask, filtering jobs at each; on aarch64 those legs are SKIP:.
#
# Inputs:
#   BWA_MEM3     — path to the bwa-mem3 binary under test
#   RESCUE_TIERS — optional: x86 tiers to force in addition (see above)
#   RESCUE_EXPECT_POST_RB_INDEX — optional: 1 requires the default leg to build and probe the
#                  sorted mate-rb copy _post keeps once a rescue has changed the list
#                  (post_rb_builds and post_rb_probes > 0). The fixture's lists are below the
#                  release gate (16 anchors, 64 regions), so set it only for a build with
#                  BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK, which indexes every list with an anchor
#                  left and cross-checks the copy and every probe (CI's debug-macro step).
#                  It also runs a -t 1 leg with only BWA3_RESCUE_POST_RB_INDEX=0, which must
#                  equal the reference and build no copy (the reference leg's REF_ENV turns the
#                  skip-set reuse off too, which alone keeps the copy from being built).
#                  The reference leg must build no copy either way.
#   RESCUE_PRUNE_PYTHON_REQUIRED — optional; when non-empty, a missing python3 is a FAIL
#                  instead of a SKIP. CI sets it, so the step cannot go green unchecked.
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if ! command -v python3 > /dev/null 2>&1; then
    if [[ -n ${RESCUE_PRUNE_PYTHON_REQUIRED:-} ]]; then
        echo "FAIL: RESCUE_PRUNE_PYTHON_REQUIRED is set but python3 is not on PATH" >&2
        exit 1
    fi
    echo "SKIP: python3 not on PATH (it generates the fixture)"
    exit 0
fi

case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[ -x "$BIN" ] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

# shellcheck source=test/framework/simd_tiers.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/simd_tiers.sh"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

python3 - << 'PY' || fail "fixture generation failed"
import random
rnd = random.Random(20260928)
L = 60000
ref = ''.join(rnd.choice('ACGT') for _ in range(L))
# A repeat: DUP_LEN bases at DUP_A copied to three more places, each copy with a
# substitution every 100 bases at its own phase, so an anchor inside it places at
# all four copies (within pen_unpaired) and mate rescue runs once per copy on the
# same mate, with a different score at each.
DUP_A, DUP_LEN = 10000, 600
for at, phase in ((30000, 50), (45000, 25), (56000, 75)):
    dup = list(ref[DUP_A:DUP_A+DUP_LEN])
    for i in range(phase, DUP_LEN, 100):
        dup[i] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[dup[i]]
    ref = ref[:at] + ''.join(dup) + ref[at+DUP_LEN:]
# An exact repeat: DUP_LEN bases at DUP_B copied unchanged to two more places, so an
# anchor inside it rescues the same mate against three byte-identical windows.
DUP_B = 20000
for at in (38000, 52000):
    ref = ref[:at] + ref[DUP_B:DUP_B+DUP_LEN] + ref[at+DUP_LEN:]
with open('ref.fa', 'w') as f:
    f.write('>chrA\n')
    for i in range(0, L, 80):
        f.write(ref[i:i+80] + '\n')

def rc(s):
    c = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    return ''.join(c[b] for b in reversed(s))
def mism(b):
    return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b]

RL, INS = 150, 400
r1, r2 = [], []
def pair(name, anchor, mate):
    r1.append('@%s\n%s\n+\n%s\n' % (name, anchor, 'I' * len(anchor)))
    r2.append('@%s\n%s\n+\n%s\n' % (name, rc(mate), 'I' * len(mate)))

# Concordant pairs: only there to populate the insert-size distribution.
for k in range(400):
    p = rnd.randint(0, L - INS - 1)
    pair('c%d' % k, ref[p:p+RL], ref[p+INS-RL:p+INS])

for k in range(300):
    p = rnd.randint(0, L - INS - 1)
    anchor = ref[p:p+RL]
    mate = list(ref[p+INS-RL:p+INS])
    kind = k % 3
    if kind == 0:
        # Near the threshold: a mismatch every 14-17 bases leaves no exact 19-mer
        # (unseedable) while the SW score stays well above min_seed_len.
        i = rnd.randint(3, 10)
        while i < RL:
            mate[i] = mism(mate[i])
            i += rnd.randint(14, 17)
    elif kind == 1:
        # Unrelated to the window: the rescue SW is attempted and fails.
        mate = [rnd.choice('ACGT') for _ in range(RL)]
    else:
        # As kind 0 plus an N: the filter must keep the full window.
        i = rnd.randint(3, 10)
        while i < RL:
            mate[i] = mism(mate[i])
            i += rnd.randint(14, 17)
        mate[rnd.randint(0, RL - 1)] = 'N'
    pair('r%d_%d' % (kind, k), anchor, ''.join(mate))

# Anchors in the repeat, mates made unseedable as for kind 0. With the mate inside
# the repeat too, every copy rescues it (the later ones are one-record inserts
# into the deduped list, the third and fourth in O(n), the fourth on the tie-free
# list the third's fast insert left); with the mate past the repeat's end,
# only the first copy does, and the later copies' dedups have nothing new to
# dedup (skips).
for k in range(60):
    p = DUP_A + (rnd.randint(0, DUP_LEN - INS) if k % 2 == 0 else rnd.randint(DUP_LEN - INS + 60, DUP_LEN - RL))
    anchor = ref[p:p+RL]
    mate = list(ref[p+INS-RL:p+INS])
    i = rnd.randint(3, 10)
    while i < RL:
        mate[i] = mism(mate[i])
        i += rnd.randint(14, 17)
    pair('d%d' % k, anchor, ''.join(mate))

# Anchors in the exact repeat, mates made unseedable as for kind 0 and inside the
# repeat: the second and third copies' rescues repeat the first byte for byte, so the
# filter answers them from its memo and _pre from the first copy's result.
for k in range(30):
    p = DUP_B + rnd.randint(0, DUP_LEN - INS)
    anchor = ref[p:p+RL]
    mate = list(ref[p+INS-RL:p+INS])
    i = rnd.randint(3, 10)
    while i < RL:
        mate[i] = mism(mate[i])
        i += rnd.randint(14, 17)
    pair('e%d' % k, anchor, ''.join(mate))

# 300 bp mates, made unseedable as for kind 0: a mate this long (times the match
# score, plus the kernel's shift) no longer fits a byte, so its rescue runs through
# the 16-bit kswv kernels.
ML = 300
for k in range(40):
    p = rnd.randint(0, L - INS - 1)
    anchor = ref[p:p+RL]
    mate = list(ref[p+INS-ML:p+INS])
    i = rnd.randint(3, 10)
    while i < ML:
        mate[i] = mism(mate[i])
        i += rnd.randint(14, 17)
    pair('l%d' % k, anchor, ''.join(mate))

with open('r1.fq', 'w') as f: f.write(''.join(r1))
with open('r2.fq', 'w') as f: f.write(''.join(r2))

# The same pairs as directional bisulfite reads for the --meth legs: every C of
# read 1 read as T (the OT strand, nothing methylated), every G of read 2 as A.
def conv(recs, f, t):
    out = []
    for r in recs:
        name, seq, plus, qual = r.split('\n')[:4]
        out.append('%s\n%s\n%s\n%s\n' % (name, seq.replace(f, t), plus, qual))
    return ''.join(out)
with open('m1.fq', 'w') as f: f.write(conv(r1, 'C', 'T'))
with open('m2.fq', 'w') as f: f.write(conv(r2, 'G', 'A'))

# A tandem repeat, its unit longer than the chaining bandwidth, so that an anchor in it places at
# several copies whose rescue windows for one mate overlap. Every other mate lies just past the
# repeat, where the end of an earlier window cuts it and only a later one holds its best end.
unit = [rnd.choice('ACGT') for _ in range(120)]
tan = [rnd.choice('ACGT') for _ in range(3000)]
for _ in range(12):
    copy = list(unit)
    i = rnd.randrange(120)
    copy[i] = mism(copy[i])
    tan += copy
tan = ''.join(tan + [rnd.choice('ACGT') for _ in range(3000)])
with open('tandem.fa', 'w') as f:
    f.write('>chrT\n' + tan + '\n')
del r1[:], r2[:]
for k in range(200):
    p = rnd.randint(4190, 4290) if k % 2 else rnd.randint(2800, 4190)
    mate = list(tan[p+INS-RL:p+INS])
    i = rnd.randint(3, 10)
    while i < RL:
        mate[i] = mism(mate[i])
        i += rnd.randint(9, 17)
    pair('t%d' % k, tan[p:p+RL], ''.join(mate))
with open('t1.fq', 'w') as f: f.write(''.join(r1))
with open('t2.fq', 'w') as f: f.write(''.join(r2))
PY

for f in ref.fa tandem.fa; do "$BIN" index "$f" > /dev/null 2>&1 || fail "index $f nonzero exit"; done

MEM_OPTS=()       # extra `mem` options for the legs that follow; set per block
FQS=(r1.fq r2.fq) # the leg's read pair; the --meth legs switch to the bisulfite pair
REF=ref.fa        # the leg's reference; the tandem legs switch it
run_leg() {       # $1 = threads, $2 = output stem, rest = env assignments
    local t="$1" stem="$2"
    shift 2
    env "$@" "$BIN" mem ${MEM_OPTS[@]+"${MEM_OPTS[@]}"} -t "$t" "$REF" "${FQS[@]}" 2> "$stem.err" \
        | grep -v '^@PG' > "$stem.sam" || fail "leg $stem nonzero exit"
    [ "$(grep -cv '^@' "$stem.sam" || true)" -gt 0 ] || fail "leg $stem produced no alignment records"
}

# The build's SIMD floor decides which shortcuts it carries: the SIMD filter and band kernel on
# neon, avx2 and avx512bw; neither below avx2 (an unrecognised floor is treated as carrying them,
# so its checks fail rather than skip).
floor="$("$BIN" version 2>&1 | sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' | head -1 || true)"
[ -n "$floor" ] || fail "could not read the SIMD floor from \`$BIN version\` (no 'SIMD floor: <tier>' line)"
case "$floor" in
    sse41 | sse42 | avx | scalar) has_simd=0 ;;
    *) has_simd=1 ;;
esac
# The tier kswv runs at on this host (the dispatcher's choice, which the x86 cost gate keys on).
# Left empty if it cannot be read; only the checks below that need it fail on that.
host_tier=""
if simd_detect_tier "$BIN" 2> simd_tier.err; then host_tier="$SIMD_HOST_TIER"; fi

# The reference: every shortcut and alternative kernel form off. Defined once so
# the unforced and forced-tier references cannot drift apart. Some kernel forms
# have no switch and so run in both legs: the lazy query end of the x86 bodies
# (BWA3_RESCUE_LAZYQE reaches only the NEON two-row sweep); the kswv unit tests
# check it against the scalar ksw_align2. BWA3_RESCUE_USQADD reaches the NEON u8
# body and the AVX2 and AVX-512BW FScan bodies, so the reference's USQADD=0
# checks each tier's signed-domain body end to end; BWA3_RESCUE_ROWPAIR reaches
# the NEON kswv bodies and the AVX2 and AVX-512BW u8 FScan bodies, so ROWPAIR=0
# checks their two-row sweeps the same way. The AVX2 sweep's default is per CPU
# (on for AMD; on Intel only for a reference of at least 100 Mbp, so off on this
# fixture), so each forced-tier leg below also runs with BWA3_RESCUE_ROWPAIR=1,
# which reaches it on every x86 host. BWA3_RESCUE_KSWV_NARROW=0 keeps every call
# of the AVX-512BW tier on the AVX-512BW kernel (KswvSmallNarrow off).
# BWA3_RESCUE_ADDC=0 and BWA3_RESCUE_ADDC512=0 score --meth matrices with the
# xor lookup and the freed-cell blend in every u8 kernel instead of the additive
# code (kswv_freed_add_code), so the --meth legs compare the code end to end.
# BWA3_RESCUE_PADCOLS reaches only the u8 FScan bodies with USQADD on (NEON, and
# the AVX2 and AVX-512BW signed-domain bodies), which the reference does not run,
# so there the default legs compare any all-pad columns the fixture's lane groups
# have against the original body's gathered score; test_kswv_pad_columns.cpp
# checks those columns directly. BWA3_RESCUE_QE_REVSCAN reaches the lazy query-end
# rescan of the NEON kernels, the AVX-512BW u8 kernel and both AVX2 kernels.
# BWA3_RESCUE_LONG_STAGE_MB=0 scores every window of more than 32767 rows with
# the scalar ksw_align2 instead of the kernels; this fixture's windows are
# shorter, and test/regression/rescue_long_window.sh compares the two routes.
REF_ENV=(BWA3_RESCUE_PRUNE=0 BWA3_RESCUE_BAND=0 BWA3_RESCUE_DEDUP_SKIP=0 BWA3_RESCUE_SKIP_REUSE=0
    BWA3_RESCUE_POST_RB_INDEX=0 BWA3_RESCUE_REPEAT=0 BWA3_RESCUE_FSCAN=0 BWA3_RESCUE_USQADD=0 BWA3_RESCUE_ROWPAIR=0
    BWA3_RESCUE_LAZYQE=0 BWA3_RESCUE_SCORE2_BITS=0 BWA3_RESCUE_PADCOLS=0
    BWA3_RESCUE_QE_REVSCAN=0 BWA3_RESCUE_REG_INDEX=0 BWA3_RESCUE_LAZY=0 BWA3_RESCUE_KSWV_NARROW=0
    BWA3_RESCUE_ADDC=0 BWA3_RESCUE_ADDC512=0 BWA3_RESCUE_LONG_STAGE_MB=0)

# x86 --meth pruning (BWA3_RESCUE_PRUNE_METH_X86, which aarch64 ignores) admits converted copies
# only by default, and nothing on AMD Zen 5 at the AVX-512BW tier. Every leg below runs with it at
# 2 (converted copies and the relation), so the --meth legs prune on x86 as they do on aarch64; the
# legs that set it to 0 check the unpruned x86 path, those at 1 that only the converted-copy runs
# prune, and those that set it to the empty string (unset: the host default) that it acts as 0 or
# as 1 does.
export BWA3_RESCUE_PRUNE_METH_X86=2

# One field of a stats line ($1 = the line, $2 = the field), empty when absent.
stat_field() { printf '%s\n' "$1" | tr ' ' '\n' | sed -n "s/^$2=//p"; }

# The one-band legs (aarch64; BWA3_RESCUE_BAND_SINGLE): a hit gate of 1 leaves most windows FULL,
# and the N-free ones run as one band; a cost gate of 1 declines every hull, which then runs as one
# band. single0 is the cost-gate-1 leg with the routing off (every declined hull on kswv).
LEGS="dedup hull prune band single declined single0"
for t in 1 4; do
    run_leg "$t" "full.t$t" BWA3_RESCUE_PRUNE_STATS=1 "${REF_ENV[@]}"
    run_leg "$t" "dedup.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE=0 BWA3_RESCUE_BAND=0
    run_leg "$t" "hull.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_BAND=0
    run_leg "$t" "prune.t$t" BWA3_RESCUE_PRUNE_STATS=1
    run_leg "$t" "band.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_BAND_COST=100000000
    run_leg "$t" "single.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_MAX_HITS=1
    run_leg "$t" "declined.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_BAND_COST=1
    run_leg "$t" "single0.t$t" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_BAND_COST=1 BWA3_RESCUE_BAND_SINGLE=0
    for leg in $LEGS; do
        if ! cmp -s "full.t$t.sam" "$leg.t$t.sam"; then
            echo "FAIL: rescue leg '$leg' differs from the reference rescue at -t $t:" >&2
            diff "full.t$t.sam" "$leg.t$t.sam" | head -20 >&2 || true
            exit 1
        fi
    done
done
case "$floor" in
    neon)
        band_stat() { # <err file> <counter>: the counter from the [RESCUE_BAND] line, empty if absent
            { grep '^\[RESCUE_BAND\]' "$1" || true; } | tr ' ' '\n' | sed -n "s/^$2=//p"
        }
        sf=$(band_stat single.t4.err single_full)
        sd=$(band_stat declined.t4.err single_declined)
        s0d=$(band_stat single0.t4.err single_declined)
        s0f=$(band_stat single0.t4.err single_full)
        [ -n "$sf" ] && [ -n "$sd" ] && [ -n "$s0d" ] && [ -n "$s0f" ] \
            || fail "a one-band leg printed no [RESCUE_BAND] single_full / single_declined counters"
        [ "$sf" -gt 0 ] || fail "no N-free FULL window ran as one band at a hit gate of 1"
        [ "$sd" -gt 0 ] || fail "no declined hull ran as one band at a cost gate of 1"
        [ "$s0d" -eq 0 ] && [ "$s0f" -eq 0 ] \
            || fail "BWA3_RESCUE_BAND_SINGLE=0 still ran jobs as one band (declined $s0d, full $s0f)"
        ;;
esac

# Overlapping whole windows of one mate (aarch64 aligns their shared rows once, link_windows).
MEM_OPTS=(-I "400,50,600,200") FQS=(t1.fq t2.fq) REF=tandem.fa
run_leg 4 tandem_full "${REF_ENV[@]}"
run_leg 4 tandem BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_MAX_HITS=1
if ! cmp -s tandem_full.sam tandem.sam; then
    echo "FAIL: overlapping whole windows of one mate differ from the reference rescue:" >&2
    diff tandem_full.sam tandem.sam | head -20 >&2 || true
    exit 1
fi
if [ "$floor" = neon ]; then
    for f in linked linked_qe; do
        v=$(band_stat tandem.err "$f")
        tandem_note="${tandem_note:-}; $f=$v"
        [ "${v:-0}" -gt 0 ] || fail "no overlapping window took the $f path on the tandem fixture"
    done
else
    echo "SKIP: tandem linked / linked_qe counters: aarch64 only (SIMD floor $floor); the output was still compared"
fi
MEM_OPTS=() FQS=(r1.fq r2.fq) REF=ref.fa

# The x86 filter's wider stages (BWA3_RESCUE_PRUNE_WIDE, src/rescue_prune_x86.h): a bit mask whose
# default depends on the host (768, the 256-bit stages, everywhere; plus 7 on Intel Sapphire Rapids
# and 19 on AMD Zen 4, the measured models), so a runner executes only its own mask. Each mask
# must equal the default leg (the host's mask): 0 (the 128-bit filter), 768, and where the 512-bit
# stages can run (avx512bw tier, AVX-512 VBMI2 in /proc/cpuinfo) 775 (later layers gathered) and
# 787 (first layer row by row), with 787 also under BWAMEM3_FORCE_TIER=avx2, which drops its
# 512-bit bits. Each leg must filter jobs, and an invalid value must be reported, so the filter
# read the knob. aarch64 never reads it (SKIP:), nor a build without the SIMD filter.
wide_note=""
case "$host_tier" in
    avx2 | avx512bw)
        if [ "$has_simd" = 1 ]; then
            w512=0
            if [ "$host_tier" = avx512bw ] && [ -r /proc/cpuinfo ]; then
                cpuflags=" $(grep -m 1 '^flags' /proc/cpuinfo || true) "
                w512=1
                # Linux spells VBMI2 avx512_vbmi2 (VBMI itself is avx512vbmi).
                for f in avx512bw avx512vl avx512vbmi avx512_vbmi2; do
                    case "$cpuflags" in *" $f "*) ;; *) w512=0 ;; esac
                done
            fi
            masks="0 768"
            [ "$w512" = 1 ] && masks="$masks 775 787"
            # The mask a leg ran with, from its stats line (wide=), must be the one it asked for:
            # a host that silently dropped its 512-bit stages would run 768 for 775 and 787.
            wide_is() { # <err file> <expected mask> <what>
                local got
                got=$(stat_field "$(grep '^\[RESCUE_PRUNE\]' "$1" || true)" wide)
                [ "${got:-}" = "$2" ] || fail "$3 ran the filter with wide mask '${got:-none}', not $2"
            }
            wide_host=$(stat_field "$(grep '^\[RESCUE_PRUNE\]' prune.t4.err || true)" wide)
            for m in $masks; do
                run_leg 4 "wide$m.t4" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_WIDE="$m"
                if ! cmp -s prune.t4.sam "wide$m.t4.sam"; then
                    echo "FAIL: BWA3_RESCUE_PRUNE_WIDE=$m differs from the host's mask (-t 4):" >&2
                    diff prune.t4.sam "wide$m.t4.sam" | head -20 >&2 || true
                    exit 1
                fi
                if grep -q 'BWA3_RESCUE_PRUNE_WIDE' "wide$m.t4.err"; then
                    fail "BWA3_RESCUE_PRUNE_WIDE=$m was not accepted: $(grep 'BWA3_RESCUE_PRUNE_WIDE' "wide$m.t4.err" | head -1)"
                fi
                # jobs alone would count windows the hit gate keeps in full; b1 + b2 are the
                # filter's own decisions, which every mask must still reach.
                wst="$(grep '^\[RESCUE_PRUNE\]' "wide$m.t4.err" || true)"
                wb1=$(stat_field "$wst" b1) wb2=$(stat_field "$wst" b2)
                [ "$((${wb1:-0} + ${wb2:-0}))" -gt 0 ] \
                    || fail "the filter decided no rescue job (b1 + b2 = 0) at BWA3_RESCUE_PRUNE_WIDE=$m: $wst"
                wide_is "wide$m.t4.err" "$m" "BWA3_RESCUE_PRUNE_WIDE=$m"
                wide_note="$wide_note $m"
            done
            run_leg 4 widebad.t4 BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_WIDE=x
            grep -q 'BWA3_RESCUE_PRUNE_WIDE="x" is not a non-negative integer' widebad.t4.err \
                || fail "BWA3_RESCUE_PRUNE_WIDE=x was not reported: the x86 filter did not read the knob"
            cmp -s prune.t4.sam widebad.t4.sam || fail "BWA3_RESCUE_PRUNE_WIDE=x (the host's mask) differs from the default"
            wide_is widebad.t4.err "$wide_host" "BWA3_RESCUE_PRUNE_WIDE=x (the host's mask)"
            # Bits no stage reads (1024 and 2048 on top of 768) are reported and dropped.
            run_leg 4 widebits.t4 BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_WIDE=3840
            grep -q 'BWA3_RESCUE_PRUNE_WIDE=3840 sets bits no stage reads (3072)' widebits.t4.err \
                || fail "BWA3_RESCUE_PRUNE_WIDE=3840 did not report its undefined bits: $(head -3 widebits.t4.err)"
            cmp -s prune.t4.sam widebits.t4.sam || fail "BWA3_RESCUE_PRUNE_WIDE=3840 differs from the default"
            wide_is widebits.t4.err 768 "BWA3_RESCUE_PRUNE_WIDE=3840"
            if [ "$w512" = 1 ]; then
                run_leg 4 wide787avx2.t4 BWA3_RESCUE_PRUNE_STATS=1 BWAMEM3_FORCE_TIER=avx2 BWA3_RESCUE_PRUNE_WIDE=787
                cmp -s full.t4.sam wide787avx2.t4.sam \
                    || fail "BWA3_RESCUE_PRUNE_WIDE=787 under BWAMEM3_FORCE_TIER=avx2 differs from the reference"
                wst="$(grep '^\[RESCUE_PRUNE\]' wide787avx2.t4.err || true)"
                wb1=$(stat_field "$wst" b1) wb2=$(stat_field "$wst" b2)
                [ "$((${wb1:-0} + ${wb2:-0}))" -gt 0 ] \
                    || fail "the filter decided no rescue job (b1 + b2 = 0) at BWA3_RESCUE_PRUNE_WIDE=787 under BWAMEM3_FORCE_TIER=avx2: $wst"
                wide_is wide787avx2.t4.err 768 "BWA3_RESCUE_PRUNE_WIDE=787 under BWAMEM3_FORCE_TIER=avx2"
                wide_note="; filter masks:$wide_note 787(avx2)"
            else
                wide_note="; filter masks:$wide_note"
                echo "SKIP: BWA3_RESCUE_PRUNE_WIDE 512-bit masks: tier $host_tier, or no AVX-512 VBMI2 in /proc/cpuinfo"
            fi
        else
            echo "SKIP: BWA3_RESCUE_PRUNE_WIDE legs: this build (SIMD floor $floor) has no SIMD filter"
        fi
        ;;
    '') fail "could not detect the host SIMD tier: $(cat simd_tier.err)" ;;
    *) echo "SKIP: BWA3_RESCUE_PRUNE_WIDE legs: x86 only (tier $host_tier)" ;;
esac

# A seed length other than the default -k 19, so the filters run at another threshold: at the
# AVX-512BW kswv tier pruning's cost gate turns pruning off there (rescue_prune_cost_ok) while
# banded pass 1 still runs (rescue_band_runs), a combination no default-k leg reaches; elsewhere
# both run. Must equal the reference at the same -k.
MEM_OPTS=(-k 25)
run_leg 4 "k25full.t4" BWA3_RESCUE_PRUNE_STATS=1 "${REF_ENV[@]}"
run_leg 4 "k25.t4" BWA3_RESCUE_PRUNE_STATS=1
MEM_OPTS=()
if ! cmp -s k25full.t4.sam k25.t4.sam; then
    echo "FAIL: rescue at -k 25 differs from the reference at -k 25 (-t 4):" >&2
    diff k25full.t4.sam k25.t4.sam | head -20 >&2 || true
    exit 1
fi
kstats="$(grep '^\[RESCUE_PRUNE\]' k25.t4.err || true)"
[ -n "$kstats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line (-k 25 leg)"
kjobs=$(printf '%s\n' "$kstats" | tr ' ' '\n' | sed -n 's/^jobs=//p')
kbstats="$(grep '^\[RESCUE_BAND\]' k25.t4.err || true)"
kp1=$(printf '%s\n' "$kbstats" | tr ' ' '\n' | sed -n 's/^pass1_banded=//p')
k25_note="; -k 25: jobs=${kjobs:-0} pass1_banded=${kp1:-0}"
if [ "$has_simd" = 1 ]; then
    [ "${kp1:-0}" -gt 0 ] || fail "no banded pass-1 job at -k 25 (SIMD floor '$floor'): $kstats $kbstats"
    [ -n "$host_tier" ] || fail "could not detect the kswv SIMD tier: $(cat simd_tier.err)"
    case "$host_tier" in
        avx512bw) [ "${kjobs:-0}" -eq 0 ] || fail "x86 pruned at -k 25 at the AVX-512BW tier, past its cost gate: $kstats" ;;
        *) [ "${kjobs:-0}" -gt 0 ] || fail "pruning filtered no rescue job at -k 25 (kswv tier '$host_tier'): $kstats" ;;
    esac
fi

# Other scorings (rescue_prune_params) and --meth, each against the reference at the same options.
# -B 6 (K = 7), -x intractg (K = 8, the tail offset 16 - 7 = 9) and -O 8 -E 2 (the per-diagonal
# charge c = 2 and the per-gap charge g = 4, so a diagonal with up to 4 hits weighs -c) the SIMD filters take, so they prune
# and narrow wherever those run, and bands planned at them must hold (a leg with every bandable
# hull banded); -B 3 the lemma refuses, so it prunes nowhere. The band kernels take all four, so
# each must band pass 1 (rescue_band_runs). The --meth legs read the same pairs as bisulfite reads
# (--meth writes SAM, as without it): with EM-seq chemistry (the default) at -B 4 and
# --meth-scoring genomic (the default) the filter
# matches converted copies, on aarch64 only (x86's cost gate); the collapsed scoring
# (b = 2a) the lemma refuses, with either chemistry. --meth bands pass 1 with the group's matrix
# exactly where it does not prune on converted copies (rescue_band_meth_on). TAPS at the genomic
# and neutral scorings (neutral is its default) filters under the exact relation on aarch64
# (rescue_meth_rel), and bands both passes on top of that pruning.
"$BIN" index --meth --force ref.fa > /dev/null 2>&1 || fail "index --meth nonzero exit"
sc_note=""
# A scoring label's output stem.
sc_stem() { printf 'sc_%s' "$(printf '%s' "$1" | tr -c 'A-Za-z0-9' '_')"; }
check_scoring() { # $1 = label, $2 = expectation, rest = mem options
    # Expectation: simd (prunes wherever the SIMD filter runs), simdk (the same, with K-mers longer
    # than 5, which every leg whose scoring admits only 5 must not use), simd16 (the same,
    # with every rescue job on the 16-bit kernels, which prune but never band), none (never prunes), meth
    # (--meth on converted copies, prunes wherever the SIMD filter runs, on x86 through the export above), methk (the
    # same, with K-mers longer than 5), methnone (--meth, never prunes), methrel (--meth=taps on the
    # unconverted pairs: prunes under the relation and bands both passes), methrelk (the same, with
    # K-mers longer than 5), methrelc (the same on the converted pairs, where the relation meets its
    # conversion cells). Every --meth leg that prunes runs again with BWA3_RESCUE_PRUNE_METH_X86=0,
    # unset and 1 (check_meth_x86_off).
    local label="$1" where="$2" stem st sj sb1 sb2 skm sj16 sb1_16 sb2_16 bst sp1 bp prunes legs leg
    shift 2
    stem="$(sc_stem "$label")"
    MEM_OPTS=("$@")
    case "$where" in
        meth | methk | methnone | methrelc) FQS=(m1.fq m2.fq) ;;
        *) FQS=(r1.fq r2.fq) ;;
    esac
    run_leg 4 "$stem.full" BWA3_RESCUE_PRUNE_STATS=1 "${REF_ENV[@]}"
    run_leg 4 "$stem" BWA3_RESCUE_PRUNE_STATS=1
    legs="$stem"
    if [ "$where" = simd ] || [ "$where" = simdk ] || [ "$where" = methrel ] || [ "$where" = methrelk ] \
        || [ "$where" = methrelc ]; then
        run_leg 4 "$stem.band" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_BAND_COST=100000000
        legs="$stem $stem.band"
    fi
    case "$where" in
        meth | methk | methrel | methrelk | methrelc) check_meth_x86_off "$stem" "$label" "$where" ;;
    esac
    MEM_OPTS=()
    FQS=(r1.fq r2.fq)
    for leg in $legs; do
        if ! cmp -s "$stem.full.sam" "$leg.sam"; then
            echo "FAIL: rescue leg $leg at $label differs from the reference at $label (-t 4):" >&2
            diff "$stem.full.sam" "$leg.sam" | head -20 >&2 || true
            exit 1
        fi
    done
    st="$(grep '^\[RESCUE_PRUNE\]' "$stem.err" || true)"
    [ -n "$st" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line ($label leg)"
    sj=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^jobs=//p')
    sb1=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^b1=//p')
    sb2=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^b2=//p')
    skm=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^kmer_jobs=//p')
    bst="$(grep '^\[RESCUE_BAND\]' "$stem.err" || true)"
    sp1=$(printf '%s\n' "$bst" | tr ' ' '\n' | sed -n 's/^pass1_banded=//p')
    if [ "$has_simd" = 1 ]; then
        case "$where" in
            simd | simdk | simd16 | meth | methk | methrel | methrelk | methrelc) prunes=1 ;;
            *) prunes=0 ;;
        esac
        # The converted-copy (EM-seq) legs' proven failures and narrowed windows, summed and checked
        # once all of them have run (below the check_scoring calls).
        case "$where" in
            meth | methk)
                meth_b1=$((meth_b1 + ${sb1:-0}))
                meth_b2=$((meth_b2 + ${sb2:-0}))
                ;;
        esac
        if [ "$prunes" = 1 ]; then
            [ "${sj:-0}" -gt 0 ] || fail "pruning filtered no rescue job at $label (SIMD floor '$floor'): $st"
        else
            [ "${sj:-0}" -eq 0 ] || fail "pruning filtered rescue jobs at $label (SIMD floor '$floor'), past its gate: $st"
        fi
        case "$where/$prunes" in
            simd/* | simdk/* | methrel/1 | methrelk/1 | methrelc/1)
                [ "${sb2:-0}" -gt 0 ] || fail "pruning narrowed no rescue window at $label: $st"
                bp=$(grep '^\[RESCUE_BAND\]' "$stem.band.err" | tr ' ' '\n' | sed -n 's/^banded_parents=//p' || true)
                [ "${bp:-0}" -gt 0 ] || fail "no banded parent at $label with the band cost gate opened"
                ;;
            simd16/*)
                sj16=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^jobs16=//p')
                sb1_16=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^b1_16=//p')
                sb2_16=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^b2_16=//p')
                [ "${sj16:-0}" -gt 0 ] || fail "no 16-bit rescue job at $label: $st"
                [ "${sb1_16:-0}" -gt 0 ] || fail "no proven-failure (B1) 16-bit rescue job at $label: $st"
                [ "${sb2_16:-0}" -gt 0 ] || fail "no narrowed (B2) 16-bit rescue job at $label: $st"
                ;;
        esac
        case "$where/$prunes" in
            meth/1 | methk/1)
                # On top of converted-copy pruning pass 1 is banded by default on x86 only
                # (BWA3_RESCUE_BAND_METH: 1 on aarch64, 3 on x86).
                if [ "$floor" = neon ]; then
                    [ "${sp1:-0}" -eq 0 ] || fail "--meth leg $label banded pass 1 on top of pruning on aarch64: $bst"
                else
                    [ "${sp1:-0}" -gt 0 ] || fail "--meth leg $label banded no pass-1 job on top of pruning on x86: $bst"
                fi
                ;;
            simd16/*) [ "${sp1:-0}" -eq 0 ] || fail "16-bit leg $label banded pass 1 (banding is 8-bit only): $bst" ;;
            *) [ "${sp1:-0}" -gt 0 ] || fail "no banded pass-1 job at $label: $bst" ;;
        esac
        # K-mers longer than 5 exactly where the scoring admits them (rescue_prune_kmax) and the leg
        # prunes: every SIMD build takes K up to 8, --meth included (on aarch64, where it prunes),
        # and the other scorings stay at 5.
        case "$where/$prunes" in
            simdk/* | methk/1 | methrelk/1)
                [ "${skm:-0}" -gt 0 ] || fail "no job filtered with K-mers longer than 5 at $label: $st"
                ;;
            *) [ "${skm:-0}" -eq 0 ] || fail "jobs filtered with K-mers longer than 5 at $label: $st" ;;
        esac
    fi
    sc_note="$sc_note; $label: jobs=${sj:-0} b1=${sb1:-0} b2=${sb2:-0} kmer_jobs=${skm:-0} pass1_banded=${sp1:-0}"
}
# A pruning --meth leg of check_scoring ($1 = its stem, $2 = its label, $3 = its expectation) with
# BWA3_RESCUE_PRUNE_METH_X86=0 (stem .mx0), at 1 (stem .mx1), which admits converted-copy runs
# only, and empty (stem .mxd), which reads as unset and so takes the host default, under the
# caller's MEM_OPTS and FQS. Each must match the leg's reference. On x86 a leg the value turns off
# (every leg at 0, the relation's legs at 1) must filter nothing and band pass 1, the unpruned
# --meth path (rescue_band_meth_on: --meth bands where it does not prune), and a converted-copy leg
# at 1 must filter jobs; unset, a leg must do one or the other as it did at 1, or filter nothing
# and band pass 1 as at 0 (the host default is 1 or 0). aarch64 ignores the knob, so there every
# leg prunes as the default leg does.
meth_b1=0
meth_b2=0
check_meth_x86_off() {
    local stem="$1" label="$2" where="$3" st sj bst sp1 sfx val what off mx1_off=1
    for sfx in mx0 mx1 mxd; do
        val=0
        what="BWA3_RESCUE_PRUNE_METH_X86=0"
        off=1
        case "$sfx" in
            mxd)
                val=""
                what="BWA3_RESCUE_PRUNE_METH_X86 unset"
                off=default
                ;;
            mx1)
                val=1
                what="BWA3_RESCUE_PRUNE_METH_X86=1"
                case "$where" in meth | methk) off=0 mx1_off=0 ;; esac
                ;;
        esac
        [ "$floor" = neon ] && off=0
        run_leg 4 "$stem.$sfx" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_METH_X86="$val"
        if ! cmp -s "$stem.full.sam" "$stem.$sfx.sam"; then
            echo "FAIL: rescue leg $label with $what differs from the reference at $label (-t 4):" >&2
            diff "$stem.full.sam" "$stem.$sfx.sam" | head -20 >&2 || true
            exit 1
        fi
        st="$(grep '^\[RESCUE_PRUNE\]' "$stem.$sfx.err" || true)"
        bst="$(grep '^\[RESCUE_BAND\]' "$stem.$sfx.err" || true)"
        sj=$(stat_field "$st" jobs)
        sp1=$(stat_field "$bst" pass1_banded)
        if [ "$off" = default ]; then # the host default: as at 1 when it filtered, else as at 0
            if [ "${sj:-0}" -gt 0 ]; then
                off=$mx1_off
                what="$what (as 1)"
            else
                off=1
                what="$what (as 0)"
            fi
        fi
        if [ "$has_simd" = 1 ]; then
            if [ "$off" = 0 ]; then
                [ "${sj:-0}" -gt 0 ] || fail "$label with $what filtered no job (SIMD floor '$floor'): $st"
            else
                [ "${sj:-0}" -eq 0 ] || fail "$label with $what filtered jobs on x86: $st"
                [ "${sp1:-0}" -gt 0 ] || fail "$label with $what banded no pass-1 job on x86: $bst"
            fi
        fi
        sc_note="$sc_note; $label $what: jobs=${sj:-0} pass1_banded=${sp1:-0}"
    done
}
check_scoring "-B 6" simdk -B 6
check_scoring "-x intractg" simdk -x intractg
# The K cap (BWA3_RESCUE_PRUNE_KMAX) at other values against the -B 6 reference (sc_stem): 3 and 5 both mean 5, so the 5-mer filter must match and still prune with
# no job decided with longer K-mers; 99 means 8, the default, so it must use them.
check_kmax() { # $1 = BWA3_RESCUE_PRUNE_KMAX value, $2 = whether longer K-mers are expected (0 or 1)
    local kv="$1" want="$2" ref stem st sj skm
    ref="$(sc_stem "-B 6")"
    stem="$ref.kmax$kv"
    MEM_OPTS=(-B 6)
    run_leg 4 "$stem" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_PRUNE_KMAX="$kv"
    MEM_OPTS=()
    if ! cmp -s "$ref.full.sam" "$stem.sam"; then
        echo "FAIL: -B 6 with BWA3_RESCUE_PRUNE_KMAX=$kv differs from the reference at -B 6 (-t 4):" >&2
        diff "$ref.full.sam" "$stem.sam" | head -20 >&2 || true
        exit 1
    fi
    st="$(grep '^\[RESCUE_PRUNE\]' "$stem.err" || true)"
    sj=$(stat_field "$st" jobs)
    skm=$(stat_field "$st" kmer_jobs)
    if [ "$has_simd" = 1 ]; then
        [ "${sj:-0}" -gt 0 ] || fail "-B 6 with BWA3_RESCUE_PRUNE_KMAX=$kv filtered no job: $st"
        if [ "$want" = 1 ]; then
            [ "${skm:-0}" -gt 0 ] || fail "-B 6 with BWA3_RESCUE_PRUNE_KMAX=$kv used no K-mer longer than 5: $st"
        else
            [ "${skm:-0}" -eq 0 ] || fail "-B 6 with BWA3_RESCUE_PRUNE_KMAX=$kv used K-mers longer than 5: $st"
        fi
    fi
    sc_note="$sc_note; -B 6 KMAX=$kv: jobs=${sj:-0} kmer_jobs=${skm:-0}"
}
check_kmax 3 0
check_kmax 5 0
check_kmax 99 1

check_scoring "-O 8 -E 2" simd -O 8 -E 2
check_scoring "-B 3" none -B 3
# -A 2 scales the other costs with it (-B 8 -O 12 -E 2), so every rescue job is 16-bit (150 bp
# mates score up to 300), and the seed-length cost gate lets the AVX-512BW tier prune it too.
check_scoring "-A 2" simd16 -A 2
# --fast keeps the default's exact rescue pruning (it sets no --rescue-kmer outside --meth-context
# cpg, #1029), under its own
# levers (the chain caps, -y 0, the strict region sort, and under --meth -s 2): each must equal its
# reference and prune wherever the SIMD filter runs. Its -m 10 never binds on this fixture, so
# --fast -m 2 caps the rescue rounds while pruning runs, and must change the output (the cap bit).
check_scoring "--fast" simd --fast
check_scoring "--fast -m 2" simd --fast -m 2
if cmp -s "$(sc_stem "--fast").sam" "$(sc_stem "--fast -m 2").sam"; then
    fail "--fast -m 2 gave the --fast output: the rescue-round cap never bound on this fixture"
fi
check_scoring "--fast --meth" meth --fast --meth
check_scoring "--meth collapsed -B 4" meth --meth --meth-scoring collapsed -B 4
check_scoring "--meth genomic" meth --meth --meth-scoring genomic
# -B 6 admits 7-mers, which --meth uses where it prunes (aarch64), on converted copies and under the
# relation alike: check_scoring's kmer_jobs check fails these legs if it does not.
check_scoring "--meth genomic -B 6" methk --meth --meth-scoring genomic -B 6
check_scoring "--meth collapsed -B 6" methk --meth --meth-scoring collapsed -B 6
check_scoring "--meth collapsed" methnone --meth --meth-scoring collapsed
check_scoring "--meth=taps collapsed" methnone --meth=taps --meth-scoring collapsed
# Collapsed scoring at -B 4 passes the lemma, so only the relation's own guard (the collapsed matrix
# frees the mirror cell, rescue_meth_rel_matrix_ok) keeps TAPS from filtering under the relation.
check_scoring "--meth=taps collapsed -B 4" methnone --meth=taps --meth-scoring collapsed -B 4
check_scoring "--meth=taps" methrel --meth=taps
check_scoring "--meth=taps genomic" methrel --meth=taps --meth-scoring genomic
check_scoring "--meth=taps converted" methrelc --meth=taps
check_scoring "--meth=taps -B 6" methrelk --meth=taps -B 6
# Over the converted-copy legs, the filter must both prove failures (B1: those jobs are not
# enqueued) and narrow windows (B2), on x86 as on aarch64.
if [ "$has_simd" = 1 ]; then
    [ "$meth_b1" -gt 0 ] || fail "no proven-failure (B1) rescue job over the --meth converted-copy legs"
    [ "$meth_b2" -gt 0 ] || fail "no narrowed (B2) rescue window over the --meth converted-copy legs"
fi
sc_note="$sc_note; --meth converted-copy legs: b1=$meth_b1 b2=$meth_b2"

# The --meth levers at their other values, each against the reference of its check_scoring block
# above (same reads and options): BWA3_RESCUE_BAND_METH=2 bands pass 0 on top of EM-seq's
# converted-copy pruning (every bandable hull banded), 0 and 1 prune without banding and 3 bands
# pass 1 alone on top of it (aarch64's default is 1, x86's 3),
# BWA3_RESCUE_PRUNE_REL=2 filters EM-seq under the relation, BWA3_RESCUE_REPEAT=0 answers no job
# from a repeat and BWA3_RESCUE_PRUNE_MAX_HITS=100000 opens the hit gate; on TAPS
# BWA3_RESCUE_BAND_METH=0 prunes without banding, 2 bands parents (as the relation's default
# does) and BWA3_RESCUE_PRUNE_REL=0 falls back to converted copies, which TAPS's cost gate then
# refuses. Wherever the SIMD filter runs, x86 included (BWA3_RESCUE_PRUNE_METH_X86=2, exported above).
lever_note=""
check_lever() { # $1 = reference stem, $2 = label, $3 = read set (m or r), $4 = expectation, rest = env
    local ref="$1" label="$2" rs="$3" want="$4" stem st sj sb2 sre bst sp1 bp
    shift 4
    stem="$ref.lever_$(printf '%s' "$label" | tr -c 'A-Za-z0-9' '_')"
    case "$ref" in
        sc___meth_genomic) MEM_OPTS=(--meth --meth-scoring genomic) ;;
        sc___meth_taps) MEM_OPTS=(--meth=taps) ;;
        *) fail "check_lever: unknown reference $ref" ;;
    esac
    if [ "$rs" = m ]; then FQS=(m1.fq m2.fq); else FQS=(r1.fq r2.fq); fi
    run_leg 4 "$stem" BWA3_RESCUE_PRUNE_STATS=1 "$@"
    MEM_OPTS=()
    FQS=(r1.fq r2.fq)
    if ! cmp -s "$ref.full.sam" "$stem.sam"; then
        echo "FAIL: $label differs from the reference at the same options (-t 4):" >&2
        diff "$ref.full.sam" "$stem.sam" | head -20 >&2 || true
        exit 1
    fi
    st="$(grep '^\[RESCUE_PRUNE\]' "$stem.err" || true)"
    bst="$(grep '^\[RESCUE_BAND\]' "$stem.err" || true)"
    sj=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^jobs=//p')
    sb2=$(printf '%s\n' "$st" | tr ' ' '\n' | sed -n 's/^b2=//p')
    sp1=$(printf '%s\n' "$bst" | tr ' ' '\n' | sed -n 's/^pass1_banded=//p')
    bp=$(printf '%s\n' "$bst" | tr ' ' '\n' | sed -n 's/^banded_parents=//p')
    sre=$(stat_field "$st" reused)
    if [ "$has_simd" = 1 ]; then
        case "$want" in
            pruned) [ "${sj:-0}" -gt 0 ] || fail "$label filtered no job: $st" ;;
            norepeat)
                [ "${sj:-0}" -gt 0 ] || fail "$label filtered no job: $st"
                [ "${sre:-0}" -eq 0 ] || fail "$label answered jobs from a repeat with BWA3_RESCUE_REPEAT=0: $st"
                ;;
            parents) [ "${bp:-0}" -gt 0 ] || fail "$label banded no parent: $bst" ;;
            narrowed) [ "${sb2:-0}" -gt 0 ] || fail "$label narrowed no window: $st" ;;
            unbanded)
                [ "${sj:-0}" -gt 0 ] || fail "$label filtered no job: $st"
                if [ "${bp:-0}" -gt 0 ] || [ "${sp1:-0}" -gt 0 ]; then
                    fail "$label banded with --meth banding off: $bst"
                fi
                ;;
            pass1only)
                [ "${sj:-0}" -gt 0 ] || fail "$label filtered no job: $st"
                [ "${bp:-0}" -eq 0 ] || fail "$label banded parents on top of converted-copy pruning: $bst"
                [ "${sp1:-0}" -gt 0 ] || fail "$label banded no pass-1 job: $bst"
                ;;
            unpruned)
                [ "${sj:-0}" -eq 0 ] || fail "$label filtered jobs past TAPS's converted-copy cost gate: $st"
                [ "${sp1:-0}" -gt 0 ] || fail "$label banded no pass-1 job: $bst"
                ;;
        esac
    fi
    lever_note="$lever_note; $label: jobs=${sj:-0} b2=${sb2:-0} reused=${sre:-0} banded_parents=${bp:-0} pass1_banded=${sp1:-0}"
}
check_lever sc___meth_genomic "EM-seq genomic BAND_METH=2" m parents BWA3_RESCUE_BAND_METH=2 \
    BWA3_RESCUE_BAND_COST=100000000
check_lever sc___meth_genomic "EM-seq genomic BAND_METH=0" m unbanded BWA3_RESCUE_BAND_METH=0
check_lever sc___meth_genomic "EM-seq genomic BAND_METH=1" m unbanded BWA3_RESCUE_BAND_METH=1
check_lever sc___meth_genomic "EM-seq genomic BAND_METH=3" m pass1only BWA3_RESCUE_BAND_METH=3 \
    BWA3_RESCUE_BAND_COST=100000000
check_lever sc___meth_genomic "EM-seq genomic PRUNE_REL=2" m narrowed BWA3_RESCUE_PRUNE_REL=2
check_lever sc___meth_genomic "EM-seq genomic REPEAT=0" m norepeat BWA3_RESCUE_REPEAT=0
check_lever sc___meth_genomic "EM-seq genomic MAX_HITS=100000" m pruned BWA3_RESCUE_PRUNE_MAX_HITS=100000
check_lever sc___meth_taps "TAPS BAND_METH=0" r unbanded BWA3_RESCUE_BAND_METH=0
check_lever sc___meth_taps "TAPS BAND_METH=2" r parents BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000
check_lever sc___meth_taps "TAPS PRUNE_REL=0" r unpruned BWA3_RESCUE_PRUNE_REL=0
sc_note="$sc_note$lever_note"

# --meth at -k 25, against a reference at the same options: the AVX-512BW seed-length gate
# (rescue_prune_cost_ok) applies only without --meth, so --meth prunes there at every SIMD tier, the
# AVX-512BW one included (on x86 with BWA3_RESCUE_PRUNE_METH_X86=2, exported above).
check_meth_k25() { # $1 = label, $2 = read set (m or r), rest = mem options
    local label="$1" rs="$2" stem st sj
    shift 2
    stem="k25m_$(printf '%s' "$label" | tr -c 'A-Za-z0-9' '_')"
    MEM_OPTS=("$@" -k 25)
    if [ "$rs" = m ]; then FQS=(m1.fq m2.fq); else FQS=(r1.fq r2.fq); fi
    run_leg 4 "$stem.full" BWA3_RESCUE_PRUNE_STATS=1 "${REF_ENV[@]}"
    run_leg 4 "$stem" BWA3_RESCUE_PRUNE_STATS=1
    MEM_OPTS=()
    FQS=(r1.fq r2.fq)
    if ! cmp -s "$stem.full.sam" "$stem.sam"; then
        echo "FAIL: rescue at $label differs from the reference at $label (-t 4):" >&2
        diff "$stem.full.sam" "$stem.sam" | head -20 >&2 || true
        exit 1
    fi
    st="$(grep '^\[RESCUE_PRUNE\]' "$stem.err" || true)"
    sj=$(stat_field "$st" jobs)
    sb1=$(stat_field "$st" b1) sb2=$(stat_field "$st" b2)
    if [ "$has_simd" = 1 ]; then
        [ "${sj:-0}" -gt 0 ] || fail "$label filtered no rescue job (kswv tier '$host_tier'): $st"
        # jobs also counts windows the hit gate and the sampled hit count keep in full.
        [ "$((${sb1:-0} + ${sb2:-0}))" -gt 0 ] || fail "$label: the filter decided no rescue job (b1 + b2 = 0; kswv tier '$host_tier'): $st"
    fi
    sc_note="$sc_note; $label: jobs=${sj:-0}"
}
check_meth_k25 "--meth -k 25" m --meth
check_meth_k25 "--meth=taps -k 25" r --meth=taps

# One --meth leg of a check_scoring block run with extra environment: $1 = the block's reference
# stem, $2 = read set (m or r), $3 = threads, $4 = output stem, rest = env. Must match the block's
# reference; a BWAMEM3_FORCE_TIER the dispatcher ignores fails.
run_meth_leg() {
    local ref="$1" rs="$2" t="$3" stem="$4"
    shift 4
    case "$ref" in
        sc___meth_genomic) MEM_OPTS=(--meth --meth-scoring genomic) ;;
        sc___meth_taps) MEM_OPTS=(--meth=taps) ;;
        *) fail "run_meth_leg: unknown reference $ref" ;;
    esac
    if [ "$rs" = m ]; then FQS=(m1.fq m2.fq); else FQS=(r1.fq r2.fq); fi
    run_leg "$t" "$stem" BWA3_RESCUE_PRUNE_STATS=1 "$@"
    MEM_OPTS=()
    FQS=(r1.fq r2.fq)
    if grep -q 'ignoring BWAMEM3_FORCE_TIER' "$stem.err"; then
        fail "the dispatcher ignored BWAMEM3_FORCE_TIER in $stem: $(grep 'ignoring BWAMEM3_FORCE_TIER' "$stem.err" | head -1)"
    fi
    if ! cmp -s "$ref.full.sam" "$stem.sam"; then
        echo "FAIL: --meth leg $stem ($*) differs from the reference $ref (-t 4):" >&2
        diff "$ref.full.sam" "$stem.sam" | head -20 >&2 || true
        exit 1
    fi
}

# The 64-lane AVX-512BW band kernel under --meth (rb_band512_pct): the relation's banded parents and
# pass 1 (TAPS, every bandable hull banded) and EM-seq with BWA3_RESCUE_BAND_METH=2, at the
# 64-lane gate off (0), at its default (82) and always taken where more than 32 jobs are left
# (100000000), which must run 64-lane groups. Only at the AVX-512BW tier, the one tier that has it.
if [ "$host_tier" = avx512bw ] && [ "$has_simd" = 1 ]; then
    g512_on=0
    g512_off=0
    for v in 0 82 100000000; do
        run_meth_leg sc___meth_taps r 4 "b512_taps_$v" BWA3_RESCUE_BAND_COST=100000000 BWA3_RESCUE_BAND_512="$v"
        run_meth_leg sc___meth_genomic m 4 "b512_em_$v" BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000 \
            BWA3_RESCUE_BAND_512="$v"
        for leg in "b512_taps_$v" "b512_em_$v"; do
            bst="$(grep '^\[RESCUE_BAND\]' "$leg.err" || true)"
            bp=$(stat_field "$bst" banded_parents)
            g=$(stat_field "$bst" groups512)
            [ -n "$g" ] || fail "no groups512 field in the [RESCUE_BAND] line of $leg: $bst"
            [ "${bp:-0}" -gt 0 ] || fail "$leg banded no parent: $bst"
            case "$v" in
                0) g512_off=$((g512_off + g)) ;;
                100000000) g512_on=$((g512_on + g)) ;;
            esac
        done
    done
    [ "$g512_off" -eq 0 ] || fail "BWA3_RESCUE_BAND_512=0 still ran $g512_off 64-lane band groups under --meth"
    [ "$g512_on" -gt 0 ] || fail "BWA3_RESCUE_BAND_512=100000000 ran no 64-lane band group under --meth"
    sc_note="$sc_note; --meth 64-lane band groups: $g512_on at BWA3_RESCUE_BAND_512=100000000"
fi

# Forced tiers: the reference and default legs under each listed tier the host
# has must equal the unforced reference. Ranked against the dispatcher's own
# tier names (as in all_tiers_parity.sh): BWAMEM3_FORCE_TIER only downgrades.
tier_note=""
if [ -n "${RESCUE_TIERS:-}" ]; then
    [ -n "$host_tier" ] || fail "could not detect the host SIMD tier: $(cat simd_tier.err)"
    rank() { # tier -> rank among the x86 SIMD tiers (simd_tier_rank without neon and scalar), or -1
        case "$1" in
            neon | scalar) echo -1 ;;
            *) simd_tier_rank "$1" ;;
        esac
    }
    host_rank="$(rank "$host_tier")"
    [ "$host_rank" -ge 0 ] || fail "RESCUE_TIERS is set but the host tier '$host_tier' is not an x86 tier"
    ran=""
    for tier in $RESCUE_TIERS; do
        [ "$(rank "$tier")" -ge 0 ] || fail "RESCUE_TIERS names an unknown x86 tier '$tier'"
        if [ "$(rank "$tier")" -gt "$host_rank" ]; then
            echo "SKIP: tier $tier is above this host's ($host_tier); not forced"
            continue
        fi
        for t in 1 4; do
            run_leg "$t" "full.$tier.t$t" BWAMEM3_FORCE_TIER="$tier" "${REF_ENV[@]}"
            run_leg "$t" "prune.$tier.t$t" BWAMEM3_FORCE_TIER="$tier"
            run_leg "$t" "rp1.$tier.t$t" BWAMEM3_FORCE_TIER="$tier" BWA3_RESCUE_ROWPAIR=1
            # --meth (x86 pruning on through the export above): the EM-seq and TAPS default legs, and TAPS with
            # every bandable hull banded (pass 0 under the relation), against their unforced references.
            if [ "$t" = 4 ]; then
                run_meth_leg sc___meth_genomic m 4 "meth_em.$tier" BWAMEM3_FORCE_TIER="$tier"
                run_meth_leg sc___meth_taps r 4 "meth_taps.$tier" BWAMEM3_FORCE_TIER="$tier"
                run_meth_leg sc___meth_taps r 4 "meth_taps_band.$tier" BWAMEM3_FORCE_TIER="$tier" \
                    BWA3_RESCUE_BAND_COST=100000000
                if [ "$has_simd" = 1 ]; then
                    for leg in "meth_em.$tier" "meth_taps.$tier"; do
                        mj=$(stat_field "$(grep '^\[RESCUE_PRUNE\]' "$leg.err" || true)" jobs)
                        [ "${mj:-0}" -gt 0 ] || fail "$leg filtered no rescue job under BWAMEM3_FORCE_TIER=$tier"
                    done
                    mbp=$(stat_field "$(grep '^\[RESCUE_BAND\]' "meth_taps_band.$tier.err" || true)" banded_parents)
                    [ "${mbp:-0}" -gt 0 ] || fail "meth_taps_band.$tier banded no parent under BWAMEM3_FORCE_TIER=$tier"
                fi
            fi
            for leg in full prune rp1; do
                # An ignored force would run the host tier and compare equal.
                if grep -q 'ignoring BWAMEM3_FORCE_TIER' "$leg.$tier.t$t.err"; then
                    fail "the dispatcher ignored BWAMEM3_FORCE_TIER=$tier: $(grep 'ignoring BWAMEM3_FORCE_TIER' "$leg.$tier.t$t.err" | head -1)"
                fi
                if ! cmp -s "full.t$t.sam" "$leg.$tier.t$t.sam"; then
                    echo "FAIL: rescue leg '$leg' under BWAMEM3_FORCE_TIER=$tier differs from the reference at -t $t:" >&2
                    diff "full.t$t.sam" "$leg.$tier.t$t.sam" | head -20 >&2 || true
                    exit 1
                fi
            done
        done
        if [ "$tier" = "$host_tier" ]; then ran="$ran $tier(host tier)"; else ran="$ran $tier"; fi
    done
    [ -n "$ran" ] || fail "RESCUE_TIERS='$RESCUE_TIERS' left no tier to force on this host ($host_tier)"
    tier_note="; forced tiers:$ran"
fi

field() { printf '%s\n' "$stats" | tr ' ' '\n' | sed -n "s/^$1=//p"; }

# The reference leg's switches took effect: nothing filtered, no dedup skipped.
stats="$(grep '^\[RESCUE_PRUNE\]' full.t1.err || true)"
[ -n "$stats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line (reference leg)"
[ "$(field jobs)" -eq 0 ] || fail "the reference leg filtered rescue jobs (BWA3_RESCUE_PRUNE=0 ignored): $stats"
[ "$(field dedup_skip)" -eq 0 ] && [ "$(field dedup_settled_checks)" -eq 0 ] \
    || fail "the reference leg took a dedup shortcut (BWA3_RESCUE_DEDUP_SKIP=0 ignored): $stats"
[ "$(field post_rb_builds)" -eq 0 ] \
    || fail "the reference leg built a _post mate-rb copy, though REF_ENV turns the skip-set reuse and the copy off: $stats"

stats="$(grep '^\[RESCUE_PRUNE\]' dedup.t1.err || true)"
[ -n "$stats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line (dedup leg)"
[ "$(field jobs)" -eq 0 ] || fail "the dedup leg filtered rescue jobs (BWA3_RESCUE_PRUNE=0 ignored): $stats"
jobs16=$(field jobs16)
[ "${jobs16:-0}" -gt 0 ] || fail "no 16-bit rescue job in the fixture (the 300 bp mates stopped reaching it): $stats"
dedup_skip=$(field dedup_skip) dedup_checks=$(field dedup_settled_checks) dedup_app=$(field dedup_appended)
dedup_chk_app=$(field dedup_checks_with_appended)
[ "${dedup_skip:-0}" -gt 0 ] || fail "no post-rescue dedup was skipped as a no-op: $stats"
[ "${dedup_checks:-0}" -gt 0 ] || fail "no rescued region was checked against a settled list: $stats"
[ "${dedup_app:-0}" -gt 0 ] || fail "no rescued region was appended without a dedup: $stats"
[ "${dedup_chk_app:-0}" -gt 0 ] || fail "no rescued region was checked against a list holding appended regions: $stats"
dstats="dedup_skip=$dedup_skip dedup_settled_checks=$dedup_checks dedup_appended=$dedup_app dedup_checks_with_appended=$dedup_chk_app jobs16=$jobs16"

stats="$(grep '^\[RESCUE_PRUNE\]' prune.t1.err || true)"
[ -n "$stats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line"
jobs=$(field jobs) full=$(field full) b1=$(field b1) b2=$(field b2) rows_in=$(field rows_in) rows_kept=$(field rows_kept)
post_rb_builds=$(field post_rb_builds) post_rb_probes=$(field post_rb_probes)
if [ "${RESCUE_EXPECT_POST_RB_INDEX:-0}" = 1 ]; then
    [ "${post_rb_builds:-0}" -gt 0 ] && [ "${post_rb_probes:-0}" -gt 0 ] \
        || fail "RESCUE_EXPECT_POST_RB_INDEX=1 but the default leg built or probed no _post mate-rb copy: $stats"
    dstats="$dstats post_rb_builds=$post_rb_builds post_rb_probes=$post_rb_probes"
    # The reference leg's REF_ENV also turns the skip-set reuse off, which on its own keeps the
    # copy from being built, so it cannot tell whether BWA3_RESCUE_POST_RB_INDEX=0 is honoured.
    # This leg runs the defaults with only that knob off: it must equal the reference and build
    # no copy.
    run_leg 1 "postrb_off.t1" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_POST_RB_INDEX=0
    if ! cmp -s full.t1.sam postrb_off.t1.sam; then
        echo "FAIL: the leg with only BWA3_RESCUE_POST_RB_INDEX=0 differs from the reference at -t 1:" >&2
        diff full.t1.sam postrb_off.t1.sam | head -20 >&2 || true
        exit 1
    fi
    ostats="$(grep '^\[RESCUE_PRUNE\]' postrb_off.t1.err || true)"
    [ -n "$ostats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_PRUNE] line (BWA3_RESCUE_POST_RB_INDEX=0 leg)"
    obuilds=$(printf '%s\n' "$ostats" | tr ' ' '\n' | sed -n 's/^post_rb_builds=//p')
    [ "${obuilds:-1}" -eq 0 ] \
        || fail "BWA3_RESCUE_POST_RB_INDEX=0 was ignored: the leg with only it off built a _post mate-rb copy: $ostats"
fi
if [ "$jobs" -eq 0 ]; then
    # Pruning is compiled in wherever the build's SIMD floor carries the SIMD filter, so no
    # filtered job there means it stopped engaging (a gate or fixture regression) and the identity
    # above held vacuously.
    [ "$has_simd" = 0 ] \
        || fail "pruning filtered no rescue job, though this build (SIMD floor '$floor') has the SIMD filter: $stats"
    echo "PASS: rescue_prune_identity (11-op cell, NEON-form defaults and dedup shortcuts == reference at -t 1 and -t 4; $dstats$tier_note$k25_note$sc_note)"
    echo "SKIP: pruning does not run in this build (SIMD floor $floor, below the SIMD filter's avx2); its legs held trivially"
    exit 0
fi
[ "$full" -gt 0 ] || fail "no filtered job kept its full window (the N mates stopped reaching the filter): $stats"
[ "$b1" -gt 0 ] || fail "no proven-failure (B1) rescue in the fixture: $stats"
[ "$b2" -gt 0 ] || fail "no narrowed (B2) rescue in the fixture: $stats"
[ "$rows_kept" -lt "$rows_in" ] || fail "pruning kept every row: $stats"
# The 300 bp mates run on the 16-bit kswv kernels, which prune too (never band): some must narrow.
b2_16=$(field b2_16)
[ "${b2_16:-0}" -gt 0 ] || fail "no narrowed (B2) 16-bit rescue job (the 300 bp mates stopped being pruned): $stats"
# The anchors present three times rescue the same mate against identical windows: the repeats
# after the first must be answered from its result (BWA3_RESCUE_REPEAT), or that path went untested.
reused=$(field reused)
[ "${reused:-0}" -gt 0 ] || fail "no rescue job was answered from an identical earlier job's result: $stats"

bstats="$(grep '^\[RESCUE_BAND\]' band.t1.err || true)"
[ -n "$bstats" ] || fail "BWA3_RESCUE_PRUNE_STATS=1 printed no [RESCUE_BAND] line"
bfield() { printf '%s\n' "$bstats" | tr ' ' '\n' | sed -n "s/^$1=//p"; }
parents=$(bfield banded_parents)
[ "${parents:-0}" -gt 0 ] || fail "no banded rescue parent with the cost gate opened: $bstats"
# The hull leg's switch took effect: nothing banded in either pass.
hstats="$(grep '^\[RESCUE_BAND\]' hull.t1.err || true)"
for f in banded_parents pass1_banded; do
    v=$(printf '%s\n' "$hstats" | tr ' ' '\n' | sed -n "s/^$f=//p")
    [ "${v:-0}" -eq 0 ] || fail "the hull leg banded jobs (BWA3_RESCUE_BAND=0 ignored): $hstats"
done
p1stats="$(grep '^\[RESCUE_BAND\]' prune.t1.err || true)"
p1=$(printf '%s\n' "$p1stats" | tr ' ' '\n' | sed -n 's/^pass1_banded=//p')
[ "${p1:-0}" -gt 0 ] || fail "no banded pass-1 (start recovery) job at the defaults: $p1stats"

echo "PASS: rescue_prune_identity (11-op cell, NEON-form defaults, dedup shortcuts, hull, pruned and banded == reference at -t 1 and -t 4; $dstats$tier_note$k25_note$wide_note$sc_note${tandem_note:-}; $stats; $bstats)"
