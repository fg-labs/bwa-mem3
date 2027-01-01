#!/usr/bin/env bash
# Regression: whole-read-pair memoization (--dedup-reads / BWAMEM3_DEDUP_READS)
# must be byte-identical to no-memoization in EVERY mode. A duplicate PAIR skips
# seed->chain->extend and copies its representative's regs, then replays the
# per-read SAM stage (pairing / MAPQ / tie-break / QNAME / QUAL), so off/on/auto
# must produce identical SAM (modulo @PG CL, which embeds argv).
#
# Why this needs its own gate: --dedup-reads is on-by-default (auto), but the
# net-cycles controller stays OFF on cheap alignments (phix included), so the
# other byte-identity gates run the flag at its default and never engage the
# memoize path -- a PASS there says nothing about it. This test forces the path
# ON and asserts non-vacuity via BWAMEM3_DEDUP_READS_STATS. Checked on a dup-rich
# and a low-dup fixture, on an N+lowercase fixture (the DUP-read 2-bit conversion
# path, which kernel1 would otherwise skip), on a '-' fixture (each read is converted
# to 2-bit exactly once), single- and multi-threaded.
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 DEDUP_READS_PHIX_FA DEDUP_READS_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
HERE="$(cd "$(dirname "$0")" && pwd)"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }
W="$DEDUP_READS_WORK_DIR"
mkdir -p "$W" || fail "create work directory"
cp "$DEDUP_READS_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"

# dup-rich: each 97 bp concordant pair repeated 8x under distinct read names, so
# every window is one representative + 7 byte-identical duplicate PAIRS.
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/dup" 600 8 \
    || fail "generate duplicate fixture" # 4800 pairs
# low-dup control: every pair unique (no memoization opportunity).
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/uniq" 4800 1 \
    || fail "generate unique fixture" # 4800 pairs

# D1 fixture: N + lowercase bases in duplicate pairs. DUP reads skip kernel1's
# in-place ASCII->2-bit conversion, so worker_bwt_memo must convert them up
# front or the SAM stage sees garbage bases. Derive from the dup fixture with a
# uniform, deterministic per-base mangle so a window's repeats stay identical
# (and therefore still detected as duplicate pairs). Length is preserved (97).
mangle() { # <in.fq> <out.fq> : lowercase bases 10-15, set bases 50 & 52 to N
    awk 'NR % 4 == 2 {
        s = substr($0, 1, 9) tolower(substr($0, 10, 6)) substr($0, 16)
        s = substr(s, 1, 49) "N" substr(s, 51, 1) "N" substr(s, 53)
        print s
        next
    } { print }' "$1" > "$2"
}
mangle "$W/dup_1.fq" "$W/nlow_1.fq" || fail "generate N/lowercase R1"
mangle "$W/dup_2.fq" "$W/nlow_2.fq" || fail "generate N/lowercase R2"

# '-' fixture: a non-ACGT byte that encodes as N (4). Each read must be
# converted exactly once (DUPs in worker_bwt_memo, REPs in kernel1); the encoded
# bytes are asserted in test/unit/test_read_memo.cpp (the helper) and by the
# CHECK_BASES run below (the armed seed stage itself). Same uniform,
# deterministic mangle as above, so the repeats stay duplicate pairs.
dash() { # <in.fq> <out.fq> : set base 30 to '-'
    awk 'NR % 4 == 2 { print substr($0, 1, 29) "-" substr($0, 31); next } { print }' \
        "$1" > "$2"
}
dash "$W/dup_1.fq" "$W/dash_1.fq" || fail "generate '-' R1"
dash "$W/dup_2.fq" "$W/dash_2.fq" || fail "generate '-' R2"

run() { # run <tag> <mode> <threads> <prefix>
    local tag=$1 mode=$2 t=$3 p=$4
    "$BWA_MEM3" mem --dedup-reads "$mode" -t "$t" "$W/phix.fa" \
        "${p}_1.fq" "${p}_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}

for t in 1 4; do
    for p in dup uniq nlow dash; do
        run "off_${p}_t${t}" off "$t" "$W/$p"
        run "on_${p}_t${t}" on "$t" "$W/$p"
        run "auto_${p}_t${t}" auto "$t" "$W/$p"
        cmp "$W/off_${p}_t${t}.sam" "$W/on_${p}_t${t}.sam" || fail "on!=off  ($p, -t $t)"
        cmp "$W/off_${p}_t${t}.sam" "$W/auto_${p}_t${t}.sam" || fail "auto!=off ($p, -t $t)"
        ok "byte-identity off==on==auto ($p, -t $t)"
    done
done

# Thread determinism of the ON path specifically: the compaction and copy pass
# run under kt_for, so -t1 must equal -t4 with the memoize path live.
for p in dup nlow dash; do
    cmp "$W/on_${p}_t1.sam" "$W/on_${p}_t4.sam" || fail "on -t1 != -t4 ($p)"
    ok "thread determinism --dedup-reads on ($p, -t1 == -t4)"
done

# Non-vacuity: the memoize path must ACTUALLY be exercised, or on==off is a
# vacuous pass. In on-mode, BWAMEM3_DEDUP_READS_STATS must report dup>0 and that
# the memo engaged (final=ON). Capture the pipeline status: under `set -e` +
# `pipefail` a bare `stats=$(...)` would abort on a nonzero `mem` exit before
# fail() could report.
stats=""
if ! stats=$(BWAMEM3_DEDUP_READS_STATS=1 "$BWA_MEM3" mem --dedup-reads on -t 1 \
    "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2>&1 > /dev/null \
    | grep 'dedup-reads-stats'); then
    fail "dedup-reads-stats run failed"
fi
dup=$(awk -F'dup=' '{split($2, a, " "); print a[1]}' <<< "$stats")
fin=$(awk -F'final=' '{split($2, a, " "); print a[1]}' <<< "$stats")
[[ "${dup:-0}" -gt 0 ]] || fail "memoize path not exercised (dup=${dup:-0}); fixture is vacuous"
[[ "$fin" == "ON" ]] || fail "on-mode did not engage the memoize path (final=$fin)"
ok "memoize path exercised (${dup} duplicate pairs, final=ON)"

# Invariance instrument: BWAMEM3_DEDUP_READS_VERIFY aligns duplicates NORMALLY
# and asserts each one's regs equal its representative's, field-by-field
# (err_fatal on any divergence -> nonzero exit). This executes the
# position-invariance claim the copy path relies on, on real alignments. Output
# must still equal off (duplicates use their own regs; the copy is replaced by a
# compare).
BWAMEM3_DEDUP_READS_VERIFY=1 "$BWA_MEM3" mem --dedup-reads on -t 4 "$W/phix.fa" \
    "$W/dup_1.fq" "$W/dup_2.fq" 2> "$W/verify.err" | grep -v '^@PG' > "$W/verify.sam" \
    || fail "VERIFY run reported a regs-invariance divergence: $(tail -1 "$W/verify.err")"
cmp "$W/off_dup_t4.sam" "$W/verify.sam" || fail "VERIFY output != off"
ok "regs-invariance VERIFY holds (duplicate regs == representative regs)"

# VERIFY on a chunk the memo does not arm: one duplicate pair among 4801 is below
# auto's duplicate floor (5 per mille), so auto leaves the chunk unarmed, and
# VERIFY must still compare that duplicate (verified=1 on the stats line).
for m in 1 2; do
    {
        cat "$W/uniq_$m.fq"
        head -n 4 "$W/uniq_$m.fq" | awk 'NR == 1 { sub(/^@/, "@sparse_dup_") } { print }'
    } \
        > "$W/sparse_$m.fq" || fail "generate sparse-duplicate R$m"
done
run "off_sparse_t4" off 4 "$W/sparse"
BWAMEM3_DEDUP_READS_VERIFY=1 BWAMEM3_DEDUP_READS_STATS=1 "$BWA_MEM3" mem --dedup-reads auto -t 4 \
    "$W/phix.fa" "$W/sparse_1.fq" "$W/sparse_2.fq" 2> "$W/sparse_verify.err" \
    | grep -v '^@PG' > "$W/sparse_verify.sam" \
    || fail "sparse VERIFY run failed: $(tail -1 "$W/sparse_verify.err")"
cmp "$W/off_sparse_t4.sam" "$W/sparse_verify.sam" || fail "sparse VERIFY output != off"
sstats=$(grep 'dedup-reads-stats' "$W/sparse_verify.err") || fail "sparse VERIFY: no stats line"
sarm=$(awk -F'armed_chunks=' '{split($2, a, "/"); print a[1]}' <<< "$sstats")
sver=$(awk -F'verified=' '{split($2, a, " "); print a[1] + 0}' <<< "$sstats")
[[ "$sarm" == 0 ]] || fail "sparse VERIFY: auto armed $sarm chunks below its floor; the leg needs an unarmed chunk ($sstats)"
[[ "$sver" == 1 ]] || fail "sparse VERIFY compared $sver duplicate pairs on the unarmed chunk, expected 1 ($sstats)"
ok "VERIFY compares the duplicate on a chunk auto leaves unarmed (verified=$sver)"

# Multi-batch: a small -K splits the dup fixture into ~9 batches, so the
# pre-pass the pipeline's read step runs for each batch is handed to that
# batch's alignment while the previous one is still aligning. A batch given
# another batch's role[]/rep_pair[] would copy the wrong regs. -t 1 and -t 4
# (different work-item cuts) and the VERIFY instrument, each against off at the
# same -K.
KS=100000
kb() { # kb <tag> <mode> <threads> [env...]
    local tag=$1 mode=$2 t=$3
    shift 3
    env "$@" "$BWA_MEM3" mem -K "$KS" --dedup-reads "$mode" -t "$t" "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" || fail "$tag: mem run failed: $(tail -1 "$W/$tag.err")"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
kb kb_off off 1
kb kb_on_t1 on 1
kb kb_on_t4 on 4
kb kb_verify on 4 BWAMEM3_DEDUP_READS_VERIFY=1
nb=$(grep -c 'Calling mem_process_seqs' "$W/kb_on_t4.err" || true)
[[ "$nb" -ge 4 ]] || fail "-K $KS gave $nb batches; expected several"
for tag in kb_on_t1 kb_on_t4 kb_verify; do
    cmp "$W/kb_off.sam" "$W/$tag.sam" || fail "multi-batch $tag != off (-K $KS)"
done
kstats=""
if ! kstats=$(BWAMEM3_DEDUP_READS_STATS=1 "$BWA_MEM3" mem -K "$KS" --dedup-reads on -t 4 \
    "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2>&1 > /dev/null | grep 'dedup-reads-stats'); then
    fail "multi-batch dedup-reads-stats run failed"
fi
kdup=$(awk -F'dup=' '{split($2, a, " "); print a[1]}' <<< "$kstats")
[[ "${kdup:-0}" -gt 0 ]] || fail "multi-batch run exercised no duplicate pairs"
ok "multi-batch (-K $KS, $nb batches, $kdup duplicate pairs): on -t1 == on -t4 == VERIFY == off"

# Seed-stage instrument: BWAMEM3_DEDUP_READS_CHECK_BASES asserts, in the armed
# copy pass, that each duplicate read's 2-bit bases equal its representative's
# (err_fatal on any difference -> nonzero exit). worker_bwt_memo must convert
# each read -- DUPs itself, REPs through kernel1 -- and a DUP left in ASCII
# would differ from its representative. Unlike VERIFY it keeps the compaction,
# so it checks the path production runs. Run on the '-' and N/lowercase
# fixtures, whose bases are the ones the table maps; output must still equal off.
for p in dash nlow; do
    BWAMEM3_DEDUP_READS_CHECK_BASES=1 "$BWA_MEM3" mem --dedup-reads on -t 4 "$W/phix.fa" \
        "$W/${p}_1.fq" "$W/${p}_2.fq" 2> "$W/check_$p.err" | grep -v '^@PG' > "$W/check_$p.sam" \
        || fail "CHECK_BASES ($p): $(tail -1 "$W/check_$p.err")"
    cmp "$W/off_${p}_t4.sam" "$W/check_$p.sam" || fail "CHECK_BASES output != off ($p)"
    ok "seed-stage conversion CHECK_BASES holds ($p: duplicate bases == representative bases)"
done

# --fast: each read also carries the chains its cap dropped, which lower its MAPQ at
# the SAM stage, so a duplicate needs its representative's. Each R1 is a phix piece of 80
# bases that a copy of phix with a substitution every 80 bases also matches, more weakly,
# and a 70-base piece from elsewhere; both weaker chains are dropped. R2 lies downstream.
# Non-vacuity: dropped chains must change the MAPQ of some of these records.
{
    cat "$W/phix.fa"
    awk '/^>/ { next } { s = s $0 } END {
        printf ">copy\n"
        for (i = 1; i <= length(s); i++) {
            c = toupper(substr(s, i, 1))
            if (i % 80 == 0) c = c == "A" ? "C" : c == "C" ? "G" : c == "G" ? "T" : "A"
            printf "%s", c
        }
        printf "\n"
    }' "$W/phix.fa"
} > "$W/fast.fa" || fail "generate --fast reference"
"$BWA_MEM3" index "$W/fast.fa" > /dev/null 2>&1 || fail "index --fast reference"
awk -v out="$W/fast" '/^>/ { next } { s = s toupper($0) } END {
    c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"
    q = sprintf("%150s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 300; i++) {
        p = (i * 37) % 2000
        r1 = substr(s, p + 1, 80) substr(s, p + 2501, 70)
        r2 = ""
        for (j = 150; j >= 1; j--) r2 = r2 c[substr(s, p + 200 + j, 1)]
        for (r = 0; r < 8; r++) {
            printf "@f_%d_%d\n%s\n+\n%s\n", i, r, r1, q > (out "_1.fq")
            printf "@f_%d_%d\n%s\n+\n%s\n", i, r, r2, q > (out "_2.fq")
        }
    }
}' "$W/phix.fa" || fail "generate --fast fixture"
fast() { # fast <tag> <mode> <threads> [env...]
    local tag=$1 mode=$2 t=$3
    shift 3
    env "$@" "$BWA_MEM3" mem --fast --dedup-reads "$mode" -t "$t" "$W/fast.fa" \
        "$W/fast_1.fq" "$W/fast_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed: $(tail -1 "$W/$tag.err")"
}
fast fast_off off 1
fast fast_on_t1 on 1 BWAMEM3_DEDUP_READS_STATS=1
fast fast_on_t4 on 4
fast fast_auto auto 4
fast fast_verify on 4 BWAMEM3_DEDUP_READS_VERIFY=1
for tag in fast_on_t1 fast_on_t4 fast_auto fast_verify; do
    cmp "$W/fast_off.sam" "$W/$tag.sam" || fail "--fast $tag != off"
done
grep 'dedup-reads-stats' "$W/fast_on_t1.err" | grep -q 'final=ON' || fail "--fast: memo not engaged"
# The gate with its charge and without it: MAPQ must differ.
"$BWA_MEM3" mem --max-extend-chains 20 --extend-tie-frac 0.95 --extend-tie-floor 1 -t 4 "$W/fast.fa" \
    "$W/fast_1.fq" "$W/fast_2.fq" 2> /dev/null | grep -v '^@' > "$W/uncharged.sam" || fail "uncharged run failed"
"$BWA_MEM3" mem --max-extend-chains 20 --extend-tie-frac 0.95 --extend-tie-floor 1 --extend-csub -t 4 "$W/fast.fa" \
    "$W/fast_1.fq" "$W/fast_2.fq" 2> /dev/null | grep -v '^@' > "$W/charged.sam" || fail "charged run failed"
nc=$(cut -f5 "$W/charged.sam" | paste - <(cut -f5 "$W/uncharged.sam") | awk '$1 != $2 { n++ } END { print n + 0 }')
[[ "$nc" -gt 0 ]] || fail "--fast: no dropped chain lowers a MAPQ; fixture is vacuous"
ok "--fast: dropped chains travel with a duplicate (on -t1 == on -t4 == auto == VERIFY == off; they set $nc MAPQs)"

# --meth: the memo also runs under --meth, keyed on each read's ORIGINAL bases
# and read number (extension scores meth_orig_seq, not the projected read
# kernel1 seeds on). Reads are bisulfite-converted deterministically (R1 C->T
# except CpG, R2 G->A except CpG), the same way in every repeat, so repeats stay
# duplicate pairs. The "mix" fixture leaves R1 unconverted in every other
# record: those pairs have the SAME projected bases as their converted repeats
# but different original bases, so a key on the projected read alone would
# wrongly group them. Both scorings; off == on == auto, VERIFY, CHECK_BASES and
# non-vacuity, as above.
cp "$W/phix.fa" "$W/phixm.fa" || fail "copy meth reference"
"$BWA_MEM3" index --meth "$W/phixm.fa" > /dev/null 2>&1 || fail "index --meth"
bsconv() { # <in.fq> <out.fq> <r1|r2> <all|even> : deterministic bisulfite conversion
    awk -v mate="$3" -v which="$4" 'NR % 4 == 2 {
        rec = (NR - 2) / 4
        if (which == "even" && rec % 2 == 1) { print; next }
        n = length($0); o = ""
        for (i = 1; i <= n; i++) {
            c = substr($0, i, 1)
            if (mate == "r1" && c == "C" && substr($0, i + 1, 1) != "G") c = "T"
            if (mate == "r2" && c == "G" && substr($0, i - 1, 1) != "C") c = "A"
            o = o c
        }
        print o
        next
    } { print }' "$1" > "$2"
}
bsconv "$W/dup_1.fq" "$W/mdup_1.fq" r1 all || fail "generate meth R1"
bsconv "$W/dup_2.fq" "$W/mdup_2.fq" r2 all || fail "generate meth R2"
bsconv "$W/dup_1.fq" "$W/mmix_1.fq" r1 even || fail "generate meth mix R1"
cp "$W/mdup_2.fq" "$W/mmix_2.fq" || fail "generate meth mix R2"
# The N / lowercase and '-' mangles on top of the conversion, so the --meth key's original bases
# and its compare encode run on non-ACGT bytes too.
for r in 1 2; do
    mangle "$W/mdup_$r.fq" "$W/mnlow_$r.fq" || fail "generate meth N/lowercase R$r"
    dash "$W/mdup_$r.fq" "$W/mdash_$r.fq" || fail "generate meth '-' R$r"
done
mrun() { # mrun <tag> <mode> <threads> <prefix> <scoring> [env...]
    local tag=$1 mode=$2 t=$3 p=$4 sc=$5
    shift 5
    env "$@" "$BWA_MEM3" mem --meth --meth-scoring "$sc" --dedup-reads "$mode" -t "$t" "$W/phixm.fa" \
        "${p}_1.fq" "${p}_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem --meth run failed: $(tail -1 "$W/$tag.err")"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
for sc in collapsed genomic; do
    for p in mdup mmix mnlow mdash; do
        for t in 1 4; do
            mrun "m_off_${p}_${sc}_t$t" off "$t" "$W/$p" "$sc"
            mrun "m_on_${p}_${sc}_t$t" on "$t" "$W/$p" "$sc"
            mrun "m_auto_${p}_${sc}_t$t" auto "$t" "$W/$p" "$sc"
            cmp "$W/m_off_${p}_${sc}_t$t.sam" "$W/m_on_${p}_${sc}_t$t.sam" || fail "--meth on!=off ($p, $sc, -t $t)"
            cmp "$W/m_off_${p}_${sc}_t$t.sam" "$W/m_auto_${p}_${sc}_t$t.sam" || fail "--meth auto!=off ($p, $sc, -t $t)"
        done
        cmp "$W/m_on_${p}_${sc}_t1.sam" "$W/m_on_${p}_${sc}_t4.sam" || fail "--meth on -t1 != -t4 ($p, $sc)"
        mrun "m_verify_${p}_$sc" on 4 "$W/$p" "$sc" BWAMEM3_DEDUP_READS_VERIFY=1
        cmp "$W/m_off_${p}_${sc}_t4.sam" "$W/m_verify_${p}_$sc.sam" || fail "--meth VERIFY output != off ($p, $sc)"
        mrun "m_check_${p}_$sc" on 4 "$W/$p" "$sc" BWAMEM3_DEDUP_READS_CHECK_BASES=1
        cmp "$W/m_off_${p}_${sc}_t4.sam" "$W/m_check_${p}_$sc.sam" || fail "--meth CHECK_BASES output != off ($p, $sc)"
        ok "--meth byte-identity off==on==auto, -t1==-t4, VERIFY, CHECK_BASES ($p, $sc)"
    done
done
# Non-vacuity: mdup's 8 repeats per window collapse to one; in mmix the
# unconverted-R1 records are their own group, so it has fewer duplicates than
# mdup (2 representatives per window instead of 1) -- the original bases split
# pairs whose projected bases match.
mdupn() { # mdupn <prefix> -> duplicate pairs reported in on-mode
    BWAMEM3_DEDUP_READS_STATS=1 "$BWA_MEM3" mem --meth --dedup-reads on -t 1 "$W/phixm.fa" \
        "${1}_1.fq" "${1}_2.fq" 2>&1 > /dev/null | grep 'dedup-reads-stats' \
        | awk -F'dup=' '{split($2, a, " "); print a[1]}'
}
md=$(mdupn "$W/mdup") || fail "--meth stats run failed (mdup)"
mm=$(mdupn "$W/mmix") || fail "--meth stats run failed (mmix)"
mn=$(mdupn "$W/mnlow") || fail "--meth stats run failed (mnlow)"
mh=$(mdupn "$W/mdash") || fail "--meth stats run failed (mdash)"
[[ "${md:-0}" -eq 4200 ]] || fail "--meth memo: expected 4200 duplicate pairs on mdup, got ${md:-0}"
[[ "${mm:-0}" -eq 3600 ]] || fail "--meth memo: expected 3600 duplicate pairs on mmix (original bases split groups), got ${mm:-0}"
# The mangles are the same in every repeat, so the repeats stay duplicate pairs.
[[ "${mn:-0}" -eq 4200 ]] || fail "--meth memo: expected 4200 duplicate pairs on mnlow, got ${mn:-0}"
[[ "${mh:-0}" -eq 4200 ]] || fail "--meth memo: expected 4200 duplicate pairs on mdash, got ${mh:-0}"
ok "--meth memoize path exercised (mdup $md, mmix $mm, mnlow $mn, mdash $mh duplicate pairs)"
# --meth auto arms a chunk on its own duplicate rate (>= 2%) instead of the
# net-cycles A/B, so on the dup-rich fixture it arms from the first chunk; and
# after a near-duplicate-free chunk it skips the pre-pass for a while. Both
# keep the output equal to off: a dup-rich multi-chunk run (armed chunks) and a
# duplicate-free one (skipped chunks).
mauto=""
if ! mauto=$(BWAMEM3_DEDUP_READS_STATS=1 "$BWA_MEM3" mem --meth -t 1 "$W/phixm.fa" \
    "$W/mdup_1.fq" "$W/mdup_2.fq" 2>&1 > /dev/null | grep 'dedup-reads-stats'); then
    fail "--meth auto stats run failed"
fi
marm=$(awk -F'armed_chunks=' '{split($2, a, "/"); print a[1]}' <<< "$mauto")
[[ "${marm:-0}" -ge 1 ]] || fail "--meth auto did not arm on the dup-rich fixture ($mauto)"
bsconv "$W/uniq_1.fq" "$W/muniq_1.fq" r1 all || fail "generate meth unique R1"
bsconv "$W/uniq_2.fq" "$W/muniq_2.fq" r2 all || fail "generate meth unique R2"
for p in mdup muniq; do
    for mode in off auto; do
        "$BWA_MEM3" mem --meth -K "$KS" --dedup-reads "$mode" -t 4 "$W/phixm.fa" "$W/${p}_1.fq" "$W/${p}_2.fq" \
            2> "$W/mk_${p}_$mode.err" | grep -v '^@PG' > "$W/mk_${p}_$mode.sam" \
            || fail "--meth -K $KS $p $mode: $(tail -1 "$W/mk_${p}_$mode.err")"
    done
    cmp "$W/mk_${p}_off.sam" "$W/mk_${p}_auto.sam" || fail "--meth multi-chunk auto != off ($p)"
done
ok "--meth auto rule (armed $marm chunk(s) on mdup; multi-chunk auto == off on mdup and muniq)"
# The skip itself, not only its output: duplicate-free chunks, then dup-rich ones. The first chunk
# is under the 5 per mille floor, so auto skips the pre-pass for the default re-probe period (far
# longer than this run) and memoizes no chunk, though the later ones are mostly duplicates. Probing
# again after every skipped chunk (BWAMEM3_DEDUP_READS_REPROBE=1) memoizes some of them, so the
# input can arm, and a run that stopped skipping would too.
cat "$W/muniq_1.fq" "$W/mdup_1.fq" > "$W/mud_1.fq" || fail "build the unique-then-dup R1"
cat "$W/muniq_2.fq" "$W/mdup_2.fq" > "$W/mud_2.fq" || fail "build the unique-then-dup R2"
mudrun() { # mudrun <tag> [env...]: SAM to $W/mud_<tag>.sam, stderr (stats line) to $W/mud_<tag>.err
    local tag=$1
    shift
    env BWAMEM3_DEDUP_READS_STATS=1 "$@" "$BWA_MEM3" mem --meth -K "$KS" -t 1 "$W/phixm.fa" \
        "$W/mud_1.fq" "$W/mud_2.fq" 2> "$W/mud_$tag.err" | grep -v '^@PG' > "$W/mud_$tag.sam" \
        || fail "--meth unique-then-dup $tag run failed: $(tail -1 "$W/mud_$tag.err")"
}
armed_of() { awk -F'armed_chunks=' '{split($2, a, "/"); print a[1]}' <<< "$1"; }
chunks_of() { awk -F'armed_chunks=' '{split($2, a, "/"); print a[2] + 0}' <<< "$1"; }
mudrun off BWAMEM3_DEDUP_READS=off
mudrun skip BWAMEM3_DEDUP_READS=auto
mudrun probe BWAMEM3_DEDUP_READS=auto BWAMEM3_DEDUP_READS_REPROBE=1
mskip=$(grep 'dedup-reads-stats' "$W/mud_skip.err") || fail "--meth unique-then-dup: no stats line"
mprobe=$(grep 'dedup-reads-stats' "$W/mud_probe.err") || fail "--meth unique-then-dup REPROBE=1: no stats line"
[[ $(chunks_of "$mskip") -gt 1 ]] || fail "--meth unique-then-dup: expected several chunks ($mskip)"
[[ $(armed_of "$mskip") -eq 0 ]] || fail "--meth auto memoized after a duplicate-free chunk ($mskip)"
[[ $(armed_of "$mprobe") -ge 1 ]] || fail "--meth auto at REPROBE=1 never memoized the dup-rich chunks ($mprobe)"
cmp "$W/mud_off.sam" "$W/mud_skip.sam" || fail "--meth unique-then-dup auto != off"
cmp "$W/mud_off.sam" "$W/mud_probe.sam" || fail "--meth unique-then-dup auto REPROBE=1 != off"
ok "--meth auto skips the pre-pass after a duplicate-free chunk ($mskip; at REPROBE=1: $mprobe)"

# CLI validation: a bad value and an explicit-but-empty value are both fatal
# (the empty form must NOT silently inherit the env), and usage advertises the
# flag. Mirrors dedup_byte_identity.sh's --dedup checks.
if "$BWA_MEM3" mem --dedup-reads bogus "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    > /dev/null 2> "$W/bogus.err"; then
    fail "--dedup-reads bogus should be fatal"
fi
grep -q "expected off|on|auto" "$W/bogus.err" || fail "--dedup-reads bogus: wrong error"
if BWAMEM3_DEDUP_READS=on "$BWA_MEM3" mem --dedup-reads= "$W/phix.fa" \
    "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/empty.err"; then
    fail "--dedup-reads= (empty) should be fatal"
fi
grep -q "expected off|on|auto" "$W/empty.err" || fail "--dedup-reads= empty: wrong error"
# `mem` with no args exits non-zero after printing usage() to stderr; capture
# first so `set -o pipefail` does not fail the pipeline on that exit code (the
# all_tiers_parity.sh / dedup_byte_identity.sh house pattern).
USAGE_OUT="$("$BWA_MEM3" mem 2>&1 || true)"
grep -q -- '--dedup-reads STR' <<< "$USAGE_OUT" || fail "usage() missing --dedup-reads"
ok "CLI flags (--dedup-reads / validation / usage)"
