#!/usr/bin/env bash
# Ordinary indexing refuses existing output artifacts unless --force is given.
# A failed ordinary --force build keeps the old index; the final install moves are
# not atomic as a set, and no test here claims concurrent-reader safety.
# Env: BWA_MEM3 (required executable); optional CC (default cc) for the install
# fault library (Linux only, LD_PRELOAD; SKIP: elsewhere, a FAIL with
# INDEX_INSTALL_FAULT_REQUIRED=1); INDEX_OVERWRITE_FSIZE=0 skips (SKIP:) the two
# RLIMIT_FSIZE legs, whose cap would also truncate a gcov-instrumented binary's
# counter files. Fixtures are generated in private scratch.
set -euo pipefail
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
[[ -n ${BWA_MEM3:-} ]] || fail "BWA_MEM3 must be set"
case "$BWA_MEM3" in
    /*) BIN=$BWA_MEM3 ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x $BIN ]] || fail "BWA_MEM3 is not executable"
SRC_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
printf '>chrA\n' > a.fa
printf '>chrB\n' > b.fa
for _ in {1..100}; do
    printf 'ACGTTGCAAGCTTAGCGATCCGATGCTAGCAT\n' >> a.fa
    printf 'TGCAACGTCGATTACGCATGCCTAGGATCGTAACG\n' >> b.fa
done
index() { "$BIN" index -t 1 "$@" > build.out 2> build.err || {
    cat build.err >&2
    fail "index $*"
}; }
reject() {
    if "$BIN" index -t 1 "$@" > reject.out 2> reject.err; then fail "accepted index $*"; fi
    grep -qF 'use --force' reject.err || {
        cat reject.err >&2
        fail "missing --force guidance"
    }
}
index --emit-unpacked-ref a.fa
mkdir saved
for suffix in amb ann pac bwt.2bit.64 0123; do cp "a.fa.$suffix" "saved/$suffix"; done
cp a.fa saved/input
reject a.fa
reject -p a.fa b.fa
for suffix in amb ann pac bwt.2bit.64 0123; do cmp "a.fa.$suffix" "saved/$suffix" || fail "refusal changed $suffix"; done
cmp a.fa saved/input || fail "refusal changed the input FASTA"
echo 'PASS: same-reference and changed-reference overwrites refused without mutation'

index --force --emit-unpacked-ref a.fa
for suffix in amb ann pac bwt.2bit.64 0123; do cmp "a.fa.$suffix" "saved/$suffix" || fail "forced same-reference build changed $suffix"; done
index --force --emit-unpacked-ref -p a.fa b.fa
index --emit-unpacked-ref -p fresh b.fa
for suffix in amb ann pac bwt.2bit.64 0123; do cmp "a.fa.$suffix" "fresh.$suffix" || fail "forced replacement differs from fresh $suffix"; done
cmp a.fa saved/input || fail "forced rebuild changed input FASTA"
echo 'PASS: forced same-reference and explicit-prefix changed-reference builds match fresh output'

# Any one artifact is enough, including a partial index and an optional .0123.
for suffix in amb ann pac bwt.2bit.64 0123; do
    mkdir "partial-$suffix"
    printf 'existing artifact\n' > "partial-$suffix/ref.$suffix"
    cp "partial-$suffix/ref.$suffix" expected
    reject -p "partial-$suffix/ref" b.fa
    cmp "partial-$suffix/ref.$suffix" expected || fail "partial $suffix changed"
    [[ $(find "partial-$suffix" -type f | wc -l) -eq 1 ]] || fail "partial refusal wrote files"
    index --force -p "partial-$suffix/ref" b.fa
    for core in amb ann pac bwt.2bit.64; do cmp "partial-$suffix/ref.$core" "fresh.$core" || fail "forced partial $suffix differs"; done
done
echo 'PASS: partial indexes require --force and can then be rebuilt'

# Validate every destination before modifying any earlier artifact. Force must
# not follow symlinks, overwrite a source alias, or replace unrelated sidecars.
for kind in symlink dangling hardlink directory input; do
    mkdir "$kind"
    printf 'keep this artifact\n' > "$kind/ref.ann"
    cp "$kind/ref.ann" keep-ann
    case "$kind" in
        symlink) ln -s "$WORK/b.fa" "$kind/ref.pac" ;;
        dangling) ln -s "$WORK/missing" "$kind/ref.pac" ;;
        hardlink) ln b.fa "$kind/ref.pac" ;;
        directory) mkdir "$kind/ref.pac" ;;
        input) cp b.fa "$kind/ref.pac" ;;
    esac
    input=b.fa
    [[ $kind != input ]] || input="$kind/ref.pac"
    cp "$input" keep-input
    if "$BIN" index --force -t 1 -p "$kind/ref" "$input" > unsafe.out 2> unsafe.err; then fail "accepted unsafe $kind output"; fi
    grep -qF 'unsafe output collision' unsafe.err || {
        cat unsafe.err >&2
        fail "wrong unsafe-output diagnostic"
    }
    cmp "$kind/ref.ann" keep-ann || fail "unsafe preflight changed an earlier output"
    cmp "$input" keep-input || fail "unsafe preflight changed the input"
done
# The unsafe destination comes after safe, replaceable .pac/.ann/.amb files: a
# writer that validated each artifact only as it reached it would replace them first.
mkdir late-unsafe
for suffix in pac ann amb; do printf 'earlier %s artifact\n' "$suffix" > "late-unsafe/ref.$suffix"; done
cp -R late-unsafe keep-late
ln -s "$WORK/a.fa" late-unsafe/ref.bwt.2bit.64
cp a.fa keep-input
if "$BIN" index --force -t 1 -p late-unsafe/ref b.fa > unsafe.out 2> unsafe.err; then fail "accepted unsafe .bwt.2bit.64 output"; fi
grep -qF 'unsafe output collision' unsafe.err || {
    cat unsafe.err >&2
    fail "wrong unsafe-output diagnostic for .bwt.2bit.64"
}
for suffix in pac ann amb; do cmp "late-unsafe/ref.$suffix" "keep-late/ref.$suffix" || fail "unsafe .bwt.2bit.64 preflight changed earlier $suffix"; done
[[ $(find late-unsafe -type f | wc -l) -eq 3 ]] || fail "unsafe .bwt.2bit.64 preflight wrote files"
cmp a.fa keep-input || fail "unsafe .bwt.2bit.64 preflight changed the symlink target"
mkdir sidecars
printf 'unrelated ALT metadata\n' > sidecars/ref.alt
printf 'unrelated header metadata\n' > sidecars/ref.hdr
cp sidecars/ref.alt keep-alt
cp sidecars/ref.hdr keep-hdr
index -p sidecars/ref b.fa
index --force -p sidecars/ref b.fa
cmp sidecars/ref.alt keep-alt || fail "ordinary indexing replaced .alt"
cmp sidecars/ref.hdr keep-hdr || fail "ordinary indexing replaced .hdr"
echo 'PASS: forced indexing rejects aliases/symlinks/directories and preserves sidecars'

# <prefix>.tsa16 (the --low-memory sidecar, which describes one index's text) is an
# output too: alone it stops a build without --force; --force removes it once the new
# index is written; a symlink is refused even with --force; a rebuild refused by the
# build's own checks (an empty reference) keeps the old index and its sidecar; and the
# --meth build removes both sidecars under --force.
mkdir t-alone
printf 'old sidecar\n' > t-alone/ref.tsa16
cp t-alone/ref.tsa16 keep-tsa
reject -p t-alone/ref b.fa
cmp t-alone/ref.tsa16 keep-tsa || fail "refusal changed .tsa16"
index --force -p t-alone/ref b.fa
[[ ! -e t-alone/ref.tsa16 ]] || fail "forced build kept the old .tsa16"
mkdir t-link
ln -s "$WORK/b.fa" t-link/ref.tsa16
if "$BIN" index --force -t 1 -p t-link/ref b.fa > unsafe.out 2> unsafe.err; then fail "accepted a symlinked .tsa16"; fi
grep -qF 'unsafe output collision' unsafe.err || fail "wrong unsafe-output diagnostic for .tsa16"
mkdir t-keep
index --low-memory -p t-keep/ref a.fa
[[ -s t-keep/ref.tsa16 ]] || fail "index --low-memory wrote no .tsa16"
cp t-keep/ref.tsa16 keep-tsa
: > empty.fa
if "$BIN" index --force -t 1 -p t-keep/ref empty.fa > refused.out 2> refused.err; then fail "indexed an empty reference"; fi
cmp t-keep/ref.tsa16 keep-tsa || fail "a refused rebuild removed the still-valid .tsa16"
mkdir t-meth
cp a.fa t-meth/ref.fa
index --meth --low-memory t-meth/ref.fa
[[ -s t-meth/ref.fa.tsa16 && -s t-meth/ref.fa.meth.tsa16 ]] || fail "index --meth --low-memory wrote no sidecars"
index --meth --force t-meth/ref.fa
[[ ! -e t-meth/ref.fa.tsa16 && ! -e t-meth/ref.fa.meth.tsa16 ]] || fail "index --meth --force kept an old sidecar"
echo 'PASS: .tsa16 is a checked output, removed by a committed --force rebuild only'

# A --force rebuild builds the whole index (FM index included) in a staging
# directory and installs it only once it is complete, so one that fails in the
# FM-index build leaves the old index byte-identical and usable. The new reference
# has the old one's length (re-masked to N), where a mix of old and new files would
# load and align against the wrong text. The old index also has a .0123 and a
# .tsa16. Leg 1 fails the FM write itself (a 4 KiB RLIMIT_FSIZE, above the new .pac
# but below the ~10 KiB .bwt.2bit.64); leg 2 runs under the same limit with
# --emit-unpacked-ref --low-memory and fails earlier, on the 6.4 KB staged .0123,
# which the staging cleanup must then remove; leg 3 fails the FM build's scratch
# directory (--tmp-dir naming a missing path).
mkdir stale-bwt
cp a.fa stale-bwt/ref.fa
index --emit-unpacked-ref --low-memory stale-bwt/ref.fa
mkdir stale-bwt/saved
kept=(amb ann pac bwt.2bit.64 0123 tsa16)
for suffix in "${kept[@]}"; do
    [[ -s stale-bwt/ref.fa.$suffix ]] || fail "the first build wrote no $suffix"
    cp "stale-bwt/ref.fa.$suffix" "stale-bwt/saved/$suffix"
done
bases=$(sed -n 3p a.fa)
printf '@r\n%s\n+\n%s\n' "$bases" "${bases//?/I}" > r.fq
mem_records() { "$BIN" mem -t 1 stale-bwt/ref.fa r.fq 2> mem.err | grep -v '^@PG' || {
    cat mem.err >&2
    fail "mem against stale-bwt/ref.fa"
}; }
mem_records > before.sam
grep -q $'^r\t0\tchrA\t' before.sam || fail "the old index did not place the read"
sed '2s/[ACGT]/N/g' a.fa > stale-bwt/ref.fa
check_kept() {
    for suffix in "${kept[@]}"; do
        cmp "stale-bwt/ref.fa.$suffix" "stale-bwt/saved/$suffix" || fail "$1 changed the old $suffix"
    done
    [[ -z $(find stale-bwt -maxdepth 1 -name 'ref.fa.tmp*') ]] || fail "$1 left its staging directory"
    mem_records > after.sam
    cmp before.sam after.sam || fail "$1 changed mem output against the old index"
}
if [[ ${INDEX_OVERWRITE_FSIZE:-1} == 0 ]]; then
    echo 'SKIP: the RLIMIT_FSIZE legs (INDEX_OVERWRITE_FSIZE=0)'
else
    if (
        trap '' XFSZ
        ulimit -f 4
        exec "$BIN" index --force -t 1 stale-bwt/ref.fa
    ) > fsize.out 2> fsize.err; then fail "index --force succeeded past a 4 KiB file-size limit"; fi
    grep -qF 'File too large' fsize.err || {
        cat fsize.err >&2
        fail "index --force under a file-size limit failed for another reason"
    }
    check_kept "a --force rebuild failing in the FM-index write"
    echo 'PASS: a --force rebuild failing in the FM-index write leaves the old index intact and usable'

    if (
        trap '' XFSZ
        ulimit -f 4
        exec "$BIN" index --force -t 1 --emit-unpacked-ref --low-memory stale-bwt/ref.fa
    ) > fsize.out 2> fsize.err; then fail "index --force --emit-unpacked-ref succeeded past a 4 KiB file-size limit"; fi
    grep -q '\.0123.*File too large' fsize.err || {
        cat fsize.err >&2
        fail "index --force --emit-unpacked-ref under a file-size limit did not fail writing the .0123"
    }
    check_kept "a --force --emit-unpacked-ref --low-memory rebuild failing in the FM-index build"
    echo 'PASS: a failed --force --emit-unpacked-ref --low-memory rebuild leaves the old index, .0123 and .tsa16 intact'
fi

if "$BIN" index --force -t 1 --tmp-dir "$WORK/no-such-dir" stale-bwt/ref.fa > tmpdir.out 2> tmpdir.err; then
    fail "index --force succeeded with a missing --tmp-dir"
fi
grep -qF 'no-such-dir' tmpdir.err || {
    cat tmpdir.err >&2
    fail "index --force with a missing --tmp-dir failed for another reason"
}
check_kept "a --force rebuild with a missing --tmp-dir"
echo 'PASS: a --force rebuild with a missing --tmp-dir leaves the old index intact and usable'

# Legs 4 and 5 fail the install itself, through a test-only LD_PRELOAD library
# (test/index_install_fault_shim.c). Leg 4 fails removing the old FM index, before
# anything at the prefix has changed: the old index must survive. Leg 5 fails
# moving the staged .ann, after the old FM index is gone: the prefix must be left
# with no .bwt.2bit.64 (so mem refuses it), and the staging directory, named in
# the error, must be kept with the files not yet moved.
if [[ $(uname -s) != Linux ]]; then
    [[ ${INDEX_INSTALL_FAULT_REQUIRED:-0} != 1 ]] || fail "install fault injection needs Linux (LD_PRELOAD); INDEX_INSTALL_FAULT_REQUIRED=1"
    echo 'SKIP: install fault injection needs Linux (LD_PRELOAD)'
else
    "${CC:-cc}" -shared -fPIC -O2 -o shim.so "$SRC_DIR/index_install_fault_shim.c" -ldl > shim.log 2>&1 || {
        cat shim.log >&2
        fail "compiling the install fault library"
    }
    if env LD_PRELOAD="$WORK/shim.so" BWA_IF_UNLINK=stale-bwt/ref.fa.bwt.2bit.64 BWA_IF_LOG="$WORK/unlink.log" \
        "$BIN" index --force -t 1 stale-bwt/ref.fa > unlink.out 2> unlink.err; then
        fail "index --force succeeded when the old FM index could not be removed"
    fi
    grep -qx 'unlink stale-bwt/ref.fa.bwt.2bit.64' unlink.log || fail "the unlink injection did not fire"
    grep -qF 'cannot remove stale-bwt/ref.fa.bwt.2bit.64' unlink.err || {
        cat unlink.err >&2
        fail "index --force with a failing unlink failed for another reason"
    }
    check_kept "a --force rebuild that cannot remove the old FM index"
    echo 'PASS: a --force rebuild that cannot remove the old FM index leaves the old index intact and usable'

    if env LD_PRELOAD="$WORK/shim.so" BWA_IF_RENAME=stale-bwt/ref.fa.ann BWA_IF_LOG="$WORK/rename.log" \
        "$BIN" index --force -t 1 stale-bwt/ref.fa > rename.out 2> rename.err; then
        fail "index --force succeeded when a staged file could not be moved"
    fi
    grep -qx 'rename stale-bwt/ref.fa.ann' rename.log || fail "the rename injection did not fire"
    grep -qF 'is now incomplete' rename.err || {
        cat rename.err >&2
        fail "index --force with a failing move did not report an incomplete index"
    }
    [[ ! -e stale-bwt/ref.fa.bwt.2bit.64 ]] || fail "a failed move left an FM index beside the new packed files"
    staging=$(find stale-bwt -maxdepth 1 -type d -name 'ref.fa.tmp*')
    [[ -n $staging && $staging != *$'\n'* ]] || fail "a failed move did not keep exactly one staging directory"
    grep -qF "$staging" rename.err || fail "the error does not name the kept staging directory $staging"
    for suffix in ann amb bwt.2bit.64; do
        [[ -s $staging/pack.$suffix ]] || fail "the kept staging directory lacks the unmoved $suffix"
    done
    if "$BIN" mem -t 1 stale-bwt/ref.fa r.fq > /dev/null 2> mem.err; then
        fail "mem loaded the index a failed move left incomplete"
    fi
    rm -rf -- "$staging"
    echo 'PASS: a --force rebuild whose move fails leaves an index that refuses to load, and keeps the unmoved files'
fi

# Once the cause is fixed, the same --force rebuild installs the new index.
index --force stale-bwt/ref.fa
index -p stale-bwt/fresh stale-bwt/ref.fa
for suffix in amb ann pac bwt.2bit.64; do
    cmp "stale-bwt/ref.fa.$suffix" "stale-bwt/fresh.$suffix" || fail "the retried --force rebuild differs from fresh $suffix"
done
echo 'PASS: the retried --force rebuild matches fresh output'
# A prefix too long for the staged paths is refused before anything is written,
# for an ordinary and a --meth build. Its length is PATH_MAX - 25 or - 24: long
# enough that the staged paths (34 more bytes, 39 under --meth) do not fit, short
# enough that every output path the overwrite check inspects (at most 17 more
# bytes, <prefix>.meth.bwt.2bit.64) still does, so the staged-path check is the
# one that refuses it.
path_max=$(getconf PATH_MAX / 2> /dev/null || echo 4096)
long=deep
while ((${#long} < path_max)); do long+=/d12345678; done
long=${long:0:path_max-24}
long=${long%/}
for mode in ordinary meth; do
    args=(-t 1 -p "$long" a.fa)
    [[ $mode == ordinary ]] || args=(--meth "${args[@]}")
    if "$BIN" index "${args[@]}" > long.out 2> long.err; then fail "a $mode index with a ${#long}-byte prefix succeeded"; fi
    grep -qF 'output prefix too long' long.err || {
        cat long.err >&2
        fail "a $mode index with a ${#long}-byte prefix failed for another reason"
    }
    [[ ! -e deep ]] || fail "a $mode index with a too-long prefix created deep/"
done
echo 'PASS: a prefix too long for the staged paths is refused (ordinary and --meth)'

# A record whose sequence lines hold only whitespace has no bases, and is refused as
# an empty record is: by the --meth preflight before any output is removed, and by the
# plain build while it packs in staging.
printf '>chrW\n  \t \n\r\n' > blank.fa
cp blank.fa saved-blank
mkdir ws-meth ws-plain ws-only
index --meth -p ws-meth/ref a.fa
index -p ws-plain/ref a.fa
index --meth --meth-only -p ws-only/ref a.fa
for dir in ws-meth ws-plain ws-only; do
    mkdir "keep-$dir"
    cp "$dir"/ref.* "keep-$dir/"
done
refuse_blank() {
    local dir=$1 want=$2
    shift 2
    if "$BIN" index -t 1 "$@" -p "$dir/ref" blank.fa > blank.out 2> blank.err; then
        fail "index $* indexed a whitespace-only reference"
    fi
    grep -qF "$want" blank.err || {
        cat blank.err >&2
        fail "index $* on a whitespace-only reference: expected '$want'"
    }
    [[ $(find "$dir" -type f | wc -l) -eq $(find "keep-$dir" -type f | wc -l) ]] \
        || fail "index $* on a whitespace-only reference changed the file count in $dir"
    local kept
    for kept in "keep-$dir"/*; do
        cmp "$kept" "$dir/${kept##*/}" || fail "index $* on a whitespace-only reference changed ${kept##*/}"
    done
}
refuse_blank ws-meth "contig 'chrW' has no bases" --meth --force
refuse_blank ws-only "contig 'chrW' has no bases" --meth --meth-only --force
refuse_blank ws-plain "contig 'chrW' has no bases" --force
# With no index at the prefix, --meth-only writes nothing (it used to leave a
# 0-base .ann/.amb/.pac behind).
mkdir ws-new
if "$BIN" index -t 1 --meth --meth-only -p ws-new/ref blank.fa > blank.out 2> blank.err; then
    fail 'index --meth --meth-only indexed a whitespace-only reference'
fi
[[ -z $(find ws-new -type f) ]] || fail 'index --meth --meth-only on a whitespace-only reference wrote files'
# A reference with no record at all never reaches the contig check.
: > no-records.fa
if "$BIN" index -t 1 --meth --force -p ws-meth/ref no-records.fa > blank.out 2> blank.err; then
    fail 'index --meth indexed a reference with no records'
fi
grep -qF 'cannot read a nonempty reference' blank.err || {
    cat blank.err >&2
    fail 'index --meth on a reference with no records: expected the nonempty-reference error'
}
cmp blank.fa saved-blank || fail 'a refused whitespace-only build changed its input'
echo 'PASS: a whitespace-only reference is refused before any existing output is removed'
# A repeated name or a record with no bases is refused before any output is
# removed or written, naming the contig as the index would (`> chrE` is chrE).
printf '>chrR\nACGTTGCA\n>chrR\nTTGCAACG\n' > repeated.fa
printf '>chrA\nACGTTGCA\n>chrE\n>chrB\nTTGCAACG\n' > empty.fa
printf '>chrA\nACGTTGCA\n> chrE desc\n' > blank-led.fa
for mode in "" "--meth" "--meth --meth-only"; do
    read -r -a flags <<< "$mode"
    rm -rf held keep-held absent
    mkdir held absent
    index ${flags[@]+"${flags[@]}"} -p held/ref a.fa
    cp -R held keep-held
    for input in repeated empty blank-led; do
        case $input in
            repeated) want="contig name 'chrR' appears more than once" ;;
            *) want="contig 'chrE' has no bases" ;;
        esac
        for dir in held absent; do
            if "$BIN" index --force -t 1 ${flags[@]+"${flags[@]}"} -p "$dir/ref" "$input.fa" > contig.out 2> contig.err; then
                fail "index $mode accepted $input.fa"
            fi
            grep -qF "ERROR: $want" contig.err || {
                cat contig.err >&2
                fail "index $mode on $input.fa: expected '$want'"
            }
        done
        diff -r held keep-held > /dev/null || fail "index $mode refusing $input.fa changed the existing index"
        [[ -z $(ls -A absent) ]] || fail "index $mode refusing $input.fa left files behind: $(ls -A absent)"
    done
done
echo 'PASS: a repeated or empty contig is refused with every output left as it was (ordinary, --meth, --meth-only)'
echo 'PASS: index_overwrite'
