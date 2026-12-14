#!/usr/bin/env bash
# Ordinary indexing refuses existing output artifacts unless --force is given.
# Forced writes are not transactional; no test here claims concurrent-reader safety.
# Env: BWA_MEM3 (required executable). Fixtures are generated in private scratch.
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

# A --force rebuild that fails in the FM-index build, after the new .pac/.ann/.amb
# are in place (here past a 4 KiB RLIMIT_FSIZE, below the ~10 KiB .bwt.2bit.64),
# must not leave the old .bwt.2bit.64 beside them: for a reference of the same
# length (re-masked) that mix loads and aligns. The half-built index must fail to load.
mkdir stale-bwt
cp a.fa stale-bwt/ref.fa
index stale-bwt/ref.fa
sed '2s/[ACGT]/N/g' a.fa > stale-bwt/ref.fa
index -p stale-bwt/fresh stale-bwt/ref.fa
if (
    trap '' XFSZ
    ulimit -f 4
    exec "$BIN" index --force -t 1 stale-bwt/ref.fa
) > fsize.out 2> fsize.err; then fail "index --force succeeded past a 4 KiB file-size limit"; fi
for suffix in amb ann pac; do cmp "stale-bwt/ref.fa.$suffix" "stale-bwt/fresh.$suffix" || fail "the failed rebuild did not install the new $suffix"; done
[[ ! -e stale-bwt/ref.fa.bwt.2bit.64 ]] || fail "a failed --force rebuild kept the old .bwt.2bit.64"
bases=$(sed -n 3p a.fa)
printf '@r\n%s\n+\n%s\n' "$bases" "${bases//?/I}" > r.fq
if "$BIN" mem -t 1 stale-bwt/ref.fa r.fq > mixed.sam 2> mixed.err; then fail "mem aligned against a half-rebuilt index"; fi
echo 'PASS: a failed --force rebuild leaves an index that fails to load, not a mixed one'
echo 'PASS: index_overwrite'
