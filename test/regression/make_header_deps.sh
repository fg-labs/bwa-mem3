#!/usr/bin/env bash
# test/regression/make_header_deps.sh
#
# Regression: every object the root Makefile builds is recompiled when a header
# it includes changes, and every vendored archive (htslib, zlib-ng, mimalloc) is
# rebuilt when its submodule moves.
#
# Was: header dependencies came from a checked-in `makedepend` block regenerated
# by hand, which listed nothing for any test/*.o and nothing for four src TUs.
# Those objects were never rebuilt when a header changed, so an incremental build
# linked an object compiled against the *old* struct layout into a library built
# against the new one — a silent ODR violation, not benign staleness.
#
# It last showed up when `worker_t` grew `smem_sort_scratch[MAX_THREADS]` ahead
# of `nthreads` (#278), moving that field's offset. A stale kt_for_pool_test.o
# kept writing `w->nthreads` at the old offset, kt_for() read zero at the new one
# and clamped the pool to one worker, and the test failed claiming the worker pool
# was not persistent — pointing at threading rather than at the build.
#
# Two checks, because they fail in different ways, plus the same guarantee for the
# vendored archives (check 3, below):
#
#   coverage — every object in the Makefile's own object lists has a .d naming at
#     least one header. Enumerated via `make print-<VAR>` rather than a copy of
#     the lists, so a compile rule added without $(DEPFLAGS) fails here even
#     though no probe names its object. This is what catches the next hole.
#   wiring — touching a header really does recompile a dependent object. Proves
#     the -include side works, which the .d files existing does not.
#
# Deliberately not `make -q`: it answers "is anything in the graph out of date",
# and this tree always has something: the FORCE'd flag and source stamps count as
# remade, so `make -q` reports work pending for every target that depends on one —
# `make -q bwa-mem3` does too, with nothing to do.
#
# Inputs:
#   MAKE      — make binary (default: make)
#   MAKE_ARGS — extra make arguments, e.g. "arch=avx2 USE_MIMALLOC=1". Pass the
#               flags the tree was built with: the wiring check recompiles, and
#               an object rebuilt at different flags than the library it is
#               archived into is the hazard this test exists to catch.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
MAKE_ARGS="${MAKE_ARGS:-}"

# Object-list variables that must carry generated dependencies. KERNEL_TIER_OBJS
# is empty on arm64 (single NEON tier), ROWALT_KERNEL_OBJ is empty on x86, and
# LIBSAIS_OBJS lives in a submodule; all are covered here rather than special-cased.
OBJ_VARS=(OBJS KERNEL_TIER_OBJS NATIVE_KERNEL_OBJS ROWALT_KERNEL_OBJ STANDALONE_TEST_OBJS MIMALLOC_HARNESS_OBJS LIBSAIS_OBJS)

# The wiring probe: an object plus a header it includes only indirectly
# (src/seed_order.cpp reaches bwamem.h via seed_order.h), since indirect
# includes are what a hand-maintained list loses first.
PROBE_OBJ=src/seed_order.o
PROBE_HEADER=src/bwamem.h

fail=0

run_make() {
    # MAKE_ARGS is intentionally word-split: it carries zero or more arguments.
    # shellcheck disable=SC2086
    "$MAKE" $MAKE_ARGS "$@"
}

# Whole-second mtime. Deliberately not `[ a -nt b ]`: bash compares with
# nanosecond precision, but GNU Make 3.81 — Apple's stock make, and what this
# repo builds with on macOS — compares whole seconds. A header 0.3 s newer than
# its object looks newer to bash and unchanged to make, which made an earlier
# version of this test report a missing dependency that was recorded correctly.
#
# Probed once rather than chained as `stat -f %m || stat -c %Y`: the two spellings
# are not fallbacks for each other. GNU's -f is --file-system, not a format flag,
# so on Linux `stat -f %m FILE` prints a multi-line "File: ..." report for FILE
# (and fails only on the literal `%m`), the || never reaches the GNU form cleanly,
# and that text lands in the arithmetic below as a bareword -- "File: unbound
# variable" under `set -u`.
if stat -c %Y . > /dev/null 2>&1; then
    mtime_sec() { stat -c %Y "$1"; } # GNU coreutils
else
    mtime_sec() { stat -f %m "$1"; } # BSD / macOS
fi

# ---------------------------------------------------------------------------
# Check 1: coverage — every built object has a .d listing headers.
# ---------------------------------------------------------------------------
objects=()
for var in "${OBJ_VARS[@]}"; do
    # `read -a` rather than mapfile: bash 3.2 (macOS) has no mapfile, and the
    # variable expands to one space-separated line of object paths.
    read -r -a var_objs <<< "$(run_make -s "print-$var")"
    # The +"..." form: bash 3.2 under set -u rejects expanding an empty array
    # (KERNEL_TIER_OBJS on arm64, ROWALT_KERNEL_OBJ on x86).
    objects+=(${var_objs[@]+"${var_objs[@]}"})
done

if ((${#objects[@]} == 0)); then
    echo "FAIL: no objects enumerated from ${OBJ_VARS[*]} — is print-% missing?"
    exit 1
fi

checked=0 skipped=0
for obj in "${objects[@]}"; do
    # Only objects that have actually been built can have a .d yet, so an unbuilt
    # object is skipped rather than failed — but a run where *everything* was
    # skipped verified nothing, and is failed below.
    [[ -f "$obj" ]] || {
        skipped=$((skipped + 1))
        continue
    }
    checked=$((checked + 1))
    dep="${obj%.o}.d"
    if [[ ! -s "$dep" ]]; then
        echo "FAIL: $obj has no dependency file ($dep) — its compile rule is missing" \
            "\$(DEPFLAGS), or the object predates it and has not been recompiled"
        fail=1
    elif ! grep -q "^$obj:" "$dep"; then
        # A .d that does not declare its own object is not wired to anything.
        # Deliberately not asserting it names a header: src/kopen.cpp includes
        # only system headers, which -MMD skips by design, so its .d correctly
        # lists just the .cpp.
        echo "FAIL: $dep does not declare $obj as a target"
        fail=1
    fi
done
echo "coverage: $checked objects checked, $skipped not built"
if ((checked == 0)); then
    echo "FAIL: no built objects to check — run this against a built tree"
    fail=1
fi

# ---------------------------------------------------------------------------
# Check 1b: every object, built or not, depends on the flag stamp, so a build
# with other flags recompiles it. CI relies on that to go from one configuration
# to the next without `make clean`. src/main.o is in none of the lists. Read from
# make's database; print-EXE runs no sub-make, so there is only one.
# ---------------------------------------------------------------------------
flags_stamp="$(run_make -s print-FLAGS_STAMP)"
stamped=" $(run_make -pn print-EXE 2> /dev/null \
    | awk -v stamp="$flags_stamp" '$1 ~ /\.o:$/ && index($0 " ", " " stamp " ") { sub(/:.*/, ""); print }' | tr '\n' ' ') "
for obj in "${objects[@]}" src/main.o; do
    if [[ -z "$flags_stamp" || "$stamped" != *" $obj "* ]]; then
        echo "FAIL: $obj does not depend on the flag stamp '$flags_stamp', so a flag change leaves it stale"
        fail=1
    fi
done

# ---------------------------------------------------------------------------
# Check 2: wiring — a header change really does recompile a dependent object.
# ---------------------------------------------------------------------------
MTIME_REF="$(mktemp)"
TOUCHED_HEADER=""

restore_header() {
    # Put the mtime back so the next build does not see a spurious change.
    # Content is never modified, only the timestamp.
    [[ -n "$TOUCHED_HEADER" ]] && touch -r "$MTIME_REF" "$TOUCHED_HEADER" 2> /dev/null || true
    TOUCHED_HEADER=""
}
trap 'restore_header; rm -f "$MTIME_REF"' EXIT

if [[ ! -f "$PROBE_HEADER" ]]; then
    echo "FAIL: $PROBE_HEADER does not exist — the probe is stale"
    fail=1
elif ! run_make "$PROBE_OBJ" > /dev/null; then
    echo "FAIL: could not build $PROBE_OBJ — a build failure, not a dependency finding"
    fail=1
else
    touch -r "$PROBE_HEADER" "$MTIME_REF"
    TOUCHED_HEADER="$PROBE_HEADER"

    # The header has to land a whole second past the object: make treats equal
    # second-granularity mtimes as up to date, and the build above routinely
    # finishes in the same second as the touch — indistinguishable from a missing
    # dependency. (`touch -d` / `-A` spellings differ GNU vs BSD, hence sleep.)
    obj_mtime="$(mtime_sec "$PROBE_OBJ")"
    for _ in 1 2 3; do
        touch "$PROBE_HEADER"
        (($(mtime_sec "$PROBE_HEADER") > obj_mtime)) && break
        sleep 1
    done

    if (($(mtime_sec "$PROBE_HEADER") <= obj_mtime)); then
        echo "FAIL: could not make $PROBE_HEADER newer than $PROBE_OBJ (timestamp granularity?)"
        fail=1
    elif ! run_make "$PROBE_OBJ" > /dev/null; then
        echo "FAIL: rebuild of $PROBE_OBJ failed after touching $PROBE_HEADER"
        fail=1
    elif [[ "$(mtime_sec "$PROBE_OBJ")" == "$obj_mtime" ]]; then
        echo "FAIL: $PROBE_OBJ was NOT recompiled after touching $PROBE_HEADER"
        echo "      (dependency recorded but not included — check the -include line)"
        fail=1
    else
        echo "wiring: $PROBE_OBJ recompiled after $PROBE_HEADER changed"
    fi
    restore_header
fi

# ---------------------------------------------------------------------------
# libbwa.a follows its list of members, without recompiling them.
# ---------------------------------------------------------------------------
# An archive in a scratch directory, of two objects that are there already and so
# are older than it: only the list tells make that it is out of date.
ARCHIVE_DIR="$(mktemp -d)"
trap 'restore_header; rm -rf "$MTIME_REF" "$ARCHIVE_DIR"' EXIT
archive_of() {
    run_make "BWA_LIB=$ARCHIVE_DIR/lib.a" "OBJS_STAMP=$ARCHIVE_DIR/objs" KERNEL_TIER_OBJS= "OBJS=$1" \
        "$ARCHIVE_DIR/lib.a" > "$ARCHIVE_DIR/log" 2>&1 || {
        cat "$ARCHIVE_DIR/log"
        echo "FAIL: could not archive $1"
        fail=1
        return
    }
    local members
    members="$(ar t "$ARCHIVE_DIR/lib.a" | grep '\.o$' | sort | tr '\n' ' ')"
    if [[ "$members" != "$2" ]]; then
        echo "FAIL: libbwa.a made of '$1' has '$members' — it does not follow its list of members"
        fail=1
    fi
    sleep 1 # make may compare whole seconds
}
archive_of "$PROBE_OBJ src/utils.o" "seed_order.o utils.o "
probe_mtime="$(mtime_sec "$PROBE_OBJ")"
archive_of "$PROBE_OBJ" "seed_order.o "
archive_of "$PROBE_OBJ src/utils.o" "seed_order.o utils.o "
if [[ "$(mtime_sec "$PROBE_OBJ")" != "$probe_mtime" ]]; then
    echo "FAIL: a change of libbwa.a's list of members recompiled $PROBE_OBJ"
    fail=1
fi
rm -r "$ARCHIVE_DIR"

# ---------------------------------------------------------------------------
# Check 3: vendored archives — each is rebuilt when its submodule moves.
# ---------------------------------------------------------------------------
# A submodule bump changes no file an archive rule names, so each vendored
# archive depends on a source stamp (the submodule commit) that a FORCE rule
# rewrites only when it differs. Per archive:
#
#   - it depends on its stamp as a normal prerequisite (read from make's
#     database, so no recipe runs; an order-only one would never rebuild it);
#   - making the stamp on an unchanged tree leaves it alone (else every build
#     rebuilds the library). The stamp is first dated 2000, so a rewrite shows
#     even within the same second;
#   - `make -n <archive>` runs nothing for real, with the stamp current, with
#     it stale but old, as right after a bump, and with it missing, as in a tree
#     built before the stamps existed. Make runs any recipe line naming $(MAKE)
#     even under -n, so an archive counted out of date would run the cmake (or
#     htslib's autoreconf) line. `cmake` and `autoreconf` are replaced by stubs
#     that record the call and fail, and the stamp (or its absence), the archive
#     and (for htslib) config.mk must come out unchanged;
#   - for htslib, `make print-HTS_LIB` with the stamp stale does not remake htslib;
#   - a stale stamp is rewritten (for htslib also dropping config.mk and
#     libhts.a, so configure reruns);
#   - with `git` failing, the stamp falls back to the version line of the
#     library's header, which must exist, instead of an empty source id, and a
#     submodule with git metadata prints a warning saying so.
#
# The stamp, and for htslib libhts.a and config.mk, are copied aside before the
# first make that could change them and put back with their mtimes.
#
# For htslib the stale case then rebuilds libhts.a for real (autoreconf, configure
# and re-archiving; config.h is left unchanged, so nothing recompiles) and requires
# `git -C ext/htslib status` to be what it was: autoreconf backs up each file it
# replaces as <file>~, which htslib's .gitignore does not cover. On an unchanged
# tree autoreconf replaces nothing, so configure is first made older than
# configure.ac and config.h.in given a different last line, as a configure.ac
# change in a bump would; the run counts as a skip if autoreconf did not replace
# config.h.in. Those two files are restored with the others; a backup that was
# there before is saved and put back, and one the rebuild leaves is removed; the
# other files configure regenerates (config.status, config.log, htslib_static.mk)
# are ignored by htslib's .gitignore and come out the same.
# The Makefile removes the same list (HTS_AUTORECONF_BACKUPS); it is repeated here so
# the cleanup does not depend on the Makefile under test.
HTS_BACKUPS=(configure~ config.h.in~ config.guess~ config.sub~ install-sh~)
HTS_CONFIG_MARK='/* make_header_deps.sh */'
SAVED="$(mktemp -d)"
SAVED_FILES=()
NEW_FILES=()
SKIPPED=()
save_file() {
    cp -p "$1" "$SAVED/${1//\//_}"
    SAVED_FILES+=("$1")
}
restore_vendored() {
    local f
    for f in ${NEW_FILES[@]+"${NEW_FILES[@]}"}; do rm -f "$f"; done
    NEW_FILES=()
    for f in ${SAVED_FILES[@]+"${SAVED_FILES[@]}"}; do cp -p "$SAVED/${f//\//_}" "$f"; done
    SAVED_FILES=()
}

# git status of ext/htslib, untracked files included whatever the user's git
# config hides.
hts_status() {
    git -c core.excludesFile=/dev/null -c status.showUntrackedFiles=normal -C ext/htslib status --porcelain 2>&1
}

# Rebuild libhts.a after a stale stamp and check the submodule is left as clean
# as it was. Call with the stamp already rewritten and config.mk removed.
check_hts_rebuild_clean() {
    local lib="$1" before after f line kept
    if [[ ! -e ext/htslib/.git ]] || ! command -v git > /dev/null; then
        echo "vendored: ext/htslib has no git metadata, rebuild cleanliness skipped"
        SKIPPED+=("htslib rebuild cleanliness")
        return 0
    fi
    if [[ ! -f ext/htslib/configure || ! -f ext/htslib/config.h.in ]]; then
        echo "FAIL: ext/htslib/configure or config.h.in is missing although $lib is built"
        fail=1
        return 0
    fi
    # Not a bare assignment: under set -e a failing git (a .git file pointing at a
    # missing gitdir, as in a copied tree) would end the script with no message.
    if ! before="$(hts_status)"; then
        echo "vendored: git status fails in ext/htslib ($before), rebuild cleanliness skipped"
        SKIPPED+=("htslib rebuild cleanliness")
        return 0
    fi
    # A backup already there is the user's file: save it to put back, and drop its
    # line from `before`, since the rebuild removes it.
    for f in "${HTS_BACKUPS[@]}"; do
        if [[ -e "ext/htslib/$f" ]]; then
            save_file "ext/htslib/$f"
            kept=""
            while IFS= read -r line; do
                [[ -z "$line" || "$line" == "?? $f" ]] || kept+="$line"$'\n'
            done <<< "$before"
            before="${kept%$'\n'}"
        else
            NEW_FILES+=("ext/htslib/$f")
        fi
    done
    save_file ext/htslib/configure
    save_file ext/htslib/config.h.in
    echo "$HTS_CONFIG_MARK" >> ext/htslib/config.h.in
    # POSIX `touch -t`, the same on GNU and BSD.
    touch -t 200001010000 ext/htslib/configure ext/htslib/config.h.in
    if ! run_make "$lib" > "$SAVED/hts-rebuild.log" 2>&1; then
        echo "FAIL: rebuilding $lib after a stale stamp failed; last lines:"
        tail -n 20 "$SAVED/hts-rebuild.log"
        fail=1
        return 0
    fi
    if grep -qF "$HTS_CONFIG_MARK" ext/htslib/config.h.in; then
        echo "vendored: autoreconf did not replace ext/htslib/config.h.in, rebuild cleanliness not exercised"
        SKIPPED+=("htslib rebuild cleanliness")
        return 0
    fi
    for f in ${NEW_FILES[@]+"${NEW_FILES[@]}"}; do
        if [[ -e "$f" ]]; then
            echo "FAIL: rebuilding $lib after a stale stamp (as after a submodule bump) left $f behind"
            fail=1
        fi
    done
    if ! after="$(hts_status)"; then
        echo "FAIL: git status failed in ext/htslib after rebuilding $lib: $after"
        fail=1
    elif [[ "$after" != "$before" ]]; then
        echo "FAIL: rebuilding $lib after a stale stamp (as after a submodule bump) changed \`git -C ext/htslib status\`:"
        # Only non-empty status lines: an empty status would otherwise diff as a blank line.
        diff <(grep . <<< "$before" || true) <(grep . <<< "$after" || true) | grep "^[<>]" || true
        fail=1
    else
        echo "vendored: rebuilding $lib after a stale stamp leaves ext/htslib's git status unchanged"
    fi
}
trap 'restore_header; restore_vendored; rm -rf "$MTIME_REF" "$SAVED"' EXIT

# Stubs for the dry-run probe: each records its name in $DRY_MARK and fails, so
# a real run is both detected and cut short. Made after the trap above, so a
# failure here still removes $SAVED.
DRY_BIN="$SAVED/dry-bin"
DRY_MARK="$SAVED/dry-run-ran"
mkdir "$DRY_BIN"
for tool in cmake autoreconf; do
    printf '#!/bin/sh\necho %s >> "%s"\nexit 1\n' "$tool" "$DRY_MARK" > "$DRY_BIN/$tool"
    chmod +x "$DRY_BIN/$tool"
done
# A git that always fails, for the version-line fallback.
NOGIT_BIN="$SAVED/nogit-bin"
mkdir "$NOGIT_BIN"
printf '#!/bin/sh\nexit 128\n' > "$NOGIT_BIN/git"
chmod +x "$NOGIT_BIN/git"

# The stamp's mtime and content, or "absent".
stamp_state() {
    if [[ -e "$1" ]]; then
        mtime_sec "$1"
        cat "$1"
    else
        echo absent
    fi
}

# `make -n <lib>` with the stub cmake/autoreconf first on PATH must run neither
# and leave the stamp (content and mtime, or its absence), the archive and
# config.mk alone.
check_dry_run() {
    local var="$1" lib="$2" stamp="$3" state="$4" before log rc=0
    before="$(stamp_state "$stamp")"
    log="$SAVED/dry-run-$var-$state.log"
    rm -f "$DRY_MARK"
    PATH="$DRY_BIN:$PATH" run_make -n "$lib" > "$log" 2>&1 || rc=$?
    if [[ -e "$DRY_MARK" ]]; then
        echo "FAIL: \`make -n $lib\` with a $state stamp ran $(tr '\n' ' ' < "$DRY_MARK")for real"
        fail=1
    elif [[ "$(stamp_state "$stamp")" != "$before" ]]; then
        echo "FAIL: \`make -n $lib\` with a $state stamp wrote $stamp"
        fail=1
    elif [[ ! -e "$lib" || ($var == HTS && ! -e ext/htslib/config.mk) ]]; then
        echo "FAIL: \`make -n $lib\` with a $state stamp removed $lib or ext/htslib/config.mk"
        fail=1
    elif ((rc != 0)); then
        echo "FAIL: \`make -n $lib\` with a $state stamp exited with status $rc"
        fail=1
    else
        return 0
    fi
    echo "      dry-run output (last lines):"
    tail -n 10 "$log"
    return 1
}

vendored=0
for var in HTS ZLIBNG MIMALLOC; do
    lib="$(run_make -s "print-${var}_LIB" | tail -n 1)"
    stamp="$(run_make -s "print-${var}_STAMP" | tail -n 1)"
    if [[ ! -f "$lib" ]]; then
        echo "vendored: ${var}_LIB ($lib) not built, skipped" # USE_MIMALLOC=0, ZLIBNG_USE_VENDORED=0
        SKIPPED+=("$var archive (not built)")
        continue
    fi
    vendored=$((vendored + 1))
    db="$(run_make -s -p -q -o FORCE -o check-htscodecs-fragment -o "$lib" "$lib" 2>&1 || true)"
    # The archive's own rule line, normal prerequisites only.
    prereqs="" found=0
    while IFS= read -r line; do
        if [[ "$line" == "$lib:"* ]]; then
            prereqs="${line#"$lib:"}"
            found=1
            break
        fi
    done <<< "$db"
    prereqs="${prereqs%%|*}"
    if [[ -z "$stamp" || $found == 0 || " $prereqs " != *" $stamp "* ]]; then
        echo "FAIL: $lib does not have its source stamp (${var}_STAMP='$stamp') as a normal prerequisite, so a submodule bump links the old archive"
        fail=1
        continue
    fi
    if [[ ! -s "$stamp" ]]; then
        echo "FAIL: $lib is built but its source stamp $stamp is missing or empty"
        fail=1
        continue
    fi

    # Saved before any make that could rewrite the stamp, which for htslib also
    # removes libhts.a and config.mk.
    save_file "$stamp"
    if [[ $var == HTS ]]; then
        save_file "$lib"
        save_file ext/htslib/config.mk
    fi

    archive_ok=1
    touch -t 200001010000 "$stamp"
    stamp_mtime="$(mtime_sec "$stamp")"
    run_make -s "$stamp" > /dev/null
    if [[ "$(mtime_sec "$stamp")" != "$stamp_mtime" ]]; then
        echo "FAIL: $stamp was rewritten although the $var source did not change, so every build rebuilds $lib"
        fail=1
        archive_ok=0
    fi

    check_dry_run "$var" "$lib" "$stamp" current || archive_ok=0
    echo stale > "$stamp"
    touch -t 200001010000 "$stamp"
    check_dry_run "$var" "$lib" "$stamp" stale || archive_ok=0
    # An archive built before the stamps existed has none: the archive is then
    # out of date whatever the stamp rule does, so its recipe must be dropped too.
    rm -f "$stamp"
    check_dry_run "$var" "$lib" "$stamp" missing || archive_ok=0
    echo stale > "$stamp"
    touch -t 200001010000 "$stamp"

    # Even with a stale stamp, printing a variable must not reconfigure and
    # rebuild htslib. The stubs cut short a rebuild that does start.
    if [[ $var == HTS ]]; then
        rm -f "$DRY_MARK"
        PATH="$DRY_BIN:$PATH" run_make -s print-HTS_LIB > "$SAVED/print-only.log" 2>&1 || true
        if [[ "$(cat "$stamp")" != stale || -e "$DRY_MARK" || ! -e "$lib" || ! -e ext/htslib/config.mk ]]; then
            echo "FAIL: \`make print-HTS_LIB\` with a stale $stamp started remaking htslib"
            fail=1
            archive_ok=0
        fi
    fi

    run_make -s "$stamp" > /dev/null
    if ! cmp -s "$stamp" "$SAVED/${stamp//\//_}"; then
        echo "FAIL: a stale $stamp (as after a submodule bump) was not rewritten, so $lib would not be rebuilt"
        fail=1
    elif [[ $var == HTS && (-e "$lib" || -e ext/htslib/config.mk) ]]; then
        echo "FAIL: a stale $stamp kept $lib or ext/htslib/config.mk, so configure would not rerun"
        fail=1
    else
        if ((archive_ok)); then
            echo "vendored: $lib depends on $stamp, which is rewritten only when the $var source moves, and \`make -n\` leaves it alone"
        fi
        if [[ $var == HTS ]]; then
            check_hts_rebuild_clean "$lib"
        fi
    fi

    # Version-line fallback: with git failing the source id must come from the
    # header, not be empty (which would never change again). A submodule with
    # git metadata must also say that git failed, since the version line misses
    # bumps between releases.
    if [[ $var == HTS ]]; then
        src_dir=ext/htslib
    else
        src_dir="$(run_make -s "print-${var}_SRC" | tail -n 1)"
    fi
    echo stale > "$stamp"
    PATH="$NOGIT_BIN:$PATH" run_make -s "$stamp" > "$SAVED/nogit-$var.log" 2>&1 || true
    first="$(head -n 1 "$stamp")"
    if [[ "$first" != "#define "* ]]; then
        echo "FAIL: with git failing, $stamp records '$first' rather than the version line of the $var header"
        fail=1
    elif [[ -e "$src_dir/.git" ]] && ! grep -qF "warning: git rev-parse HEAD failed in $src_dir" "$SAVED/nogit-$var.log"; then
        echo "FAIL: with git failing in $src_dir, making $stamp printed no warning that it fell back to the version line"
        fail=1
    else
        echo "vendored: with git failing, $stamp records '$first'"
    fi
    restore_vendored
done
if ((vendored == 0)); then
    echo "FAIL: no vendored archive built — run this against a built tree"
    fail=1
fi

if ((fail != 0)); then
    echo "FAIL: root Makefile header or vendored-archive dependencies are incomplete"
    exit 1
fi
skipped_note=""
for s in ${SKIPPED[@]+"${SKIPPED[@]}"}; do
    skipped_note+="${skipped_note:+, }$s"
done
skipped_note="${skipped_note:+; skipped: $skipped_note}"
echo "PASS: header dependencies generated and wired for all built objects; vendored archives rebuilt on a submodule bump$skipped_note"
