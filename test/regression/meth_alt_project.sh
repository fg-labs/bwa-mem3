#!/usr/bin/env bash
# Generated CLI, alignment, methylation, and ownership checks for ALT projection.
# BWA_MEM3 optionally selects the binary (default: this repository's bwa-mem3).
# TMPDIR optionally selects the scratch parent; only the owned child is removed
# on success. BWAMEM3_ALT_PROJECT_PAIR_GAP and BWAMEM3_ALT_PROJECT_TRACE are
# cleared at startup; cells that need them set them per command. CDPATH is
# cleared too, so `cd` resolves relative paths (such as a relative TMPDIR)
# without printing them into a path it captures. Failures
# retain artifacts and print their path.
# python3 (3.9 or newer) and samtools are required, never optional skips.
# Additional gates use construction-derived alignment and methylation truth.
set -euo pipefail
set -E # Keep FAIL diagnostics when an oracle fails inside a function.

fail() {
    echo "FAIL: meth_alt_project: $*" >&2
    exit 1
}
unset BWAMEM3_ALT_PROJECT_PAIR_GAP BWAMEM3_ALT_PROJECT_TRACE CDPATH
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN=${BWA_MEM3:-$here/../../bwa-mem3}
[[ $BIN = /* ]] || BIN=$PWD/$BIN
[[ -x $BIN ]] || fail "BWA_MEM3 ($BIN) is not executable"
for tool in python3 samtools; do
    command -v "$tool" > /dev/null 2>&1 || fail "$tool not on PATH"
done
# The fixture code uses built-in generic annotations (list[...]), new in 3.9.
python3 -I -c 'import sys; sys.exit(sys.version_info < (3, 9))' \
    || fail "python3 3.9 or newer is required ($(python3 -I -V 2>&1))"
parent=${TMPDIR:-/tmp}
[[ -d $parent ]] || fail "scratch parent does not exist: $parent"
# A relative name such as `-scratch` would read as cd options, and `-` as $OLDPWD.
[[ $parent = /* ]] || parent=./$parent
parent=$(cd -- "$parent" && pwd) || fail "cannot resolve the scratch parent: $parent"
export TMPDIR=$parent # Subcommands must see the same parent after changing directory.
WORK=$(mktemp -d "$parent/meth-alt-project.XXXXXX") || fail "cannot create a scratch directory under $parent"
cleanup() {
    local status=$?
    if [[ $status -eq 0 ]]; then
        rm -rf "$WORK"
    else
        echo "meth_alt_project: artifacts retained at $WORK" >&2
    fi
}
trap cleanup EXIT
trap 'fail "line $LINENO: $BASH_COMMAND (artifacts: $WORK)"' ERR
cd "$WORK"

python3 -I - << 'PY'
import json
import random
from pathlib import Path

rng = random.Random(50123)


def dna(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def fq(path: str, rows: list[tuple[str, str]]) -> None:
    Path(path).write_text("".join(f"@{n}\n{s}\n+\n{'I' * len(s)}\n" for n, s in rows))


# The ALT's retained C beats a mirror-T competitor in genomic scoring, but
# ties it conversion-blind. Real transversions in the destination make the ALT
# win the lift. A second, independent ALT makes exclusion nonvacuous.
motif_bases = list(dna(70))
motif_bases[20] = "C"
motif = "".join(motif_bases)
hap = dna(200) + motif + dna(330)
target = list(hap)
for pos in (208, 230, 250):
    target[pos] = "G" if target[pos] != "G" else "A"
primary = dna(400) + "".join(target) + dna(400)
competitor = motif[:20] + "T" + motif[21:]
second = dna(600)
Path("input.fa").write_text(
    f">chrA\n{primary}\n>hapA\n{hap}\n"
    f">chrB\n{dna(400) + competitor + dna(400)}\n"
    f">hapB\n{second}\n>chrC\n{dna(400) + second + dna(400)}\n"
)
Path("input.fa.alt").write_text(
    "hapA\t0\tchrA\t401\t60\t600M\t*\t0\t0\t*\t*\nhapB\t0\tchrC\t401\t60\t600M\t*\t0\t0\t*\t*\n"
)
Path("exclude.bed").write_text("chrC\t400\t401\n")
Path("empty.bed").write_text("# no intervals\n")
Path("all.bed").write_text("chrA\t400\t1000\nchrC\t400\t1000\n")
Path("none.bed").write_text("chrA\t0\t1\n")
Path("unknown.bed").write_text("fchrA\t0\t1\n")
Path("alt.bed").write_text("hapA\t0\t1\n")
short = motif[:40].replace("C", "T")
short = short[:20] + "C" + short[21:]
long = motif.replace("C", "T")
long = long[:20] + "C" + long[21:]
fq("se.fq", [("short", short), ("long", long)])
fq("control.fq", [("control", hap[120:270].replace("C", "T"))])
fq("cpg.fq", [("control", hap[120:270])])
fq("p1.fq", [("mixed", hap[30:70].replace("C", "T"))])
mate = rc(motif).replace("G", "A")
mate = mate[:49] + "G" + mate[50:]
fq("p2.fq", [("mixed", mate)])
# The same pair with the lengths swapped: a 70-base first mate on the motif and a
# 40-base second mate ending 240 bases from the first mate's start, so only the
# second mate is short.
fq("s1.fq", [("swapped", long)])
fq("s2.fq", [("swapped", rc(hap[400:440]).replace("G", "A"))])
# Expected read identities, coordinates and lengths come only from construction.
Path("expected.json").write_text(
    json.dumps(
        {
            "se": {"short/0": [601, 40], "long/0": [601, 70]},
            "control": {"control/0": [521, 150]},
            "pe": {"mixed/64": [431, 40], "mixed/128": [601, 70]},
            "swap": {"swapped/64": [601, 70], "swapped/128": [801, 40]},
        }
    )
)
PY

# A relocated, seed-only index still carries ORIGINAL metadata and .alt.
mkdir relocated
"$BIN" index --meth --meth-only -p relocated/ref input.fa > index.log 2>&1
[[ -s relocated/ref.alt && ! -e relocated/ref.meth.alt ]] || fail "bad relocated fixture"

cat > check.py << 'PY'
import json
import sys
from collections import Counter
from pathlib import Path


def records(path: str) -> list[list[str]]:
    return [s.split("\t") for s in Path(path).read_text().splitlines() if not s.startswith("@")]


def prim(path: str) -> dict[str, list[str]]:
    result = {}
    for row in records(path):
        flag = int(row[1])
        if flag & 0x900:
            continue
        key = f"{row[0]}/{flag & 0xC0}"
        assert key not in result, f"duplicate primary {key}"
        result[key] = row
    return result


def tags(row: list[str]) -> dict[str, str]:
    return {tag[:2]: tag[5:] for tag in row[11:]}


Record = tuple[tuple[str, ...], tuple[tuple[str, str], ...]]


def policy_records(path: str, omit_confidence: bool = False) -> Counter[Record]:
    """Compare every record, retaining typed tags and nonconfidence SA fields."""
    result: Counter[Record] = Counter()
    for row in records(path):
        assert len(row) >= 11, (path, row)
        fields = row[:11]
        aux: dict[str, str] = {}
        for tag in row[11:]:
            key, kind, value = tag.split(":", 2)
            assert len(key) == 2 and len(kind) == 1 and key not in aux, (path, row)
            if key in ("MQ", "YQ"):
                assert kind == "i", (path, tag)
            if omit_confidence and key == "SA":
                assert kind == "Z" and value.endswith(";"), (path, tag)
                entries = []
                for entry in value[:-1].split(";"):
                    columns = entry.split(",")
                    assert len(columns) == 6, (path, tag)
                    columns[4] = "confidence"
                    entries.append(",".join(columns))
                value = ";".join(entries) + ";"
            aux[key] = kind + ":" + value
        if omit_confidence:
            fields[4] = "confidence"
            for key in ("YQ", "MQ"):
                aux.pop(key, None)
        result[(tuple(fields), tuple(sorted(aux.items())))] += 1
    assert result, (path, "empty record collection")
    return result


def check(path: str, layout: str, mode: str) -> None:
    if layout == "cpg":
        layout = "control"
    expected = json.loads(Path("expected.json").read_text())[layout]
    rows = prim(path)
    assert rows.keys() == expected.keys(), (path, rows.keys(), expected.keys())
    for key, (pos, length) in expected.items():
        row = rows[key]
        assert not int(row[1]) & 4, (path, key, "unmapped")
        assert (row[2], int(row[3]), row[5]) == ("chrA", pos, f"{length}M"), row
        if layout in ("se", "control") or key.endswith("/64" if layout == "swap" else "/128"):
            assert tags(row).get("XL") == "hapA", (path, key, "missing original ALT source")
        assert {"XR", "XG", "XM", "NM", "MD", "AS"} <= tags(row).keys(), row
    sq = [line for line in Path(path).read_text().splitlines() if line.startswith("@SQ\t")]
    names = [next(t[3:] for t in line.split("\t") if t.startswith("SN:")) for line in sq]
    assert names == (
        ["chrA", "chrB", "chrC"] if mode == "primary" else ["chrA", "hapA", "chrB", "hapB", "chrC"]
    ), names


def equal(left: str, right: str) -> None:
    def content(path: str) -> list[str]:
        return [s for s in Path(path).read_text().splitlines() if not s.startswith("@PG\t")]

    assert records(left) and records(right), "empty comparison"
    assert content(left) == content(right), (left, right, "content differs beyond PG")


def stats(path: str, active: bool) -> None:
    lines = [s for s in Path(path).read_text().splitlines() if "\tmeth_source_stats\t" in s]
    # Scoring never allocates source slots, so worker_free has no stats to print.
    if not active and not lines:
        return
    assert len(lines) == 1, (path, "missing source accounting")
    fields = dict(t.split("=", 1) for t in lines[0].split("\t")[2:])
    assert int(fields["live_bytes"]) == 0, (path, fields)
    assert (int(fields["snapshots"]) > 0) == active, (path, fields)
    assert (int(fields["peak_live_bytes"]) > 0) == active, (path, fields)


def confidence(scoring_path: str, blind_path: str) -> None:
    """Check conditional YQ and both mates' actual emitted confidence."""
    scoring, blind = prim(scoring_path), prim(blind_path)
    assert scoring and scoring.keys() == blind.keys()
    for key in scoring:
        a, b = scoring[key], blind[key]
        assert "YQ" not in tags(a), (scoring_path, key, a)
        assert tags(b).get("YQ") == (a[4] if int(b[4]) < int(a[4]) else None), (blind_path, key, b)
        for rows, row in ((scoring, a), (blind, b)):
            if key.endswith("/0"):
                assert "MQ" not in tags(row), row
            else:
                mate_key = key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")
                assert tags(row).get("MQ") == rows[mate_key][4], (key, row, rows[mate_key])


def pair_policy(base: str, layout: str = "pe") -> None:
    """At limit 40 only the 40-base mate qualifies, yet the 70-base mate is capped."""
    name, long_end, short_end = (
        ("swapped", "64", "128") if layout == "swap" else ("mixed", "128", "64")
    )
    scoring_path, blind_path = f"{base}.{layout}.scoring.sam", f"{base}.{layout}40.sam"
    assert policy_records(scoring_path, True) == policy_records(
        blind_path, True
    ), "pair policy changed complete records"
    confidence(scoring_path, blind_path)
    scoring, blind = prim(scoring_path), prim(blind_path)
    assert scoring.keys() == blind.keys() == {f"{name}/64", f"{name}/128"}
    a, b = scoring[f"{name}/{long_end}"], blind[f"{name}/{long_end}"]
    assert int(b[4]) < int(a[4]) and tags(b).get("YQ") == a[4], "long mate not capped"
    assert tags(blind[f"{name}/{short_end}"])["MQ"] == b[4], "mate MAPQ not propagated"
    for key in scoring:
        a, b = scoring[key], blind[key]
        assert int(b[4]) <= int(a[4])
        assert a[:4] + a[5:11] == b[:4] + b[5:11], "pair policy changed placement"


def policy(base: str) -> None:
    assert policy_records(base + ".scoring.sam", True) == policy_records(
        base + ".default.sam", True
    ), "policy changed complete records"
    confidence(base + ".scoring.sam", base + ".default.sam")
    scoring, blind = prim(base + ".scoring.sam"), prim(base + ".default.sam")
    assert scoring.keys() == blind.keys() == {"short/0", "long/0"}
    for key in scoring:
        a, b = scoring[key], blind[key]
        assert int(a[4]) > int(b[4]), (base, key, "fixture must lower MAPQ", a, b)
        assert int(b[4]) == 0 and tags(b).get("YQ") == a[4], (base, key, b)
        assert a[:4] + a[5:11] == b[:4] + b[5:11], "policy changed placement"
    equal(base + ".default.sam", base + ".blind.sam")
    equal(base + ".scoring.sam", base + ".limit39.sam")
    short = Counter(
        {key: n for key, n in policy_records(base + ".default.sam").items() if key[0][0] == "short"}
    )
    long = Counter(
        {key: n for key, n in policy_records(base + ".scoring.sam").items() if key[0][0] == "long"}
    )
    assert short and long and policy_records(base + ".limit40.sam") == short + long, (
        base,
        "length boundary changed complete records",
    )
    boundary = prim(base + ".limit40.sam")
    assert boundary["short/0"] == blind["short/0"], "inclusive max-len boundary lost"
    assert boundary["long/0"] == scoring["long/0"], "long end incorrectly capped"


command, *args = sys.argv[1:]
if command == "check":
    check(*args)
elif command == "equal":
    equal(*args)
elif command == "stats":
    stats(args[0], args[1] == "1")
elif command == "policy":
    policy(*args)
elif command == "pair-policy":
    pair_policy(*args)
else:
    raise AssertionError(command)
PY

run() { # label mode layout prefix meth-options...
    local label=$1 mode=$2 layout=$3 prefix=$4
    shift 4
    local reads=(se.fq)
    case "$layout" in
        pe) reads=(p1.fq p2.fq) ;;
        swap) reads=(s1.fq s2.fq) ;;
        control) reads=(control.fq) ;;
        cpg) reads=(cpg.fq) ;;
    esac
    BWAMEM3_ALT_PROJECT_TRACE=short,long,mixed,swapped "$BIN" mem -t 1 -k 9 -T 10 -I 240,10 \
        --alt-project "$mode" "$@" "$prefix" "${reads[@]}" > "$label.sam" 2> "$label.log" \
        || fail "$label command failed (see $WORK/$label.log)"
    grep -q 'alt-project: [12] ALT contigs lift onto the primary assembly' "$label.log" \
        || fail "$label did not load an original ALT table"
    python3 -I check.py check "$label.sam" "$layout" "$mode"
}
ref=relocated/ref
for mode in keep-alt primary; do
    run "$mode.default" "$mode" se "$ref" --meth
    run "$mode.blind" "$mode" se "$ref" --meth --meth-mapq conversion-blind
    run "$mode.scoring" "$mode" se "$ref" --meth --meth-mapq scoring
    run "$mode.limit39" "$mode" se "$ref" --meth --meth-mapq-max-len 39
    run "$mode.limit40" "$mode" se "$ref" --meth --meth-mapq-max-len 40
    python3 -I check.py policy "$mode"
    for spelling in "$ref" "$ref.meth"; do
        label="$mode.$spelling"
        label=${label//\//_}
        run "$label" "$mode" se "$spelling" --meth
        python3 -I check.py equal "$mode.default.sam" "$label.sam"
        run "$label.exclude" "$mode" se "$spelling" --meth --alt-project-exclude-bed exclude.bed
        grep -q 'excluded=1 retained=1$' "$label.exclude.log" || fail "wrong exclusion namespace"
        python3 -I check.py equal "$mode.default.sam" "$label.exclude.sam"
    done
    # Explicit seed-sidecar poison must not override a valid original table.
    printf 'not-an-original-contig\t0\tfchrA\t1\t60\t1M\t*\t0\t0\t*\t*\n' > "$ref.meth.alt"
    run "$mode.poison" "$mode" se "$ref.meth" --meth
    python3 -I check.py equal "$mode.default.sam" "$mode.poison.sam"
    rm "$ref.meth.alt"
    for policy in collapsed neutral taps fivebase; do
        args=(--meth --meth-scoring "$policy")
        case "$policy" in
            taps) args=(--meth=taps) ;;
            fivebase) args=(--meth=5base) ;;
        esac
        run "$mode.$policy" "$mode" control "$ref" "${args[@]}"
        run "$mode.$policy.scoring" "$mode" control "$ref" "${args[@]}" --meth-mapq scoring
        python3 -I check.py equal "$mode.$policy.sam" "$mode.$policy.scoring.sam"
        python3 -I check.py stats "$mode.$policy.log" 0
    done
    grep -q 'WARNING: --meth-scoring neutral with em-seq' "$mode.neutral.log" || fail "missing neutral warning"
    for chem in taps 5base; do
        label=$chem
        [[ $chem != 5base ]] || label=fivebase
        run "$mode.$label.neutral" "$mode" control "$ref" "--meth=$chem" --meth-scoring neutral
        python3 -I check.py equal "$mode.$label.sam" "$mode.$label.neutral.sam"
        run "$mode.$label.cpg" "$mode" cpg "$ref" "--meth=$chem" --meth-context cpg
    done
    run "$mode.collapsed.blind" "$mode" control "$ref" --meth --meth-scoring collapsed --meth-mapq conversion-blind
    python3 -I check.py equal "$mode.collapsed.sam" "$mode.collapsed.blind.sam"
    python3 -I check.py stats "$mode.collapsed.blind.log" 0
    python3 -I check.py stats "$mode.default.log" 1
    python3 -I check.py stats "$mode.scoring.log" 0
    # Capture precedes length eligibility: a short mate qualifies the whole pair,
    # whichever mate it is.
    for layout in pe swap; do
        for limit in 0 39 40 70; do
            run "$mode.$layout$limit" "$mode" "$layout" "$ref" --meth --meth-mapq-max-len "$limit"
            python3 -I check.py stats "$mode.$layout$limit.log" 1
        done
        run "$mode.$layout.scoring" "$mode" "$layout" "$ref" --meth --meth-mapq scoring
        python3 -I check.py equal "$mode.${layout}0.sam" "$mode.${layout}40.sam"
        python3 -I check.py equal "$mode.${layout}0.sam" "$mode.${layout}70.sam"
        python3 -I check.py equal "$mode.$layout.scoring.sam" "$mode.${layout}39.sam"
        python3 -I check.py pair-policy "$mode" "$layout"
    done
done

refuse() { # label diagnostic mem-options...
    local label=$1 message=$2 status=0
    shift 2
    "$BIN" mem -t 1 "$@" > "$label.sam" 2> "$label.log" || status=$?
    # A refusal is the CLI's own error exit, not a crash after the diagnostic.
    [[ $status -eq 1 ]] || fail "$label exited $status, not the CLI error status 1 (see $WORK/$label.log)"
    grep -Fq -- "$message" "$label.log" || fail "$label wrong error (see $WORK/$label.log)"
    if grep -q -v '^@' "$label.sam"; then
        fail "$label emitted records"
    fi
}
for mode in keep-alt primary; do
    refuse "$mode.j" 'cannot be combined with -j' --meth -j --alt-project "$mode" "$ref" se.fq
    refuse "$mode.compat" '--compat is not supported with --meth' --meth --compat bwa-mem2 --alt-project "$mode" "$ref" se.fq
    refuse "$mode.neutral.invalid" 'not --meth-scoring neutral' --meth --meth-scoring neutral --meth-mapq conversion-blind --alt-project "$mode" "$ref" se.fq
    for chem in taps 5base; do
        refuse "$mode.$chem.invalid" 'not --meth=taps or --meth=5base' "--meth=$chem" --meth-mapq conversion-blind --alt-project "$mode" "$ref" se.fq
    done
    refuse "$mode.cpg.invalid" '--meth-context cpg requires' --meth --meth-context cpg --alt-project "$mode" "$ref" se.fq
    refuse "$mode.cpg.collapsed" 'incompatible with --meth-scoring collapsed' --meth=taps --meth-context cpg --meth-scoring collapsed --alt-project "$mode" "$ref" se.fq
    for bed in empty all none unknown alt; do
        case "$bed" in
            empty) message='no nonempty intervals' ;;
            all) message='excludes all 2 usable' ;;
            none) message='excludes no usable' ;;
            unknown) message='unknown reference contig' ;;
            alt) message='BED contig is an ALT contig' ;;
        esac
        refuse "$mode.bed.$bed" "$message" --meth --alt-project "$mode" --alt-project-exclude-bed "$bed.bed" "$ref.meth" se.fq
    done
    refuse "$mode.bed.gap" 'positive --alt-project-min-gap' --meth --alt-project "$mode" --alt-project-min-gap 1 --alt-project-exclude-bed exclude.bed "$ref" se.fq
    BWAMEM3_ALT_PROJECT_PAIR_GAP=1 refuse "$mode.bed.pairgap" 'BWAMEM3_ALT_PROJECT_PAIR_GAP=1' --meth --alt-project "$mode" --alt-project-exclude-bed exclude.bed "$ref" se.fq
    # A .meth path whose original prefix exceeds PATH_MAX (4096 on Linux) is fatal
    # under projection, never an enrichment warning.
    long_prefix=$(printf '%05000d' 0)
    refuse "$mode.longprefix" 'prefix that --alt-project needs' --meth --alt-project "$mode" "$long_prefix.meth" se.fq
    if grep -q 'enrichment skipped' "$mode.longprefix.log"; then
        fail "$mode.longprefix promised an enrichment fallback"
    fi
    mv "$ref.alt" saved.alt
    # Even a VALID seed .alt cannot satisfy a missing original sidecar.
    cp saved.alt "$ref.meth.alt"
    for spelling in "$ref" "$ref.meth"; do
        label=${spelling//\//_}
        refuse "$mode.missing.$label" "needs $ref.alt:" --meth --alt-project "$mode" "$spelling" se.fq
    done
    printf 'hapA\t0\tchrA\t401\t60\t1M\t*\t0\t0\t*\t*\n' > "$ref.alt"
    refuse "$mode.unusable" "no ALT contig in $ref.alt has a usable alignment" --meth --alt-project "$mode" "$ref.meth" se.fq
    mv saved.alt "$ref.alt"
    rm "$ref.meth.alt"
done
# Without projection the original prefix is still needed: every --meth run
# loads the original bns and pac, so the same path is fatal at once.
refuse noproj.longprefix 'prefix that --meth needs' --meth "$(printf '%05000d' 0).meth" se.fq
refuse bed.requires 'requires --alt-project' --meth --alt-project-exclude-bed exclude.bed "$ref" se.fq
refuse bed.missing 'cannot read' --meth --alt-project primary --alt-project-exclude-bed missing.bed "$ref" se.fq

# Resolving prefixes for projection must not reorder unrelated CLI errors.
long_prefix=$(python3 -I -c 'print("x" * 4096)')
refuse order.policy 'not --meth-scoring neutral' --meth --meth-scoring neutral --meth-mapq conversion-blind "$long_prefix" se.fq
refuse order.compat '--compat is not supported with --meth' --meth --compat bwa-mem2 "$long_prefix" se.fq

# samtools is required above even for CLI-only iteration; check real serialization.
"$BIN" mem -t 1 -k 9 -T 10 --meth --alt-project primary --bam=0 "$ref.meth" se.fq > primary.bam 2> primary.bam.log
samtools quickcheck primary.bam
samtools view -h --no-PG primary.bam > primary.bam.sam
python3 -I check.py check primary.bam.sam se primary
python3 -I check.py equal primary.default.sam primary.bam.sam

# Construction-derived end-to-end matrix; the earlier CLI/prefix checks stay intact.
cat > core.py << 'COREPY'
"""Construct deterministic projection truth without consulting alignment output."""

import gzip
import json
import sys
import zlib
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional, Union


def reverse_complement(seq: str) -> str:
    """Return the reverse complement in original four-letter space."""
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def alignment_fields(
    ref: str,
    start: int,
    seq: str,
    xg: str,
    scoring: str = "genomic",
    chemistry: str = "em",
    context: str = "all",
) -> dict[str, str]:
    """Derive literal MD, conversion-aware NM and EM-seq XM for known 150M columns."""
    source, converted, neighbor, step = ("C", "T", "G", 1) if xg == "CT" else ("G", "A", "C", -1)
    nm, matches = 0, 0
    md: list[str] = []
    xm: list[str] = []
    for i, base in enumerate(seq):
        pos = start + i
        target = ref[pos]
        if target == base:
            matches += 1
        else:
            md.extend((str(matches), target))
            matches = 0
            free = (target, base) == (source, converted) and (
                context == "all" or ref[pos + step] == neighbor
            )
            if scoring == "collapsed":
                free = (target, base) in ((source, converted), (converted, source))
            nm += not free
        call = "."
        if target == source and base in (source, converted):
            code = (
                "Z"
                if ref[pos + step] == neighbor
                else ("X" if ref[pos + 2 * step] == neighbor else "H")
            )
            methylated = (base == source) == (chemistry == "em")
            call = code if methylated else code.lower()
        xm.append(call)
    md.append(str(matches))
    return {"NM": str(nm), "MD": "".join(md), "XM": "".join(xm)}


def source_score(ref: str, start: int, seq: str, xg: str) -> int:
    """Score the best ungapped source span; AS need not score regenerated end columns."""
    conversion = ("C", "T") if xg == "CT" else ("G", "A")
    best = current = 0
    for target, base in zip(ref[start : start + len(seq)], seq):
        current = max(0, current + (1 if target == base or (target, base) == conversion else -4))
        best = max(best, current)
    return best


def generate_fixture(root: Path) -> None:
    """Write core references, identical FASTQs, and independently derived expectations."""
    state = 77503

    def dna(length: int) -> str:
        nonlocal state
        bases = []
        for _ in range(length):
            state = state * 16807 % 2147483647
            bases.append("ACGT"[state % 4])
        return "".join(bases)

    transversion = str.maketrans("ACGT", "CATG")
    primary_a = dna(12000)
    hap = list(primary_a[2000:4000])
    for pos in range(25, 2000, 31):
        hap[pos] = hap[pos].translate(transversion)
    h = "".join(hap)
    core_b = list(h)
    for pos in range(50, 2000, 113):
        core_b[pos] = core_b[pos].translate(transversion)
    primary_b = dna(2000) + "".join(core_b) + dna(2000)
    alt_u = dna(300) + "".join(core_b)
    refs = {"primaryA": primary_a, "altA": h, "primaryB": primary_b, "altU": alt_u}
    for representation in ("forward", "reverse"):
        dest = root / representation
        (dest / "relocated").mkdir(parents=True)
        (dest / "input.fa").write_text(
            "".join(
                f">{name}\n{reverse_complement(seq) if name == 'altA' and representation == 'reverse' else seq}\n"
                for name, seq in refs.items()
            )
        )
        (dest / "input.fa.alt").write_text(
            f"altA\t{16 if representation == 'reverse' else 0}\tprimaryA\t2001\t60\t2000M\t*\t0\t0\t*\t*\n"
            "altU\t0\tprimaryB\t2001\t60\t300S2000M\t*\t0\t0\t*\t*\n"
        )
    expected: dict[str, dict[str, dict[str, str]]] = {"se": {}, "pe": {}}
    fastq: list[list[str]] = [[], []]
    for direction in ("F", "R"):
        for index, start in enumerate([100 + 70 * i for i in range(8)] + [100, 1000]):
            free = index >= 8
            name = f"{'free' if free else 'core'}{direction}{index}"
            source_ref = primary_b if free else h
            xg = "CT" if direction == "F" else "GA"
            positions = [start, start + 300] if direction == "F" else [start + 300, start]
            for end, pos in enumerate(positions):
                rev = (direction == "R") != (end == 1)
                original = source_ref[pos : pos + 150]
                oriented = reverse_complement(original) if rev else original
                old, new = ("C", "T") if end == 0 else ("G", "A")
                # Retain a subset of source cytosines, not just a fully collapsed read.
                retained = oriented.index(old)
                read = "".join(
                    new if b == old and i != retained else b for i, b in enumerate(oriented)
                )
                assert old in read and read != oriented
                qual = "".join(chr(40 + (i + 7 * end + index) % 34) for i in range(150))
                fastq[end].append(f"@{name}\n{read}\n+\n{qual}\n")
                seq = reverse_complement(read) if rev else read
                target_start = pos if free else 2000 + pos
                target_ref = primary_b if free else primary_a
                columns = alignment_fields(target_ref, target_start, seq, xg)
                competitor = alignment_fields(primary_b, target_start, seq, xg)
                if not free:
                    assert int(columns["NM"]) > int(competitor["NM"]), (
                        name,
                        end,
                        columns,
                        competitor,
                    )
                    assert int(columns["NM"]) >= 3
                row = {
                    "RNAME": "primaryB" if free else "primaryA",
                    "POS": str(target_start + 1),
                    "REV": str(int(rev)),
                    "CIGAR": "150M",
                    "SEQ": seq,
                    "QUAL": qual[::-1] if rev else qual,
                    "XR": "CT" if end == 0 else "GA",
                    "XG": xg,
                    "AS": "150",
                    "XL": "" if free else "altA",
                    **columns,
                }
                expected["pe"][f"{name}/{64 if end == 0 else 128}"] = row
                if end == 0:
                    expected["se"][f"{name}/0"] = row
    for end in range(2):
        (root / f"r{end + 1}.fq").write_text("".join(fastq[end]))
        (root / f"free{end + 1}.fq").write_text(
            "".join(row for row in fastq[end] if row.startswith("@free"))
        )
    (root / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    (root / "refs.json").write_text(json.dumps(refs) + "\n")


def primary_records(path: Path) -> dict[str, list[str]]:
    """Reject empty, malformed, and duplicate-primary decoded SAM input."""
    result: dict[str, list[str]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("@"):
            continue
        row = line.split("\t")
        assert len(row) >= 11, (path, "malformed SAM", row)
        flag = int(row[1])
        if flag & 0x900:
            continue
        key = f"{row[0]}/{flag & 0xC0}"
        assert key not in result, (path, "duplicate primary", key)
        result[key] = row
    assert result, (path, "empty primary set")
    return result


def single_placement_records(path: Path) -> dict[str, list[str]]:
    """Census constructed single-locus fixtures, including their independent controls.

    Provenance/context/indel/rescue/demotion inputs have no split or retained
    alternate hits. Core projection-off fixtures deliberately do, so do not use
    this census there.
    """
    for line in path.read_text().splitlines():
        if not line.startswith("@"):
            row = line.split("\t")
            assert len(row) >= 11 and not int(row[1]) & 0x900, (
                path,
                "unexpected nonprimary in single-placement fixture",
                row,
            )
            auxiliary(row)
    return primary_records(path)


def auxiliary(row: list[str]) -> dict[str, str]:
    """Read unique typed SAM tags, rejecting duplicate keys."""
    result: dict[str, str] = {}
    for value in row[11:]:
        key, kind, data = value.split(":", 2)
        assert len(key) == 2 and len(kind) == 1 and key not in result, row
        expected_kind = (
            "i"
            if key in ("NM", "AS", "XS", "MQ", "YQ", "HN")
            else (
                "Z" if key in ("XL", "XM", "XR", "XG", "MD", "SA", "XA", "XB", "OA", "MC") else kind
            )
        )
        assert kind == expected_kind, (key, kind, expected_kind, row)
        result[key] = data
    if "YQ" in result:
        assert 0 <= int(row[4]) < int(result["YQ"]) <= 60, (row, "invalid conditional YQ")
    return result


def check_cell(
    root: Path,
    path: Path,
    layout: str,
    mode: str,
    off: bool = False,
    representation: str = "forward",
) -> None:
    """Check complete core read-end truth, using target rather than source columns.

    A retained ALT record must sit where its read was drawn from altA: each core read
    takes 150 bases at offset POS - 2001 of altA (it maps to altA's primaryA locus,
    2000 bases in), which the reverse representation stores reverse-complemented.
    """
    expected = json.loads((root / "expected.json").read_text())[layout]
    refs = json.loads((root / "refs.json").read_text())
    rows = primary_records(path)
    check_dictionary(path, mode, refs)
    check_mate_mapq(path, rows)
    assert rows.keys() == expected.keys(), (path, rows.keys(), expected.keys())
    all_rows = [
        line.split("\t") for line in path.read_text().splitlines() if not line.startswith("@")
    ]
    extras = [row for row in all_rows if int(row[1]) & 0x900]
    if off and mode == "keep-alt":
        extra_keys = [f"{row[0]}/{int(row[1]) & 0xC0}" for row in extras]
        # The paired emitter writes the retained ALT hit as supplementary; the
        # single-end one writes it as secondary to the primary-assembly hit.
        alt_class = 0x800 if layout == "pe" else 0x100
        for extra in extras:
            assert (
                int(extra[1]) & 0x900 == alt_class
                and extra[2] == "altA"
                and auxiliary(extra).get("AS") == "150"
                and auxiliary(extra).get("NM") == "0"
            ), (path, extra)
            oracle = expected[f"{extra[0]}/{int(extra[1]) & 0xC0}"]
            source = int(oracle["POS"]) - 2001
            alt_pos = (
                source + 1 if representation == "forward" else len(refs["altA"]) - source - 149
            )
            alt_rev = bool(int(oracle["REV"])) != (representation == "reverse")
            assert (extra[3], extra[5], bool(int(extra[1]) & 16)) == (
                str(alt_pos),
                "150M",
                alt_rev,
            ), (path, extra, alt_pos, alt_rev)
        assert len(extra_keys) == len(set(extra_keys)) and set(extra_keys) == {
            key for key in expected if key.startswith("core")
        }, (path, extra_keys)
    else:
        assert not extras, (path, "unexpected nonprimary emissions", extras)
    sq = [
        line.split("\t")[1:3] for line in path.read_text().splitlines() if line.startswith("@SQ\t")
    ]
    names = ["primaryA", "primaryB"] if mode == "primary" else list(refs)
    assert sq == [[f"SN:{name}", f"LN:{len(refs[name])}"] for name in names], (path, sq)
    for key, oracle in expected.items():
        row = rows[key]
        flag = int(row[1])
        tags = auxiliary(row)
        assert not flag & 4 and bool(flag & 16) == bool(int(oracle["REV"])), (path, key, row)
        want = dict(oracle)
        if off and key.startswith("core"):
            want["RNAME"] = "primaryB"
            want["XL"] = ""
            want.update(
                alignment_fields(refs["primaryB"], int(want["POS"]) - 1, want["SEQ"], want["XG"])
            )
            want["AS"] = str(
                source_score(refs["primaryB"], int(want["POS"]) - 1, want["SEQ"], want["XG"])
            )
        assert row[2:4] == [want["RNAME"], want["POS"]], (path, key, row, want)
        assert (row[5], row[9], row[10]) == (want["CIGAR"], want["SEQ"], want["QUAL"]), (
            path,
            key,
            row,
            want,
        )
        for tag in ("NM", "MD", "XM", "XR", "XG", "AS"):
            assert tags.get(tag) == want[tag], (path, key, tag, tags.get(tag), want[tag])
        assert tags.get("XL", "") == want["XL"], (path, key, tags)
        assert "XS" in tags and int(tags["XS"]) <= int(tags["AS"]), (path, key, tags)
        if not off and key.startswith("core"):
            assert tags["XS"] == str(
                source_score(refs["primaryB"], int(want["POS"]) - 1, want["SEQ"], want["XG"])
            ), (path, key, tags)
        if not off and key.startswith("core"):
            # Four or more nonconversion target changes, versus a nearer ordinary paralog,
            # explain why source-perfect lifted hypotheses can remain informative.
            assert int(row[4]) > 0, (path, key, "uninformative projected placement", row)
        if layout == "pe":
            mate_key = key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")
            mate = rows[mate_key]
            assert flag & 1 and flag & 2 and not flag & 8, (path, key, row)
            assert bool(flag & 32) == bool(int(mate[1]) & 16), (path, key, row, mate)
            assert row[6:8] == ["=", mate[3]] and int(row[8]) == -int(mate[8]), (
                path,
                key,
                row,
                mate,
            )
            want_tlen = 450 if int(oracle["POS"]) < int(expected[mate_key]["POS"]) else -450
            assert int(row[8]) == want_tlen, (path, key, row, mate)
            assert tags.get("MQ") == mate[4], (path, key, row, mate)
        if mode == "primary":
            assert row[2] in names and row[6] in ("*", "=", *names), row
            for tag in ("SA", "XA", "XB"):
                assert not any(name in tags.get(tag, "") for name in ("altA", "altU")), row


def check_mate_mapq(path: Path, rows: dict[str, list[str]]) -> None:
    """Check every PE MQ against its actual emitted mate; SE has no mate confidence."""
    for key, row in rows.items():
        if key.endswith("/0"):
            assert "MQ" not in auxiliary(row), (path, key, "SE has MQ")
            continue
        mate_key = key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")
        assert mate_key in rows, (path, key, "missing mate")
        assert auxiliary(row).get("MQ") == rows[mate_key][4], (path, key, row, rows[mate_key])


def check_policy_confidence(blind: Path, scoring: Path) -> None:
    """Restore MQ/YQ invariants excluded by the policy's nonconfidence comparison."""
    a, b = primary_records(blind), primary_records(scoring)
    assert a.keys() == b.keys(), (blind, scoring, "policy keys differ")
    check_mate_mapq(blind, a)
    check_mate_mapq(scoring, b)
    assert semantic(blind, True) == semantic(scoring, True), (
        blind,
        scoring,
        "policy changed truth",
    )
    for key in a:
        capped, uncapped = int(a[key][4]), int(b[key][4])
        assert capped <= uncapped, (blind, key, capped, uncapped)
        assert "YQ" not in auxiliary(b[key]), (scoring, key, "uncapped policy has YQ")
        yq = auxiliary(a[key]).get("YQ")
        assert yq == (str(uncapped) if capped < uncapped else None), (blind, key, yq, uncapped)


def check_unmapped_coordinates(
    path: Path, rows: dict[str, list[str]], mapped: dict[str, tuple[str, str, int]]
) -> None:
    """Allow borrowing only from construction-validated mapped partners in these fixtures."""
    for key, row in rows.items():
        assert bool(int(row[1]) & 4) == (key not in mapped), (path, key, "mapped-state oracle")
        if key in mapped:
            name, position, reverse = mapped[key]
            assert row[2:4] == [name, position] and row[5] == "150M", (path, key, row)
            assert bool(int(row[1]) & 16) == bool(reverse), (path, key, row)
    for key, row in rows.items():
        flag = int(row[1])
        paired = not key.endswith("/0")
        assert bool(flag & 1) == paired, (path, key, row)
        if not paired:
            assert row[6:9] == ["*", "0", "0"], (path, key, "SE mate coordinates", row)
            if key not in mapped:
                assert row[2:4] == ["*", "0"] and not flag & 16, (path, key, row)
            continue
        mate_key = key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")
        assert mate_key in rows, (path, key, "missing paired end")
        assert bool(flag & 8) == (mate_key not in mapped), (path, key, row)
        if key not in mapped:
            assert row[4:6] == ["0", "*"], (path, key, row)
            if mate_key in mapped:
                name, position, reverse = mapped[mate_key]
                assert row[2:4] == [name, position] and row[6:8] == ["=", position], (
                    path,
                    key,
                    row,
                )
                assert bool(flag & 16) == bool(reverse), (path, key, "borrowed orientation", row)
            else:
                assert row[2:9] == ["*", "0", "0", "*", "*", "0", "0"], (path, key, row)
                assert not flag & (16 | 32), (path, key, row)
        if key not in mapped or mate_key not in mapped:
            assert row[8] == "0" and not flag & 2, (path, key, row)
        mate = rows[mate_key]
        assert row[7] == mate[3] and row[6] == (
            "=" if row[2] == mate[2] and row[2] != "*" else mate[2]
        ), (path, key, row, mate)
        assert bool(flag & 32) == bool(int(mate[1]) & 16), (path, key, row, mate)
    check_mate_mapq(path, rows)


Record = tuple[tuple[str, ...], tuple[tuple[str, str], ...]]


def ordered_lines(path: Path) -> list[str]:
    """Every emitted line in order, without the command-dependent @PG."""
    primary_records(path)  # Retain the existing nonempty/unique-primary input contract.
    return [line for line in path.read_text().splitlines() if not line.startswith("@PG\t")]


def semantic(path: Path, omit_confidence: bool = False) -> Counter[Record]:
    """Compare complete record multisets, normalizing only permitted confidence."""
    primary_records(path)  # Retain the existing nonempty/unique-primary input contract.
    result: Counter[Record] = Counter()
    for line in path.read_text().splitlines():
        if line.startswith("@"):
            continue
        row = line.split("\t")
        assert len(row) >= 11, (path, "malformed SAM", row)
        fields = row[:11]
        auxiliary(row)
        tags = {tag[:2]: tag[3:] for tag in row[11:]}
        if omit_confidence:
            fields[4] = "confidence"
            for tag in ("YQ", "MQ"):
                tags.pop(tag, None)
            if "SA" in tags:
                kind, value = tags["SA"].split(":", 1)
                assert kind == "Z" and value.endswith(";"), (path, tags["SA"])
                entries = []
                for entry in value[:-1].split(";"):
                    columns = entry.split(",")
                    assert len(columns) == 6, (path, tags["SA"])
                    columns[4] = "confidence"
                    entries.append(",".join(columns))
                tags["SA"] = kind + ":" + ";".join(entries) + ";"
        result[(tuple(fields), tuple(sorted(tags.items())))] += 1
    assert result, (path, "empty record collection")
    return result


def alt_free_records(path: Path) -> Counter[Record]:
    """Keep complete ALT-free read collections in the constructed mixed cohorts."""
    return Counter(
        {key: n for key, n in semantic(path).items() if not key[0][0].startswith("core")}
    )


def check_parity_oracle(root: Path) -> None:
    """Prove complete-record and SA sensitivity with independent synthetic SAM rows."""
    base = "probe\t0\tprimary\t1\t60\t10M\t*\t0\t0\tACGTACGTNN\tIIIIIIIIII\tNM:i:0"
    sa = "primary,77,+,10M,0,0;"
    with TemporaryDirectory(prefix="parity-oracle-", dir=root) as scratch:
        left, right = Path(scratch) / "left.sam", Path(scratch) / "right.sam"
        left.write_text(base + "\tSA:Z:" + sa + "\n")
        right.write_text(base + "\tSA:Z:primary,77,+,10M,60,0;\n")
        assert semantic(left, True) == semantic(right, True), "legal SA MAPQ delta rejected"
        assert semantic(left) != semantic(right), "strict SA MAPQ comparison weakened"
        variants = [
            base,
            base + "\tSA:i:1",
            base + "\tSA:Z:" + sa + sa,
            *(
                base + "\tSA:Z:" + value
                for value in (
                    "other,77,+,10M,60,0;",
                    "primary,78,+,10M,60,0;",
                    "primary,77,-,10M,60,0;",
                    "primary,77,+,9M1S,60,0;",
                    "primary,77,+,10M,60,1;",
                )
            ),
        ]
        for value in variants:
            right.write_text(value + "\n")
            try:
                same = semantic(left, True) == semantic(right, True)
            except AssertionError:
                same = False
            assert not same, ("SA nonconfidence mutation accepted", value)
        left.write_text(base + "\n")
        for flag in (256, 2048):
            extra = base.replace("\t0\tprimary", f"\t{flag}\tprimary", 1)
            for count in (1, 2):
                right.write_text(base + "\n" + (extra + "\n") * count)
                assert semantic(left) != semantic(right), "extra/duplicate nonprimary lost"
                assert semantic(left, True) != semantic(right, True), "policy lost nonprimary"
            left.write_text(base + "\n" + extra + "\n")
            right.write_text(extra + "\n" + base + "\n")
            assert semantic(left) == semantic(right), "record order should not matter"
            right.write_text(right.read_text() + extra + "\n")
            assert semantic(left) != semantic(right), "secondary multiplicity lost"
            assert semantic(left, True) != semantic(right, True), (
                "policy secondary multiplicity lost"
            )
            left.write_text(base + "\n")
        right.write_text(base + "\n" + base + "\n")
        try:
            semantic(right)
        except AssertionError:
            pass
        else:
            raise AssertionError("duplicate primary input accepted")


def check_bam_container(path: Path) -> None:
    """Validate every BGZF block before checking the decompressed BAM magic."""
    data = path.read_bytes()
    offset = 0
    while offset < len(data):
        header = data[offset : offset + 12]
        assert len(header) == 12 and header[:4] == b"\x1f\x8b\x08\x04", (
            path, "expected BGZF header", offset
        )
        extra_len = int.from_bytes(header[10:12], "little")
        extra = data[offset + 12 : offset + 12 + extra_len]
        assert len(extra) == extra_len, (path, "truncated BGZF extra fields")
        cursor, block_size = 0, None
        while cursor < extra_len:
            assert cursor + 4 <= extra_len, (path, "truncated BGZF subfield")
            size = int.from_bytes(extra[cursor + 2 : cursor + 4], "little")
            end = cursor + 4 + size
            assert end <= extra_len, (path, "truncated BGZF subfield payload")
            if extra[cursor : cursor + 2] == b"BC":
                assert size == 2 and block_size is None, (path, "invalid BGZF BC field")
                block_size = int.from_bytes(extra[cursor + 4 : end], "little") + 1
            cursor = end
        assert block_size is not None and 12 + extra_len + 8 <= block_size <= 65536, (
            path, "invalid BGZF block size", block_size
        )
        end = offset + block_size
        assert end <= len(data), (path, "truncated BGZF block")
        assert int.from_bytes(data[end - 4 : end], "little") <= 65536, (
            path, "oversized BGZF payload"
        )
        # A block is exactly one gzip member, with a valid CRC and ISIZE.
        decoder = zlib.decompressobj(31)
        payload = decoder.decompress(data[offset:end]) + decoder.flush()
        assert decoder.eof and not decoder.unused_data, (path, "BGZF size crosses member boundary")
        assert len(payload) == int.from_bytes(data[end - 4 : end], "little")
        offset = end
    assert offset > 0, (path, "empty BGZF file")
    try:
        with gzip.open(path, "rb") as handle:
            magic = handle.read(4)
    except (OSError, EOFError) as error:
        raise AssertionError((path, "expected gzip-compressed BAM", str(error))) from error
    assert magic == b"BAM\x01", (path, "expected compressed BAM magic", magic)


def check_bam_negative_control() -> None:
    """Reject plain gzip and malformed sizes, with a constructed valid BGZF control."""
    payload = b"BAM\x01"
    compressor = zlib.compressobj(wbits=-15)
    compressed = compressor.compress(payload) + compressor.flush()
    header = bytearray.fromhex("1f8b08040000000000ff0600424302000000")
    block_size = len(header) + len(compressed) + 8
    header[16:18] = (block_size - 1).to_bytes(2, "little")
    block = bytes(header) + compressed + zlib.crc32(payload).to_bytes(4, "little")
    block += len(payload).to_bytes(4, "little")
    bad_size = bytearray(block)
    bad_size[16:18] = (block_size + 1).to_bytes(2, "little")
    with TemporaryDirectory() as directory:
        path = Path(directory) / "control.bam"
        path.write_bytes(block)
        check_bam_container(path)
        for label, content in (
            ("plain gzip", gzip.compress(payload)),
            ("incorrect block size", bytes(bad_size)),
            ("truncated block", block[:-1]),
        ):
            path.write_bytes(content)
            try:
                check_bam_container(path)
            except AssertionError:
                pass
            else:
                raise AssertionError(f"{label} accepted as BGZF")


def generate_memo_smoke(root: Path) -> None:
    """Duplicate two designated core pairs without using observed alignment output."""
    dest = root / "memo"
    dest.mkdir()
    manifest = json.loads((root / "expected.json").read_text())
    expected: dict[str, dict[str, dict[str, str]]] = {"se": {}, "pe": {}}
    for end in (1, 2):
        lines = (root / f"r{end}.fq").read_text().splitlines()
        assert len(lines) % 4 == 0
        reads = {lines[i][1:]: lines[i : i + 4] for i in range(0, len(lines), 4)}
        output = []
        for name in ("coreF0", "coreR0"):
            record = reads[name]
            assert len(record[1]) == len(record[3]) == 150
            for suffix in ("", "_dup"):
                duplicate = name + suffix
                output.append("\n".join(["@" + duplicate, *record[1:]]) + "\n")
                key = f"{name}/{64 if end == 1 else 128}"
                expected["pe"][f"{duplicate}/{64 if end == 1 else 128}"] = manifest["pe"][key]
                if end == 1:
                    expected["se"][duplicate + "/0"] = manifest["se"][name + "/0"]
        (dest / f"r{end}.fq").write_text("".join(output))
    (dest / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    (dest / "refs.json").write_text((root / "refs.json").read_text())


def check_memo_smoke(root: Path) -> None:
    """Calibrate memo diagnostics, then prove projected methylation remains ineligible."""
    memo = root / "memo"
    expected = json.loads((memo / "expected.json").read_text())["pe"]
    calibration = primary_records(memo / "calibration.sam")
    assert calibration.keys() == expected.keys(), (memo, "calibration lost input ends")
    assert any(not int(row[1]) & 4 for row in calibration.values()), "empty plain mapping control"
    assert all("XR" not in auxiliary(row) for row in calibration.values()), "control is not plain"
    calibration_log = (memo / "calibration.log").read_text()
    lines = [
        line for line in calibration_log.splitlines() if line.startswith("[dedup-reads-stats]")
    ]
    # The existing dumper suppresses its entire line when eligible pairs == 0.
    # A same-binary, same-reads control must first prove the armed diagnostic works.
    assert lines == ["[dedup-reads-stats] pairs=4 dup=2 rate=50.00% final=ON armed_chunks=1/1"], (
        memo,
        lines,
    )
    for route in ("off", "on"):
        path = memo / f"{route}.sam"
        check_cell(memo, path, "pe", "primary")
        log = path.with_suffix(".log").read_text()
        assert "Processed 8 reads" in log, (path, "missing processed-read witness")
        activity = [line for line in log.splitlines() if line.startswith("[dedup-reads")]
        assert not activity, (path, "methylation entered the memo prepass", activity)
        fields = check_resource_cell(path.with_suffix(".log"), (8, 8, 4, 0, 0))
        assert fields is not None and int(fields["reads"]) == 8 and int(fields["snapshots"]) == 8, (
            path,
            fields,
        )
        assert int(fields["unmatched"]) == 0 and int(fields["rescue_copies"]) == 0, (path, fields)
    assert semantic(memo / "on.sam") == semantic(memo / "off.sam"), "memo exclusion changed records"


def check_projection(root: Path) -> None:
    """Validate the core matrix, policy monotonicity and representation/container parity."""
    for mode in ("keep-alt", "primary"):
        for representation in ("forward", "reverse"):
            for layout in ("se", "pe"):
                base = root / f"{mode}.{representation}.{layout}"
                blind = Path(str(base) + ".default.sam")
                scoring = Path(str(base) + ".scoring.sam")
                for path in (blind, scoring):
                    check_cell(root, path, layout, mode)
                check_policy_confidence(blind, scoring)
                if representation == "reverse":
                    for policy in ("default", "scoring"):
                        assert semantic(root / f"{mode}.forward.{layout}.{policy}.sam") == semantic(
                            root / f"{mode}.reverse.{layout}.{policy}.sam"
                        ), (mode, layout, policy, "representation changed semantics")
        check_bam_container(root / f"{mode}.reverse.pe.bam")
        bam = root / f"{mode}.reverse.pe.bam.sam"
        check_cell(root, bam, "pe", mode)
        assert semantic(bam) == semantic(root / f"{mode}.reverse.pe.default.sam"), (
            mode,
            "BAM differs",
        )
    for representation in ("forward", "reverse"):
        for layout in ("se", "pe"):
            check_cell(
                root,
                root / f"off.{representation}.{layout}.sam",
                layout,
                "keep-alt",
                True,
                representation,
            )
    assert semantic(root / "primary.forward.se.explicit.sam") == semantic(
        root / "primary.forward.se.default.sam"
    )


def generate_provenance(root: Path) -> None:
    """Make true source-150 versus primary-145 mirror ties, plus a transversion control."""
    state = 77503
    bases = []
    for _ in range(2000):
        state = state * 16807 % 2147483647
        bases.append("ACGT"[state % 4])
    for pos, base in ((250, "T"), (1050, "A"), (1450, "A")):
        bases[pos] = base
    primary = "".join(bases)
    bases[250], bases[1050], bases[1450] = "C", "G", "C"
    hap = "".join(bases)
    root.mkdir()
    for representation in ("forward", "reverse"):
        dest = root / representation
        (dest / "relocated").mkdir(parents=True)
        alt = reverse_complement(hap) if representation == "reverse" else hap
        (dest / "input.fa").write_text(f">first\n{primary}\n>altA\n{alt}\n>second\n{primary}\n")
        (dest / "input.fa.alt").write_text(
            f"altA\t{16 if representation == 'reverse' else 0}\tfirst\t1\t60\t2000M\t*\t0\t0\t*\t*\n"
        )
    fastq: list[list[str]] = [[], []]
    expected: dict[str, dict[str, dict[str, str]]] = {"se": {}, "pe": {}}
    for name, start, reverse in (
        ("tieF", 200, False),
        ("tieR", 700, True),
        ("advantage", 1400, False),
    ):
        for end in range(2):
            rev = reverse != (end == 1)
            pos = start + (300 if rev else 0)
            oriented = reverse_complement(hap[pos : pos + 150]) if rev else hap[pos : pos + 150]
            old, new = ("C", "T") if end == 0 else ("G", "A")
            designated = 1050 if reverse else (1450 if name == "advantage" else 250)
            retained = 149 - (designated - pos) if rev else designated - pos
            read = "".join(
                new if base == old and i != retained else base for i, base in enumerate(oriented)
            )
            qual = "".join(chr(45 + (i + 3 * end) % 30) for i in range(150))
            fastq[end].append(f"@{name}\n{read}\n+\n{qual}\n")
            seq = reverse_complement(read) if rev else read
            xg = "GA" if reverse else "CT"
            columns = alignment_fields(primary, pos, seq, xg)
            assert source_score(hap, pos, seq, xg) == 150
            assert source_score(primary, pos, seq, xg) == (145 if end == 0 else 150)
            oracle = {
                "RNAME": "first",
                "POS": str(pos + 1),
                "REV": str(int(rev)),
                "CIGAR": "150M",
                "SEQ": seq,
                "QUAL": qual[::-1] if rev else qual,
                "XR": "CT" if end == 0 else "GA",
                "XG": xg,
                "AS": "150",
                **columns,
            }
            expected["pe"][f"{name}/{64 if end == 0 else 128}"] = oracle
            if end == 0:
                expected["se"][f"{name}/0"] = oracle
    for end in range(2):
        (root / f"r{end + 1}.fq").write_text("".join(fastq[end]))
    (root / "refs.json").write_text(
        json.dumps({"first": primary, "altA": hap, "second": primary}) + "\n"
    )
    (root / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")


def check_provenance(root: Path) -> None:
    """Require real first-locus winners with source AS and independently regenerated fields."""
    expected = json.loads((root / "expected.json").read_text())
    for mode in ("keep-alt", "primary"):
        for representation in ("forward", "reverse"):
            for layout in ("se", "pe"):
                paths = [
                    root / f"{mode}.{representation}.{layout}.{policy}.sam"
                    for policy in ("default", "scoring")
                ]
                rows_by_policy = []
                for path in paths:
                    check_dictionary(path, mode, json.loads((root / "refs.json").read_text()))
                    rows = single_placement_records(path)
                    assert rows.keys() == expected[layout].keys(), (path, rows.keys())
                    for key, oracle in expected[layout].items():
                        row, tags = rows[key], auxiliary(rows[key])
                        assert row[2:4] == [oracle["RNAME"], oracle["POS"]], (path, key, row)
                        assert int(row[1]) & 0x14 == (16 if int(oracle["REV"]) else 0), (
                            path,
                            key,
                            row,
                        )
                        assert (row[5], row[9], row[10]) == (
                            oracle["CIGAR"],
                            oracle["SEQ"],
                            oracle["QUAL"],
                        ), (path, key, row)
                        for tag in ("AS", "NM", "MD", "XM", "XR", "XG"):
                            assert tags.get(tag) == oracle[tag], (path, key, tag, tags, oracle)
                        if layout == "se" or key.endswith("/64"):
                            assert tags.get("XL") == "altA" and tags.get("XS") == "145", (
                                path,
                                key,
                                tags,
                            )
                        if layout == "pe":
                            mate_key = key.rsplit("/", 1)[0] + (
                                "/128" if key.endswith("/64") else "/64"
                            )
                            want_tlen = (
                                450 if int(oracle["POS"]) < int(expected[layout][mate_key]["POS"])
                                else -450
                            )
                            assert int(row[1]) & 3 == 3 and int(row[8]) == want_tlen, (
                                path,
                                key,
                                row,
                            )
                            # The mate fields name the mate's own oracle locus and strand,
                            # not this end's, in both policies and representations.
                            mate = expected[layout][mate_key]
                            flag = int(row[1])
                            want_rnext = "=" if mate["RNAME"] == oracle["RNAME"] else mate["RNAME"]
                            assert (
                                row[6:8] == [want_rnext, mate["POS"]]
                                and not flag & 8
                                and bool(flag & 32) == bool(int(mate["REV"]))
                                and flag & 0xC0 == (64 if key.endswith("/64") else 128)
                            ), (path, key, row, mate)
                    rows_by_policy.append(rows)
                check_policy_confidence(paths[0], paths[1])
                blind, scoring = rows_by_policy
                for key in blind:
                    if key.startswith("tie"):
                        assert int(blind[key][4]) == 0 < int(scoring[key][4]), (
                            paths,
                            key,
                            blind[key],
                            scoring[key],
                        )
                    else:
                        assert int(scoring[key][4]) >= int(blind[key][4]) > 0, (
                            paths,
                            key,
                            blind[key],
                            scoring[key],
                        )
                if representation == "reverse":
                    for policy in ("default", "scoring"):
                        assert semantic(root / f"{mode}.forward.{layout}.{policy}.sam") == semantic(
                            root / f"{mode}.reverse.{layout}.{policy}.sam"
                        ), (mode, layout, policy)


def generate_context(root: Path, core: Path) -> None:
    """Build hand-marked target contexts and nonshiftable indels, plus ALT-free truth."""
    refs = json.loads((core / "refs.json").read_text())
    primary = list(refs["primaryA"][2000:4000])
    hap = list(refs["altA"])
    primary[300:303], hap[300:303] = "CAA", "CGA"
    primary[500:503], hap[500:503] = "TGA", "CGA"
    p, h = "".join(primary), "".join(hap)
    root.mkdir()
    reads: list[str] = []
    expected: dict[str, dict[str, dict[str, str]]] = {}
    for name, start, site, convert in (
        ("chh.converted", 260, 300, True),
        ("chh.retained", 260, 300, False),
        ("altC.converted", 460, 500, True),
        ("altC.retained", 460, 500, False),
    ):
        read = h[start : start + 150]
        if convert:
            read = read[: site - start] + "T" + read[site - start + 1 :]
        quality = "".join(chr(45 + i % 30) for i in range(150))
        reads.append(f"@{name}\n{read}\n+\n{quality}\n")
        for direction in ("top", "bottom"):
            rev = direction == "bottom"
            expected.setdefault(direction, {})[name + "/0"] = {
                "POS": str(2000 - start - 150 + 1 if rev else start + 1),
                "REV": str(int(rev)),
                "SEQ": reverse_complement(read) if rev else read,
                "QUAL": quality[::-1] if rev else quality,
                "SITE": str(149 - (site - start) if rev else site - start),
                "CONVERTED": str(int(convert)),
            }
    for direction in ("top", "bottom"):
        dest = root / direction
        (dest / "relocated").mkdir(parents=True)
        pref, href = (
            (reverse_complement(p), reverse_complement(h)) if direction == "bottom" else (p, h)
        )
        (dest / "input.fa").write_text(f">primaryA\n{pref}\n>altA\n{href}\n")
        (dest / "input.fa.alt").write_text("altA\t0\tprimaryA\t1\t60\t2000M\t*\t0\t0\t*\t*\n")
        (dest / "truth.fa").write_text(f">primaryA\n{pref}\n")
    (root / "r1.fq").write_text("".join(reads))
    (root / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    (root / "refs.json").write_text(json.dumps({"primaryA": p, "altA": h}) + "\n")

    primary = list(refs["primaryA"][2000:4000])
    for pos, base in ((234, "A"), (235, "T"), (274, "A"), (275, "A"), (276, "T"), (277, "T")):
        primary[pos] = base
    p = "".join(primary)
    h = p[:235] + "GC" + p[235:275] + p[277:]
    flanks: dict[str, list[str]] = {}
    for space, conversion_map in (
        ("original", str.maketrans("", "")),
        ("CT", str.maketrans("C", "T")),
        ("GA", str.maketrans("G", "A")),
    ):
        insertion = (p[234] + "GC" + p[235]).translate(conversion_map)
        deletion = p[274:278].translate(conversion_map)
        for suffix, ins, deletion_seq in (
            ("forward", insertion, deletion),
            ("reverse", reverse_complement(insertion), reverse_complement(deletion)),
        ):
            assert ins[0] != ins[-2] and ins[1] != ins[-1], (space, suffix, ins)
            assert deletion_seq[0] != deletion_seq[-2] and deletion_seq[1] != deletion_seq[-1], (
                space,
                suffix,
                deletion_seq,
            )
            flanks[f"{space}.{suffix}"] = [ins, deletion_seq]
    dest = root / "indel"
    (dest / "relocated").mkdir(parents=True)
    (dest / "input.fa").write_text(f">primaryA\n{p}\n>altA\n{h}\n")
    (dest / "input.fa.alt").write_text(
        "altA\t0\tprimaryA\t1\t60\t235M2I40M2D1723M\t*\t0\t0\t*\t*\n"
    )
    (dest / "truth.fa").write_text(f">primaryA\n{p}\n")
    original = h[200:350]
    retained = original.index("C")
    read = "".join("T" if b == "C" and i != retained else b for i, b in enumerate(original))
    (dest / "r1.fq").write_text(f"@indel\n{read}\n+\n{'I' * 150}\n")
    (dest / "expected.json").write_text(
        json.dumps({"flanks": flanks, "primary": p, "hap": h, "seq": read}, indent=2) + "\n"
    )


def check_context(root: Path) -> None:
    """Check target context against hand sites and a direct-primary construction oracle."""
    expected = json.loads((root / "expected.json").read_text())
    refs = json.loads((root / "refs.json").read_text())
    models = {
        "genomic": ("genomic", "em", "all"),
        "collapsed": ("collapsed", "em", "all"),
        "neutral": ("neutral", "em", "all"),
        "taps": ("neutral", "taps", "all"),
        "fivebase": ("neutral", "taps", "all"),
        "taps-cpg": ("neutral", "taps", "cpg"),
    }
    for direction in ("top", "bottom"):
        rev = direction == "bottom"
        ref = reverse_complement(refs["primaryA"]) if rev else refs["primaryA"]
        for model, (scoring, chemistry, context) in models.items():
            truth_path = root / f"truth.{direction}.{model}.sam"
            truth = single_placement_records(truth_path)
            for mode in ("keep-alt", "primary"):
                path = root / f"{mode}.{direction}.{model}.sam"
                check_dictionary(path, mode, refs)
                rows = single_placement_records(path)
                assert rows.keys() == truth.keys() == expected[direction].keys(), (
                    path,
                    rows.keys(),
                )
                for key, oracle in expected[direction].items():
                    row, tags = rows[key], auxiliary(rows[key])
                    columns = alignment_fields(
                        ref,
                        int(oracle["POS"]) - 1,
                        oracle["SEQ"],
                        "GA" if rev else "CT",
                        scoring,
                        chemistry,
                        context,
                    )
                    assert row[2:4] == ["primaryA", oracle["POS"]] and row[5] == "150M", (
                        path,
                        key,
                        row,
                    )
                    assert int(row[1]) & 0x14 == (16 if rev else 0), (path, key, row)
                    assert row[9:11] == [oracle["SEQ"], oracle["QUAL"]], (path, key, row)
                    for tag in ("NM", "MD", "XM"):
                        assert tags.get(tag) == columns[tag], (path, key, tag, tags, columns)
                    converted = int(oracle["CONVERTED"])
                    assert tags.get("AS") == str(
                        150 - (converted if scoring == "neutral" else 0)
                    ), (path, key, tags)
                    assert (
                        tags.get("XL") == "altA"
                        and tags.get("XR") == "CT"
                        and tags.get("XG") == ("GA" if rev else "CT")
                    ), (path, key, tags)
                    site = int(oracle["SITE"])
                    if key.startswith("chh"):
                        want = "H" if converted == (chemistry == "taps") else "h"
                        assert tags["XM"][site] == want, (path, key, site, tags["XM"])
                    else:
                        assert tags["XM"][site] == ".", (path, key, tags["XM"])
                    direct = truth[key]
                    assert (
                        direct[2:4] + direct[5:6] + direct[9:11] == row[2:4] + row[5:6] + row[9:11]
                    ), (path, key, direct, row)
                    for tag in ("NM", "MD", "XM", "XR", "XG"):
                        assert auxiliary(direct).get(tag) == tags[tag], (
                            path,
                            key,
                            tag,
                            direct,
                            row,
                        )


def check_indel(root: Path) -> None:
    """Check the prescribed indel columns, literal deletion MD, and gap-base NM."""
    oracle = json.loads((root / "expected.json").read_text())
    seq, ref = oracle["seq"], oracle["primary"]
    # 35M2I40M2D73M: insertion read[35:37], deletion ref[275:277].
    columns = [(i, 200 + i) for i in range(35)]
    columns += [(i, 200 + i - 2) for i in range(37, 77)]
    columns += [(i, 200 + i) for i in range(77, 150)]
    nm, run = 4, 0
    md: list[str] = []
    xm = ["."] * 150
    for i, pos in columns:
        if i == 77:
            md.extend((str(run), "^AT"))
            run = 0
        base, target = seq[i], ref[pos]
        if base == target:
            run += 1
        else:
            md.extend((str(run), target))
            run = 0
            nm += (target, base) != ("C", "T")
        xm[i] = alignment_fields(ref, pos, base, "CT")["XM"]
    md.append(str(run))
    assert nm == 4
    expected_md = "".join(md)
    for label in ("keep-alt", "primary", "truth"):
        path = root / f"{label}.sam"
        rows = single_placement_records(path)
        assert rows.keys() == {"indel/0"}, (path, rows.keys())
        row, tags = rows["indel/0"], auxiliary(rows["indel/0"])
        assert row[2:4] == ["primaryA", "201"] and row[5] == "35M2I40M2D73M", (path, row)
        assert row[9:11] == [seq, "I" * 150] and int(row[1]) & 0x14 == 0, (path, row)
        for tag, value in (
            ("NM", "4"),
            ("MD", expected_md),
            ("XM", "".join(xm)),
            ("XR", "CT"),
            ("XG", "CT"),
        ):
            assert tags.get(tag) == value, (path, tag, tags.get(tag), value)
        if label != "truth":
            assert tags.get("AS") == "150" and tags.get("XL") == "altA", (path, tags)
        else:
            # 148 aligned matches, two length-two affine gaps: 148 - 2*(6+2).
            assert tags.get("AS") == "132", (path, tags)


def generate_rescue(root: Path) -> None:
    """Build projected anchors whose mates have no exact 19-base seed in either space."""
    refs = json.loads((root / "refs.json").read_text())
    primary, hap = refs["primaryA"], refs["altA"]
    expected: dict[str, dict[str, str]] = {}
    fastq: list[list[str]] = [[], []]
    for name, anchor_start, reverse in (("rescueF", 1850, False), ("rescueR", 50, True)):
        xg = "GA" if reverse else "CT"
        anchor = hap[anchor_start : anchor_start + 150]
        if reverse:
            anchor = reverse_complement(anchor)
        anchor = anchor.replace("C", "T")
        anchor_seq = reverse_complement(anchor) if reverse else anchor
        anchor_pos = 2000 + anchor_start
        mate_pos = anchor_pos - 300 if reverse else anchor_pos + 300
        mate_ref = primary[mate_pos : mate_pos + 150]
        src, dest = ("G", "A") if reverse else ("C", "T")
        mate_seq = list(mate_ref.replace(src, dest))
        errors = []
        next_pos = 10
        while next_pos <= 140:
            while mate_ref[next_pos] not in "AT":
                next_pos += 1
            assert next_pos < 144
            mate_seq[next_pos] = "T" if mate_ref[next_pos] == "A" else "A"
            errors.append(next_pos)
            next_pos += 12
        edges = [-1, *errors, 150]
        assert max(b - a - 1 for a, b in zip(edges, edges[1:])) < 19, errors
        sequence = "".join(mate_seq)
        mate_rev = not reverse
        read2 = reverse_complement(sequence) if mate_rev else sequence
        fastq[0].append(f"@{name}\n{anchor}\n+\n{'I' * 150}\n")
        fastq[1].append(f"@{name}\n{read2}\n+\n{'H' * 150}\n")
        for end, seq, pos, rev, qual in (
            (64, anchor_seq, anchor_pos, reverse, "I" * 150),
            (128, sequence, mate_pos, mate_rev, "H" * 150),
        ):
            columns = alignment_fields(primary, pos, seq, xg)
            expected[f"{name}/{end}"] = {
                "POS": str(pos + 1),
                "REV": str(int(rev)),
                "SEQ": seq,
                "QUAL": qual,
                "XR": "CT" if end == 64 else "GA",
                "XG": xg,
                "XL": "altA" if end == 64 else "",
                "AS": "150" if end == 64 else str(150 - 5 * len(errors)),
                **columns,
            }
            if end == 128:
                assert int(columns["NM"]) == len(errors)
    for end in range(2):
        (root / f"rescue{end + 1}.fq").write_text("".join(fastq[end]))
    (root / "rescue-expected.json").write_text(json.dumps(expected, indent=2) + "\n")


def check_rescue(root: Path) -> None:
    """Prove mate rescue is necessary, chemistry-local and identical batched/scalar."""
    expected = json.loads((root / "rescue-expected.json").read_text())
    for mode in ("keep-alt", "primary"):
        no_seed = single_placement_records(root / f"rescue.{mode}.no-seed.sam")
        assert no_seed.keys() == expected.keys()
        for key in expected:
            assert bool(int(no_seed[key][1]) & 4) == key.endswith("/128"), (mode, key, no_seed[key])
        anchor_placements = {}
        for key, oracle in expected.items():
            row = no_seed[key]
            tags = auxiliary(row)
            if key.endswith("/64"):
                assert row[2:4] == ["primaryA", oracle["POS"]] and row[5] == "150M", (
                    mode,
                    key,
                    row,
                )
                assert row[9:11] == [oracle["SEQ"], oracle["QUAL"]], (mode, key, row)
                for tag in ("AS", "NM", "MD", "XM", "XR", "XG"):
                    assert tags.get(tag) == oracle[tag], (mode, key, tag, tags, oracle)
                assert tags.get("XL") == "altA", (mode, key, tags)
                anchor_placements[key] = ("primaryA", oracle["POS"], int(oracle["REV"]))
            else:
                mate_key = key.rsplit("/", 1)[0] + "/64"
                borrow_reverse = bool(int(expected[mate_key]["REV"]))
                read = reverse_complement(oracle["SEQ"]) if int(oracle["REV"]) else oracle["SEQ"]
                sequence = reverse_complement(read) if borrow_reverse else read
                assert row[9:11] == [sequence, oracle["QUAL"]], (mode, key, row)
                assert tags.get("XR") == "GA" and not (
                    {"NM", "MD", "XG", "XM", "XL", "OA", "YQ"} & tags.keys()
                ), (mode, key, tags)
        check_unmapped_coordinates(root / f"rescue.{mode}.no-seed.sam", no_seed, anchor_placements)
        for route in ("batched", "scalar"):
            path = root / f"rescue.{mode}.{route}.sam"
            check_dictionary(path, mode, json.loads((root / "refs.json").read_text()))
            rows = single_placement_records(path)
            assert rows.keys() == expected.keys(), (path, rows.keys())
            for key, oracle in expected.items():
                row, tags = rows[key], auxiliary(rows[key])
                assert row[2:4] == ["primaryA", oracle["POS"]] and row[5] == "150M", (
                    path,
                    key,
                    row,
                )
                # Neither end unmapped, nor marked mate-unmapped once rescue mapped its mate.
                assert int(row[1]) & 0x1C == (16 if int(oracle["REV"]) else 0), (path, key, row)
                assert row[9:11] == [oracle["SEQ"], oracle["QUAL"]], (path, key, row)
                for tag in ("AS", "NM", "MD", "XM", "XR", "XG"):
                    assert tags.get(tag) == oracle[tag], (path, key, tag, tags, oracle)
                assert tags.get("XL", "") == oracle["XL"], (path, key, tags)
                mate_key = key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")
                mate = rows[mate_key]
                assert int(row[1]) & 3 == 3 and int(row[8]) == (
                    450 if int(oracle["POS"]) < int(expected[mate_key]["POS"]) else -450
                ), (path, key, row)
                assert row[6:8] == ["=", mate[3]] and int(row[8]) == -int(mate[8]), (
                    path,
                    key,
                    row,
                    mate,
                )
                assert tags.get("MQ") == mate[4] and bool(int(row[1]) & 32) == bool(
                    int(mate[1]) & 16
                ), (path, key, row, mate)
        runtime = (root / "runtime.txt").read_text()
        tier = runtime.split("SIMD runtime: ", 1)[1].split()[0]
        jobs = []
        for route in ("batched", "scalar"):
            log = (root / f"rescue.{mode}.{route}.log").read_text()
            jobs.append(sum(
                int(line.rsplit("=", 1)[1]) for line in log.splitlines()
                if "\tmeth_rescue_batched_jobs=" in line
            ))
        assert jobs[1] == 0, (mode, "scalar control ran batched rescue", jobs)
        if tier in ("neon", "avx2", "avx512bw"):
            assert jobs[0] > 0, (mode, "batched rescue never ran", jobs, tier)
        else:
            print(f"SKIP: meth_alt_project batched rescue comparison on scalar-only {tier}")
        assert semantic(root / f"rescue.{mode}.batched.sam") == semantic(
            root / f"rescue.{mode}.scalar.sam"
        ), mode


def generate_demotions(root: Path) -> None:
    """Create one- and two-end ALT-only placements with independent source OA truth."""
    refs = json.loads((root / "refs.json").read_text())
    alt = refs["altU"]
    expected: dict[str, dict[str, str]] = {}
    first: list[str] = []
    second: list[str] = []
    for name, positions in (("both", (10, 140)), ("half", (100, 400))):
        for end, pos in enumerate(positions):
            original = alt[pos : pos + 150]
            oriented = reverse_complement(original) if end else original
            old, new = ("G", "A") if end else ("C", "T")
            read = oriented.replace(old, new)
            seq = reverse_complement(read) if end else read
            record = f"@{name}\n{read}\n+\n{'I' * 150}\n"
            (second if end else first).append(record)
            expected[f"{name}/{128 if end else 64}"] = {
                "SOURCE_POS": str(pos + 1),
                "REV": str(end),
                "SEQ": seq,
                "READ": read,
                "DEMOTED": str(int(pos < 300)),
                "POS": str(2000 + pos - 300 + 1),
                "OA": f"altU,{pos + 1},{'-' if end else '+'},150M,60,0;",
            }
    (root / "demote1.fq").write_text("".join(first))
    (root / "demote2.fq").write_text("".join(second))
    (root / "demote-expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    (root / "exclude-core.bed").write_text("primaryA\t2000\t4000\n")
    # Existing primary @SQ redeclarations are rejected by the methylation writer.
    # Supply only ALT entries to isolate the primary-mode ALT filtering contract.
    (root / "user.hdr").write_text(
        "".join(
            f"@SQ\tSN:{name}\tLN:{len(seq)}\n"
            for name, seq in refs.items()
            if name.startswith("alt")
        )
        + "@CO\tuser-header-sentinel\n"
    )
    (root / "original.dict").write_text(
        "@HD\tVN:1.6\n"
        + "".join(
            f"@SQ\tSN:{name}\tLN:{len(seq)}\tM5:{sidecar_m5(index)}\n"
            for index, (name, seq) in enumerate(refs.items())
        )
        + "@CO\tsidecar-header-sentinel\n"
    )


def sidecar_m5(index: int) -> str:
    """A synthetic M5 that differs per contig, so a swapped or dropped one is seen."""
    return f"{index + 1:032x}"


def check_dictionary(path: Path, mode: str, refs: dict[str, str]) -> None:
    """Validate names/lengths and all reference-bearing fields, including nonprimaries."""
    names = [name for name in refs if not (mode == "primary" and name.startswith("alt"))]
    sq = []
    for line in path.read_text().splitlines():
        if line.startswith("@SQ\t"):
            values = dict(field.split(":", 1) for field in line.split("\t")[1:])
            sq.append((values["SN"], int(values["LN"])))
        elif not line.startswith("@") and mode == "primary":
            row = line.split("\t")
            tags = auxiliary(row)
            assert row[2] in ("*", *names) and row[6] in ("*", "=", *names), (path, row)
            for tag in ("SA", "XA", "XB"):
                for entry in tags.get(tag, "").rstrip(";").split(";"):
                    if entry:
                        assert entry.split(",")[0] in names, (path, tag, entry)
    assert sq == [(name, len(refs[name])) for name in names], (path, sq)


def check_demotions(root: Path) -> None:
    """Require original ALT OA, exact demotion counts, and reciprocal paired fields."""
    refs = json.loads((root / "refs.json").read_text())
    expected = json.loads((root / "demote-expected.json").read_text())
    for layout_label in ("se", "pe", "pe.excluded"):
        layout = layout_label.split(".")[0]
        oracle = (
            expected
            if layout == "pe"
            else {
                key.replace("/64", "/0"): value
                for key, value in expected.items()
                if key.endswith("/64")
            }
        )
        for mode in ("keep-alt", "primary"):
            path = root / f"demote.{mode}.{layout_label}.sam"
            check_dictionary(path, mode, refs)
            rows = single_placement_records(path)
            assert rows.keys() == oracle.keys(), (path, rows.keys())
            demoted = 0
            for key, want in oracle.items():
                row, tags = rows[key], auxiliary(rows[key])
                unmapped = mode == "primary" and want["DEMOTED"] == "1"
                expected_rev = (
                    (layout == "pe" and key == "half/64") if unmapped else bool(int(want["REV"]))
                )
                expected_seq = reverse_complement(want["READ"]) if expected_rev else want["READ"]
                assert bool(int(row[1]) & 16) == expected_rev, (path, key, row)
                assert row[9:11] == [expected_seq, "I" * 150], (path, key, row)
                assert bool(int(row[1]) & 4) == unmapped, (path, key, row)
                # XR is the input conversion on every record, demoted or not.
                assert tags.get("XR") == ("GA" if key.endswith("/128") else "CT"), (
                    path,
                    key,
                    tags,
                )
                if unmapped:
                    demoted += 1
                    assert row[4:6] == ["0", "*"] and row[8] == "0" and not int(row[1]) & 2, (
                        path,
                        key,
                        row,
                    )
                    assert tags.get("OA") == want["OA"], (path, key, tags, want)
                    assert not ({"NM", "MD", "XG", "XM", "SA", "XA", "XB"} & tags.keys()), (
                        path,
                        key,
                        tags,
                    )
                elif want["DEMOTED"] == "1":
                    assert row[2:6] == ["altU", want["SOURCE_POS"], "60", "150M"], (path, key, row)
                    assert (
                        bool(int(row[1]) & 16) == bool(int(want["REV"])) and tags.get("NM") == "0"
                    ), (path, key, row)
                else:
                    assert row[2:4] == ["primaryB", want["POS"]] and row[5] == "150M", (
                        path,
                        key,
                        row,
                    )
                if not unmapped and want["DEMOTED"] == "0":
                    columns = alignment_fields(
                        refs["primaryB"], int(want["POS"]) - 1, want["SEQ"], "CT"
                    )
                    assert (
                        tags.get("AS") == "150" and tags.get("XG") == "CT"
                    ), (path, key, tags)
                    for tag in ("NM", "MD", "XM"):
                        assert tags.get(tag) == columns[tag], (path, key, tag, tags, columns)
                if layout == "pe":
                    mate = rows[key.rsplit("/", 1)[0] + ("/128" if key.endswith("/64") else "/64")]
                    assert bool(int(row[1]) & 8) == bool(int(mate[1]) & 4), (path, key, row, mate)
                    assert bool(int(row[1]) & 32) == bool(int(mate[1]) & 16), (path, key, row, mate)
                    assert row[7] == mate[3] and row[6] == (
                        "=" if row[2] == mate[2] and row[2] != "*" else mate[2]
                    ), (path, key, row, mate)
                    if unmapped or int(mate[1]) & 4:
                        assert row[8] == "0" and not int(row[1]) & 2, (path, key, row)
            mapped = {
                key: (
                    "altU" if want["DEMOTED"] == "1" else "primaryB",
                    want["SOURCE_POS"] if want["DEMOTED"] == "1" else want["POS"],
                    int(want["REV"]),
                )
                for key, want in oracle.items()
                if not (mode == "primary" and want["DEMOTED"] == "1")
            }
            check_unmapped_coordinates(path, rows, mapped)
            assert demoted == (3 if layout == "pe" else 2) if mode == "primary" else demoted == 0
            if mode == "primary":
                assert f"{demoted} read ends" in path.with_suffix(".log").read_text(), path
    header_path = root / "header.primary.sam"
    check_cell(root, header_path, "pe", "primary")
    check_dictionary(header_path, "primary", refs)
    header = header_path.read_text()
    assert "@CO\tuser-header-sentinel" in header and "@CO\tsidecar-header-sentinel" in header, (
        header_path
    )
    # The sidecar's identity fields reach the emitted dictionary, each on its own contig.
    emitted_m5 = {}
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            values = dict(field.split(":", 1) for field in line.split("\t")[1:])
            emitted_m5[values["SN"]] = values.get("M5")
    wanted_m5 = {
        name: sidecar_m5(index) for index, name in enumerate(refs) if not name.startswith("alt")
    }
    assert len(wanted_m5) >= 2 and emitted_m5 == wanted_m5, (header_path, emitted_m5, wanted_m5)


def read_stats(path: Path) -> Optional[dict[str, str]]:
    """Require complete, unique worker-free counters when source slots were allocated."""
    lines = [line for line in path.read_text().splitlines() if "\tmeth_source_stats\t" in line]
    if not lines:
        return None
    assert len(lines) == 1, (path, "duplicate resource summary")
    pairs = [field.split("=", 1) for field in lines[0].split("\t")[2:]]
    fields = dict(pairs)
    assert len(fields) == len(pairs), (path, "duplicate counter key")
    assert fields.keys() == {
        "reads",
        "snapshots",
        "fraction",
        "live_bytes",
        "peak_live_bytes",
        "unmatched",
        "snapshotted_pairs",
        "rescue_copies",
        "rescue_copies_per_pair",
    }, (path, fields)
    assert int(fields["live_bytes"]) == 0, (path, "retained owned storage", fields)
    reads, snapshots = int(fields["reads"]), int(fields["snapshots"])
    assert abs(float(fields["fraction"]) - (snapshots / reads if reads else 0)) < 0.000001, (
        path,
        fields,
    )
    pair_count, copies = int(fields["snapshotted_pairs"]), int(fields["rescue_copies"])
    assert (
        abs(float(fields["rescue_copies_per_pair"]) - (copies / pair_count if pair_count else 0))
        < 0.000001
    ), (path, fields)
    return fields


ResourceCounts = tuple[int, int, int, int, int]
# An untraced cell cannot report source accounting, so only its log is required.
UNTRACED = "untraced"
ResourceExpectation = Union[None, str, ResourceCounts]


def check_resource_cell(path: Path, expected: ResourceExpectation) -> Optional[dict[str, str]]:
    """Require a traced cell's complete counts or forbid its summary; untraced cells need a log."""
    assert path.is_file(), (path, "missing known cell log")
    if expected == UNTRACED:
        return None
    fields = read_stats(path)
    if expected is None:
        assert fields is None, (path, "source accounting forbidden for this cell", fields)
        return None
    assert fields is not None, (path, "missing required source accounting")
    keys = ("reads", "snapshots", "snapshotted_pairs", "rescue_copies", "unmatched")
    assert tuple(int(fields[key]) for key in keys) == expected, (path, fields, expected)
    assert int(fields["peak_live_bytes"]) > 0, (path, "missing owned slot allocation", fields)
    return fields


def resource_expectations(root: Path) -> dict[str, ResourceExpectation]:
    """Enumerate all 67 core alignment cells and two index logs from constructed inputs."""
    oracle = json.loads((root / "expected.json").read_text())
    core_counts = {}
    free_counts = {}
    for layout in ("se", "pe"):
        records = oracle[layout]
        snapshots = sum(record["XL"] == "altA" for record in records.values())
        pair_count = len({key.rsplit("/", 1)[0] for key in records if key.startswith("core")})
        core_counts[layout] = (len(records), snapshots, pair_count if layout == "pe" else 0, 0, 0)
        free_counts[layout] = (sum(key.startswith("free") for key in records), 0, 0, 0, 0)
    rescue = json.loads((root / "rescue-expected.json").read_text())
    anchors = sum(record["XL"] == "altA" for record in rescue.values())
    rescued_ends = len(rescue) - anchors
    cohort = json.loads((root / "inferred/expected.json").read_text())["pe"]
    cohort_counts = (len(cohort), core_counts["pe"][1], core_counts["pe"][2], 0, 0)
    memo = json.loads((root / "memo/expected.json").read_text())["pe"]
    memo_counts = (len(memo), len(memo), len(memo) // 2, 0, 0)
    demotions = json.loads((root / "demote-expected.json").read_text())
    # Every demotion read end is drawn from altU, so each one is snapshotted.
    first_ends = sum(key.endswith("/64") for key in demotions)
    demote_pairs = len({key.split("/")[0] for key in demotions})
    demote_counts = {
        "se": (first_ends, first_ends, 0),
        "pe": (len(demotions), len(demotions), demote_pairs),
    }
    expected: dict[str, ResourceExpectation] = {}
    for mode in ("keep-alt", "primary"):
        for representation in ("forward", "reverse"):
            for layout in ("se", "pe"):
                stem = f"{mode}.{representation}.{layout}"
                expected[stem + ".default.log"] = core_counts[layout]
                expected[stem + ".scoring.log"] = None
        expected[f"{mode}.reverse.pe.bam.log"] = core_counts["pe"]
        for layout in ("se", "pe"):
            expected[f"free.{mode}.{layout}.log"] = free_counts[layout]
            expected[f"thread.{mode}.{layout}.log"] = core_counts[layout]
            # Measured: the paired keep-alt run accepts two rescue copies; primary, none.
            copies = 2 if mode == "keep-alt" and layout == "pe" else 0
            expected[f"demote.{mode}.{layout}.log"] = demote_counts[layout] + (copies, 0)
        for route in ("no-seed", "batched", "scalar"):
            copies = 0 if route == "no-seed" else rescued_ends
            expected[f"rescue.{mode}.{route}.log"] = (len(rescue), anchors, anchors, copies, 0)
        for cell in ("fast", "chunk"):
            expected[f"{cell}.{mode}.pe.log"] = core_counts["pe"]
        for model in ("fixed", "inferred"):
            expected[f"inferred/{mode}.{model}.log"] = cohort_counts
        for label in ("exclude", "gap"):
            # Measured: the refused runs' pairs keep a live ALT hit, so the seed prune's ALT
            # realign aligns them without the prune, and they then accept 12 rescue copies;
            # with the bare prune, none. check_resources also requires the same count from the
            # same run with --meth-seed-prune=off.
            expected[f"refuse.{mode}.{label}.log"] = core_counts["pe"][:3] + (12, 0)
            expected[f"refuse.{mode}.{label}.off.log"] = core_counts["pe"][:3] + (12, 0)
        expected[f"demote.{mode}.pe.excluded.log"] = expected[f"demote.{mode}.pe.log"]
    for representation in ("forward", "reverse"):
        for layout in ("se", "pe"):
            expected[f"off.{representation}.{layout}.log"] = None
        expected[f"{representation}/index.log"] = UNTRACED
    for layout in ("se", "pe"):
        expected[f"free.off.{layout}.log"] = None
    for model in ("fixed", "inferred"):
        expected[f"inferred/off.{model}.log"] = None
    expected["primary.forward.se.explicit.log"] = core_counts["se"]
    expected["header.primary.log"] = core_counts["pe"]
    expected["memo/calibration.log"] = None
    for route in ("on", "off"):
        expected[f"memo/{route}.log"] = memo_counts
    assert len(expected) == 69
    return expected


def check_resources(root: Path) -> None:
    """Enforce every known core cell's allocation policy/counts and ALT-free identity."""
    expected = resource_expectations(root)
    logs = {str(path.relative_to(root)) for path in root.rglob("*.log")}
    assert logs == expected.keys(), (root, "resource log census differs", logs ^ expected.keys())
    summaries = {
        label: check_resource_cell(root / label, counts) for label, counts in expected.items()
    }
    for mode in ("keep-alt", "primary"):
        for label in ("exclude", "gap"):
            # The realigned refused runs accept the rescue copies --meth-seed-prune=off does.
            stem = f"refuse.{mode}.{label}"
            realigned = summaries[f"{stem}.log"]["rescue_copies"]
            off = summaries[f"{stem}.off.log"]["rescue_copies"]
            assert realigned == off, (stem, "rescue copies differ from prune off", realigned, off)
    for mode in ("keep-alt", "primary"):
        for layout in ("se", "pe"):
            stem = f"free.{mode}.{layout}"
            assert semantic(root / f"{stem}.sam") == semantic(root / f"free.off.{layout}.sam"), stem
            free_on = alt_free_records(root / f"{mode}.forward.{layout}.default.sam")
            free_off = alt_free_records(root / f"off.forward.{layout}.sam")
            assert free_on == semantic(root / f"{stem}.sam"), (stem, "ALT-free subset differs")
            assert free_on == free_off, (stem, "fixed-model mixed-cohort ALT-free ends changed")
    (root / "resource-observations.json").write_text(json.dumps(summaries, indent=2) + "\n")


def check_replay(root: Path) -> None:
    """Check fixed-batch thread parity and --fast placement without enabling meth dedup."""
    for mode in ("keep-alt", "primary"):
        for layout in ("se", "pe"):
            threaded = root / f"thread.{mode}.{layout}.sam"
            check_cell(root, threaded, layout, mode)
            # A fixed batch fixes the emission order too, not only the record multiset.
            assert ordered_lines(threaded) == ordered_lines(
                root / f"{mode}.forward.{layout}.default.sam"
            ), threaded
        check_cell(root, root / f"fast.{mode}.pe.sam", "pe", mode)
        chunked = root / f"chunk.{mode}.pe.sam"
        check_cell(root, chunked, "pe", mode)
        assert semantic(chunked) == semantic(root / f"{mode}.forward.pe.default.sam"), chunked
        fields = check_resource_cell(chunked.with_suffix(".log"), (40, 32, 16, 0, 0))
        full = check_resource_cell(root / f"{mode}.forward.pe.default.log", (40, 32, 16, 0, 0))
        assert fields is not None and full is not None
        assert int(fields["reads"]) == 40 and int(fields["snapshots"]) == 32, (chunked, fields)
        assert int(fields["unmatched"]) == 0 and int(fields["rescue_copies"]) == 0, (
            chunked,
            fields,
        )
        boundaries = [
            line for line in chunked.with_suffix(".log").read_text().splitlines()
            if "\tmeth_source_boundary\t" in line
        ]
        assert len(boundaries) > 1, (chunked, "no next-batch ownership observation")
        assert all(line.endswith("source_live_bytes=0") for line in boundaries), (
            chunked, "source snapshots retained across batches", boundaries
        )
        assert int(fields["peak_live_bytes"]) <= int(full["peak_live_bytes"]), (
            chunked,
            fields,
            full,
        )


def generate_cohort(root: Path) -> None:
    """Add unique, known-insert controls so the inferred model has actual observations."""
    refs = json.loads((root / "refs.json").read_text())
    expected = json.loads((root / "expected.json").read_text())
    dest = root / "inferred"
    dest.mkdir()
    fastq = [(root / "r1.fq").read_text(), (root / "r2.fq").read_text()]
    for i in range(80):
        start = 100 + 10 * i
        for end in range(2):
            pos = start + (300 if end else 0)
            ref = refs["primaryB"][pos : pos + 150]
            read = reverse_complement(ref).replace("G", "A") if end else ref.replace("C", "T")
            seq = reverse_complement(read) if end else read
            name = f"insert{i}"
            fastq[end] += f"@{name}\n{read}\n+\n{'I' * 150}\n"
            expected["pe"][f"{name}/{128 if end else 64}"] = {
                "RNAME": "primaryB",
                "POS": str(pos + 1),
                "REV": str(end),
                "CIGAR": "150M",
                "SEQ": seq,
                "QUAL": "I" * 150,
                "XR": "GA" if end else "CT",
                "XG": "CT",
                "AS": "150",
                "XL": "",
                **alignment_fields(refs["primaryB"], pos, seq, "CT"),
            }
    for end in range(2):
        (dest / f"r{end + 1}.fq").write_text(fastq[end])
    (dest / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    (dest / "refs.json").write_text(json.dumps(refs) + "\n")


def check_cohort(root: Path) -> None:
    """Check inferred ownership and supplied-model identity, not arbitrary cohort identity."""
    cohort = root / "inferred"
    for mode in ("keep-alt", "primary"):
        for model in ("fixed", "inferred"):
            path = cohort / f"{mode}.{model}.sam"
            check_cell(cohort, path, "pe", mode)
            fields = check_resource_cell(path.with_suffix(".log"), (200, 32, 16, 0, 0))
            assert (
                fields is not None
                and int(fields["reads"]) == 200
                and int(fields["snapshots"]) == 32
            ), (path, fields)
            assert (
                int(fields["snapshotted_pairs"]) == 16
                and int(fields["rescue_copies"]) == 0
                and int(fields["unmatched"]) == 0
            ), (path, fields)
            if model == "inferred":
                log = path.with_suffix(".log").read_text()
                # The insert estimator uses inclusive outer-end distance (450 bases minus one).
                assert "mean and std.dev: (449.00, 0.00)" in log, path
            # Only ends with neither ALT, in a cohort with identical known insert inputs.
            assert (
                primary_records(path).keys() == primary_records(cohort / f"off.{model}.sam").keys()
            )
            assert alt_free_records(path) == alt_free_records(cohort / f"off.{model}.sam"), (
                path,
                "ALT-free supplied-model cohort differs",
            )


def check_refusals(root: Path) -> None:
    """Keep the mixed ALT table live while refusing core lifts by BED or min-gap."""
    refs = json.loads((root / "refs.json").read_text())
    for mode in ("keep-alt", "primary"):
        for label in ("exclude", "gap"):
            path = root / f"refuse.{mode}.{label}.sam"
            check_cell(root, path, "pe", mode, True)
            check_dictionary(path, mode, refs)
            if label == "exclude":
                assert "excluded=1 retained=1" in path.with_suffix(".log").read_text(), path


if __name__ == "__main__":
    command, directory = sys.argv[1:]
    if command == "generate":
        generate_fixture(Path(directory))
    elif command == "check":
        check_parity_oracle(Path(directory))
        check_projection(Path(directory))
    elif command == "generate-provenance":
        generate_provenance(Path(directory))
    elif command == "check-provenance":
        check_provenance(Path(directory))
    elif command == "generate-context":
        generate_context(Path(directory), Path(directory).parent / "core")
    elif command == "check-context":
        check_context(Path(directory))
    elif command == "check-indel":
        check_indel(Path(directory))
    elif command == "generate-rescue":
        generate_rescue(Path(directory))
    elif command == "check-rescue":
        check_rescue(Path(directory))
    elif command == "generate-demotions":
        generate_demotions(Path(directory))
    elif command == "check-demotions":
        check_demotions(Path(directory))
    elif command == "check-resources":
        check_resources(Path(directory))
    elif command == "check-replay":
        check_replay(Path(directory))
    elif command == "generate-cohort":
        generate_cohort(Path(directory))
    elif command == "check-cohort":
        check_cohort(Path(directory))
    elif command == "check-refusals":
        check_refusals(Path(directory))
    elif command == "generate-memo":
        generate_memo_smoke(Path(directory))
    elif command == "check-bam":
        check_bam_negative_control()
        check_bam_container(Path(directory))
    elif command == "check-memo":
        check_memo_smoke(Path(directory))
    else:
        raise AssertionError(command)
COREPY
# samtools reads SAM too: require real BAM bytes from the relocated single-end run.
python3 -I core.py check-bam primary.bam
mkdir core
python3 -I core.py generate core
python3 -I core.py generate-provenance provenance
python3 -I core.py generate-context context
python3 -I core.py generate-rescue core
python3 -I core.py generate-demotions core
python3 -I core.py generate-cohort core
python3 -I core.py generate-memo core
projection_run() { # fixture label representation layout [mem-options...]
    local fixture=$1 label=$2 representation=$3 layout=$4
    shift 4
    local reads=("$fixture/r1.fq")
    [[ $layout != pe ]] || reads+=("$fixture/r2.fq")
    BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0,freeF8,freeR8,tieF,tieR "$BIN" mem \
        --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 "$@" \
        "$fixture/$representation/relocated/ref" "${reads[@]}" \
        > "$fixture/$label.sam" 2> "$fixture/$label.log" || fail "$label failed"
}
for fixture in core provenance; do
    for representation in forward reverse; do
        "$BIN" index --meth --meth-only -p "$fixture/$representation/relocated/ref" \
            "$fixture/$representation/input.fa" > "$fixture/$representation/index.log" 2>&1
        [[ -s $fixture/$representation/relocated/ref.alt && ! -e $fixture/$representation/relocated/ref.meth.alt ]] \
            || fail "$fixture relocated original sidecar missing"
        for mode in keep-alt primary; do
            for layout in se pe; do
                for policy in default scoring; do
                    args=(--alt-project "$mode")
                    [[ $policy != scoring ]] || args+=(--meth-mapq scoring)
                    projection_run "$fixture" "$mode.$representation.$layout.$policy" "$representation" "$layout" "${args[@]}"
                done
            done
        done
    done
done
for mode in keep-alt primary; do
    BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0 "$BIN" mem --meth --meth-scoring genomic \
        -t 1 -K 1000000 -I 450,10 --alt-project "$mode" --bam=0 \
        core/reverse/relocated/ref core/r1.fq core/r2.fq \
        > "core/$mode.reverse.pe.bam" 2> "core/$mode.reverse.pe.bam.log"
    samtools quickcheck "core/$mode.reverse.pe.bam"
    samtools view -h --no-PG "core/$mode.reverse.pe.bam" > "core/$mode.reverse.pe.bam.sam"
done
for representation in forward reverse; do
    for layout in se pe; do
        projection_run core "off.$representation.$layout" "$representation" "$layout"
    done
done
projection_run core primary.forward.se.explicit forward se --alt-project primary --meth-mapq conversion-blind
python3 -I core.py check core
python3 -I core.py check-provenance provenance
for direction in top bottom; do
    "$BIN" index --meth --meth-only -p "context/$direction/relocated/ref" "context/$direction/input.fa" > "context/$direction/index.log" 2>&1
    "$BIN" index --meth --meth-only "context/$direction/truth.fa" > "context/$direction/truth-index.log" 2>&1
    for model in genomic collapsed neutral taps fivebase taps-cpg; do
        args=(--meth --meth-scoring "$model")
        case "$model" in
            taps) args=(--meth=taps) ;;
            fivebase) args=(--meth=5base) ;;
            taps-cpg) args=(--meth=taps --meth-context cpg) ;;
        esac
        for mode in keep-alt primary truth; do
            prefix=context/$direction/relocated/ref
            project=(--alt-project "$mode")
            if [[ $mode == truth ]]; then
                prefix=context/$direction/truth.fa
                project=(--meth-mapq scoring)
            fi
            "$BIN" mem -t 1 -K 1000000 "${args[@]}" "${project[@]}" "$prefix" context/r1.fq > "context/$mode.$direction.$model.sam" 2> "context/$mode.$direction.$model.log"
        done
    done
done
python3 -I core.py check-context context
"$BIN" index --meth --meth-only -p context/indel/relocated/ref context/indel/input.fa > context/indel/index.log 2>&1
"$BIN" index --meth --meth-only context/indel/truth.fa > context/indel/truth-index.log 2>&1
for mode in keep-alt primary truth; do
    prefix=context/indel/relocated/ref
    project=(--alt-project "$mode")
    if [[ $mode == truth ]]; then
        prefix=context/indel/truth.fa
        project=(--meth-mapq scoring)
    fi
    "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 "${project[@]}" "$prefix" context/indel/r1.fq > "context/indel/$mode.sam" 2> "context/indel/$mode.log"
done
python3 -I core.py check-indel context/indel

for mode in keep-alt primary; do
    for route in no-seed batched scalar; do
        args=(--alt-project "$mode")
        [[ $route != no-seed ]] || args+=(-S)
        batch=1
        [[ $route != scalar ]] || batch=0
        BWAMEM3_METH_BATCHED_RESCUE=$batch BWAMEM3_ALT_PROJECT_TRACE=rescueF,rescueR "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 "${args[@]}" "core/forward/relocated/ref" "core/rescue1.fq" "core/rescue2.fq" > "core/rescue.$mode.$route.sam" 2> "core/rescue.$mode.$route.log"
    done
done
"$BIN" version > core/runtime.txt
python3 -I core.py check-rescue "core"

# Tracing a QNAME no read carries arms the source accounting without trace rows,
# so a cell's resource summary (or its absence) is observed, not assumed.
quiet_trace=no-such-read
for mode in keep-alt primary; do
    for layout in se pe; do
        reads=("core/demote1.fq")
        [[ $layout != pe ]] || reads+=("core/demote2.fq")
        BWAMEM3_ALT_PROJECT_TRACE=$quiet_trace "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --alt-project "$mode" "core/forward/relocated/ref" "${reads[@]}" > "core/demote.$mode.$layout.sam" 2> "core/demote.$mode.$layout.log"
    done
done
cp "core/original.dict" "core/forward/relocated/ref.dict"
BWAMEM3_ALT_PROJECT_TRACE=$quiet_trace "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --alt-project primary -H "core/user.hdr" "core/forward/relocated/ref" "core/r1.fq" "core/r2.fq" > "core/header.primary.sam" 2> "core/header.primary.log"
rm "core/forward/relocated/ref.dict"
for mode in keep-alt primary; do
    BWAMEM3_ALT_PROJECT_TRACE=$quiet_trace "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --alt-project "$mode" --alt-project-exclude-bed core/exclude-core.bed core/forward/relocated/ref core/demote1.fq core/demote2.fq > "core/demote.$mode.pe.excluded.sam" 2> "core/demote.$mode.pe.excluded.log"
done
python3 -I core.py check-demotions "core"

for layout in se pe; do
    reads=("core/free1.fq")
    [[ $layout != pe ]] || reads+=("core/free2.fq")
    for mode in keep-alt primary off; do
        args=(--meth --meth-scoring genomic)
        [[ $mode == off ]] || args+=(--alt-project "$mode")
        BWAMEM3_ALT_PROJECT_TRACE=freeF8,freeR8 "$BIN" mem -t 1 -K 1000000 -I 450,10 "${args[@]}" "core/forward/relocated/ref" "${reads[@]}" > "core/free.$mode.$layout.sam" 2> "core/free.$mode.$layout.log"
    done
    reads=("core/r1.fq")
    [[ $layout != pe ]] || reads+=("core/r2.fq")
    for mode in keep-alt primary; do
        BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0,freeF8,freeR8 "$BIN" mem --meth --meth-scoring genomic -t 2 -K 1000000 -I 450,10 --alt-project "$mode" "core/forward/relocated/ref" "${reads[@]}" > "core/thread.$mode.$layout.sam" 2> "core/thread.$mode.$layout.log"
    done
done
for mode in keep-alt primary; do
    BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0 "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --alt-project "$mode" --fast "core/forward/relocated/ref" "core/r1.fq" "core/r2.fq" > "core/fast.$mode.pe.sam" 2> "core/fast.$mode.pe.log"
done
for mode in keep-alt primary; do
    BWAMEM3_ALT_PROJECT_TRACE=coreF0,freeR8 "$BIN" mem --meth --meth-scoring genomic -t 1 -K 600 -I 450,10 --alt-project "$mode" core/forward/relocated/ref core/r1.fq core/r2.fq > "core/chunk.$mode.pe.sam" 2> "core/chunk.$mode.pe.log"
done
python3 -I core.py check-replay "core"

for mode in keep-alt primary off; do
    for model in fixed inferred; do
        args=(--meth --meth-scoring genomic)
        [[ $mode == off ]] || args+=(--alt-project "$mode")
        [[ $model != fixed ]] || args+=(-I "450,10")
        BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0,insert0 "$BIN" mem -t 1 -K 1000000 "${args[@]}" "core/forward/relocated/ref" "core/inferred/r1.fq" "core/inferred/r2.fq" > "core/inferred/$mode.$model.sam" 2> "core/inferred/$mode.$model.log"
    done
done
python3 -I core.py check-cohort "core"
for mode in keep-alt primary; do
    for label in exclude gap; do
        args=(--alt-project-exclude-bed "core/exclude-core.bed")
        [[ $label != gap ]] || args=(--alt-project-min-gap 10000)
        BWAMEM3_ALT_PROJECT_TRACE=$quiet_trace "$BIN" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --alt-project "$mode" "${args[@]}" "core/forward/relocated/ref" "core/r1.fq" "core/r2.fq" > "core/refuse.$mode.$label.sam" 2> "core/refuse.$mode.$label.log"
        # The same run with the prune off, for check_resources' rescue-copy comparison.
        BWAMEM3_ALT_PROJECT_TRACE=$quiet_trace "$BIN" mem --meth --meth-scoring genomic --meth-seed-prune=off -t 1 -K 1000000 -I 450,10 --alt-project "$mode" "${args[@]}" "core/forward/relocated/ref" "core/r1.fq" "core/r2.fq" > "core/refuse.$mode.$label.off.sam" 2> "core/refuse.$mode.$label.off.log"
    done
done
python3 -I core.py check-refusals "core"
# Calibrate the existing memo diagnostics before interpreting their zero-eligible silence.
for route in off on calibration; do
    prefix=core/forward/relocated/ref
    args=(--meth --meth-scoring genomic --alt-project primary --dedup-reads "$route")
    if [[ $route == calibration ]]; then
        prefix=$prefix.meth
        args=(--dedup-reads on)
    fi
    BWAMEM3_DEDUP_READS_STATS=1 BWAMEM3_ALT_PROJECT_TRACE=coreF0,coreR0 "$BIN" mem -t 1 -K 1000000 -I 450,10 "${args[@]}" "$prefix" core/memo/r1.fq core/memo/r2.fq > "core/memo/$route.sam" 2> "core/memo/$route.log"
done
python3 -I core.py check-memo core
python3 -I core.py check-resources "core"

# The seed prune and an unlifted ALT (reported in #908, item 31; this fixture is from #962).
# chr1_alt4 is a copy of 2 kb of chr1 with 42 transversions (about 2%, seen under either
# conversion) that .alt lists without a lift; chr2_alt, lifted, keeps --alt-project usable. The
# pair comes from chr1_alt4, and each read has two differences 21 bases apart around its middle.
# spec30 keeps a read's longest seed, its exact ALT match, and drops the shorter seeds it shares
# with chr1, so chr1 is never found: with the bare prune both ends land on the ALT at MAPQ 60 (with
# -j, without chr1 in XA), and --alt-project primary writes them unmapped. Both ends are left with
# a live ALT region, so the pair is realigned without the prune: the default, an explicit
# --meth-seed-prune=spec30, -j and --alt-project primary all equal --meth-seed-prune=off, and
# BWAMEM3_METH_PRUNE_ALT_REALIGN=0 still shows the bare prune's records.
mkdir prune
python3 -I - << 'PY'
import random
from pathlib import Path

rng = random.Random(90831)


def dna(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


chr1 = dna(6000)
# One every 50 bases, and two 21 apart around each read's middle (ALT 675 and 875).
subs = {p for p in range(25, 2000, 50) if not 640 <= p <= 710 and not 840 <= p <= 910}
subs |= {664, 685, 864, 885}
alt = list(chr1[2000:4000])
for p in subs:
    alt[p] = alt[p].translate(str.maketrans("ACGT", "TGCA"))
alt = "".join(alt)
chr2 = dna(3000)
Path("prune/ref.fa").write_text(
    f">chr1\n{chr1}\n>chr1_alt4\n{alt}\n>chr2\n{chr2}\n>chr2_alt\n{chr2[1000:2000]}\n"
)
Path("prune/ref.fa.alt").write_text(
    "chr1_alt4\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\nchr2_alt\t0\tchr2\t1001\t60\t1000M\t*\t0\t0\t*\t*\n"
)
# A fully converted fragment of ALT 600..950, which is chr1 2600..2950.
frag = alt[600:950].replace("C", "T")
mate = frag.translate(str.maketrans("ACGT", "TGCA"))[::-1]
qual = "I" * 150
Path("prune/r1.fq").write_text(f"@alt\n{frag[:150]}\n+\n{qual}\n")
Path("prune/r2.fq").write_text(f"@alt\n{mate[:150]}\n+\n{qual}\n")
Path("prune/expected.txt").write_text(f"alt chr1 {2000 + 600 + 1}\nalt chr1 {2000 + 800 + 1}\n")
PY
"$BIN" index --meth prune/ref.fa > prune/index.log 2>&1
prune_run() { # label mem-options...
    local label=$1
    shift
    BWAMEM3_METH_SEED_PRUNE_STATS=1 "$BIN" mem --meth -t 1 "$@" prune/ref.fa prune/r1.fq prune/r2.fq \
        > "prune/$label.sam" 2> "prune/$label.log"
    grep -v '^@PG' "prune/$label.sam" > "prune/$label.body"
}
prune_run default
prune_run off --meth-seed-prune=off
prune_run spec30 --meth-seed-prune=spec30
prune_run j -j
prune_run j.off -j --meth-seed-prune=off
prune_run primary --alt-project primary
prune_run primary.off --alt-project primary --meth-seed-prune=off
for label in default spec30 j primary; do
    off=$label.off
    [[ $label != default && $label != spec30 ]] || off=off
    cmp -s "prune/$label.body" "prune/$off.body" \
        || fail "seed prune: $label differs from --meth-seed-prune=off on a pair with a live ALT hit"
    grep -Fq 'alt_fired_reads=2 alt_realigned_reads=2' "prune/$label.log" \
        || fail "seed prune: $label did not realign both ends ($(grep -F meth-seed-prune-stats "prune/$label.log"))"
done
# The bare prune still loses chr1, so the equalities above are the realign's doing.
for label in default j primary; do
    opts=()
    [[ $label != j ]] || opts=(-j)
    [[ $label != primary ]] || opts=(--alt-project primary)
    BWAMEM3_METH_PRUNE_ALT_REALIGN=0 prune_run "$label.raw" ${opts[@]+"${opts[@]}"}
    off=$label.off
    [[ $label != default ]] || off=off
    if cmp -s "prune/$label.raw.body" "prune/$off.body"; then
        fail "seed prune: $label with BWAMEM3_METH_PRUNE_ALT_REALIGN=0 equals --meth-seed-prune=off (the fixture no longer loses chr1)"
    fi
    grep -Fq 'alt_fired_reads=0 alt_realigned_reads=0' "prune/$label.raw.log" \
        || fail "seed prune: $label realigned with BWAMEM3_METH_PRUNE_ALT_REALIGN=0"
done
# The primary records (neither secondary nor supplementary): name, contig and position.
for label in default primary; do
    python3 -I - "prune/$label.body" "prune/$label.placed" << 'PY'
import sys

with open(sys.argv[1]) as body, open(sys.argv[2], "w") as out:
    for line in body:
        if line.startswith("@"):
            continue
        f = line.split("\t")
        if not int(f[1]) & 0x900:
            out.write(f"{f[0]} {f[2]} {f[3]}\n")
PY
    cmp -s "prune/$label.placed" prune/expected.txt \
        || fail "seed prune: $label does not place both ends on chr1 (prune/$label.placed)"
done
# The projection trace names each realigned read's two projections (pass=initial, then
# pass=realign, whose result is the output), and the realign has its own 64-read budget, so the
# discarded initial pass cannot crowd it out. Tracing must not change the records. With the pair
# repeated 40 times (80 reads, one extension round), the initial pass alone fills a shared budget.
BWAMEM3_ALT_PROJECT_TRACE=alt prune_run primary.trace --alt-project primary
cmp -s prune/primary.trace.body prune/primary.body || fail "seed prune: the ALT projection trace changed the records"
for mate in 1 2; do
    for _ in $(seq 40); do cat "prune/r$mate.fq"; done > "prune/many$mate.fq"
done
BWAMEM3_ALT_PROJECT_TRACE=alt "$BIN" mem --meth -t 1 -K 1000000 --dedup-reads off --alt-project primary \
    prune/ref.fa prune/many1.fq prune/many2.fq > prune/many.sam 2> prune/many.log
python3 -I - prune/primary.trace.log prune/many.log << 'PY'
import sys


def trace_rows(path: str) -> list[list[str]]:
    with open(path) as log:
        rows = [line.rstrip("\n").split("\t") for line in log if line.startswith("[alt-project-trace]\t")]
    return rows


rows = trace_rows(sys.argv[1])
passes = [f for r in rows if r[3] == "begin" for f in r if f.startswith("pass=")]
assert passes == ["pass=initial"] * 2 + ["pass=realign"] * 2, ("one pair's projection passes", passes)
rows = trace_rows(sys.argv[2])
passes = [f for r in rows if r[3] == "begin" for f in r if f.startswith("pass=")]
for name in ("initial", "realign"):
    got = passes.count(f"pass={name}")
    assert got == 64, (f"pass={name} projections traced", got)
limits = sorted(f for r in rows if r[3] == "call_limit" for f in r if f.startswith("phase="))
assert limits == ["phase=0", "phase=1", "phase=2", "phase=3"], ("trace limit markers (projection, paired, realign projection)", limits)
PY

echo "PASS: meth_alt_project CLI/prefix/policy, independent projection/context/indel/source/rescue gates, identity and ownership"
