#!/usr/bin/env bash
# Generated exact-copy fixture: marked ALT copies preserve primary MAPQ; primary
# copies (including ALT under -j) make placement ambiguous. No projection is used.
# Environment: BWA_MEM3 defaults to the repository binary; TMPDIR selects scratch.
# Requires working python3 and samtools. Failures retain this script's scratch.
set -Eeuo pipefail

work=''
diagnostic='dependency checks'
success=0
fail() {
    printf 'FAIL: meth_alt_mapq: %s\n' "$*" >&2
    exit 1
}
trap 'fail "unexpected failure at line $LINENO: $BASH_COMMAND"' ERR
finish() {
    local status=$?
    trap - EXIT
    if [[ $status == 0 && $success == 1 ]]; then
        rm -rf "$work" || fail "cannot remove owned scratch: $work"
        printf 'PASS: meth_alt_mapq (17 cells; 64 SE/128 PE primary keys per cell; MAPQ 60/0 controls; SAM/BAM parity)\n'
    else
        printf 'FAIL: meth_alt_mapq: diagnostics: %s\n' "$diagnostic" >&2
        if [[ -n $work ]]; then
            printf 'FAIL: meth_alt_mapq: retained fixture, indexes, outputs and logs: %s\n' "$work" >&2
        fi
        [[ $status != 0 ]] || status=1
        exit "$status"
    fi
}
trap finish EXIT

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
bin=${BWA_MEM3:-$here/../../bwa-mem3}
# Resolve relative paths and bare PATH commands before entering scratch.
if [[ $bin != */* ]]; then
    bin=$(command -v "$bin") || fail 'BWA_MEM3 command not found'
fi
[[ $bin == /* ]] || bin=$PWD/$bin
[[ -f $bin && -x $bin ]] || fail "BWA_MEM3 is not an executable file: $bin"
command -v python3 > /dev/null 2>&1 || fail 'python3 is required'
command -v samtools > /dev/null 2>&1 || fail 'samtools is required'
work=$(mktemp -d "${TMPDIR:-/tmp}/meth-alt-mapq.XXXXXX") || fail 'cannot create scratch'
work=$(cd "$work" && pwd)
cd "$work"
diagnostic="$work/python-version.log"
python3 -I -c 'import sys; print(sys.version); sys.exit(sys.version_info < (3, 9))' > "$diagnostic" 2>&1 || fail "working Python 3.9+ required; see $diagnostic"
diagnostic="$work/samtools-version.log"
samtools --version > "$diagnostic" 2>&1 || fail "samtools is unusable; see $diagnostic"

diagnostic="$work/generate.log"
python3 -I - "$work" > "$diagnostic" 2>&1 << 'PY_METH_ALT_MAPQ_GENERATE'
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import TypedDict


class Expected(TypedDict):
    qname: str
    end: int
    pos: int
    reverse: bool
    original: str
    converted: str
    conversions: int
    retained: int
    partial: bool


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def convert(
    sequence: str, source: str, target: str, retain_alternate: bool
) -> tuple[str, int, int]:
    """Convert after orientation, retaining even source-occurrence ordinals if partial."""
    bases = list(sequence)
    conversions = retained = ordinal = 0
    for offset, base in enumerate(sequence):
        if base != source:
            continue
        if retain_alternate and ordinal % 2 == 0:
            retained += 1
        else:
            bases[offset] = target
            conversions += 1
        ordinal += 1
    return "".join(bases), conversions, retained


def generate_fixture(root: Path) -> None:
    """Generate references, converted reads and an oracle independent of aligner output."""
    state = 20261202
    bases: list[str] = []
    for _ in range(12000):
        state = state * 16807 % 2147483647
        bases.append("ACGT"[state % 4])
    reference = "".join(bases)
    if len(reference) != 12000 or set(reference) != set("ACGT"):
        raise ValueError("fixture: expected 12000 A/C/G/T bases")

    for scenario, contigs in (
        ("primary", ("chrP",)),
        ("alt", ("chrP", "chrALT")),
        ("repeat", ("chrP", "chrCopy", "chrALT")),
    ):
        directory = root / scenario
        directory.mkdir()
        fasta = directory / "ref.fa"
        fasta.write_text("".join(f">{name}\n{reference}\n" for name in contigs))
        written = fasta.read_text().splitlines()
        if written[::2] != [f">{name}" for name in contigs] or any(
            sequence != reference for sequence in written[1::2]
        ):
            raise ValueError(f"fixture {scenario}: contig copies differ")
        if scenario != "primary":
            sidecar = directory / "ref.fa.alt"
            sidecar.write_text("chrALT\t0\tchrP\t1\t60\t12000M\t*\t0\t0\t*\t*\n")
            if [line.split("\t")[0] for line in sidecar.read_text().splitlines()] != ["chrALT"]:
                raise ValueError(f"fixture {scenario}: only chrALT may be annotated")

    reads = root / "reads"
    reads.mkdir()
    fastq: dict[int, list[str]] = {1: [], 2: []}
    expected: list[Expected] = []
    for direction in ("f", "r"):
        for index in range(32):
            name = f"{direction}{index:02d}"
            start = 1000 + 97 * index
            if not 0 <= start < start + 450 <= len(reference):
                raise ValueError(f"fixture {name}: fragment out of bounds")
            left = (reference[start : start + 150], start + 1, False)
            right = (
                reverse_complement(reference[start + 300 : start + 450]),
                start + 301,
                True,
            )
            ends = (left, right) if direction == "f" else (right, left)
            for end, (original, pos, reverse) in enumerate(ends, 1):
                source, target = ("C", "T") if end == 1 else ("G", "A")
                partial = index % 2 == 1
                converted, conversions, retained = convert(original, source, target, partial)
                quality = "I" * 150
                if len(original) != 150 or len(converted) != len(quality):
                    raise ValueError(f"fixture {name}/R{end}: read/quality length is not 150")
                actual = sum(a != b for a, b in zip(original, converted))
                if conversions <= 0 or actual != conversions:
                    raise ValueError(f"fixture {name}/R{end}: no real conversions or bad count")
                if retained != converted.count(source) or conversions + retained != original.count(
                    source
                ):
                    raise ValueError(f"fixture {name}/R{end}: inconsistent conversion counts")
                if (partial and retained <= 0) or (not partial and retained != 0):
                    raise ValueError(f"fixture {name}/R{end}: incorrect retention pattern")
                fastq[end].append(f"@{name}\n{converted}\n+\n{quality}\n")
                expected.append(
                    Expected(
                        qname=name,
                        end=end,
                        pos=pos,
                        reverse=reverse,
                        original=original,
                        converted=converted,
                        conversions=conversions,
                        retained=retained,
                        partial=partial,
                    )
                )
    if len(expected) != 128 or any(len(records) != 64 for records in fastq.values()):
        raise ValueError("fixture: expected 64 SE reads and 64 pairs")
    if len({(record["qname"], record["end"]) for record in expected}) != 128:
        raise ValueError("fixture: duplicate expected keys")
    for end in (1, 2):
        (reads / f"r{end}.fq").write_text("".join(fastq[end]))
    (reads / "se.fq").write_text("".join(fastq[1]))
    (root / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")


generate_fixture(Path(sys.argv[1]))
PY_METH_ALT_MAPQ_GENERATE

for reference in primary alt repeat; do
    diagnostic="$work/$reference/index.log"
    "$bin" index --meth --meth-only "$reference/ref.fa" > "$diagnostic" 2>&1 || fail "$reference index failed; see $diagnostic"
done
mkdir outputs
for scenario in primary alt alt-j repeat; do
    reference=$scenario
    [[ $scenario != alt-j ]] || reference=alt
    for layout in se pe; do
        for mode in default scoring; do
            cell="$scenario.$layout.$mode.sam"
            args=(--meth --meth-scoring genomic -t 1 -K 1000000)
            [[ $scenario != alt-j ]] || args+=(-j)
            [[ $mode != scoring ]] || args+=(--meth-mapq scoring)
            reads=(reads/se.fq)
            if [[ $layout == pe ]]; then
                args+=(-I '450,10')
                reads=(reads/r1.fq reads/r2.fq)
            fi
            diagnostic="$work/outputs/$cell.err"
            "$bin" mem "${args[@]}" "$reference/ref.fa" "${reads[@]}" > "outputs/$cell" 2> "$diagnostic" || fail "$cell mapping failed; see $diagnostic"
        done
    done
done
diagnostic="$work/outputs/alt.pe.default.bam.err"
"$bin" mem --meth --meth-scoring genomic -t 1 -K 1000000 -I 450,10 --bam=0 alt/ref.fa reads/r1.fq reads/r2.fq > outputs/alt.pe.default.bam 2> "$diagnostic" || fail "BAM mapping failed; see $diagnostic"
diagnostic="$work/outputs/alt.pe.default.bam.decode.err"
samtools view outputs/alt.pe.default.bam > outputs/alt.pe.default.bam.sam 2> "$diagnostic" || fail "BAM decoding failed; see $diagnostic"

diagnostic="$work/check.log"
python3 -I - "$work" > "$diagnostic" 2>&1 << 'PY_METH_ALT_MAPQ_CHECK'
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path
from typing import TypedDict

Key = tuple[str, int]


class Record(TypedDict):
    flag: int
    rname: str
    pos: int
    mapq: int
    cigar: str
    rnext: str
    pnext: int
    tlen: int
    seq: str
    qual: str
    tags: dict[str, tuple[str, object]]


def require(cell: str, key: object, field: str, expected: object, actual: object) -> None:
    if actual != expected:
        raise ValueError(f"{cell} {key}: {field}: expected {expected!r}, actual {actual!r}")


def read_primary_records(path: Path, paired: bool) -> dict[Key, Record]:
    """Read the whole SAM, enforcing unique mapped primary read/end identities."""
    records: dict[Key, Record] = {}
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            location = f"line {number} ({fields[0]})"
            if len(fields) < 11 or not fields[0]:
                raise ValueError(
                    f"{path.name} {location}: expected >=11 SAM fields, actual {len(fields)}"
                )
            numeric: list[int] = []
            for column in (1, 3, 4, 7, 8):
                token = fields[column]
                if not re.fullmatch(r"-?[0-9]+", token):
                    raise ValueError(
                        f"{path.name} {location}: expected integer column {column + 1}, "
                        f"actual {token!r}"
                    )
                numeric.append(int(token))
            flag, pos, mapq, pnext, tlen = numeric
            if not (0 <= flag <= 65535 and pos >= 0 and 0 <= mapq <= 255 and pnext >= 0):
                raise ValueError(f"{path.name} {location}: malformed SAM numeric fields {numeric}")
            if not all(fields[column] for column in (2, 5, 6, 9, 10)):
                raise ValueError(f"{path.name} {location}: expected nonempty mandatory SAM fields")
            tags: dict[str, tuple[str, object]] = {}
            for token in fields[11:]:
                parts = token.split(":", 2)
                if len(parts) != 3 or not re.fullmatch(r"[A-Za-z][A-Za-z0-9]", parts[0]):
                    raise ValueError(f"{path.name} {location}: malformed SAM tag {token!r}")
                tag, kind, value = parts
                if kind not in ("A", "i", "f", "Z", "H", "B") or tag in tags:
                    raise ValueError(f"{path.name} {location}: invalid/duplicate SAM tag {token!r}")
                try:
                    decoded = float(value) if kind == "f" else value
                except ValueError as error:
                    raise ValueError(
                        f"{path.name} {location}: malformed SAM tag {token!r}"
                    ) from error
                tags[tag] = (kind, decoded)
            # Extra ALT output is legal; only primary records own the expected keys.
            if flag & (0x100 | 0x800):
                continue
            if paired:
                end_bits = flag & (0x40 | 0x80)
                if not flag & 0x1 or end_bits not in (0x40, 0x80):
                    raise ValueError(
                        f"{path.name} {location}: expected paired flag and exactly one R1/R2 bit, "
                        f"actual FLAG {flag}"
                    )
                end = 1 if end_bits == 0x40 else 2
            else:
                require(path.name, location, "SE paired/mate bits", 0, flag & (0x1 | 0x40 | 0x80))
                end = 0
            key = (fields[0], end)
            if key in records:
                raise ValueError(f"{path.name} {key}: expected one primary key, actual duplicate")
            if flag & 0x4 or fields[2] == "*" or pos == 0:
                raise ValueError(f"{path.name} {key}: expected mapped primary, actual unmapped")
            records[key] = Record(
                flag=flag,
                rname=fields[2],
                pos=pos,
                mapq=mapq,
                cigar=fields[5],
                rnext=fields[6],
                pnext=pnext,
                tlen=tlen,
                seq=fields[9],
                qual=fields[10],
                tags=tags,
            )
    return records


def check_matrix(root: Path) -> None:
    """Check analytic placement/MAPQ oracles and the single SAM/BAM smoke comparison."""
    bam_path = root / "outputs/alt.pe.default.bam"
    try:
        with gzip.open(bam_path, "rb") as handle:
            magic = handle.read(4)
    except (OSError, EOFError) as error:
        raise ValueError(
            f"{bam_path.name}: expected gzip-compressed BAM, actual {error}"
        ) from error
    require(bam_path.name, "container", "BAM magic", b"BAM\x01", magic)

    manifest = json.loads((root / "expected.json").read_text())
    expected_pe = {(entry["qname"], entry["end"]): entry for entry in manifest}
    require("manifest", "all", "unique PE keys", 128, len(expected_pe))
    require("manifest", "all", "entries", 128, len(manifest))
    expected_se = {(name, 0): entry for (name, end), entry in expected_pe.items() if end == 1}
    require("manifest", "all", "SE keys", 64, len(expected_se))
    for key, entry in expected_pe.items():
        if entry["conversions"] <= 0 or (entry["partial"] and entry["retained"] <= 0):
            raise ValueError(
                f"manifest {key}: expected real conversions/partial retention, {entry}"
            )

    cells = [
        (scenario, layout, mode, "sam")
        for scenario in ("primary", "alt", "alt-j", "repeat")
        for layout in ("se", "pe")
        for mode in ("default", "scoring")
    ]
    cells.append(("alt", "pe", "default", "bam.sam"))
    checked: dict[str, dict[Key, Record]] = {}
    for scenario, layout, mode, container in cells:
        cell = f"{scenario}.{layout}.{mode}.{container}"
        paired = layout == "pe"
        expected = expected_pe if paired else expected_se
        records = read_primary_records(root / "outputs" / cell, paired)
        missing = sorted(expected.keys() - records.keys())
        unexpected = sorted(records.keys() - expected.keys())
        if missing or unexpected:
            raise ValueError(
                f"{cell}: expected complete {len(expected)}-key set, actual {len(records)}; "
                f"missing keys {missing}; unexpected keys {unexpected}"
            )
        positive = scenario in ("primary", "alt")
        allowed = (
            {"chrP"}
            if positive
            else ({"chrP", "chrALT"} if scenario == "alt-j" else {"chrP", "chrCopy"})
        )
        for key, record in records.items():
            entry = expected[key]
            if record["rname"] not in allowed:
                raise ValueError(
                    f"{cell} {key}: RNAME: expected one of {sorted(allowed)}, "
                    f"actual {record['rname']!r}"
                )
            require(cell, key, "POS", entry["pos"], record["pos"])
            require(cell, key, "reverse", entry["reverse"], bool(record["flag"] & 0x10))
            require(cell, key, "MAPQ", 60 if positive else 0, record["mapq"])
            require(cell, key, "CIGAR", "150M", record["cigar"])
            for tag, value in (
                ("AS", ("i", "150")),
                ("NM", ("i", "0")),
                ("XR", ("Z", "GA" if key[1] == 2 else "CT")),
            ):
                require(cell, key, tag, value, record["tags"].get(tag))
            if paired:
                mate = records[(key[0], 3 - key[1])]
                require(cell, key, "mate mapped", 0, record["flag"] & 0x8)
                mate_contig = record["rname"] if record["rnext"] == "=" else record["rnext"]
                require(cell, key, "RNEXT", mate["rname"], mate_contig)
                require(cell, key, "PNEXT", mate["pos"], record["pnext"])
                require(
                    cell,
                    key,
                    "mate reverse",
                    bool(mate["flag"] & 0x10),
                    bool(record["flag"] & 0x20),
                )
                if positive:
                    require(cell, key, "proper pair", True, bool(record["flag"] & 0x2))
                    require(cell, key, "absolute TLEN", 450, abs(record["tlen"]))
                    require(cell, key, "reciprocal TLEN", -mate["tlen"], record["tlen"])
        checked[cell] = records
        print(f"checked {cell}: {len(records)} primary keys; MAPQ {60 if positive else 0}")

    sam = checked["alt.pe.default.sam"]
    bam = checked["alt.pe.default.bam.sam"]
    for key in sam:
        for field in (
            "flag",
            "rname",
            "pos",
            "mapq",
            "cigar",
            "rnext",
            "pnext",
            "tlen",
            "seq",
            "qual",
        ):
            require("alt.pe.default SAM/BAM", key, field, sam[key][field], bam[key][field])
        require("alt.pe.default SAM/BAM", key, "auxiliary tags", sam[key]["tags"], bam[key]["tags"])


try:
    check_matrix(Path(sys.argv[1]))
except (OSError, ValueError, KeyError, TypeError) as error:
    print(f"FAIL: meth_alt_mapq: {error}", file=sys.stderr)
    sys.exit(1)
PY_METH_ALT_MAPQ_CHECK
success=1
