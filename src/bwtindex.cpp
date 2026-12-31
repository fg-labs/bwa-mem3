/* The MIT License

   Copyright (c) 2008 Genome Research Ltd (GRL).

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

   Modified Copyright (C) 2019 Intel Corporation, Heng Li.
   Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
   Heng Li <hli@jimmy.harvard.edu> 
*/


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <time.h>
#include <getopt.h>
#include <limits.h>
#include <stdint.h>
#include <errno.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/mman.h>
#include <zlib.h>
#include <algorithm>
#include <string>
#include <vector>

#include "bntseq.h"
#include "bns_contig_check.h"
#include "bwa.h"
#include "bwt.h"
#include "utils.h"
#include "FMI_search.h"
#include "fm_index_writer.h"
#include "bwa_shm.h"
#include "kseq.h"
#include "libsais_build.h"
#include "system.h"

KSEQ_DECLARE(gzFile)

/* Writes two converted contigs per input chromosome to the seed FASTA — the
 * G→A-projected reverse-strand target (`>r<name>`) and the C→T-projected
 * forward-strand target (`>f<name>`), wrapped at 100 bp. The caller
 * (meth_index_build) then builds the seed FM-index over it. The per-strand
 * projection matches bwameth.py's `index-mem2` contig layout. kseq, which reads
 * the seed FASTA back, takes a '>', '@' or '+' that starts a line as a record
 * marker. The ordinary index makes each of these a hole when it is inside a
 * sequence line, so there they are written as N: a hole at the same position,
 * though the seed .amb records N where the original .amb records the byte
 * (PR #1035). kseq also drops a '\r' that ends a line; `seq` must hold none, which
 * bns_seq_strip_space in the caller ensures. */
static void meth_project_and_write(FILE *out, const char *prefix, const char *name,
                                   const char *seq, size_t len, char from, char to)
{
    char buf[65536];
    size_t bl = 0;
    fprintf(out, ">%s%s\n", prefix, name);
    for (size_t i = 0; i < len; i += 100) {
        const size_t n = std::min(len - i, (size_t)100);
        if (bl + n + 1 > sizeof(buf)) { fwrite(buf, 1, bl, out); bl = 0; }
        for (size_t j = 0; j < n; ++j) buf[bl + j] = (seq[i + j] == from) ? to : seq[i + j];
        // kseq reads these as a record marker at a line start; N is a hole at the same
        // position.
        if (seq[i] == '>' || seq[i] == '@' || seq[i] == '+') buf[bl] = 'N';
        bl += n;
        buf[bl++] = '\n';
    }
    if (bl) fwrite(buf, 1, bl, out);
}

/* Scratch is registered with atexit as well as scoped cleanup: index writers
 * below this layer can call exit(). SIGKILL and machine failure cannot clean up. */
static std::string meth_scratch_dir;
static void meth_cleanup_scratch()
{
    if (!meth_scratch_dir.empty()) {
        unlink((meth_scratch_dir + "/seed.fa").c_str());
        rmdir(meth_scratch_dir.c_str());
        meth_scratch_dir.clear();
    }
}
struct MethScratchGuard {
    ~MethScratchGuard() { meth_cleanup_scratch(); }
};

/* Use the same fallback naming as the alignment header loader. */
static std::string meth_dict_path(const std::string& prefix)
{
    char *path = bwa_dict_path(prefix.c_str());
    std::string result(path);
    free(path);
    return result;
}

/* Read and validate the whole source before touching any destination. zlib can
 * report a truncated gzip stream as EOF to kseq, so check both error channels.
 * Returns -2 when a contig cannot be indexed, which BnsContigCheck has reported. */
static int64_t fasta_count_bases(const char *fa)
{
    gzFile in = gzopen(fa, "r");
    if (!in) return -1;
    kseq_t *seq = kseq_init(in);
    int64_t total = 0;
    int64_t kr; // kseq_read returns the length, which an int would truncate
    bool refused = false;
    BnsContigCheck contigs(/*meth=*/true);
    while ((kr = kseq_read(seq)) >= 0) {
        // Count what bns_fasta2bntseq packs, so a contig of only whitespace is refused here,
        // before any existing output is removed.
        seq->seq.l = bns_seq_strip_space(seq->seq.s, seq->seq.l);
        if (seq->seq.l == 0 && bns_gz_failed(in)) break; // a cut-off record, not an empty one
        if (seq->seq.l > (size_t)((INT64_MAX / 12 - 1) / 4 - total)) { kr = -2; break; }
        const bns_fasta_header_t h = bns_fasta_header(seq->name.s, seq->name.l, seq->comment.s, seq->comment.l);
        if (!contigs.ok(h, seq->seq.l)) { refused = true; break; }
        total += (int64_t)seq->seq.l;
    }
    int ze;
    gzerror(in, &ze);
    kseq_destroy(seq);
    int close_rc = gzclose(in);
    if (refused) return -2;
    return kr < -1 || (ze != Z_OK && ze != Z_STREAM_END) || close_rc != Z_OK ? -1 : total;
}

/* Copy a file verbatim, except that drop_HD leaves out the @HD lines of a .dict:
 * relocated to <prefix>.hdr, it would otherwise have mem use the dictionary's
 * @HD (bwa_load_hdr_from_index drops it from a .dict only). */
static bool meth_copy_file(const std::string& source, const std::string& dest, bool drop_HD = false)
{
    FILE *in = fopen(source.c_str(), "rb");
    if (!in) return false;
    FILE *out = fopen(dest.c_str(), "wb");
    if (!out) { fclose(in); return false; }
    bool ok = true;
    if (drop_HD) {
        char *line = NULL;
        size_t cap = 0;
        ssize_t n;
        for (bool first = true; ok && (n = getline(&line, &cap, in)) > 0; first = false) {
            // As the loader reads it: a byte-order mark at the start of the file is
            // skipped, and carriage returns are ignored wherever they are.
            ssize_t i = first && n >= 3 && memcmp(line, "\xEF\xBB\xBF", 3) == 0 ? 3 : 0;
            int matched = 0;
            for (; i < n && matched < 4; ++i)
                if (line[i] != '\r') {
                    if (line[i] != "@HD\t"[matched]) break;
                    ++matched;
                }
            if (matched == 4) continue;
            ok = fwrite(line, 1, (size_t)n, out) == (size_t)n;
        }
        free(line);
        ok = ok && feof(in);   // getline also stops, with no stream error, when out of memory
    } else {
        char buffer[65536];
        size_t n;
        while ((n = fread(buffer, 1, sizeof(buffer), in)) != 0)
            if (fwrite(buffer, 1, n, out) != n) { ok = false; break; }
    }
    ok = ok && !ferror(in) && !ferror(out);
    if (fclose(in) != 0) ok = false;
    if (fclose(out) != 0) ok = false;
    if (!ok) fprintf(stderr, "ERROR: copying %s to %s failed\n", source.c_str(), dest.c_str());
    return ok;
}

/* bwa_idx_build stages a whole index under <prefix>.tmpXXXXXX/pack; the deepest
 * path it creates is the FM-index writer's temporary, <staged>.bwt.2bit.64.XXXXXX.
 * kStagedPathExtra is how much longer that path is than <prefix>. */
static const char kStagingDirSuffix[] = ".tmpXXXXXX";
static const char kStagedBase[] = "/pack";
static const size_t kStagedPathExtra = (sizeof(kStagingDirSuffix) - 1) + (sizeof(kStagedBase) - 1) +
                                       (sizeof(CP_FILENAME_SUFFIX) - 1) + (sizeof(".XXXXXX") - 1);

/* Resolve aliases, including a symlinked parent directory, before comparing
 * names. The output parent must already exist; indexing never creates it. */
static std::string meth_absolute_path(const std::string& path)
{
    size_t slash = path.find_last_of('/');
    std::string parent = slash == std::string::npos ? "." : path.substr(0, slash + 1);
    char resolved[PATH_MAX];
    if (!realpath(parent.c_str(), resolved)) return "";
    return std::string(resolved) + "/" + path.substr(slash == std::string::npos ? 0 : slash + 1);
}

static bool meth_same_file(const std::string& a, const std::string& b)
{
    struct stat sa, sb;
    return (stat(a.c_str(), &sa) == 0 && stat(b.c_str(), &sb) == 0 &&
            sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino) ||
           meth_absolute_path(a) == meth_absolute_path(b);
}

/* Ordinary indexing writes only these artifacts, not .alt/.hdr or .meth.*.
 * Inspect every destination before the build can replace any of them. --force
 * authorizes replacement, never following an output symlink or clobbering an
 * input alias. This is a preflight, not a lock against concurrent writers. */
static bool plain_index_outputs_ok(const char *fa, const char *prefix, bool force)
{
    /* .tsa16 too: a text-sampled SA left from the replaced index describes another
     * text, so --force removes it (bwa_index) and a rebuild never inherits it. */
    const char *suffixes[] = {".pac", ".ann", ".amb", CP_FILENAME_SUFFIX, ".0123", TSA_FILENAME_SUFFIX};
    const std::vector<std::string> inputs = {fa, std::string(fa) + ".alt",
        std::string(fa) + ".hdr", meth_dict_path(fa)};
    for (const char *suffix : suffixes) {
        const std::string path = std::string(prefix) + suffix;
        struct stat st;
        if (lstat(path.c_str(), &st) != 0) {
            if (errno == ENOENT) continue;
            fprintf(stderr, "ERROR: cannot inspect output %s: %s\n", path.c_str(), strerror(errno));
            return false;
        }
        bool aliases_input = false;
        for (const auto &input : inputs)
            if (meth_same_file(path, input)) aliases_input = true;
        if (!S_ISREG(st.st_mode) || st.st_nlink != 1 || aliases_input) {
            fprintf(stderr, "ERROR: unsafe output collision: %s (source, alias, symlink or non-regular file)\n",
                    path.c_str());
            return false;
        }
        if (!force) {
            fprintf(stderr, "ERROR: output exists: %s; use --force to replace known index artifacts\n", path.c_str());
            return false;
        }
    }
    return true;
}

/* Convert into private scratch, checking parser, gzip, write and close errors.
 * The reference is read again here, after fasta_count_bases, so check its
 * contigs here as well: the existing index is removed only after this returns,
 * and the seed pack reads what this writes. */
static bool meth_write_seed_fasta(const char *fa, const std::string& conv)
{
    gzFile in = gzopen(fa, "r");
    FILE *out = fopen(conv.c_str(), "wb");
    if (!in || !out) {
        if (in) gzclose(in);
        if (out) fclose(out);
        fprintf(stderr, "ERROR: cannot open methylation conversion input/output\n");
        return false;
    }
    fprintf(stderr, "[bwa_index:--meth] writing fresh seed FASTA %s\n", conv.c_str());
    kseq_t *seq = kseq_init(in);
    int64_t kr; // kseq_read returns the length, which an int would truncate
    bool refused = false;
    BnsContigCheck contigs(/*meth=*/true);
    while ((kr = kseq_read(seq)) >= 0) {
        // The seed FASTA (kept as <prefix>.meth.fa) carries the bases the index packs, wrapped
        // at 100 bases a line.
        seq->seq.l = bns_seq_strip_space(seq->seq.s, seq->seq.l);
        if (seq->seq.l == 0 && bns_gz_failed(in)) break; // a cut-off record, not an empty one
        // The name the original index stores for this record (`> chr1 x` is `chr1`), so that
        // bns_meth_seed_mismatch finds r<name> and f<name>.
        const bns_fasta_header_t h = bns_fasta_header(seq->name.s, seq->name.l, seq->comment.s, seq->comment.l);
        if (!contigs.ok(h, seq->seq.l)) { refused = true; break; }
        for (size_t i = 0; i < seq->seq.l; ++i) {
            char c = seq->seq.s[i];
            if (c >= 'a' && c <= 'z') seq->seq.s[i] = (char)(c - 'a' + 'A');
        }
        const std::string name(h.name, h.name_len);
        meth_project_and_write(out, "r", name.c_str(), seq->seq.s, seq->seq.l, 'G', 'A');
        meth_project_and_write(out, "f", name.c_str(), seq->seq.s, seq->seq.l, 'C', 'T');
        if (ferror(out)) break;
    }
    int ze;
    gzerror(in, &ze);
    bool ok = kr == -1 && (ze == Z_OK || ze == Z_STREAM_END) && !ferror(out);
    kseq_destroy(seq);
    if (gzclose(in) != Z_OK) ok = false;
    if (fclose(out) != 0) ok = false;
    if (refused) return false; // BnsContigCheck has reported it
    if (!ok) {
        fprintf(stderr, "ERROR: failed reading or writing methylation conversion\n");
        return false;
    }
    return true;
}

/* Publish retained conversion atomically; scratch and output may be on different
 * filesystems. A failed copy never exposes a partial retained FASTA. */
static bool meth_retain_fasta(const std::string& source, const std::string& dest)
{
    if (rename(source.c_str(), dest.c_str()) == 0) return true;
    if (errno != EXDEV) {
        fprintf(stderr, "ERROR: retaining %s: %s\n", dest.c_str(), strerror(errno));
        return false;
    }
    std::string pattern = dest + ".XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end());
    name.push_back('\0');
    int fd = mkstemp(name.data());
    if (fd < 0) { fprintf(stderr, "ERROR: retaining %s: %s\n", dest.c_str(), strerror(errno)); return false; }
    close(fd);
    bool ok = meth_copy_file(source, name.data());
    if (ok && rename(name.data(), dest.c_str()) != 0) {
        fprintf(stderr, "ERROR: publishing %s: %s\n", dest.c_str(), strerror(errno));
        ok = false;
    }
    unlink(name.data());
    return ok;
}

/* Only these known artifacts may be replaced. No globbing, recursive removal,
 * or symlink following is permitted, even when --force was requested. */
static int meth_index_build(const char *fa, const char *prefix, bool minimal,
                            bool keep_fasta, bool force, int emit_unpacked_ref,
                            int64_t max_memory_bytes, int max_memory_user_specified)
{
    std::string dest(prefix), source(fa);
    // The seed build stages under <dest>.meth, the deepest path either build makes.
    if (dest.size() + sizeof(".meth") - 1 + kStagedPathExtra >= PATH_MAX) {
        fprintf(stderr, "ERROR: output prefix too long: %s\n", prefix);
        return 1;
    }
    if (dest.empty() || dest.back() == '/' ||
        (dest.size() >= 5 && dest.compare(dest.size() - 5, 5, ".meth") == 0)) {
        fprintf(stderr, "ERROR: invalid methylation output prefix (must not end in .meth)\n");
        return 1;
    }
    if (meth_absolute_path(dest).empty()) {
        fprintf(stderr, "ERROR: output parent directory does not exist: %s\n", prefix);
        return 1;
    }
    char *header_path = NULL;
    int header_error = 0;
    FILE *header = bwa_open_index_header(fa, 1, &header_path, &header_error);
    std::string hdr(header_path);
    free(header_path);
    if (header_error) {
        fprintf(stderr, "ERROR: cannot read metadata %s: %s\n", hdr.c_str(), strerror(header_error));
        return 1;
    }
    const bool have_hdr = header != NULL;
    if (header) fclose(header);
    std::string alt = source + ".alt";
    struct stat alt_stat;
    bool have_alt = stat(alt.c_str(), &alt_stat) == 0;
    if (!have_alt && (errno != ENOENT || lstat(alt.c_str(), &alt_stat) == 0)) {
        fprintf(stderr, "ERROR: cannot inspect metadata %s\n", alt.c_str());
        return 1;
    }
    if (have_alt) {
        FILE *fp = S_ISREG(alt_stat.st_mode) ? fopen(alt.c_str(), "r") : NULL;
        if (!fp) { fprintf(stderr, "ERROR: cannot read metadata %s\n", alt.c_str()); return 1; }
        fclose(fp);
    }
    // In-place builds must continue to consult the source dictionary on each
    // alignment, not shadow future updates with a newly materialized .hdr.
    const bool relocated = meth_absolute_path(source) != meth_absolute_path(dest);
    std::vector<std::pair<std::string, std::string>> sidecars;
    if (have_alt) sidecars.emplace_back(alt, dest + ".alt");
    if (have_hdr) sidecars.emplace_back(hdr, relocated ? dest + ".hdr" : hdr);
    std::vector<std::string> protected_paths = {source, source + ".alt", source + ".hdr", meth_dict_path(source)};
    std::vector<std::string> remove_paths;
    const char *suffixes[] = {".amb", ".ann", ".pac", ".bwt.2bit.64", ".0123", TSA_FILENAME_SUFFIX,
        ".meth.amb", ".meth.ann", ".meth.pac", ".meth.bwt.2bit.64", ".meth.0123", ".meth" TSA_FILENAME_SUFFIX,
        ".meth.fa", ".alt", ".hdr"};
    for (const char *suffix : suffixes) {
        std::string path = dest + suffix;
        struct stat st;
        if (lstat(path.c_str(), &st) != 0) {
            if (errno == ENOENT) continue;
            fprintf(stderr, "ERROR: cannot inspect output %s: %s\n", path.c_str(), strerror(errno));
            return 1;
        }
        // Sidecars already at their source name are inputs, not replacements.
        bool input_sidecar = false;
        for (const auto& mapping : sidecars)
            if (path == mapping.second &&
                meth_absolute_path(mapping.first) == meth_absolute_path(mapping.second))
                input_sidecar = true;
        if (input_sidecar) continue;
        bool protected_file = false;
        for (const auto& input : protected_paths)
            if (meth_same_file(path, input)) protected_file = true;
        if (!S_ISREG(st.st_mode) || st.st_nlink != 1 || protected_file) {
            fprintf(stderr, "ERROR: unsafe output collision: %s (source, alias, symlink or non-regular file)\n", path.c_str());
            return 1;
        }
        if (!force) {
            fprintf(stderr, "ERROR: output exists: %s; use --force to replace known index artifacts\n", path.c_str());
            return 1;
        }
        remove_paths.push_back(path);
    }
    // Seed metadata would describe the wrong contigs. An unrelated destination
    // dictionary must not silently become the relocated original's header.
    for (const auto& path : {dest + ".meth.alt", dest + ".meth.hdr", meth_dict_path(dest), meth_dict_path(dest + ".meth")}) {
        struct stat st;
        if (lstat(path.c_str(), &st) == 0 &&
            !(path == meth_dict_path(dest) && meth_same_file(path, meth_dict_path(source)))) {
            fprintf(stderr, "ERROR: conflicting metadata: %s; refusing to replace unrelated files\n", path.c_str());
            return 1;
        }
    }

    int64_t length = fasta_count_bases(fa);
    if (length <= 0) {
        if (length != -2) fprintf(stderr, "ERROR: cannot read a nonempty reference from %s\n", fa);
        return 2;
    }
    // Both builds read the same environment, and --meth takes no -u.
    const MethBudget budget = libsais_meth_budget(length, libsais_build_opts_from_env());
    if (max_memory_bytes > 0 && budget.need_bytes > max_memory_bytes) {
        if (budget.seed_dominates)
            fprintf(stderr, "[bwa_index:--meth] the seed index dominates: ~%s vs ~%s for "
                            "the original, because its per-strand-converted text is twice as long\n",
                    bwa::fmt_bytes(budget.seed_bytes).c_str(), bwa::fmt_bytes(budget.orig_bytes).c_str());
        libsais_report_budget_shortfall("index --meth", budget.need_bytes, max_memory_bytes,
                                        max_memory_user_specified != 0, budget.ref_bases);
        return 3;
    }

    const char *tmp = getenv("BWA_INDEX_TMPDIR");
    if (!tmp) tmp = getenv("TMPDIR");
    if (!tmp) tmp = "/tmp";
    std::string pattern = std::string(tmp) + "/bwa-meth-XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end());
    name.push_back('\0');
    if (!mkdtemp(name.data())) {
        fprintf(stderr, "ERROR: cannot create methylation scratch in %s: %s\n", tmp, strerror(errno));
        return 1;
    }
    meth_scratch_dir = name.data();
    static bool registered = false;
    if (!registered) { atexit(meth_cleanup_scratch); registered = true; }
    MethScratchGuard guard;
    std::string conv = meth_scratch_dir + "/seed.fa";
    if (!meth_write_seed_fasta(fa, conv)) return 2;
    for (const auto& path : remove_paths) {
        if (unlink(path.c_str()) != 0) {
            fprintf(stderr, "ERROR: cannot remove %s: %s\n", path.c_str(), strerror(errno));
            return 1;
        }
    }
    if (minimal) {
        gzFile fp = xzopen(fa, "r");
        bns_fasta2bntseq(fp, prefix);
        err_gzclose(fp);
    } else if (bwa_idx_build(fa, prefix, emit_unpacked_ref) != 0) return 5;
    if (bwa_idx_build(conv.c_str(), (dest + ".meth").c_str(), false) != 0) return 5;
    for (const auto& mapping : sidecars)
        if (!meth_same_file(mapping.first, mapping.second) &&
            !meth_copy_file(mapping.first, mapping.second,
                            mapping.first == meth_dict_path(source))) return 5;
    if (keep_fasta && !meth_retain_fasta(conv, dest + ".meth.fa")) return 5;
    return 0;
}

// Parse a memory spec such as "64G", "512M", "1024K", or a bare integer
// (bytes).  Returns the number of bytes, or -1 on parse error / overflow.
static int64_t parse_memory_spec(const char *s)
{
    char *end;
    errno = 0;
    int64_t v = strtoll(s, &end, 10);
    if (errno != 0 || end == s || v < 0) return -1;
    int shift = 0;
    if      (*end == 'G' || *end == 'g') { shift = 30; ++end; }
    else if (*end == 'M' || *end == 'm') { shift = 20; ++end; }
    else if (*end == 'K' || *end == 'k') { shift = 10; ++end; }
    if (*end != '\0') return -1;
    if (shift && v > (INT64_MAX >> shift)) return -1;
    v <<= shift;
    return v;
}

static void index_usage(void)
{
	fprintf(stderr, "Usage: bwa-mem3 index [-p prefix] [-t N] [--max-memory SIZE] [--tmp-dir PATH] [--meth] <in.fasta>\n");
	fprintf(stderr, "\n"
	        "  -p STR             output prefix (default: <in.fasta>)\n"
	        "  -t INT             worker threads [auto: detected cores, cgroup-aware]\n"
	        "  --max-memory SIZE  peak memory budget; SIZE accepts a G/M/K suffix\n"
	        "                     (case-insensitive) or bare bytes\n"
	        "                     [auto: RAM less a reserve of min(max(2G, 5%%), 50%%),\n"
	        "                     cgroup-aware]\n"
	        "  --tmp-dir PATH     scratch directory [$TMPDIR]\n"
	        "  --meth             build original <prefix>.* and converted <prefix>.meth.*\n"
	        "                     indexes; -p defaults to <in.fasta>. Use with mem --meth.\n"
	        "  --meth-only        with --meth, pack the original without its FM-index;\n"
	        "                     seven index files, for methylation alignment only\n"
	        "  --keep-meth-fasta  with --meth, retain fresh conversion as <prefix>.meth.fa\n"
	        "                     (otherwise removed from unique scratch on exit)\n"
	        "  --force            allow replacement of existing known index artifacts;\n"
	        "                     required if an output exists; rejects source aliases,\n"
	        "                     hard links, symlinks and directories\n"
	        "  --emit-unpacked-ref also write the unpacked `<prefix>.0123` reference. Off by\n"
	        "                     default: `mem` pac-fetches bases from `.pac`, so `.0123`\n"
	        "                     is never read. Enable only for an external consumer that\n"
	        "                     still requires it (e.g. bwa-mem2); ~8x the size of `.pac`.\n"
	        "  -u INT             SA sample rate 1/(1<<INT) [3]\n"
	        "  --low-memory       also write <prefix>.tsa16, the text-sampled suffix array\n"
	        "                     `mem --low-memory` needs (see `bwa-mem3 tsa16`); with\n"
	        "                     --meth, for each FM-index built that can hold one (an\n"
	        "                     index where a base occurs 2^32 times or more, such as\n"
	        "                     a human-scale --meth seed index, is skipped with a\n"
	        "                     warning). --force also removes an old <prefix>.tsa16\n"
	        "                     once the new index is written\n"
	        "  -h, --help         print this help message and exit\n");
}

static int tsa16_make(const char *prefix, int n_threads, bool verify, bool write);

/* tsa16 refuses an index staged in shared memory (the staged copy keeps the samples
 * it was staged with). The registry knows a staged index by its file name only, so
 * the message says that the match may be an index of the same name elsewhere. 1 (with
 * the message) when prefix's name is staged. */
static int tsa16_staged(const char *func, const char *prefix)
{
	if (bwa_shm_test(prefix) != 1) return 0;
	const char *slash = strrchr(prefix, '/');
	fprintf(stderr, "[E::%s] an index named '%s' is staged in shared memory (`bwa-mem3 shm -l`; staged "
	        "indexes are known by file name, so it may be one in another directory), and a staged copy keeps "
	        "the samples it was staged with: drop the staged indexes with `bwa-mem3 shm -d` first\n", func,
	        slash ? slash + 1 : prefix);
	return 1;
}

/* index --low-memory's sidecar step for the FM-index at prefix, after a successful build.
 * An index the format cannot hold (tsa_index_ok 1: a base occurring 2^32 times or more,
 * or more than 2^36 rows) is skipped with a warning, rc 0: the build succeeded, and no
 * sidecar can exist for it; the warning adds what saves memory instead
 * (FMI_search::wide_low_memory_advice). Any other failure leaves the index intact, so the error says
 * how to build the sidecar alone instead of rebuilding. */
static int index_tsa16(const char *prefix, int n_threads)
{
	const char *why = NULL;
	std::string advice;
	const int ok = FMI_search::tsa_index_ok(prefix, &why, &advice);
	if (ok == 1) {
		fprintf(stderr, "[W::bwa_index] --low-memory: not writing %s" TSA_FILENAME_SUFFIX ", because %s; "
		        "`mem --low-memory` is refused for this index (`mem` and `mem --compact-occ` are not "
		        "affected); %s\n", prefix, why, advice.c_str());
		return 0;
	}
	if (ok != 0) {   /* the index just written cannot be read back: not a sidecar problem */
		fprintf(stderr, "[E::bwa_index] --low-memory: %s: %s\n", prefix, why);
		return 1;
	}
	const int rc = tsa16_make(prefix, n_threads, false, true);
	if (rc != 0)
		fprintf(stderr, "[E::bwa_index] the index %s was written; only %s" TSA_FILENAME_SUFFIX " failed. "
		        "Build it alone with `bwa-mem3 tsa16 %s`\n", prefix, prefix, prefix);
	return rc;
}

/* Report, at index time, the ALT/AH gap `mem` also reports -- see
 * bwa_warn_sidecar_missing_AH (bwa.cpp) for why a sidecar's @SQ is emitted
 * verbatim rather than enriched. Worth saying here as well: this is when the
 * reference layout is in front of the user and regenerating the sidecar still
 * costs nothing, whereas `mem` reports it only once an alignment is running.
 *
 * `mem` remains the authoritative check -- the .alt and the sidecar are both
 * optional and either may be dropped in after indexing, so a quiet `index` is
 * not a guarantee.
 *
 * The .alt existence test is what makes this cheap: with no .alt no contig can
 * be ALT, so the check is provably a no-op, and skipping it avoids reading the
 * sidecar and the .ann/.amb (~1 MB on hg38) to reach that conclusion. */
static void warn_if_sidecar_hides_alt(const char *prefix)
{
	char alt_path[PATH_MAX];
	int n = snprintf(alt_path, sizeof(alt_path), "%s.alt", prefix);
	if (n <= 0 || (size_t)n >= sizeof(alt_path)) return;
	if (access(alt_path, F_OK) != 0) return;

	char *idx_hdr = bwa_load_hdr_from_index(prefix);   /* NULL when no sidecar */
	if (idx_hdr == NULL) return;
	bntseq_t *bns = bns_restore(prefix);               /* applies .alt -> is_alt */
	bwa_warn_sidecar_missing_AH(bns, idx_hdr, prefix); /* no-ops on a NULL bns */
	bns_destroy(bns);                                  /* NULL-safe */
	free(idx_hdr);
}

int bwa_index(int argc, char *argv[]) // the "index" command
{
	int c;
	char *prefix = 0;
	int meth = 0;
	bool meth_only = false, keep_meth_fasta = false, force = false, low_memory = false;
	int emit_unpacked_ref = 0;     // 0 => don't write <prefix>.0123 (mem pac-fetches)
	int64_t user_max_memory = 0;   // 0 => auto default
	int     user_threads    = 0;   // 0 => auto default
	int     user_sa_compx   = 3;   // SA sample-rate shift; 3 reproduces the historical rate
	static struct option long_opts[] = {
		{"meth",              no_argument,       0, 1000},
		{"max-memory",        required_argument, 0, 1001},
		{"tmp-dir",           required_argument, 0, 1002},
		{"emit-unpacked-ref", no_argument,       0, 1003},
		{"meth-only",         no_argument,       0, 1004},
		{"keep-meth-fasta",   no_argument,       0, 1005},
		{"force",             no_argument,       0, 1006},
		{"low-memory",        no_argument,       0, 1007},
		{"threads",           required_argument, 0, 't'},
		{"help",              no_argument,       0, 'h'},
		{0, 0, 0, 0}
	};
	while ((c = getopt_long(argc, argv, "p:t:u:h", long_opts, NULL)) >= 0) {
		if (c == 'p') prefix = optarg;
		else if (c == 't') {
			// Mirror parse_memory_spec's strict strtol parsing: atoi
			// silently accepts numeric-prefix garbage like "4abc" and
			// has implementation-defined behaviour on overflow.
			char *end = NULL;
			errno = 0;
			long t = strtol(optarg, &end, 10);
			if (errno || end == optarg || *end != '\0' || t <= 0 || t > INT_MAX) {
				fprintf(stderr, "ERROR: invalid -t spec '%s'\n", optarg);
				return 1;
			}
			user_threads = (int)t;
		} else if (c == 'u') {
			// Strict strtol, mirroring -t: reject non-numeric or
			// numeric-prefix-garbage input rather than silently truncating.
			// [0,6] is the writer's supported range (write_fm_index_streaming
			// requires the sample period 1<<u to divide CP_BLOCK_SIZE=64).
			char *end = NULL;
			errno = 0;
			long v = strtol(optarg, &end, 10);
			if (errno || end == optarg || *end != '\0' || v < 0 || v > 6) {
				fprintf(stderr, "[index] -u must be an integer in [0,6]\n");
				return 1;
			}
			user_sa_compx = (int)v;
		} else if (c == 1000) {
			meth = 1;
		} else if (c == 1001) {
			int64_t mem = parse_memory_spec(optarg);
			if (mem <= 0) {
				fprintf(stderr, "ERROR: invalid --max-memory spec '%s'\n", optarg);
				return 1;
			}
			user_max_memory = mem;
		} else if (c == 1002) {
			setenv("BWA_INDEX_TMPDIR", optarg, 1);
		} else if (c == 1003) {
			emit_unpacked_ref = 1;
		} else if (c == 1004) {
			meth_only = true;
		} else if (c == 1005) {
			keep_meth_fasta = true;
		} else if (c == 1006) {
			force = true;
		} else if (c == 1007) {
			low_memory = true;
		} else if (c == 'h') {
			index_usage();
			return 0;
		} else {
			return 1;
		}
	}

	if (optind + 1 > argc) {
		index_usage();
		return 1;
	}

	if (!meth && (meth_only || keep_meth_fasta)) {
		fprintf(stderr, "ERROR: --meth-only and --keep-meth-fasta require --meth\n");
		return 1;
	}
	if (meth_only && emit_unpacked_ref) {
		fprintf(stderr, "ERROR: --meth-only cannot be combined with --emit-unpacked-ref\n");
		return 1;
	}

	// Resolve --max-memory and -t: user value wins; otherwise auto from
	// cgroup-aware host detection. Emit a one-line audit per flag.
	int64_t resolved_mem = 0;
	int     resolved_cpu = 1;   // also the tsa16 build's worker count (--low-memory)
	{
		int64_t detected_mem = bwa::detect_total_memory_bytes();
		int     detected_cpu = bwa::detect_cpu_count();

		if (user_max_memory > 0) {
			resolved_mem = user_max_memory;
			fprintf(stderr, "[bwa_index] --max-memory = %s (user-specified)\n",
			        bwa::fmt_bytes(resolved_mem).c_str());
		} else if (detected_mem > 0) {
			// Index construction is a one-shot batch job: give it the host less
			// a reserve, not a fraction. A fractional default refuses hg38 on
			// every machine below ~48 GiB even though the build fits in ~18 GiB.
			resolved_mem = bwa::resolve_batch_memory_budget(detected_mem);
			fprintf(stderr, "[bwa_index] --max-memory = %s (auto: %s detected less a reserve, cgroup-aware)\n",
			        bwa::fmt_bytes(resolved_mem).c_str(),
			        bwa::fmt_bytes(detected_mem).c_str());
		} else {
			resolved_mem = 4LL << 30;
			fprintf(stderr, "[bwa_index] --max-memory = 4.0 GiB (fallback: host detection failed; "
			                "pass --max-memory explicitly to override)\n");
		}

		if (user_threads > 0) {
			resolved_cpu = user_threads;
			fprintf(stderr, "[bwa_index] -t = %d (user-specified)\n", resolved_cpu);
		} else if (detected_cpu > 0) {
			resolved_cpu = detected_cpu;
			fprintf(stderr, "[bwa_index] -t = %d (auto: detected cores, cgroup-aware)\n", resolved_cpu);
		} else {
			resolved_cpu = 1;
			fprintf(stderr, "[bwa_index] -t = 1 (fallback: CPU detection failed; "
			                "pass -t explicitly to override)\n");
		}

		char buf[32];
		snprintf(buf, sizeof(buf), "%lld", (long long)resolved_mem);
		setenv("BWA_INDEX_MAX_MEMORY", buf, 1);
		snprintf(buf, sizeof(buf), "%d", resolved_cpu);
		setenv("BWA_INDEX_THREADS", buf, 1);
		// Diagnostics only: lets the preflight suppress a "retry on a bigger
		// host" hint when the budget came from the command line.
		setenv("BWA_INDEX_MAX_MEMORY_USER", user_max_memory > 0 ? "1" : "0", 1);
	}

	/* --low-memory ends with tsa16, which refuses a staged index: refuse here instead,
	 * before any index file is written, rather than after the index is replaced. */
	if (low_memory) {
		const std::string out = prefix ? prefix : argv[optind];
		if ((!(meth && meth_only) && tsa16_staged("bwa_index", out.c_str())) ||
		    (meth && tsa16_staged("bwa_index", (out + ".meth").c_str())))
			return 1;
	}
	if (meth) {
		if (prefix == 0) prefix = argv[optind];
		if (user_sa_compx != 3) {
			fprintf(stderr, "ERROR: --meth does not accept -u (SA sampling rate is fixed for meth indexes)\n");
			return 1;
		}
		int rc = meth_index_build(argv[optind], prefix, meth_only, keep_meth_fasta, force, emit_unpacked_ref,
		                         resolved_mem, user_max_memory > 0);
		/* The real reference only. The `.meth` seed index has no .alt of its own
		 * and its contigs are f/r-prefixed, so it can never have ALT status to
		 * lose -- the same reason `mem` skips this check in meth mode
		 * (fastmap.cpp). Stating it here beats relying on the seed prefix
		 * happening not to resolve a sidecar. */
		if (rc == 0) warn_if_sidecar_hides_alt(prefix);
		if (rc == 0 && low_memory) {
			const std::string seed = std::string(prefix) + ".meth";
			/* Each FM-index on its own (index_tsa16): the seed index of a human-scale
			 * genome has a base occurring 2^32 times or more and is skipped with a
			 * warning; the plain one is still written. */
			if (!meth_only) rc = index_tsa16(prefix, resolved_cpu);
			const int rc_seed = index_tsa16(seed.c_str(), resolved_cpu);
			if (rc == 0) rc = rc_seed;
		}
		return rc;
	}
	if (prefix == 0) prefix = argv[optind];
	if (!plain_index_outputs_ok(argv[optind], prefix, force)) return 1;
	int rc = bwa_idx_build(argv[optind], prefix, emit_unpacked_ref, user_sa_compx);
	if (rc == 0) {
		/* plain_index_outputs_ok passed an existing sidecar only under --force. Remove it
		 * once the new index is installed, not before: a build that fails (its own checks,
		 * a full disk, a bad --tmp-dir) leaves the old index in place, and so its
		 * still-valid sidecar. If the process dies after the install but before this
		 * unlink, the sidecar's .pac hash refuses it against the new index. */
		const std::string stale = std::string(prefix) + TSA_FILENAME_SUFFIX;
		if (unlink(stale.c_str()) != 0 && errno != ENOENT) {
			fprintf(stderr, "ERROR: cannot remove %s: %s\n", stale.c_str(), strerror(errno));
			return 1;
		}
	}
	if (rc == 0) warn_if_sidecar_hides_alt(prefix);
	if (rc == 0 && low_memory) rc = index_tsa16(prefix, resolved_cpu);
	return rc;
}

static void resa_usage(void)
{
	fprintf(stderr, "Usage: bwa-mem3 re-sa [-u INT] [-t INT] <idxbase>\n");
	fprintf(stderr, "\n"
	        "With -u, resample the on-disk SA sample table of an existing index to a\n"
	        "new sample rate, rewriting <idxbase>.bwt.2bit.64 in place. This persists\n"
	        "on disk what `shm -u` synthesises per-stage: a DENSER table (smaller -u)\n"
	        "means fewer LF-walk steps per SA resolve at `mem` time, trading disk +\n"
	        "memory for speed; a COARSER table (larger -u) shrinks the index. Only the\n"
	        "SA-sample layer is touched -- the BWT/cp_occ and the sibling index files\n"
	        "(.pac/.ann/.amb/.0123) are unchanged. Output is byte-identical to an index\n"
	        "built at the target rate with `index -u`.\n\n"
	        "Without -u, report the index's current on-disk SA sample rate and exit.\n\n"
	        "  -u INT             target SA sample rate 1/(1<<INT), in [0,6]. Omit to\n"
	        "                     just report the current rate. e.g. `-u 2` rewrites a\n"
	        "                     stride-8 (default, -u 3) index as a stride-4 table.\n"
	        "                     A target equal to the current rate is a no-op.\n"
	        "  -t, --threads INT  worker threads for the densify pass [1]. The\n"
	        "                     per-sample LF-walks are independent, so this scales\n"
	        "                     near-linearly; has no effect when coarsening or\n"
	        "                     inspecting.\n"
	        "  -h, --help         print this help message and exit\n\n"
	        "The write is atomic (temp file + rename), so a failed run never leaves a\n"
	        "partial index. re-sa warns if the index is currently staged in shared\n"
	        "memory: `mem` still attaches the staged copy, since the SA rate does not\n"
	        "change the reference it holds, and that copy keeps serving the old SA\n"
	        "rate until you run `bwa-mem3 shm -d` and re-stage. Alignment records do\n"
	        "not depend on the rate, except under --compat=bwa-mem2, where a read\n"
	        "whose suffix-array walk reaches the sentinel row can be placed\n"
	        "elsewhere at another rate.\n");
}

// Rewrite an existing index's SA sample table at a new rate. See resa_usage()
// for the user-facing contract. The source .bwt.2bit.64 is mmap'd read-only, so
// the (large) cp_occ block and disk SA samples are borrowed from the page cache
// rather than copied onto the heap -- only the resampled destination arrays are
// allocated. A denser target is filled by FMI_search::densify_sa_into (the same
// LF-walk the resolver uses, so every synthesised sample is byte-identical to
// `index -u`); a coarser target is a straight decimation of the disk table
// (every (target-disk)-th sample), which needs no cp_occ walk.
int main_resa(int argc, char *argv[]) // the "re-sa" command
{
	int c;
	int target_sa_compx = -1;   // < 0 => inspect (report current rate) only
	int n_threads       = 1;

	// Honor `--help`/`-h` before getopt (which would flag -h as unknown). Skip the
	// value token of an argument-taking option so `-u --help` / `-t --help` is a
	// bad-value error from getopt below, not a spurious help request.
	for (int i = 1; i < argc; ++i) {
		const char *a = argv[i];
		if (strcmp(a, "-u") == 0 || strcmp(a, "-t") == 0 ||
		    strcmp(a, "--threads") == 0) {
			++i;   // consume its value
			continue;
		}
		if (strcmp(a, "--help") == 0 || strcmp(a, "-h") == 0) {
			resa_usage();
			return 0;
		}
	}

	optind = 1;
	opterr = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
	extern int optreset;
	optreset = 1;
#endif
	static struct option long_opts[] = {
		{"threads", required_argument, 0, 't'},
		{"help",    no_argument,       0, 'h'},
		{0, 0, 0, 0}
	};
	while ((c = getopt_long(argc, argv, "u:t:h", long_opts, NULL)) >= 0) {
		if (c == 'u') {
			// Strict strtol, mirroring `index -u`: [0,6] is the writer-supported
			// range (1<<u must divide CP_BLOCK_SIZE=64).
			char *end = NULL;
			errno = 0;
			long v = strtol(optarg, &end, 10);
			if (errno || end == optarg || *end != '\0' || v < 0 || v > 6) {
				fprintf(stderr, "[re-sa] -u must be an integer in [0,6]\n");
				return 1;
			}
			target_sa_compx = (int)v;
		} else if (c == 't') {
			char *end = NULL;
			errno = 0;
			long v = strtol(optarg, &end, 10);
			if (errno || end == optarg || *end != '\0' || v < 1 || v > 1024) {
				fprintf(stderr, "[re-sa] -t must be an integer in [1,1024]\n");
				return 1;
			}
			n_threads = (int)v;
		} else if (c == 'h') {
			resa_usage();
			return 0;
		} else {
			return 1;   // getopt printed the error
		}
	}

	if (optind + 1 != argc) {
		fprintf(stderr, "[re-sa] expected exactly one <idxbase>\n");
		resa_usage();
		return 1;
	}
	const char *prefix = argv[optind];

	char cp_path[PATH_MAX];
	{
		int n = snprintf(cp_path, sizeof(cp_path), "%s%s", prefix, CP_FILENAME_SUFFIX);
		if (n < 0 || (size_t)n >= sizeof(cp_path)) {
			fprintf(stderr, "[re-sa] index path too long for prefix '%s'\n", prefix);
			return 1;
		}
	}

	int fd = open(cp_path, O_RDONLY);
	if (fd < 0) {
		fprintf(stderr, "[re-sa] cannot open '%s': %s\n", cp_path, strerror(errno));
		fmi_suggest_convert_index(prefix);
		return 1;
	}
	struct stat st;
	if (fstat(fd, &st) != 0) {
		fprintf(stderr, "[re-sa] fstat('%s') failed: %s\n", cp_path, strerror(errno));
		close(fd);
		return 1;
	}
	const int64_t file_size = (int64_t)st.st_size;

	// Header: ref_seq_len, then the RAW cumulative C[] (written back verbatim).
	int64_t hdr[6];
	if (file_size < FMI_BWT2BIT_HDR_BYTES ||
	    pread(fd, hdr, sizeof(hdr), 0) != (ssize_t)sizeof(hdr)) {
		fprintf(stderr, "[re-sa] %s: truncated header\n", cp_path);
		close(fd);
		return 1;
	}
	const int64_t ref_seq_len = hdr[0];
	int64_t count_raw[5];
	memcpy(count_raw, &hdr[1], sizeof(count_raw));
	if (ref_seq_len <= 0 || ref_seq_len > 0x7fffffffffLL) {
		fprintf(stderr, "[re-sa] %s: reference_seq_len=%lld out of bounds\n",
		        cp_path, (long long)ref_seq_len);
		close(fd);
		return 1;
	}
	for (int i = 0; i < 5; ++i) {
		/* Raw counts leave out the one sentinel: at most ref_seq_len - 1. */
		if (count_raw[i] < 0 || count_raw[i] > ref_seq_len - 1 ||
		    (i > 0 && count_raw[i] < count_raw[i - 1])) {
			fprintf(stderr, "[re-sa] %s: count[] corrupt (bad/non-monotonic)\n", cp_path);
			close(fd);
			return 1;
		}
	}
	/* Every row but the sentinel's holds a base: the last count is ref_seq_len - 1. */
	if (count_raw[4] != ref_seq_len - 1) {
		fprintf(stderr, "[re-sa] %s: count[4]=%lld != reference_seq_len - 1 (%lld)\n", cp_path,
		        (long long)count_raw[4], (long long)ref_seq_len - 1);
		close(fd);
		return 1;
	}

	// Disk SA rate: the trailing tag if present, else the legacy default.
	const int64_t disk_sa_compx =
		detect_sa_compx(fd, file_size, ref_seq_len, SA_COMPX);
	const std::string ann_path = std::string(prefix) + ".ann";
	int64_t l_pac;
	int32_t n_seqs;
	uint32_t seed;
	if (!fmi_bwt_size_ok("re-sa", cp_path, file_size, ref_seq_len, disk_sa_compx, fd) ||
	    !bns_read_ann_header(ann_path.c_str(), &l_pac, &n_seqs, &seed) ||
	    !fmi_bwt_matches_ann("re-sa", prefix, ref_seq_len, l_pac)) {
		close(fd);
		return 1;
	}

	// -t only affects densification (a target below the current rate). Warn if it
	// was set but no densify will happen (inspection, no-op, or coarsen), mirroring
	// `shm`'s "--threads without -u" warning.
	if (n_threads > 1 && !(target_sa_compx >= 0 && target_sa_compx < disk_sa_compx)) {
		fprintf(stderr,
		        "[re-sa] -t/--threads only affects densification (a -u below the "
		        "current rate 1/%d); ignoring\n", 1 << (int)disk_sa_compx);
	}

	// Inspection mode: no -u given -> report the current rate and exit.
	if (target_sa_compx < 0) {
		int64_t disk_count = (ref_seq_len >> disk_sa_compx) + 1;
		fprintf(stderr,
		        "[re-sa] %s: SA sample rate 1/%d (shift %lld), ref_seq_len %lld, "
		        "%lld samples\n",
		        cp_path, 1 << (int)disk_sa_compx, (long long)disk_sa_compx,
		        (long long)ref_seq_len, (long long)disk_count);
		close(fd);
		return 0;
	}

	if (target_sa_compx == disk_sa_compx) {
		fprintf(stderr,
		        "[re-sa] %s already at SA rate 1/%d (shift %d); nothing to do\n",
		        cp_path, 1 << (int)disk_sa_compx, (int)disk_sa_compx);
		close(fd);
		return 0;
	}

	// From here we will mutate the on-disk index. The check bwa_shm_attach makes
	// against the files on disk compares the reference (contigs, length, base
	// counts, sentinel row, and SA samples at rows both rates hold), not the SA
	// sample rate, so a live segment of this index is still attached and keeps
	// serving the OLD SA rate. Alignment records do not depend on the rate,
	// except under --compat=bwa-mem2, where a read whose LF walk reaches the
	// sentinel row can be placed elsewhere at another rate (docs/src/cli/mem.md,
	// --compact-occ). The cost is that the new rate's performance is not picked
	// up until the segment is re-staged. Warn (best-effort) but proceed.
	// bwa_shm_test goes by the basename alone, so the segment may be another
	// directory's index of this file name: hence the "if".
	if (bwa_shm_test(prefix) == 1) {
		fprintf(stderr,
		        "[re-sa] WARNING: an index named as '%s' is currently staged in "
		        "shared memory. This rewrite will NOT update the staged segment. If "
		        "it was staged from these files, `mem` still attaches it, and it "
		        "keeps serving the old SA rate until you run `bwa-mem3 shm -d` and "
		        "re-stage.\n", prefix);
	}

	// Section offsets in the DISK layout (disk stride), from the shared layout
	// helper so the reader agrees bit-for-bit with the writer. The target-rate
	// layout gives the destination sample count. sentinel_index sits right after
	// the SA arrays.
	const Bwt2bitLayout disk_layout = fmi_bwt2bit_layout(ref_seq_len, (int)disk_sa_compx);
	const int64_t cp_occ_size = disk_layout.cp_occ_count;
	const int64_t disk_count  = disk_layout.sa_sample_count;
	const int64_t dst_count   = fmi_bwt2bit_layout(ref_seq_len, target_sa_compx).sa_sample_count;
	const int64_t off_ms   = disk_layout.off_ms_byte;
	const int64_t off_ls   = disk_layout.off_ls_word;
	const int64_t off_sent = disk_layout.off_sentinel;
	if (file_size < off_sent + (int64_t)sizeof(int64_t)) {
		fprintf(stderr, "[re-sa] %s: file too small for its declared layout "
		        "(corrupt?)\n", cp_path);
		close(fd);
		return 1;
	}

	// Borrow cp_occ from the page cache instead of copying it onto the heap: it
	// is read-only here and dominates the index size (~6.4 GB on hg38). cp_occ
	// sits at FMI_BWT2BIT_HDR_BYTES (mod 8 == 0) on a page-aligned map, so its
	// 8-byte-aligned int64 fields are safe to read in place.
	void *map = mmap(NULL, (size_t)file_size, PROT_READ, MAP_PRIVATE, fd, 0);
	if (map == MAP_FAILED) {
		fprintf(stderr, "[re-sa] mmap('%s', %lld bytes) failed: %s\n",
		        cp_path, (long long)file_size, strerror(errno));
		close(fd);
		return 1;
	}
	const uint8_t  *base    = (const uint8_t *)map;
	const CP_OCC   *cp_occ  = (const CP_OCC   *)(base + FMI_BWT2BIT_HDR_BYTES);
	const int8_t   *disk_ms = (const int8_t   *)(base + off_ms);   // int8: any alignment
	int64_t sentinel_index;
	memcpy(&sentinel_index, base + off_sent, sizeof(int64_t));
	if (sentinel_index < 0 || sentinel_index >= ref_seq_len) {
		fprintf(stderr, "[re-sa] %s: sentinel_index=%lld out of bounds\n",
		        cp_path, (long long)sentinel_index);
		munmap(map, (size_t)file_size);
		close(fd);
		return 1;
	}

	// sa_ls_word is uint32 but its file offset follows the odd-length sa_ms
	// array, so base+off_ls is not guaranteed 4-byte aligned — reading uint32
	// through it in place is UB (every other reader freads it into an aligned
	// buffer). Copy it into an aligned heap buffer; cp_occ stays borrowed.
	uint32_t *disk_ls = (uint32_t *)malloc((size_t)disk_count * sizeof(uint32_t));
	int8_t   *dst_ms  = (int8_t   *)malloc((size_t)dst_count  * sizeof(int8_t));
	uint32_t *dst_ls  = (uint32_t *)malloc((size_t)dst_count  * sizeof(uint32_t));
	if (!disk_ls || !dst_ms || !dst_ls) {
		fprintf(stderr, "[re-sa] out of memory sizing SA resample buffers\n");
		free(disk_ls); free(dst_ms); free(dst_ls);
		munmap(map, (size_t)file_size);
		close(fd);
		return 1;
	}
	memcpy(disk_ls, base + off_ls, (size_t)disk_count * sizeof(uint32_t));

	const bool densify = (target_sa_compx < disk_sa_compx);
	struct timespec t0, t1;
	clock_gettime(CLOCK_MONOTONIC, &t0);
	if (densify) {
		// Recover each added sample by the resolver's own LF-walk against the disk
		// samples. densify_sa_into needs the +1-adjusted C[].
		fprintf(stderr, "[re-sa] densifying SA samples %lld -> %lld "
		        "(rate 1/%d -> 1/%d, %d thread%s); this can take a while for large "
		        "indices...\n",
		        (long long)disk_count, (long long)dst_count,
		        1 << (int)disk_sa_compx, 1 << target_sa_compx,
		        n_threads, n_threads == 1 ? "" : "s");
		int64_t count_adj[5];
		for (int i = 0; i < 5; ++i) count_adj[i] = count_raw[i] + 1;
		FMI_search fmi(prefix);
		if (!fmi.densify_sa_into(cp_occ, count_adj, ref_seq_len, sentinel_index,
		                         disk_ms, disk_ls, disk_sa_compx,
		                         dst_ms, /*dst_hi=*/NULL, dst_ls, target_sa_compx, n_threads)) {
			fprintf(stderr, "[re-sa] ERROR: could not densify the SA samples of %s\n", cp_path);
			exit(EXIT_FAILURE);
		}
	} else {
		// Coarsen: every target-sampled row is also a disk-sampled row (both
		// periods divide 64 and target > disk), so decimate the disk table --
		// row = j << target, disk index = row >> disk = j << (target - disk).
		// Serial: this is a memory-bandwidth-bound gather that gains nothing from
		// threads, so -t is (as documented) ignored here.
		const int shift = target_sa_compx - (int)disk_sa_compx;
		for (int64_t j = 0; j < dst_count; ++j) {
			int64_t s = j << shift;
			dst_ms[j] = disk_ms[s];
			dst_ls[j] = disk_ls[s];
		}
	}
	clock_gettime(CLOCK_MONOTONIC, &t1);
	const double fill_secs = (t1.tv_sec - t0.tv_sec)
	                       + (t1.tv_nsec - t0.tv_nsec) / 1e9;
	fprintf(stderr, "[re-sa] %s SA samples %lld -> %lld (rate 1/%d -> 1/%d) in %.1fs\n",
	        densify ? "densified" : "coarsened",
	        (long long)disk_count, (long long)dst_count,
	        1 << (int)disk_sa_compx, 1 << target_sa_compx, fill_secs);

	// cp_occ is copied through unchanged (it does not depend on the SA rate); the
	// writer reads it from the mmap and rewrites the file atomically (tmp+rename)
	// before we unmap.
	rewrite_fm_index_resampled_sa(cp_path, ref_seq_len, count_raw,
	                              cp_occ, cp_occ_size, dst_ms, dst_ls, dst_count,
	                              sentinel_index, target_sa_compx);

	free(disk_ls); free(dst_ms); free(dst_ls);
	munmap(map, (size_t)file_size);
	close(fd);
	fprintf(stderr, "[re-sa] wrote %s at SA rate 1/%d (shift %d)\n",
	        cp_path, 1 << target_sa_compx, target_sa_compx);
	return 0;
}

/* The whole index (packed reference, FM index and optional .0123) is built in a
 * scratch directory beside the output and moved into place only once every file
 * is written, so a build that fails for any reason (memory budget, empty
 * reference, full disk, bad --tmp-dir) leaves an existing index at <prefix>
 * untouched. pack_staging is that directory; the files are <dir>/pack plus one of
 * kStagedSuffixes. Removed on every return and exit(), including the err_fatal
 * exits inside the packer and the FM-index build (whose own temporaries are
 * removed by atexit hooks registered later, so they run first); a signal or an
 * abort() (an xassert failure) can leave it behind, and so does a failed install
 * move, on purpose (see bwa_idx_build).
 *
 * kStagedSuffixes is every file the build writes, in install order: the FM index
 * must stay last (bwa_idx_build removes the old one before the first move). The
 * cleanup unlinks the same list, so a file added here is both installed and
 * cleaned up. */
static std::string pack_staging;
static const char *const kStagedSuffixes[] = {".0123", ".pac", ".ann", ".amb", CP_FILENAME_SUFFIX};

static void pack_staging_cleanup(void)
{
	if (pack_staging.empty()) return;
	for (const char *suffix : kStagedSuffixes) unlink((pack_staging + kStagedBase + suffix).c_str());
	rmdir(pack_staging.c_str());
	pack_staging.clear();
}

int bwa_idx_build(const char *fa, const char *prefix, int emit_unpacked_ref, int sa_compx)
{
	clock_t t;
	int rc = 0;

	{ // nucleotide indexing
		// Refuse a prefix whose staged paths would not fit, before packing.
		if (strlen(prefix) + kStagedPathExtra >= PATH_MAX) {
			fprintf(stderr, "ERROR: output prefix too long: %s\n", prefix);
			return 1;
		}
		// The reference length that decides the budget is known only once the
		// FASTA has been read, so pack it into a staging directory beside the
		// output first. Same filesystem, so the moves below are renames.
		std::string pattern = std::string(prefix) + kStagingDirSuffix;
		std::vector<char> name(pattern.begin(), pattern.end());
		name.push_back('\0');
		if (!mkdtemp(name.data())) {
			fprintf(stderr, "ERROR: cannot create a staging directory beside %s: %s\n",
			        prefix, strerror(errno));
			return 1;
		}
		pack_staging = name.data();
		static bool registered = false;
		if (!registered) { atexit(pack_staging_cleanup); registered = true; }
		const std::string staged = pack_staging + kStagedBase;

		gzFile fp = xzopen(fa, "r");
		t = clock();
		fprintf(stderr, "[bwa_index] Pack FASTA...\n");
		int64_t l_pac = bns_fasta2bntseq(fp, staged.c_str());
		fprintf(stderr, "[bwa_index] Packed FASTA in %.2f sec\n", (float)(clock() - t) / CLOCKS_PER_SEC);
		err_gzclose(fp);

		// Reject an empty reference here, with a clear message, rather than in
		// the FM-index build.
		if (l_pac <= 0) {
			fprintf(stderr, "ERROR: malformed reference '%s': no bases to index\n", fa);
			pack_staging_cleanup();
			return 1;
		}
		{
			// The FM-index build reads <staged>.pac/.ann and writes <staged>.bwt.2bit.64
			// (and <staged>.0123); its scratch still goes to --tmp-dir/BWA_INDEX_TMPDIR.
			// It checks the memory budget before writing anything (libsais_build_fm_index).
			FMI_search *fmi = new FMI_search(staged.c_str());
			rc = fmi->build_index(emit_unpacked_ref, sa_compx);
			delete fmi;
			if (rc != 0) { pack_staging_cleanup(); return rc; }
		}
		// Install. Remove the old FM index first and move the new one in last, so an
		// interruption between the moves leaves <prefix> with no .bwt.2bit.64: an
		// index that refuses to load, never the old FM index beside the new packed
		// files (which, for a reference of the same length, loads and aligns against
		// the old text). The old index stays complete until this point.
		const std::string bwt = std::string(prefix) + CP_FILENAME_SUFFIX;
		if (unlink(bwt.c_str()) != 0 && errno != ENOENT) {
			fprintf(stderr, "ERROR: cannot remove %s: %s\n", bwt.c_str(), strerror(errno));
			pack_staging_cleanup();
			return 1;
		}
		for (const char *suffix : kStagedSuffixes) {
			if (!emit_unpacked_ref && !strcmp(suffix, ".0123")) continue;
			std::string from = staged + suffix, to = std::string(prefix) + suffix;
			if (rename(from.c_str(), to.c_str()) != 0) {
				fprintf(stderr, "ERROR: cannot move %s to %s: %s\n",
				        from.c_str(), to.c_str(), strerror(errno));
				// The old FM index is gone, so the staging directory now holds the
				// only copy of the new files not yet moved: keep it.
				fprintf(stderr, "ERROR: the index at %s is now incomplete (no %s) and will not load; "
				        "rebuild it with --force. The new files not yet moved are kept in %s; "
				        "remove that directory afterwards.\n",
				        prefix, CP_FILENAME_SUFFIX, pack_staging.c_str());
				pack_staging.clear();
				return 1;
			}
		}
		pack_staging_cleanup();
	}
	return rc;
}

static void tsa16_usage()
{
	fprintf(stderr, "Usage: bwa-mem3 tsa16 [-t INT] [--verify] [--no-write] <idxbase>\n");
	fprintf(stderr, "\n"
	        "Build <idxbase>.tsa16, the text-sampled suffix array that `mem --low-memory`\n"
	        "uses in place of the row samples of <idxbase>.bwt.2bit.64: every row whose\n"
	        "suffix-array value is a multiple of 16 (on hg38, about 1.8 GB in memory in\n"
	        "place of about 3.3 GB). It is built from the existing index by LF walks; the\n"
	        "index files are unchanged. The file is tied to its index (the checkpoints and\n"
	        "a hash of <idxbase>.pac), so a rebuilt index rejects a stale one; re-sa keeps\n"
	        "it valid. For a --meth index, run it on <idxbase>.meth as well (refused for a\n"
	        "seed index where a base occurs 2^32 times or more, as on a human genome).\n"
	        "`index --low-memory` builds it with the index.\n\n"
	        "  -t, --threads INT  worker threads [the host's CPU count]\n"
	        "      --verify       compare every row's suffix-array value against the row\n"
	        "                     samples before writing; exit 1 on any difference\n"
	        "      --no-write     build (and verify) only; with --verify, a check that\n"
	        "                     writes nothing\n"
	        "  -h, --help         print this help message and exit\n\n"
	        "The write is atomic (temp file + rename). A staged shared-memory copy of the\n"
	        "index must be dropped first (`bwa-mem3 shm -d`).\n");
}

int main_tsa16(int argc, char *argv[]) // the "tsa16" command
{
	int c, verify = 0, no_write = 0;
	const int n_cpu = bwa::detect_cpu_count();
	int n_threads = n_cpu > 0 ? n_cpu : 1;
	static struct option long_opts[] = {
		{"threads",  required_argument, 0, 't'},
		{"verify",   no_argument,       0, 1000},
		{"no-write", no_argument,       0, 1001},
		{"help",     no_argument,       0, 'h'},
		{0, 0, 0, 0}
	};
	while ((c = getopt_long(argc, argv, "t:h", long_opts, NULL)) >= 0) {
		if (c == 't') {
			char *end = NULL;
			errno = 0;
			long t = strtol(optarg, &end, 10);
			if (errno || end == optarg || *end != '\0' || t <= 0 || t > 4096) {
				fprintf(stderr, "[E::%s] -t expects a positive integer, got '%s'\n", __func__, optarg);
				return 1;
			}
			n_threads = (int)t;
		} else if (c == 1000) verify = 1;
		else if (c == 1001) no_write = 1;
		else if (c == 'h') { tsa16_usage(); return 0; }
		else { tsa16_usage(); return 1; }
	}
	if (optind + 1 != argc) { tsa16_usage(); return 1; }
	if (no_write && !verify)
		fprintf(stderr, "[W::%s] --no-write without --verify builds the samples and discards them\n", __func__);
	return tsa16_make(argv[optind], n_threads, verify != 0, !no_write);
}

/* Build `<prefix>.tsa16` from the index at prefix (bwa-mem3 tsa16, index --low-memory): load it in the compact
 * layout with its row samples, sample by text, optionally compare every row, write. 0 on success. */
static int tsa16_make(const char *prefix, int n_threads, bool verify, bool write)
{
	char path[PATH_MAX];
	if (!FMI_search::tsa_path(path, sizeof(path), prefix)) {
		fprintf(stderr, "[E::%s] index prefix too long\n", __func__);
		return 1;
	}
	/* A staged copy keeps the samples it was staged with: refuse, as the help says. The
	 * build itself always reads the disk (the paired counts alone are no staged layout). */
	if (tsa16_staged(__func__, prefix)) return 1;
	/* Before the multi-GB load: an index the paired counts cannot hold is refused here,
	 * with the reason (load_index would exit with a mem-oriented message). */
	const char *why = NULL;
	std::string advice;
	const int ok = FMI_search::tsa_index_ok(prefix, &why, &advice);
	if (ok != 0) {
		fprintf(stderr, "[E::%s] %s %s: %s%s%s\n", __func__, prefix,
		        ok > 0 ? "cannot have a text-sampled suffix array" : "is not a usable index", why,
		        advice.empty() ? "" : "; ", advice.c_str());
		fmi_suggest_convert_index(prefix);
		return 1;
	}
	/* The index files' identity before the load, which the file's header records:
	 * tsa_write refuses to publish if they change before it renames the file. */
	uint64_t want_fp = 0, want_ph = 0;
	errno = 0;
	if (write && !FMI_search::tsa_index_identity(prefix, n_threads, &want_fp, &want_ph)) {
		if (errno == ENOMEM)
			fprintf(stderr, "[E::%s] out of memory hashing the .pac of %s\n", __func__, prefix);
		else
			fprintf(stderr, "[E::%s] could not read the .bwt.2bit.64 or .pac of %s\n", __func__, prefix);
		return 1;
	}
	FMI_search fmi(prefix);
	fmi.set_paired_counts(true);   /* the compact layout's paired form, over the row samples */
	fmi.load_index(/*load_pac=*/false, n_threads, /*build_seed_jump=*/false);
	double t0 = realtime();
	const int64_t n = fmi.tsa_build(n_threads);
	xassert(n >= 0, "tsa16: tsa_index_ok passed an index tsa_build refuses");
	fprintf(stderr, "[M::%s] %lld rows of %lld sampled in %.1f s\n", __func__, (long long)n,
	        (long long)fmi.reference_seq_len, realtime() - t0);
	if (verify) {
		t0 = realtime();
		const int64_t bad = fmi.tsa_verify(n_threads);
		fprintf(stderr, "[M::%s] verify: %lld of %lld rows differ (%.1f s)\n", __func__, (long long)bad,
		        (long long)fmi.reference_seq_len, realtime() - t0);
		if (bad != 0) return 1;
	}
	if (write) {
		t0 = realtime();
		const int wrc = fmi.tsa_write(path, n_threads, want_fp, want_ph);
		if (wrc == -3) {
			fprintf(stderr, "[E::%s] the samples built from the index at %s are inconsistent (damaged "
			        "suffix-array samples in %s.bwt.2bit.64?); nothing was written to %s: rebuild the index\n",
			        __func__, prefix, prefix, path);
			return 1;
		}
		if (wrc == -2) {
			fprintf(stderr, "[E::%s] the index at %s changed while %s was built (rebuilt?); nothing was "
			        "written: run `bwa-mem3 tsa16 %s` again\n", __func__, prefix, path, prefix);
			return 1;
		}
		if (wrc != 0) {
			/* not every failure sets errno (the .bwt.2bit.64 fingerprint, the temporary's name) */
			fprintf(stderr, "[E::%s] writing %s failed: %s\n", __func__, path,
			        errno != 0 ? strerror(errno) : "could not read the index's .bwt.2bit.64 or .pac");
			return 1;
		}
		fprintf(stderr, "[M::%s] wrote %s in %.1f s\n", __func__, path, realtime() - t0);
	}
	return 0;
}
