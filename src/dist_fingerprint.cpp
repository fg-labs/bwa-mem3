/* src/dist_fingerprint.cpp -- see dist_fingerprint.h. */
#include "dist_fingerprint.h"

#include <algorithm>
#include <cerrno>
#include <cinttypes>
#include <cstdio>
#include <cstring>

static std::string joined(std::vector<std::string> v, bool sort)
{
    if (sort) std::sort(v.begin(), v.end());
    std::string out;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0) out.push_back('\0');
        out += v[i];
    }
    return out;
}

dist_fingerprint_t dist_fingerprint_make_start(const dist_fingerprint_in_t &in)
{
    dist_fingerprint_t f;
    char b[64];
    f.add("version", in.version != NULL ? in.version : "");
    std::vector<std::string> args;
    for (int i = 0; i < in.argc; ++i) args.emplace_back(in.argv[i]);
    f.add("argv", joined(args, false));
    snprintf(b, sizeof(b), "%zu", sizeof(long));
    f.add("long_size", b);
    const uint32_t one = 1;
    unsigned char first;
    memcpy(&first, &one, 1);
    f.add("byte_order", first == 1 ? "little" : "big");
    f.add("environment", joined(in.environment, true));
    return f;
}

dist_fingerprint_t dist_fingerprint_make_run(const dist_fingerprint_in_t &in)
{
    dist_fingerprint_t f;
    char b[64];
    snprintf(b, sizeof(b), "%" PRId64, in.task_size);
    f.add("task_size", b);
    snprintf(b, sizeof(b), "0x%x", (unsigned)in.flag);
    f.add("flag", b);
    snprintf(b, sizeof(b), "%d", in.n_threads);
    f.add("threads", b);
    f.add("insert_size", in.insert_size);
    snprintf(b, sizeof(b), "%" PRIu64, in.header_len);
    f.add("header_length", b);
    snprintf(b, sizeof(b), "%016" PRIx64, in.header_hash);
    f.add("header_hash", b);
    snprintf(b, sizeof(b), "%016" PRIx64, in.index_hash);
    f.add("index_hash", b);
    snprintf(b, sizeof(b), "%016" PRIx64, in.seed_index_sample);
    f.add("seed_index_sample", b);
    return f;
}

std::string dist_insert_size_text(const mem_pestat_t *pes0)
{
    if (pes0 == NULL) return "none";
    std::string s;
    for (int r = 0; r < 4; ++r) {
        char b[160];
        snprintf(b, sizeof(b), "%s%d:%d-%d:%.17g:%.17g", r ? "," : "", pes0[r].failed, pes0[r].low, pes0[r].high,
                 pes0[r].avg, pes0[r].std);
        s += b;
    }
    return s;
}

static inline uint64_t mix(uint64_t h, uint64_t w)
{
    h = (h ^ w) * 0x9e3779b97f4a7c15ULL;
    return h ^ (h >> 29);
}

uint64_t dist_content_hash(uint64_t h, const void *data, size_t len)
{
    const unsigned char *p = (const unsigned char *)data;
    /* Four independent lanes, so the multiplies overlap. */
    uint64_t l[4] = {h ^ 0x243f6a8885a308d3ULL, h ^ 0x13198a2e03707344ULL, h ^ 0xa4093822299f31d0ULL,
                     h ^ 0x082efa98ec4e6c89ULL};
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        uint64_t w[4];
        memcpy(w, p + i, 32);
        for (int k = 0; k < 4; ++k) l[k] = mix(l[k], w[k]);
    }
    uint64_t t = 0;
    for (; i + 8 <= len; i += 8) {
        uint64_t w;
        memcpy(&w, p + i, 8);
        t = mix(t, w);
    }
    uint64_t last = 0;
    if (i < len) memcpy(&last, p + i, len - i);
    uint64_t out = mix(mix(mix(mix(l[0], l[1]), l[2]), l[3]), t);
    out = mix(out, last);
    return mix(out, (uint64_t)len);
}

static uint64_t hash_text(uint64_t h, const char *text)
{
    const uint64_t n = text != NULL ? strlen(text) : 0;
    h = dist_content_hash(h, &n, sizeof(n));
    return dist_content_hash(h, text, (size_t)n);
}

uint64_t dist_index_hash(const bntseq_t *bns, const uint8_t *pac, const alt_lift_t *lift)
{
    uint64_t h = 0;
    const int64_t head[4] = {bns->l_pac, bns->n_seqs, bns->n_holes, bns->seed};
    h = dist_content_hash(h, head, sizeof(head));
    for (int i = 0; i < bns->n_seqs; ++i) {
        const bntann1_t &ann = bns->anns[i];
        const int64_t a[5] = {ann.offset, ann.len, ann.n_ambs, ann.gi, ann.is_alt};
        h = dist_content_hash(h, a, sizeof(a));
        // A supplied -H header can hide names and ALT flags; -V uses anno.
        h = hash_text(h, ann.name);
        h = hash_text(h, ann.anno);
    }
    for (int i = 0; i < bns->n_holes; ++i) {
        const int64_t a[3] = {bns->ambs[i].offset, bns->ambs[i].len, bns->ambs[i].amb};
        h = dist_content_hash(h, a, sizeof(a));
    }
    if (pac != NULL && bns->l_pac > 0) h = dist_content_hash(h, pac, (size_t)(bns->l_pac / 4 + 1));
    // Hash the effective table after BED exclusion/first-retained selection,
    // not paths, addresses or skipped-line statistics. No other BED state is
    // consulted after loading. The per-op offsets (qoff/roff) are left out:
    // alt_lift_load computes them from the CIGAR and tpos hashed here.
    const int64_t state[2] = {lift != NULL, lift != NULL ? lift->n_seqs : 0};
    h = dist_content_hash(h, state, sizeof(state));
    if (lift != NULL) {
        for (int i = 0; i < lift->n_seqs; ++i) {
            const alt_lift1_t &a = lift->a[i];
            const int64_t target = a.trid;
            h = dist_content_hash(h, &target, sizeof(target));
            if (a.trid < 0) continue;
            const int64_t fields[5] = {a.rev, a.tpos, a.tlen, a.qlen, a.n_cigar};
            h = dist_content_hash(h, fields, sizeof(fields));
            h = dist_content_hash(h, a.cigar, (size_t)a.n_cigar * sizeof(*a.cigar));
        }
    }
    return h;
}

/* Each field as <name length> ':' <name> <value length> ':' <value>, lengths
 * in decimal. */
std::string dist_fingerprint_encode(const dist_fingerprint_t &f)
{
    std::string out;
    for (const auto &kv : f.fields) {
        out += std::to_string(kv.first.size()) + ":" + kv.first;
        out += std::to_string(kv.second.size()) + ":" + kv.second;
    }
    return out;
}

/* Read "<decimal>:" at *p, then that many bytes into *s. */
static int take(const char **p, const char *end, std::string *s)
{
    uint64_t n = 0;
    const char *q = *p;
    if (q == end || *q < '0' || *q > '9') return -1;
    while (q < end && *q >= '0' && *q <= '9') {
        if (n > (uint64_t)(end - *p)) return -1;   /* longer than the input: malformed */
        n = n * 10 + (uint64_t)(*q - '0');
        ++q;
    }
    if (q == end || *q != ':') return -1;
    ++q;
    if (n > (uint64_t)(end - q)) return -1;
    s->assign(q, (size_t)n);
    *p = q + n;
    return 0;
}

int dist_fingerprint_decode(const void *data, size_t len, dist_fingerprint_t *f)
{
    f->fields.clear();
    const char *p = (const char *)data, *end = p + len;
    while (p < end) {
        std::string name, value;
        if (take(&p, end, &name) != 0 || take(&p, end, &value) != 0) {
            f->fields.clear();
            return -1;
        }
        f->fields.emplace_back(std::move(name), std::move(value));
    }
    return 0;
}

/* A value as printable text from byte `from` ("..." before it when it is not
 * the start): NUL bytes as spaces, other bytes outside printable ASCII as
 * \xHH, cut after 120 bytes of text, so at most 126 bytes. */
static std::string show(const std::string &v, size_t from = 0)
{
    std::string out;
    const size_t limit = 120;
    if (from > v.size()) from = v.size();
    if (from > 0) out = "...";
    const size_t start = out.size();
    size_t i = from;
    for (; i < v.size(); ++i) {
        const unsigned char c = (unsigned char)v[i];
        char b[8];
        if (c == 0) {
            b[0] = ' ';
            b[1] = '\0';
        } else if (c < 0x20 || c >= 0x7f || c == '\\') {
            snprintf(b, sizeof(b), "\\x%02x", c);
        } else {
            b[0] = (char)c;
            b[1] = '\0';
        }
        if (out.size() - start + strlen(b) > limit) break;
        out += b;
    }
    if (i < v.size()) out += "...";
    return out;
}

/* The NUL-separated items of `v` (none when it is empty). */
static std::vector<std::string> items(const std::string &v)
{
    std::vector<std::string> out;
    if (v.empty()) return out;
    size_t b = 0;
    for (;;) {
        const size_t e = v.find('\0', b);
        out.push_back(v.substr(b, e == std::string::npos ? std::string::npos : e - b));
        if (e == std::string::npos) return out;
        b = e + 1;
    }
}

/* The width show() gives byte `c`. */
static size_t shown_width(unsigned char c)
{
    return c != 0 && (c < 0x20 || c >= 0x7f || c == '\\') ? 4 : 1;
}

/* "this process has <a>, rank 0 has <b>", both shown (show) from the same
 * byte: at most 40 characters of shown text before their first difference,
 * so the differing byte is within the 120 that show() keeps, on both sides,
 * however the bytes before it are escaped. */
static std::string show_both(const std::string &a, const std::string &b)
{
    size_t p = 0;
    while (p < a.size() && p < b.size() && a[p] == b[p]) ++p;
    size_t from = p, width = 0;
    while (from > 0 && width + shown_width((unsigned char)a[from - 1]) <= 40)
        width += shown_width((unsigned char)a[--from]);
    return "this process has " + show(a, from) + ", rank 0 has " + show(b, from);
}

/* How two different values of field `name` differ: by item for the fields
 * that are lists, then (as for any other field) from shortly before the first
 * differing byte. */
static std::string value_diff(const std::string &name, const std::string &a, const std::string &b)
{
    if (name == "argv" || name == "environment") {
        const std::vector<std::string> x = items(a), y = items(b);
        for (size_t k = 0; k < x.size() || k < y.size(); ++k) {
            if (k < x.size() && k < y.size() && x[k] == y[k]) continue;
            const std::string head = name + ": item " + std::to_string(k + 1) + ": ";
            if (k < x.size() && k < y.size()) return head + show_both(x[k], y[k]);
            return head + "this process has " + (k < x.size() ? show(x[k]) : std::string("nothing")) +
                   ", rank 0 has " + (k < y.size() ? show(y[k]) : std::string("nothing"));
        }
    }
    return name + ": " + show_both(a, b);
}

static std::string first_diff(const dist_fingerprint_t &mine, const dist_fingerprint_t &root)
{
    const size_t n = mine.fields.size() > root.fields.size() ? mine.fields.size() : root.fields.size();
    for (size_t i = 0; i < n; ++i) {
        if (i >= mine.fields.size())
            return root.fields[i].first + ": this process has no such field, rank 0 has " + show(root.fields[i].second);
        if (i >= root.fields.size())
            return mine.fields[i].first + ": this process has " + show(mine.fields[i].second) +
                   ", rank 0 has no such field";
        const auto &a = mine.fields[i], &b = root.fields[i];
        if (a.first != b.first)
            return "fields differ: this process has " + show(a.first) + " where rank 0 has " + show(b.first);
        if (a.second != b.second) return value_diff(a.first, a.second, b.second);
    }
    return "";
}

std::string dist_fingerprint_diff(const dist_fingerprint_t &mine, const dist_fingerprint_t &root)
{
    std::string d = first_diff(mine, root);
    /* Two shown values are at most 252 bytes; a long field name could still
     * make the line too long. */
    if (d.size() >= DIST_DIFF_MAX) d = d.substr(0, DIST_DIFF_MAX - 4) + "...";
    return d;
}

uint64_t dist_seed_index_sample(int64_t n_rows, int64_t sentinel, int64_t (*sa_at)(void *ctx, int64_t row), void *ctx,
                                const int64_t *counts)
{
    const int64_t head[2] = {n_rows, sentinel};
    uint64_t h = dist_content_hash(0, head, sizeof(head));
    if (counts != NULL) h = dist_content_hash(h, counts, 5 * sizeof(*counts));
    if (n_rows <= 0) return h;
    const int64_t n = n_rows < DIST_SEED_SAMPLE_ROWS ? n_rows : DIST_SEED_SAMPLE_ROWS;
    for (int64_t k = 0; k < n; ++k) {
        // Spread evenly, both ends included; k * (n_rows - 1) stays far below
        // INT64_MAX (n_rows is under 2^40).
        const int64_t row = n > 1 ? k * (n_rows - 1) / (n - 1) : 0;
        const int64_t a[2] = {row, sa_at(ctx, row)};
        h = dist_content_hash(h, a, sizeof(a));
    }
    return h;
}

int dist_seed_sa_resolve(int64_t n_rows, int64_t row,
                         int64_t (*step)(void *ctx, int64_t row, int64_t *value, int64_t *offset),
                         void *ctx, int64_t *value)
{
    if (n_rows <= 0 || row < 0 || row >= n_rows) return EINVAL;
    int64_t offset = 0, anchor = row, distance = 0, span = 1;
    // Brent's cycle check uses constant space. A valid LF walk visits no
    // row twice before reaching a sample, so n_rows calls always suffice.
    for (int64_t calls = 0; calls < n_rows; ++calls) {
        const int64_t rc = step(ctx, row, value, &offset);
        if (*value < 0 || *value >= n_rows || offset < 0 || offset >= n_rows) return EINVAL;
        if (rc == 1) return 0;
        if (rc != 0) return EINVAL;
        row = *value;
        if (row == anchor) return ELOOP;
        if (++distance == span) {
            anchor = row;
            distance = 0;
            span = span <= n_rows / 2 ? span * 2 : n_rows;
        }
    }
    return ELOOP;
}
