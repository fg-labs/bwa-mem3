/* fastq_list.cpp -- see fastq_list.h. Helpers return the reason a check failed,
 * or an empty string; fastq_list_read adds the file and line. */

#include "fastq_list.h"

#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#include <algorithm>
#include <map>
#include <set>
#include <utility>

#include "bwa.h"
#include "fastmap.h"

namespace {

const char *const BLANKS = " \t\r\n";   /* a line keeps its ending, so CRLF needs no care of its own */

/* The first character of `s` from `i` on that is not a blank, or its size. */
size_t skip_blanks(const std::string &s, size_t i) { return std::min(s.find_first_not_of(BLANKS, i), s.size()); }

/* Split a line into CSV fields: a quoted one as written, any other trimmed. */
std::string split_line(const std::string &line, std::vector<std::string> *fields)
{
    for (size_t i = 0;; ++i) {   /* ++i steps over the comma */
        std::string f;
        i = skip_blanks(line, i);
        if (i < line.size() && line[i] == '"') {
            for (++i;; ++i) {
                if (i == line.size()) return "a quoted field is not closed on its line";
                if (line[i] == '"' && line[++i] != '"') break;   /* line[size()] is a NUL */
                f += line[i];
            }
            i = skip_blanks(line, i);
            if (i < line.size() && line[i] != ',') return "text after a closing quote; write a quote as \"\"";
        } else {
            const size_t start = i;
            i = std::min(line.find(',', i), line.size());
            f = line.substr(start, i - start);
            f.erase(f.find_last_not_of(BLANKS) + 1);
        }
        fields->push_back(f);
        if (i == line.size()) return "";
    }
}

/* A manifest being read, one line at a time. */
struct parser_t {
    fastq_list_t list;
    int line_no = 0;                   /* of the line at fault; 0 when no line is */
    std::map<std::string, int> cols;   /* the columns used, by name */
    std::vector<int> rg_tags;          /* the RG<tag> ones: RGID first, the others in file order */
    std::vector<std::string> names;    /* of all columns; empty until the header is read */
    std::vector<std::string> row;      /* the current line's fields */
    std::map<std::string, int> paths;                            /* path -> line */
    std::map<std::string, std::pair<std::string, int> > groups;  /* ID -> read group as written, line */
    std::set<std::string> samples;

    std::string read_header();
    std::string check_path(const char *col, std::string *path);
    std::string read_group(std::string *id);
    std::string add_line(std::string line);
    std::string read(const char *fn);
};

std::string parser_t::read_header()
{
    names = row;
    for (int i = 0; i < (int) names.size(); ++i) {
        const std::string &name = names[i];
        const bool is_tag = name.size() == 4 && name.compare(0, 2, "RG") == 0 && isalpha((unsigned char) name[2])
                            && isalnum((unsigned char) name[3]);
        if (is_tag || name == "Read1File" || name == "Read2File" || name == "ReadGroup") {
            if (!cols.insert({name, i}).second) return "column '" + name + "' appears twice";
            if (is_tag) rg_tags.insert(name == "RGID" ? rg_tags.begin() : rg_tags.end(), i);
            continue;
        }
        const char *start = name.c_str() + skip_blanks(name, 0);
        if (strncasecmp(start, "Read", 4) == 0 || strncasecmp(start, "RG", 2) == 0)
            return "unknown column '" + name + "'; use Read1File, Read2File, ReadGroup, or RG and a two-character "
                   "tag (RGID, RGSM), or rename it";
    }
    if (!cols.count("Read1File")) return "no Read1File column";
    if (cols.count("ReadGroup") ? !rg_tags.empty() : !cols.count("RGID"))
        return "give the read group in a ReadGroup column, or in RGID and other RG columns, and not in both";
    return "";
}

/* Set *path to the cell of column `col`, which may be used once in the file. */
std::string parser_t::check_path(const char *col, std::string *path)
{
    *path = row[cols[col]];
    const std::string source = std::string(col) + " '" + *path + "'";
    if (!kopen_is_local_path(path->c_str()) || path->find("://") < path->find('/'))
        return source + " is standard input, a '<command' or a URL; give the path of a file";
    const auto ins = paths.insert({*path, line_no});
    return ins.second ? "" : source + " is already used on line " + std::to_string(ins.first->second);
}

/* Set *id to the row's read-group ID, and add its @RG line if it is new. */
std::string parser_t::read_group(std::string *id)
{
    const int main_col = rg_tags.empty() ? cols["ReadGroup"] : rg_tags[0];
    const std::string source = names[main_col] + " '" + row[main_col] + "'";
    std::string text = rg_tags.empty() ? row[main_col] : "@RG";
    for (int c : rg_tags) {
        if (row[c].find_first_of("\t\r\\") != std::string::npos)
            return names[c] + " '" + row[c] + "' has a tab, a carriage return or a backslash; remove it";
        if (!row[c].empty()) text += "\t" + names[c].substr(2) + ":" + row[c];
        else if (c == main_col) return "RGID is empty";
    }
    char id_buf[BWA_RG_ID_SIZE];
    const char *why = NULL;
    char *parsed = bwa_rg_parse(text.c_str(), id_buf, &why);
    if (parsed == NULL) {
        const std::string reason = why;
        return source + ": " + reason.substr(0, reason.find(" -- "));   /* what follows is advice about -R */
    }
    const std::string line = parsed;
    free(parsed);
    *id = id_buf;
    /* bwa_insert_header unescapes the line again, which could then change its ID
     * or merge two, and a line break could hide a second @RG. */
    if (line.find_first_of("\r\n\\") != std::string::npos)
        return source + " has a line break, or a backslash left after unescaping; remove it";

    const auto ins = groups.insert({*id, {text, line_no}});
    if (ins.second) {
        list.rg_lines.push_back(line);
        const size_t sm = line.find("\tSM:");
        if (sm != std::string::npos) samples.insert(line.substr(sm + 4, line.find('\t', sm + 4) - (sm + 4)));
    } else if (ins.first->second.first != text)
        /* Compared as written: -R drops an escape it does not know, so the IDs
         * run\1 and run\2 would otherwise be merged, both as "run". */
        return "read group ID '" + *id + "' is also that of line " + std::to_string(ins.first->second.second)
               + ", whose read group is written differently; make them the same or change one ID";
    return "";
}

std::string parser_t::add_line(std::string line)
{
    ++line_no;
    if (line_no == 1 && line.compare(0, 3, "\xef\xbb\xbf") == 0) line.erase(0, 3);   /* a UTF-8 byte-order mark */
    if (skip_blanks(line, 0) == line.size()) return "";
    /* A path or a read group is a C string later, and would be cut short here. */
    if (line.find('\0') != std::string::npos) return "the line has a NUL byte";
    row.clear();
    std::string why = split_line(line, &row);
    if (!why.empty()) return why;
    if (names.empty()) return read_header();
    if (row.size() != names.size())
        return "the row has " + std::to_string(row.size()) + " fields and the header has "
               + std::to_string(names.size());

    fastq_list_row_t r;
    r.line = line_no;
    if (row[cols["Read1File"]].empty()) return "Read1File is empty";
    if (!(why = check_path("Read1File", &r.read1)).empty()) return why;
    if (cols.count("Read2File") && !row[cols["Read2File"]].empty()
        && !(why = check_path("Read2File", &r.read2)).empty())
        return why;
    if (!(why = read_group(&r.rg_id)).empty()) return why;
    list.rows.push_back(r);
    return "";
}

/* Read all of `fn`, stopping at the first bad line, so that a FASTQ given by
 * mistake is refused at its first line, whatever its size. */
std::string parser_t::read(const char *fn)
{
    FILE *fp = fopen(fn, "rb");
    if (fp == NULL) return std::string("cannot open the file: ") + strerror(errno);
    std::string why;
    char *buf = NULL;
    size_t cap = 0;
    ssize_t n = 0;
    while (why.empty() && (n = getline(&buf, &cap, fp)) > 0) why = add_line(std::string(buf, n));
    if (why.empty()) {
        line_no = 0;
        if (ferror(fp) || !feof(fp)) why = std::string("cannot read the file: ") + strerror(errno);
        else if (names.empty()) why = "no line of column names";
        else if (list.rows.empty()) why = "no rows after the column names";
    }
    free(buf);
    fclose(fp);
    samples.erase("");
    list.n_samples = (int) samples.size();
    return why;
}

}  // namespace

bool fastq_list_read(const char *fn, fastq_list_t *list, std::string *err)
{
    parser_t parser;
    const std::string why = parser.read(fn);
    if (why.empty()) {
        *list = parser.list;
        return true;
    }
    *err = std::string(fn) + ":" + (parser.line_no ? std::to_string(parser.line_no) + ":" : "") + " " + why;
    return false;
}
