/* src/fastq_list.h -- the CSV manifest of `mem --fastq-list` (#1025): one row
 * per input, naming its FASTQ files and its read group.
 *
 * The first line that is not blank names the columns, in any order:
 *   Read1File    required
 *   Read2File    optional; empty or absent means the row has one file
 *   ReadGroup    an @RG line, as -R takes it, but with no line break, and no
 *                backslash left once its escapes are read
 *   RG<tag>      the value of one @RG tag, a letter then a letter or digit
 *                (RGID, RGSM, ...). It is literal, so it may not hold a tab, a
 *                carriage return or a backslash. An empty cell omits the tag,
 *                except RGID, which may not be empty
 * The read group is either ReadGroup, or RGID with any other RG<tag> columns.
 * Rows with one ID must have the same read group, written the same way.
 * None of these columns may be repeated. Any other column (Lane) is ignored,
 * unless its name starts with Read or RG in any case: that is an error, since a
 * misspelt Read2File would drop its mates.
 *
 * Blanks around a field are trimmed; a quoted field is taken as written, and
 * ends on its line. A path is used as it then stands, and only once in the
 * manifest; standard input (-), a `<command` and a URL (scheme://) are refused.
 * Two spellings of one file (a.fq and ./a.fq) are not detected. */

#ifndef BWAMEM3_FASTQ_LIST_H
#define BWAMEM3_FASTQ_LIST_H

#include <string>
#include <vector>

struct fastq_list_row_t {
    int         line;    /* where the row is in the manifest, from 1 */
    std::string read1;
    std::string read2;   /* empty: the row has one file */
    std::string rg_id;   /* 1 to 255 characters (BWA_RG_ID_SIZE) */
};

struct fastq_list_t {
    std::vector<fastq_list_row_t> rows;   /* in file order; never empty */
    /* The distinct @RG lines, in order of first appearance, with real tabs. Each
     * is one line and holds no backslash, so bwa_insert_header, which unescapes
     * what it is given, leaves it as it is. */
    std::vector<std::string> rg_lines;
    int n_samples = 0;   /* distinct SM values; a read group without one is not counted */
};

/* Read and check the manifest `fn`. Returns true and fills *list, or returns
 * false, leaves *list alone and sets *err to one line without a newline:
 * "<fn>:<line>: <reason>", or "<fn>: <reason>" when no line is at fault. Prints
 * nothing, and reads `fn` once from the start, so it may be a pipe. The
 * FASTQ files are neither opened nor looked up: whether they exist is the
 * caller's check. */
bool fastq_list_read(const char *fn, fastq_list_t *list, std::string *err);

#endif /* BWAMEM3_FASTQ_LIST_H */
