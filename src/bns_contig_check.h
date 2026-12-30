/* The records of a reference FASTA an index cannot hold, or `mem` could not write a valid SAM
 * header for: a contig longer than BNS_MAX_CONTIG_LEN, one with no bases (@SQ LN must be at least
 * 1), and one whose name repeats an earlier contig's (each name is one @SQ SN).
 *
 * Every index-time reader of the reference runs its own instance over all records, so they refuse
 * the same contigs with the same message: bns_fasta2bntseq, and the two `index --meth` readers
 * that run before an existing index is removed, the preflight and the seed FASTA writer. */
#ifndef BNS_CONTIG_CHECK_H
#define BNS_CONTIG_CHECK_H

#include <cstddef>
#include <string>
#include <unordered_set>
#include <zlib.h>

#include "bntseq.h"

class BnsContigCheck {
public:
	/* `meth`: the contigs also become the seed index's r<name> and f<name>, so names must differ
	 * within one character less than an index keeps. */
	explicit BnsContigCheck(bool meth = false) : name_max(BNS_MAX_NAME - (meth ? 1 : 0)) {}
	/* Whether the next record, with header `h` and `len` bases, can be indexed; false after
	 * printing why to stderr. Names are compared, and printed, as bns_restore reads them back
	 * from the .ann: an empty one is `(null)`, and a longer one keeps its first BNS_MAX_NAME
	 * characters. */
	bool ok(const bns_fasta_header_t &h, size_t len);

private:
	size_t name_max;
	std::unordered_set<std::string> names;
};

/* Whether zlib has reported an error on `fp`. A gzip stream cut off inside a header line gives
 * kseq a last record with part of a name and no bases: the readers ask this before they call a
 * record empty, so that they report the damaged stream instead. */
static inline bool bns_gz_failed(gzFile fp)
{
	int ze;
	gzerror(fp, &ze);
	return ze != Z_OK && ze != Z_STREAM_END;
}

#endif /* BNS_CONTIG_CHECK_H */
