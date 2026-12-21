/* SPDX-License-Identifier: MIT */
/*
 * bwa_gen_cigar4's certified band (cigar_cert.cpp). Internal to the aligner; the unit-test hooks
 * over the same code are declared in bwa.h.
 */
#ifndef BWA_CIGAR_CERT_H
#define BWA_CIGAR_CERT_H

#include <stdint.h>

/* The certified band kc for the banded global alignment of query[0, qlen) against rseq[0, tlen)
 * over an M x M matrix (M = 5, or 7 for the --meth-context cpg alphabet; cigar_cert.cpp
 * instantiates only those two, so any other M fails to link): every band w >= kc gives the score
 * and CIGAR of any wider band; -1 when the bound does not apply. diag_ok (optional) is set to
 * whether, at equal lengths and kc > 0, the diagonal is provably the traceback anyway.
 * See cigar_cert.cpp. */
template <int M>
int bwa_cert_band(const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int qlen, const uint8_t *query,
                  int tlen, const uint8_t *rseq, bool *diag_ok);

#endif /* BWA_CIGAR_CERT_H */
