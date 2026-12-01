/* direction: --adjustdirection / --adjustdirectionaccurately
 * (upstream makedirectionlist + setdirection).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_DIRECTION_H
#define CMAFFT_DIRECTION_H

#include <stddef.h>
#include "seqio.h"

/* makedirectionlist -F -C 0 -m -I nadd -t 0.00 -r <5000|100> -o a [-d]:
 * 'F' or 'R' for each sequence of the FASTA text.  accurate: local DP
 * scores (-d, 100 references) instead of shared 6-mers (5000 references).
 * The last nadd sequences are the added ones (--add*); then only they are
 * oriented, against the others.  Protein input: all 'F'.  Returns NULL
 * after an error message (unknown residue). */
char *direction_list( const char *text, size_t len, int nadd, int accurate, int nthreads );

/* setdirection: reverse-complement the 'R' sequences of s; with show_R
 * their titles get the prefix "_R_" (title cut to 253 characters first). */
void direction_apply( seqset *s, const char *dir, int show_R );

/* s as FASTA text (">title\nsequence\n"), malloc'ed. */
char *seqset_to_fasta( const seqset *s, size_t *len );

#endif
