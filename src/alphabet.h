/* alphabet: --anysymbol / --preservecase (upstream replaceu + restoreu).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_ALPHABET_H
#define CMAFFT_ALPHABET_H

#include <stddef.h>
#include "seqio.h"
#include "add.h"

/* replaceu: FASTA text in which every title becomes "_os_<i>_oe_<title>"
 * and every residue outside the usual alphabet becomes 'X' (protein,
 * upper case) or 'n' (nucleotide, lower case).  seqtype is 'd', 'p' or 0
 * (detect as upstream does).  Returns a malloc'ed, NUL-terminated buffer. */
char *anysymbol_replace( const seqset *orig, char seqtype, size_t *outlen );

/* restoreu: put the original residues back into the aligned sequences and
 * strip the "_os_<i>_oe_" prefix from the titles; aln->seq[k] belongs to
 * orig->seq[i], i taken from its title (upstream's oripos).  deletelist (restoreu -Y, may be
 * NULL): residues deleted from the last added sequences by --keeplength,
 * one list per added sequence, NULL-terminated.  Returns 0, or -1 when the
 * alignment does not match the originals. */
int anysymbol_restore( seqset *aln, const seqset *orig, add_gappos **deletelist );

#endif
