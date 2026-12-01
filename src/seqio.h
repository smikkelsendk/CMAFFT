/* seqio: FASTA parsing and alignment output formats for cmafft.
 *
 * Derived from MAFFT's f2cl.c and io.c (Copyright (c) 2009 Kazutaka Katoh,
 * BSD license).  The output is byte-identical to `f2cl`.
 */
#ifndef CMAFFT_SEQIO_H
#define CMAFFT_SEQIO_H

#include <stddef.h>
#include <stdio.h>

typedef struct {
	int n;          /* number of sequences */
	char **name;    /* title lines without the leading '>' */
	char **seq;     /* residues (and gaps), NUL terminated */
} seqset;

enum out_format { OUT_FASTA, OUT_CLUSTAL, OUT_PHYLIP };

typedef struct {
	enum out_format format;
	int linelength;        /* FASTA line width, -1 = unwrapped */
	int namelength;        /* clustal/phylip name width, -1 = default */
	const char *comment;   /* clustal header comment (strategy name) */
	int extendedalphabet;  /* --text: '*' marks only for identical columns */
	const int *order;      /* output order (NULL = input order) */
} out_options;

void seqset_free( seqset *s );

/* Split FASTA text into records (titles cut to 254 characters); sequences
 * keep every byte except LF. */
int seqset_parse_raw( seqset *s, const char *text, size_t len );

/* Read FASTA the way readData_pointer_casepreserve does (replaceu,
 * restoreu, setdirection): titles <= 254 characters; LF, CR and blank
 * removed from sequence lines, case kept; '=', '<', '>' in a sequence are
 * an error (-1). */
int seqset_parse_casepreserve( seqset *s, const char *text, size_t len );

/* Parse aligner input the way the upstream stages do (readData_pointer):
 * keep letters, '-', '*' and '.', map '*' to '-', and upper-case protein /
 * lower-case nucleotide sequences.  *seqtype is 'd', 'p', or 0 to detect it
 * (more than 75% ACGTUN among letters => nucleotide). */
int seqset_parse_input( seqset *s, const char *text, size_t len, char *seqtype );

/* The sequence type detection of seqset_parse_input ('d' or 'p'). */
char seqset_guess_type( const seqset *s );

/* Write an alignment in one of MAFFT's output formats. */
void write_alignment( FILE *fp, const seqset *s, const out_options *o );

#endif
