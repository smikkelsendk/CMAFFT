/* Amino acid substitution data (BLOSUM, JTT, transmembrane PAM). */
#ifndef CMAFFT_MATRICES_H
#define CMAFFT_MATRICES_H

/* BLOSUM n (30, 45, 50, 62, 80, 90, 100; 0 = special) in 1/2-bit units and
 * background frequencies.  Returns -1 for an unknown n. */
int matrix_blosum( int n, double matrix[20][20], double freq[20] );

/* JTT (isTM = 0) or transmembrane (isTM = 1) relative substitution rates
 * and amino acid frequencies. */
void matrix_jtt( double rsr[20][20], double freq[20], int isTM );

/* User-defined matrix (--aamatrix; MAFFT's loadaamtx + BLOSUMmtx(-1)):
 * text is the file after the script's tr '\r' '\n' | grep -v '^$'.  The
 * first non-'#' line names the 20 residues, then the lower triangle,
 * optionally "norescale" or "frequency f1 .. f20".  Fills the matrix in
 * ARNDCQEGHILKMFPSTWYV order, the frequencies (the given ones, normalised,
 * or BLOSUM's) and *rescale.  Returns -1 (message printed) on a format
 * error, where MAFFT exits with status 1. */
int matrix_user( const char *text, double matrix[20][20], double freq[20], int *rescale );

#endif
