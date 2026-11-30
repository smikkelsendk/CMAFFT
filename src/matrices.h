/* Amino acid substitution data (BLOSUM, JTT, transmembrane PAM). */
#ifndef CMAFFT_MATRICES_H
#define CMAFFT_MATRICES_H

/* BLOSUM n (30, 45, 50, 62, 80, 90, 100; 0 = special) in 1/2-bit units and
 * background frequencies.  Returns -1 for an unknown n. */
int matrix_blosum( int n, double matrix[20][20], double freq[20] );

/* JTT (isTM = 0) or transmembrane (isTM = 1) relative substitution rates
 * and amino acid frequencies. */
void matrix_jtt( double rsr[20][20], double freq[20], int isTM );

#endif
