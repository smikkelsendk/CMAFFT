/* Upper-triangular distance matrix: m[i][j-i] holds d(i,j) for j >= i. */
#ifndef CMAFFT_HALFMTX_H
#define CMAFFT_HALFMTX_H

double **halfmtx_alloc( int n );
void halfmtx_free( double **m, int n );

/* The matrix as read back from MAFFT's hat2 file (3 decimals). */
double **halfmtx_hat2_roundtrip( double **m, int n );
/* Exit 1 if a distance does not fit upstream's 6-character hat2 field. */
void halfmtx_hat2_check( double **m, int n );

/* WriteHat2_part_pointer + readhat2_doublehalf_part_pointer: the
 * rectangular matrix m[i][j] (norg x nadd) written with "%#6.3f", a line
 * break after every 12th value and after each row, read back six
 * characters at a time.  Returns a new norg x nadd matrix (rows malloc'd). */
double **rectmtx_hat2_roundtrip( double **m, int norg, int nadd );

#endif
