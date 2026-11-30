/* Upper-triangular distance matrix: m[i][j-i] holds d(i,j) for j >= i. */
#ifndef CMAFFT_HALFMTX_H
#define CMAFFT_HALFMTX_H

double **halfmtx_alloc( int n );
void halfmtx_free( double **m, int n );

#endif
