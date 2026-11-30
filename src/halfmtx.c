#include "halfmtx.h"

#include <stdio.h>
#include <stdlib.h>

double **halfmtx_alloc( int n )
{
	int i;
	double **m = calloc( (size_t)n + 1, sizeof( double * ) );
	if( !m ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
	{
		m[i] = calloc( (size_t)( n - i ), sizeof( double ) );
		if( !m[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	}
	return m;
}

void halfmtx_free( double **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}
