#include "halfmtx.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

/* Upstream passes distances between its programs as text, "%#6.3f" read
 * back six characters at a time; a wider value (100 or more, or -10 or
 * less, e.g. from a positive --gep) shifts every value after it and the
 * next stage works on garbage.  cmafft stops there instead. */
#define HAT2_WIDE "\ncmafft: a distance (%g) does not fit MAFFT's distance table (6 characters);\n" \
                  "upstream MAFFT would continue on corrupted distances here.  Check the gap penalties (e.g. --gep).\n"

static void hat2_value_check( double v )
{
	char buf[64];
	if( snprintf( buf, sizeof buf, "%#6.3f", v ) > 6 )
	{
		fprintf( stderr, HAT2_WIDE, v );
		exit( 1 );
	}
}

void halfmtx_hat2_check( double **m, int n )
{
	int i, j;
	for( i=0; i<n; i++ )
		for( j=i+1; j<n; j++ )
			hat2_value_check( m[i][j-i] );
}

/* WriteFloatHat2_pointer_halfmtx + readhat2_pointer: values are written
 * with "%#6.3f", twelve per line and a line break after each row, and read
 * back six characters at a time (input_new); a value wider than six
 * characters would shift the ones after it, so cmafft exits 1 there. */
double **halfmtx_hat2_roundtrip( double **m, int n )
{
	double **r = halfmtx_alloc( n );
	size_t cap = 1024, len = 0, pos = 0;
	char *text = malloc( cap ), buf[64];
	int i, j, k;

	if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
		for( j=i+1; j<n; j++ )
		{
			int w = snprintf( buf, sizeof buf, "%#6.3f", m[i][j-i] ), ijsa = j-i;
			if( w > 6 ) hat2_value_check( m[i][j-i] );
			if( ijsa % 12 == 0 || ijsa == n-i-1 ) buf[w++] = '\n';
			if( len + w + 1 > cap )
			{
				cap = 2 * ( len + w + 1 );
				text = realloc( text, cap );
				if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			memcpy( text + len, buf, w );
			len += w;
		}
	for( i=0; i<n-1; i++ )
		for( j=i+1; j<n; j++ )
		{
			if( pos < len && text[pos] == '\n' ) pos++;
			for( k=0; k<6; k++ ) buf[k] = pos < len ? text[pos++] : 0;
			buf[6] = 0;
			r[i][j-i] = atof( buf );
		}
	free( text );
	return r;
}

double **rectmtx_hat2_roundtrip( double **m, int norg, int nadd )
{
	double **r = malloc( ( norg > 0 ? norg : 1 ) * sizeof( double * ) );
	size_t cap = 1024, len = 0, pos = 0;
	char *text = malloc( cap ), buf[64];
	int i, j, k;

	if( !text || !r ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<norg; i++ )
		for( j=0; j<nadd; j++ )
		{
			int w = snprintf( buf, sizeof buf, "%#6.3f", m[i][j] );
			if( w > 6 ) hat2_value_check( m[i][j] );
			if( (j+1) % 12 == 0 || j == nadd-1 ) buf[w++] = '\n';
			if( len + w + 1 > cap )
			{
				cap = 2 * ( len + w + 1 );
				text = realloc( text, cap );
				if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			memcpy( text + len, buf, w );
			len += w;
		}
	for( i=0; i<norg; i++ )
	{
		r[i] = calloc( nadd > 0 ? nadd : 1, sizeof( double ) );
		if( !r[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		for( j=0; j<nadd; j++ )
		{
			if( pos < len && text[pos] == '\n' ) pos++;
			for( k=0; k<6; k++ ) buf[k] = pos < len ? text[pos++] : 0;
			buf[6] = 0;
			r[i][j] = atof( buf );
		}
	}
	free( text );
	return r;
}
