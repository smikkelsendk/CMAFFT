/* sort: glibc's qsort (msort.c, msort_with_tmp), see sort.h.  The order of
 * comparisons and the tie rule (the left run wins when cmp <= 0) are what
 * make the result match; glibc's indirect variant for large elements sorts
 * pointers with the same comparisons, so it gives the same order. */
#include <stdlib.h>
#include <string.h>

#include "sort.h"

static void msort( char *b, size_t n, size_t size, int (*cmp)( const void *, const void * ), char *tmp )
{
	size_t n1, n2;
	char *b1, *b2, *t;
	if( n <= 1 ) return;
	n1 = n / 2;
	n2 = n - n1;
	b1 = b;
	b2 = b + n1 * size;
	msort( b1, n1, size, cmp, tmp );
	msort( b2, n2, size, cmp, tmp );
	t = tmp;
	while( n1 > 0 && n2 > 0 )
	{
		if( cmp( b1, b2 ) <= 0 )
		{
			memcpy( t, b1, size );
			b1 += size;
			n1--;
		}
		else
		{
			memcpy( t, b2, size );
			b2 += size;
			n2--;
		}
		t += size;
	}
	if( n1 > 0 ) memcpy( t, b1, n1 * size );
	memcpy( b, tmp, ( n - n2 ) * size );
}

void glibc_qsort( void *base, size_t n, size_t size, int (*cmp)( const void *, const void * ) )
{
	char *tmp;
	if( n <= 1 ) return;
	tmp = malloc( n * size );
	if( !tmp )
	{
		/* glibc falls back to an in-place sort here; never reached in
		 * practice, and the merge needs the buffer */
		abort();
	}
	msort( base, n, size, cmp, tmp );
	free( tmp );
}
