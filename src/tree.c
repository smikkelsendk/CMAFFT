/* tree: guide trees and sequence weights.
 *
 * Ports of fixed_musclesupg_double_realloc_nobk_halfmtx_memsave(),
 * topolorderz() and counteff_simple_double_nostatic_memsave() from MAFFT's
 * mltaln9.c.  Tie-breaking and floating point order follow upstream.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "tree.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define GETA3 0.001

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

typedef struct bchain {
	struct bchain *next, *prev;
	int pos;
} bchain;

/* nearest active cluster to pos */
static void setnearest( bchain *acpt, double **eff, double *mindisfrompt, int *nearestpt, int pos )
{
	int j, nearest = -1;
	double tmp, mindisfrom = 999.9;
	bchain *a;

	for( a=( acpt+pos )->next; a!=NULL; a=a->next )
	{
		j = a->pos;
		if( ( tmp = eff[pos][j-pos] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	for( a=acpt; a && a->pos!=pos; a=a->next )
	{
		j = a->pos;
		if( ( tmp = eff[j][pos-j] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	*mindisfrompt = mindisfrom;
	*nearestpt = nearest;
}

void guide_tree_cluster( int nseq, double **eff, double sueff, guide_step *steps )
{
	int i, k, im = -1, jm = -1, prevnode;
	int miniim, maxiim, minijm, maxijm;
	double sueff1 = 1 - sueff, sueff05 = sueff * 0.5;
	double *tmptmplen = xcalloc( nseq, sizeof( double ) );
	double *mindisfrom = xcalloc( nseq, sizeof( double ) );
	int *hist = xcalloc( nseq, sizeof( int ) );
	int *nearest = xcalloc( nseq, sizeof( int ) );
	bchain *ac = xcalloc( nseq, sizeof( bchain ) );
	bchain *a;

	for( i=0; i<nseq; i++ )
	{
		ac[i].next = ac+i+1;
		ac[i].prev = ac+i-1;
		ac[i].pos = i;
	}
	ac[nseq-1].next = NULL;

	for( i=0; i<nseq; i++ ) setnearest( ac, eff, mindisfrom+i, nearest+i, i );
	for( i=0; i<nseq; i++ ) hist[i] = -1;

	fprintf( stderr, "\n" );
	for( k=0; k<nseq-1; k++ )
	{
		double minscore = 999.9, eff0, eff1, tmp;
		guide_step *st = steps + k;

		if( k % 10 == 0 ) fprintf( stderr, "\r% 5d / %d", k, nseq );

		for( a=ac; a->next!=NULL; a=a->next )
		{
			i = a->pos;
			if( mindisfrom[i] < minscore )
			{
				im = i;
				minscore = mindisfrom[i];
			}
		}
		jm = nearest[im];
		if( jm < im )
		{
			i = jm; jm = im; im = i;
		}

		/* side 0 */
		prevnode = hist[im];
		st->child[0] = prevnode;
		if( prevnode == -1 )
			st->member[0] = im;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[0] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}
		/* side 1 */
		prevnode = hist[jm];
		st->child[1] = prevnode;
		if( prevnode == -1 )
			st->member[1] = jm;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[1] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}

		minscore *= 0.5;
		st->len[0] = ( minscore - tmptmplen[im] );
		st->len[1] = ( minscore - tmptmplen[jm] );
		st->distfromtip = minscore;
		tmptmplen[im] = minscore;
		hist[im] = k;

		mindisfrom[im] = 999.9;
		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( i == im || i == jm ) continue;
			if( i < im )
			{
				miniim = i; maxiim = im;
				minijm = i; maxijm = jm;
			}
			else if( i < jm )
			{
				miniim = im; maxiim = i;
				minijm = i; maxijm = jm;
			}
			else
			{
				miniim = im; maxiim = i;
				minijm = jm; maxijm = i;
			}
			eff0 = eff[miniim][maxiim-miniim];
			eff1 = eff[minijm][maxijm-minijm];
			tmp = eff[miniim][maxiim-miniim] = ( eff0 < eff1 ? eff0 : eff1 ) * sueff1 + ( eff0 + eff1 ) * sueff05;
			if( tmp < mindisfrom[i] )
			{
				mindisfrom[i] = tmp;
				nearest[i] = im;
			}
			if( tmp < mindisfrom[im] )
			{
				mindisfrom[im] = tmp;
				nearest[im] = i;
			}
			if( nearest[i] == jm ) nearest[i] = im;
		}

		/* remove jm from the active list */
		ac[jm].prev->next = ac[jm].next;
		if( ac[jm].next != NULL ) ac[jm].next->prev = ac[jm].prev;

		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( nearest[i] == im )
			{
				if( i < im ) { miniim = i; maxiim = im; }
				else         { miniim = im; maxiim = i; }
				if( eff[miniim][maxiim-miniim] > mindisfrom[i] )
					setnearest( ac, eff, mindisfrom+i, nearest+i, i );
			}
		}
	}

	free( tmptmplen );
	free( mindisfrom );
	free( hist );
	free( nearest );
	free( ac );
}

static int *leaf_order( const guide_step *steps, int pos, int *order )
{
	int k;
	for( k=0; k<2; k++ )
	{
		if( steps[pos].child[k] == -1 )
			*order++ = steps[pos].member[k];
		else
			order = leaf_order( steps, steps[pos].child[k], order );
	}
	return order;
}

void guide_tree_leaf_order( int n, const guide_step *steps, int *order )
{
	if( n < 2 ) { if( n == 1 ) order[0] = 0; return; }
	leaf_order( steps, n-2, order );
}

int **guide_tree_members( int n, const guide_step *steps )
{
	int k, s, **mem = xcalloc( n > 1 ? n-1 : 1, sizeof( int * ) );
	for( k=0; k<n-1; k++ )
	{
		int len[2], *side[2], leaf[2][2];
		for( s=0; s<2; s++ )
		{
			if( steps[k].child[s] == -1 )
			{
				leaf[s][0] = steps[k].member[s];
				leaf[s][1] = -1;
				side[s] = leaf[s];
				len[s] = 1;
			}
			else
			{
				side[s] = mem[steps[k].child[s]];
				for( len[s]=0; side[s][len[s]] != -1; len[s]++ ) ;
			}
		}
		mem[k] = xcalloc( len[0] + len[1] + 1, sizeof( int ) );
		memcpy( mem[k], side[0], len[0] * sizeof( int ) );
		memcpy( mem[k] + len[0], side[1], len[1] * sizeof( int ) );
		mem[k][len[0]+len[1]] = -1;
	}
	return mem;
}

void guide_tree_members_free( int n, int **members )
{
	int k;
	if( !members ) return;
	for( k=0; k<n-1; k++ ) free( members[k] );
	free( members );
}

void guide_tree_weights( int nseq, guide_step *steps, double *node )
{
	int i, j, s;
	double total, *rootnode, *eff;
	int **mem;

	rootnode = xcalloc( nseq, sizeof( double ) );
	eff = xcalloc( nseq, sizeof( double ) );

	for( i=0; i<nseq-1; i++ )
	{
		for( s=0; s<2; s++ )
			if( steps[i].len[s] < 0.0 )
			{
				fprintf( stderr, "WARNING: negative branch length %f, step %d-%d\n", steps[i].len[s], i, s );
				steps[i].len[s] = 0.0;
			}
	}
	for( i=0; i<nseq; i++ )
	{
		rootnode[i] = 0.0;
		eff[i] = 1.0;
	}

	mem = guide_tree_members( nseq, steps );
	for( i=0; i<nseq-1; i++ )
	{
		/* members of side 0 come first in mem[i], then side 1 */
		int n0;
		if( steps[i].child[0] == -1 ) n0 = 1;
		else for( n0=0; mem[steps[i].child[0]][n0] != -1; n0++ ) ;
		for( j=0; ( s = mem[i][j] ) > -1; j++ )
		{
			rootnode[s] += (double)steps[i].len[j < n0 ? 0 : 1] * eff[s];
			eff[s] *= 0.5;
		}
	}
	guide_tree_members_free( nseq, mem );

	for( i=0; i<nseq; i++ ) rootnode[i] += GETA3;
	total = 0.0;
	for( i=0; i<nseq; i++ ) total += rootnode[i];
	for( i=0; i<nseq; i++ ) node[i] = rootnode[i] / total;

	free( rootnode );
	free( eff );
}
