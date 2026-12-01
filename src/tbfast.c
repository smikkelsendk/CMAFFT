/* tbfast: progressive alignment with pairwise constraints.
 *
 * Port of the L/G/E-INS path of MAFFT's tbfast.c (main() and treebase()):
 * all-pairs alignment (pairwise.c), UPGMA-like guide tree from the
 * pairwise distances, sequence weights, constraint importances
 * (calcimportance_half), and merging along the tree with the constrained
 * profile aligner (A__align with impmtx).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "tbfast.h"
#include "tree.h"
#include "halfmtx.h"
#include "dpalign.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void tbfast_opts_default( tbfast_opts *o )
{
	pairwise_opts_default( &o->pair );
	o->outgap = 1;
	o->unweighted = 0;
	o->sueff = 0.1;
	o->minimumweight = 0.00001;
	o->fastathreshold = 2.7;
	o->legacygapcost = 0;
	o->outputhat23 = 0;
}

/* fastconjuction_noname */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff, double mineff,
                   double *oritotal )
{
	int k, m;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		m = members[k];
		mseq[k] = aseq[m];
		peff[k] = eff[m] < mineff ? mineff : eff[m];
		total += peff[k];
	}
	*oritotal = total;
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

/* treebase() with constraint == 2, alg 'A' */
static void merge_along_tree( const tbfast_opts *o, const scoring *sc, int nseq, char **aseq, int *alloclen,
                              const guide_step *steps, const double *eff, localhom **lh )
{
	dp_workspace *ws = dp_workspace_new();
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	double *effarr1 = xcalloc( nseq, sizeof( double ) );
	double *effarr2 = xcalloc( nseq, sizeof( double ) );
	double *zeros = xcalloc( nseq, sizeof( double ) );
	char **mseq1 = xcalloc( nseq, sizeof( char * ) );
	char **mseq2 = xcalloc( nseq, sizeof( char * ) );
	double ***cpmxhist = xcalloc( nseq, sizeof( double ** ) );
	localhom ***shrink = NULL;
	int **members = guide_tree_members( nseq, steps );
	lh_impmtx imp = { NULL, 0 };   /* Salignmm.c's impmtx */
	int l, i;

	if( lh )
	{
		shrink = xcalloc( nseq, sizeof( localhom ** ) );
		for( i=0; i<nseq; i++ ) shrink[i] = xcalloc( nseq, sizeof( localhom * ) );
		lh_calc_importance( nseq, eff, aseq, lh, *alloclen );
	}

	for( l=0; l<nseq-1; l++ )
	{
		const guide_step *st = steps + l;
		int m1 = st->member[0], m2 = st->member[1];
		int leaf0[2] = { m1, -1 }, leaf1[2] = { m2, -1 };
		const int *mem0 = st->child[0] == -1 ? leaf0 : members[st->child[0]];
		const int *mem1 = st->child[1] == -1 ? leaf1 : members[st->child[1]];
		int len1 = (int)strlen( aseq[m1] ), len2 = (int)strlen( aseq[m2] );
		int clus1, clus2;
		double orieff1, orieff2, dumdb = 0.0;
		dp_profile_args pa;

		if( *alloclen < len1 + len2 )
		{
			fprintf( stderr, "\nReallocating.." );
			*alloclen = ( len1 + len2 ) + 1000;
			for( i=0; i<nseq; i++ )
			{
				aseq[i] = realloc( aseq[i], *alloclen + 10 );
				if( !aseq[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			fprintf( stderr, "done. *alloclen = %d\n", *alloclen );
		}

		clus1 = gather( mem0, aseq, mseq1, effarr1, eff, o->minimumweight, &orieff1 );
		clus2 = gather( mem1, aseq, mseq2, effarr2, eff, o->minimumweight, &orieff2 );

		if( l < 1000 || l % 100 == 0 ) fprintf( stderr, "\rSTEP % 5d /%d ", l+1, nseq-1 );

		dp_profile_args_default( &pa, sc, dyn );
		pa.headgp = pa.tailgp = o->outgap;
		pa.firstmem = mem0[0];
		pa.calledbyfulltreebase = 1;
		pa.cpmxchild0 = st->child[0] == -1 ? NULL : cpmxhist + st->child[0];
		pa.cpmxchild1 = st->child[1] == -1 ? NULL : cpmxhist + st->child[1];
		pa.cpmxresult = cpmxhist + l;
		pa.orieff1 = orieff1;
		pa.orieff2 = orieff2;
		pa.legacygapcost = o->legacygapcost;

		if( lh )
		{
			int lgth1 = (int)strlen( mseq1[0] ), lgth2 = (int)strlen( mseq2[0] );
			lh_shrink( mem0, mem1, lh, shrink );
			lh_imp_reserve( &imp, lgth1, lgth2 );
			lh_fill_imp( imp.m, clus1, clus2, lgth1, lgth2, mseq1, mseq2, effarr1, effarr2, zeros, zeros,
			             shrink, mem0, mem1, o->fastathreshold );
			pa.imp = imp.m;
			pa.impmatch = &dumdb;
		}
		dp_align_profile( ws, sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen );
	}
	fprintf( stderr, "\ndone.\n" );

	dp_workspace_free( ws );
	for( l=0; l<nseq-1; l++ ) dp_profile_cache_free( cpmxhist[l] );
	free( cpmxhist );
	guide_tree_members_free( nseq, members );
	if( shrink )
	{
		for( i=0; i<nseq; i++ ) free( shrink[i] );
		free( shrink );
	}
	lh_imp_free( &imp );
	free( effarr1 );
	free( effarr2 );
	free( zeros );
	free( mseq1 );
	free( mseq2 );
}

static int check_alphabet( const scoring *sc, int nseq, char **seq )
{
	int i;
	for( i=0; i<nseq; i++ )
	{
		const unsigned char *p;
		for( p=(const unsigned char *)seq[i]; *p; p++ )
		{
			if( *p >= 0x80 || sc->amino_n[*p] == -1 )
			{
				fprintf( stderr, "Illegal character %c\n", *p );
				return -1;
			}
		}
	}
	return 0;
}

int tbfast_align( const tbfast_opts *o, const scoring *scpair, const scoring *sc, int nseq, char **seq,
                  char ***alnout, int **orderout, double ***hat2, localhom ***hat3 )
{
	int i, maxlen = 0, alloclen, constraint = o->fastathreshold >= 0.0001;
	double **dist, *eff;
	localhom **lh = NULL;
	guide_step *steps;
	char **bseq;
	int *order;

	*alnout = NULL;
	*orderout = NULL;
	*hat2 = NULL;
	*hat3 = NULL;
	for( i=0; i<nseq; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > maxlen ) maxlen = l;
	}

	if( nseq < 2 )
	{
		char **aln = xcalloc( nseq > 0 ? (size_t)nseq : 1, sizeof( char * ) );
		for( i=0; i<nseq; i++ )
		{
			const char *p;
			char *q;
			aln[i] = xcalloc( strlen( seq[i] ) + 1, 1 );
			for( p=seq[i], q=aln[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;
			*q = 0;
		}
		fprintf( stderr, "Warning: Only %d sequence found.\n", nseq );
		*alnout = aln;
		return 0;
	}
	if( check_alphabet( scpair, nseq, seq ) ) return -1;

	dist = halfmtx_alloc( nseq );
	if( constraint ) lh = lh_table_new( nseq );
	{
		pairwise_opts po = o->pair;
		po.store_localhom = constraint && po.store_localhom;
		pairwise_all( &po, scpair, nseq, seq, dist, lh );
	}
	if( lh )
	{
		lh_table_scale( lh, nseq, 600, 5.8 );
		if( o->outputhat23 )
		{
			fprintf( stderr, "Writing hat3 for iterative refinement\n" );
			*hat3 = lh_table_hat3_roundtrip( lh, nseq );
			*hat2 = halfmtx_hat2_roundtrip( dist, nseq );
		}
	}

	steps = xcalloc( (size_t)nseq - 1, sizeof( guide_step ) );
	order = xcalloc( nseq, sizeof( int ) );
	eff = xcalloc( nseq, sizeof( double ) );

	fprintf( stderr, "Constructing a UPGMA tree ... " );
	guide_tree_cluster( nseq, dist, o->sueff, steps );
	fprintf( stderr, "\ndone.\n\n" );
	halfmtx_free( dist, nseq );

	guide_tree_leaf_order( nseq, steps, order );
	if( o->unweighted )
		for( i=0; i<nseq; i++ ) eff[i] = 1.0;
	else
		guide_tree_weights( nseq, steps, eff );

	alloclen = maxlen*2+1;
	bseq = xcalloc( nseq, sizeof( char * ) );
	for( i=0; i<nseq; i++ )
	{
		const char *p;
		char *q;
		bseq[i] = xcalloc( alloclen + 10, 1 );
		for( p=seq[i], q=bseq[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;
		*q = 0;
	}

	fprintf( stderr, "Progressive alignment ... \n" );
	merge_along_tree( o, sc, nseq, bseq, &alloclen, steps, eff, lh );

	lh_table_free( lh, nseq );
	free( steps );
	free( eff );
	*alnout = bseq;
	*orderout = order;
	return 0;
}
