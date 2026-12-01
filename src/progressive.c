/* progressive: FFT-NS / NW-NS progressive alignment.
 *
 * Port of the FFT-NS path of MAFFT's disttbfast.c (disttbfast() and
 * treebase()): 6-mer distances, guide tree, sequence weights, progressive
 * merging along the tree, and (for FFT-NS-2) a second round with distances
 * taken from the first alignment.
 *
 * Group-to-group alignment uses the global-free ports in dpalign.c,
 * fftalign.c and msalign.c.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "progressive.h"
#include "kmer.h"
#include "tree.h"
#include "halfmtx.h"
#include "dpalign.h"
#include "spscore.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void progressive_opts_default( progressive_opts *o )
{
	o->nguidetree = 2;
	o->use_fft = 1;
	o->force_fft = 0;
	o->sueff = 0.1;
	o->nevermemsave = 0;
	o->outgap = 0;
	o->unweighted = 0;
	o->legacygapcost = 0;
	o->nadd = 0;
	o->keeplength = 0;
}

static void strip_gaps( char *out, const char *in )
{
	for( ; *in; in++ ) if( *in != '-' ) *out++ = *in;
	*out = 0;
}

/* ---- distances from an alignment (msadistmtxthread) --------------------- */

static void msa_distances( const scoring *sc, int nseq, char **aln, const int *selfscore, double **mtx )
{
	int i, j;
	for( i=0; i<nseq-1; i++ )
	{
		double ssi = selfscore[i];
		if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i, nseq );
		for( j=i+1; j<nseq; j++ )
		{
			double ssj = selfscore[j], bunbo = ssi < ssj ? ssi : ssj, d;
			if( bunbo == 0.0 )
				d = 2.0;
			else
			{
				d = ( 1.0 - sp_pairscore( sc, aln[i], aln[j], sc->penalty_dist ) / bunbo ) * 2.0;
				if( d > 10 ) d = 10.0;
			}
			if( d < 0.0 )
			{
				fprintf( stderr, "WARNING: negative distance, iscoretmp = %f\n", d );
				d = 0.0;
			}
			mtx[i][j-i] = d;
		}
	}
}

/* ---- merging along the tree (treebase) --------------------------------- */

/* Group of sequences for one side of a merge: pointers into aseq and
 * normalised weights (fastconjuction_noname). */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff, double *oritotal )
{
	int k, m;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		mseq[k] = aseq[members[k]];
		peff[k] = eff[members[k]];
		total += peff[k];
	}
	*oritotal = total;
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

/* --add: which merges to do (disttbfast's mergeoralign).  'n': both sides
 * are already aligned, skip; '2': side 1 consists of added sequences only,
 * insert it into the alignment of side 0; 'w': both sides consist of added
 * sequences, an ordinary merge.  ('1' cannot occur: added sequences have
 * the highest numbers.) */
static void merge_plan( int nseq, int nadd, const guide_step *steps, int **members, char *mergeoralign )
{
	int l, k, j, side;
	for( l=0; l<nseq-1; l++ ) mergeoralign[l] = 'n';
	for( l=0; l<nseq-1; l++ )
	{
		const int *mem[2];
		int leaf[2][2], single[2], onlyadd[2];
		for( side=0; side<2; side++ )
		{
			leaf[side][0] = steps[l].member[side]; leaf[side][1] = -1;
			mem[side] = steps[l].child[side] == -1 ? leaf[side] : members[steps[l].child[side]];
			for( k=0; mem[side][k]>-1; k++ ) ;
			single[side] = ( k == 1 ) ? mem[side][0] : -1;
			for( k=0; mem[side][k]>-1; k++ ) if( mem[side][k] < nseq-nadd ) break;
			onlyadd[side] = ( mem[side][k] == -1 );   /* includemember( mem, addmem ) */
		}
		/* samemembern( mem, {j}, 1 ) for each added sequence j */
		for( j=nseq-nadd; j<nseq; j++ )
		{
			if( single[0] == j ) mergeoralign[l] = mergeoralign[l] != 'n' ? 'w' : '1';
			else if( single[1] == j ) mergeoralign[l] = mergeoralign[l] != 'n' ? 'w' : '2';
		}
		if( onlyadd[0] && onlyadd[1] ) mergeoralign[l] = 'w';
		else if( onlyadd[0] ) mergeoralign[l] = '1';
		else if( onlyadd[1] ) mergeoralign[l] = '2';
	}
}

static void merge_along_tree( const progressive_opts *o, const scoring *sc, int nseq, int *nlen,
                              char **aseq, int *alloclen, const guide_step *steps, const double *eff,
                              const char *mergeoralign )
{
	dp_workspace *ws = dp_workspace_new();
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	double *effarr1 = xcalloc( nseq, sizeof( double ) );
	double *effarr2 = xcalloc( nseq, sizeof( double ) );
	char **mseq1 = xcalloc( nseq, sizeof( char * ) );
	char **mseq2 = xcalloc( nseq, sizeof( char * ) );
	int *fftlog = xcalloc( nseq, sizeof( int ) );
	double ***cpmxhist = xcalloc( nseq, sizeof( double ** ) );
	int **members = guide_tree_members( nseq, steps );
	int memsave = 0;   /* switched on for the rest of this tree once a group gets very long */
	dp_fft_args fa;
	int l, i;
	int *gaplen = xcalloc( *alloclen+10, sizeof( int ) );
	int *gapmap = xcalloc( *alloclen+10, sizeof( int ) );
	int *alreadyaligned = xcalloc( nseq, sizeof( int ) );

	for( i=0; i<nseq; i++ ) alreadyaligned[i] = ( i < nseq - o->nadd );

	memset( &fa, 0, sizeof fa );
	fa.dyn = dyn;
	fa.outgap = o->outgap;
	fa.fftscore = 1;
	fa.legacygapcost = o->legacygapcost;

	for( l=0; l<nseq; l++ ) fftlog[l] = 1;

	for( l=0; l<nseq-1; l++ )
	{
		const guide_step *st = steps + l;
		int m1 = st->member[0], m2 = st->member[1];
		int leaf0[2] = { m1, -1 }, leaf1[2] = { m2, -1 };
		const int *mem0 = st->child[0] == -1 ? leaf0 : members[st->child[0]];
		const int *mem1 = st->child[1] == -1 ? leaf1 : members[st->child[1]];
		double ***cpmxchild0 = st->child[0] == -1 ? NULL : cpmxhist + st->child[0];
		double ***cpmxchild1 = st->child[1] == -1 ? NULL : cpmxhist + st->child[1];
		int len1, len2, len1nocommongap;
		int clus1, clus2, ffttry;
		double orieff1, orieff2;
		dp_profile_args pa;
		char moa = mergeoralign ? mergeoralign[l] : 'a';
		char gapchar = ( moa == '1' || moa == '2' ) ? '=' : '-';   /* newgapstr */

		if( moa == 'n' ) continue;

		len1 = (int)strlen( aseq[m1] );
		len2 = (int)strlen( aseq[m2] );
		if( *alloclen < len1 + len2 )
		{
			fprintf( stderr, "\nReallocating.." );
			*alloclen = ( len1 + len2 ) + 1000;
			for( i=0; i<nseq; i++ )
			{
				aseq[i] = realloc( aseq[i], *alloclen + 10 );
				if( !aseq[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			gaplen = realloc( gaplen, ( *alloclen + 10 ) * sizeof( int ) );
			gapmap = realloc( gapmap, ( *alloclen + 10 ) * sizeof( int ) );
			if( !gaplen || !gapmap ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			fprintf( stderr, "done. *alloclen = %d\n", *alloclen );
		}

		clus1 = gather( mem0, aseq, mseq1, effarr1, eff, &orieff1 );
		clus2 = gather( mem1, aseq, mseq2, effarr2, eff, &orieff2 );

		/* --add: the existing alignment loses its all-gap columns for the
		 * merge; they are put back afterwards */
		len1nocommongap = len1;
		if( moa == '1' )
		{
			add_findcommongaps( clus2, mseq2, gapmap );
			add_commongappick( clus2, mseq2 );
		}
		else if( moa == '2' )
		{
			add_findcommongaps( clus1, mseq1, gapmap );
			add_commongappick( clus1, mseq1 );
			len1nocommongap = (int)strlen( mseq1[0] );
		}

		if( l < 500 || l % 100 == 0 ) fprintf( stderr, "\rSTEP % 5d / %d ", l+1, nseq-1 );

		if( !o->nevermemsave && !memsave && ( len1 > 30000 || len2 > 30000 ) )
		{
			fprintf( stderr, "\nlen1=%d, len2=%d, Switching to the memsave mode.\n", len1, len2 );
			memsave = 1;
		}

		dp_profile_args_default( &pa, sc, dyn );
		pa.headgp = pa.tailgp = o->outgap;
		pa.firstmem = mem0[0];
		pa.calledbyfulltreebase = 1;
		pa.cpmxchild0 = cpmxchild0;
		pa.cpmxchild1 = cpmxchild1;
		pa.cpmxresult = cpmxhist + l;
		pa.orieff1 = orieff1;
		pa.orieff2 = orieff2;
		pa.legacygapcost = o->legacygapcost;
		pa.gapchar = gapchar;
		fa.gapchar = gapchar;

		ffttry = ( nlen[m1] > clus1 && nlen[m2] > clus2 );
		if( o->force_fft || ( o->use_fft && ffttry ) )
		{
			if( l < 500 || l % 100 == 0 ) fprintf( stderr, " f\b\b" );
			if( memsave )
				dp_falign_long( ws, sc, &fa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen, fftlog+m1 );
			else
				dp_falign( ws, sc, &fa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen, fftlog+m1 );
		}
		else
		{
			if( l < 500 || l % 100 == 0 ) fprintf( stderr, " d\b\b" );
			fftlog[m1] = 0;
			if( memsave )
				dp_align_profile_memsave( sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen );
			else if( clus1 == 1 && clus2 == 1 )
				dp_align11( ws, sc, dyn, mseq1[0], mseq2[0], *alloclen, o->outgap, o->outgap, gapchar );
			else
				dp_align_profile( ws, sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen );
		}
		nlen[m1] = 0.5 * ( nlen[m1] + nlen[m2] );

		if( moa == '1' )
		{
			fprintf( stderr, "Check source!!!\n" );
			exit( 1 );
		}
		if( moa == '2' )
		{
			int gapmaplen = (int)strlen( mseq1[0] ) - len1nocommongap + len1, m;
			add_adjustgapmap( gapmaplen, gapmap, mseq1[0] );
			add_restorecommongaps( nseq, nseq-(clus1+clus2), aseq, mem0, mem1, gapmap, *alloclen, '-' );
			add_findnewgaps( clus1, 0, mseq1, gaplen );
			add_insertnewgaps( ws, sc, nseq, alreadyaligned, aseq, mem0, mem1, gaplen, gapmap, *alloclen,
			                   memsave ? 'M' : 'A', '-', o->legacygapcost );
			add_eq2dash( mseq1, clus1 );
			add_eq2dash( mseq2, clus2 );
			for( i=0; (m=mem1[i])>-1; i++ ) alreadyaligned[m] = 1;
		}
	}

	free( gaplen );
	free( gapmap );
	free( alreadyaligned );
	dp_workspace_free( ws );
	for( l=0; l<nseq-1; l++ ) dp_profile_cache_free( cpmxhist[l] );
	free( cpmxhist );
	guide_tree_members_free( nseq, members );
	free( effarr1 );
	free( effarr2 );
	free( mseq1 );
	free( mseq2 );
	free( fftlog );
}

/* ---- driver ------------------------------------------------------------- */

int progressive_align( const progressive_opts *o, const scoring *sc, int nseq, char **seq,
                       char ***alnout, int **orderout, add_gappos ***deletelist )
{
	int i, iguidetree, maxlen = 0, alloclen, nunknown, nadd = o->nadd, norg = nseq - o->nadd;
	int *nlen, *order, *selfscore = NULL;
	double **mtx, *eff;
	char **bseq = NULL, *mergeoralign = NULL, *originalgaps = NULL;
	guide_step *steps;

	if( deletelist ) *deletelist = NULL;
	*alnout = NULL;
	*orderout = NULL;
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
			aln[i] = xcalloc( strlen( seq[i] ) + 1, 1 );
			strip_gaps( aln[i], seq[i] );
		}
		fprintf( stderr, "Warning: Only %d sequence found.\n", nseq );
		*alnout = aln;
		return 0;
	}

	if( scoring_check_alphabet( sc, nseq, seq ) ) return -1;


	nlen = xcalloc( nseq, sizeof( int ) );
	for( i=0; i<nseq; i++ ) nlen[i] = (int)strlen( seq[i] );

	fprintf( stderr, "\n\nMaking a distance matrix ..\n" );
	mtx = kmer_distance_matrix( sc, nseq, seq, &nunknown );
	if( nunknown ) fprintf( stderr, "\nThere are %d ambiguous characters.\n", nunknown );

	if( nadd )
	{
		for( i=0; i<norg; i++ )
			if( strlen( seq[i] ) != strlen( seq[0] ) )
			{
				fprintf( stderr, "#################################################################################\n" );
				fprintf( stderr, "# ERROR!\n" );
				fprintf( stderr, "# The original %d sequences must be aligned\n", norg );
				fprintf( stderr, "# alignmentlength = %d, but strlen(seq[%d])=%d\n", (int)strlen( seq[0] ), i, (int)strlen( seq[i] ) );
				fprintf( stderr, "#################################################################################\n" );
				halfmtx_free( mtx, nseq );
				free( nlen );
				return -1;
			}
		if( o->keeplength )
		{
			originalgaps = xcalloc( maxlen+1, 1 );
			add_recordoriginalgaps( originalgaps, norg, seq );
		}
		mergeoralign = xcalloc( nseq, 1 );
	}

	steps = xcalloc( (size_t)nseq - 1, sizeof( guide_step ) );
	order = xcalloc( nseq, sizeof( int ) );
	eff = xcalloc( nseq, sizeof( double ) );

	for( iguidetree=0; iguidetree<o->nguidetree; iguidetree++ )
	{
		int calcpairdists = ( iguidetree != o->nguidetree - 1 );

		fprintf( stderr, "Constructing a UPGMA tree (efffree=%d) ... ", !calcpairdists );
		guide_tree_cluster( nseq, mtx, o->sueff, steps );
		fprintf( stderr, "\ndone.\n\n" );
		if( !calcpairdists ) { halfmtx_free( mtx, nseq ); mtx = NULL; }

		guide_tree_leaf_order( nseq, steps, order );
		if( o->unweighted )
			for( i=0; i<nseq; i++ ) eff[i] = 1.0;
		else
			guide_tree_weights( nseq, steps, eff );

		alloclen = maxlen*2+1;
		bseq = xcalloc( nseq, sizeof( char * ) );
		for( i=0; i<nseq; i++ ) bseq[i] = xcalloc( alloclen + 10, 1 );
		if( nadd )
		{
			int **members = guide_tree_members( nseq, steps );
			merge_plan( nseq, nadd, steps, members, mergeoralign );
			guide_tree_members_free( nseq, members );
			for( i=norg; i<nseq; i++ ) strip_gaps( bseq[i], seq[i] );
			add_commongappick( norg, seq );   /* in place, as upstream */
			for( i=0; i<norg; i++ ) strcpy( bseq[i], seq[i] );
		}
		else
			for( i=0; i<nseq; i++ ) strip_gaps( bseq[i], seq[i] );
		if( calcpairdists )
		{
			selfscore = xcalloc( nseq, sizeof( int ) );
			for( i=0; i<nseq; i++ ) selfscore[i] = (int)sp_pairscore( sc, seq[i], seq[i], sc->penalty_dist );
		}

		fprintf( stderr, "Progressive alignment %d/%d... \n", iguidetree+1, o->nguidetree );
		merge_along_tree( o, sc, nseq, nlen, bseq, &alloclen, steps, eff, mergeoralign );
		fprintf( stderr, "\ndone.\n\n" );

		if( calcpairdists )
		{
			fprintf( stderr, "Making a distance matrix from msa.. \n" );
			msa_distances( sc, nseq, bseq, selfscore, mtx );
			fprintf( stderr, "\ndone.\n\n" );
			free( selfscore ); selfscore = NULL;
			for( i=0; i<nseq; i++ ) free( bseq[i] );
			free( bseq ); bseq = NULL;
		}
	}

	if( o->keeplength && nadd )
	{
		/* deletenewinsertions_whole, then restoreoriginalgaps */
		add_gappos **dl = xcalloc( nadd+1, sizeof( add_gappos * ) );
		int ndeleted;
		for( i=0; i<nadd; i++ )
		{
			dl[i] = xcalloc( 1, sizeof( add_gappos ) );
			dl[i][0].pos = -1;
		}
		ndeleted = add_deletenewinsertions_whole( norg, nadd, bseq, bseq+norg, dl );
		add_restoreoriginalgaps( nseq, bseq, originalgaps );
		if( ndeleted > 0 )
		{
			fprintf( stderr, "\nTo keep the alignment length, %d letters were DELETED.\n", ndeleted );
			fprintf( stderr, "To know the positions of deleted letters, rerun the same command with the --mapout option.\n" );
		}
		if( deletelist ) *deletelist = dl;
		else
		{
			for( i=0; i<nadd; i++ ) free( dl[i] );
			free( dl );
		}
	}

	free( originalgaps );
	free( mergeoralign );
	free( steps );
	free( eff );
	free( nlen );
	*alnout = bseq;
	*orderout = order;
	return 0;
}
