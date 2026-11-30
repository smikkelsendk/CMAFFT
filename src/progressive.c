/* progressive: FFT-NS / NW-NS progressive alignment.
 *
 * Port of the FFT-NS path of MAFFT's disttbfast.c (disttbfast() and
 * treebase()): 6-mer distances, guide tree, sequence weights, progressive
 * merging along the tree, and (for FFT-NS-2) a second round with distances
 * taken from the first alignment.
 *
 * The group-to-group aligners (Falign, A__align, G__align11, MSalignmm)
 * are still the legacy implementations; they read the scoring setup from
 * the globals filled by scoring_export_legacy().
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "mltaln.h"   /* legacy kernels and their globals */
#include "progressive.h"
#include "kmer.h"
#include "tree.h"
#include "halfmtx.h"
#include "dpalign.h"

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
}

static void strip_gaps( char *out, const char *in )
{
	for( ; *in; in++ ) if( *in != '-' ) *out++ = *in;
	*out = 0;
}

/* ---- sum-of-pairs score of two aligned sequences (naivepairscore11) ---- */

static double pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal )
{
	size_t len = strlen( seq1 );
	char *s1 = xcalloc( len + 1, 1 ), *s2 = xcalloc( len + 1, 1 ), *p1, *p2, *r1 = s1, *r2 = s2;
	double vali = 0.0;

	/* drop columns that are gaps in both (commongappickpair) */
	for( ; *seq1; seq1++, seq2++ )
	{
		if( *seq1 == '-' && *seq2 == '-' ) continue;
		*r1++ = *seq1;
		*r2++ = *seq2;
	}
	*r1 = *r2 = 0;

	p1 = s1; p2 = s2;
	while( *p1 )
	{
		if( *p1 == '-' )
		{
			vali += (double)penal;
			while( *p1 == '-' ) { p1++; p2++; }
			continue;
		}
		if( *p2 == '-' )
		{
			vali += (double)penal;
			while( *p2 == '-' ) { p1++; p2++; }
			continue;
		}
		vali += (double)sc->amino_dis[(unsigned char)*p1++][(unsigned char)*p2++];
	}
	free( s1 );
	free( s2 );
	return vali;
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
				d = ( 1.0 - pairscore( sc, aln[i], aln[j], sc->penalty_dist ) / bunbo ) * 2.0;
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

static void kernel_cleanup( void )
{
	/* the legacy aligners keep buffers and "previous call" state in statics */
	Falign( NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, 0, NULL, NULL, 0, NULL );
	Falign_udpari_long( NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, 0, NULL );
	Falign_givenanchors( NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, 0, NULL );
	A__align( NULL, 0, 0, NULL, NULL, NULL, NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, 0, 0, -1, -1, NULL, NULL, NULL, 0.0, 0.0 );
	D__align( NULL,  NULL, NULL, NULL, NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, 0, 0 );
	G__align11( NULL, NULL, NULL, 0, 0, 0 );
}

/* Group of sequences for one side of a merge: pointers into aseq and
 * normalised weights (fastconjuction_noname). */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff, double *oritotal )
{
	int k;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		mseq[k] = aseq[members[k]];
		peff[k] = eff[members[k]];
		total += peff[k];
	}
	*oritotal = total;
	for( int m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

static void merge_along_tree( const progressive_opts *o, const scoring *sc, int nseq, int *nlen,
                              char **aseq, int *alloclen, const guide_step *steps, const double *eff )
{
	dp_workspace *ws = dp_workspace_new();
	double *effarr1 = xcalloc( nseq, sizeof( double ) );
	double *effarr2 = xcalloc( nseq, sizeof( double ) );
	char **mseq1 = xcalloc( nseq, sizeof( char * ) );
	char **mseq2 = xcalloc( nseq, sizeof( char * ) );
	int *fftlog = xcalloc( nseq, sizeof( int ) );
	double ***cpmxhist = xcalloc( nseq, sizeof( double ** ) );
	int **members = guide_tree_members( nseq, steps );
	double **dynamicmtx = n_dis_consweight_multi;   /* legacy copy of sc->n_dis_consweight_multi */
	int l, i;

	newgapstr = "-";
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
		int len1 = (int)strlen( aseq[m1] ), len2 = (int)strlen( aseq[m2] );
		int clus1, clus2, ffttry;
		double orieff1, orieff2;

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

		clus1 = gather( mem0, aseq, mseq1, effarr1, eff, &orieff1 );
		clus2 = gather( mem1, aseq, mseq2, effarr2, eff, &orieff2 );

		if( l < 500 || l % 100 == 0 ) fprintf( stderr, "\rSTEP % 5d / %d ", l+1, nseq-1 );

		/* switch to the linear-memory aligner for very long sequences;
		 * the legacy kernels read the global 'alg' */
		if( !o->nevermemsave && alg != 'M' && ( len1 > 30000 || len2 > 30000 ) )
		{
			fprintf( stderr, "\nlen1=%d, len2=%d, Switching to the memsave mode.\n", len1, len2 );
			alg = 'M';
			if( commonIP ) FreeIntMtx( commonIP );
			commonIP = NULL;
			commonAlloc1 = 0;
			commonAlloc2 = 0;
		}

		ffttry = ( nlen[m1] > clus1 && nlen[m2] > clus2 );
		if( o->force_fft || ( o->use_fft && ffttry ) )
		{
			if( l < 500 || l % 100 == 0 ) fprintf( stderr, " f\b\b" );
			if( alg == 'M' )
				Falign_udpari_long( NULL, NULL, dynamicmtx, mseq1, mseq2, effarr1, effarr2, NULL, NULL, clus1, clus2, *alloclen, fftlog+m1 );
			else
			{
				dp_fft_args fa;
				memset( &fa, 0, sizeof fa );
				fa.dyn = (double (*)[26])sc->n_dis_consweight_multi;
				fa.outgap = o->outgap;
				fa.fftscore = 1;
				fa.legacygapcost = o->legacygapcost;
				dp_falign( ws, sc, &fa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen, fftlog+m1 );
			}
		}
		else
		{
			if( l < 500 || l % 100 == 0 ) fprintf( stderr, " d\b\b" );
			fftlog[m1] = 0;
			if( alg == 'M' )
				MSalignmm( dynamicmtx, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen, NULL, NULL, NULL, NULL, NULL, 0, NULL, o->outgap, o->outgap, cpmxchild0, cpmxchild1, cpmxhist+l, orieff1, orieff2 );
			else if( clus1 == 1 && clus2 == 1 )
				dp_align11( ws, sc, (double (*)[26])sc->n_dis_consweight_multi, mseq1[0], mseq2[0], *alloclen, o->outgap, o->outgap, '-' );
			else
			{
				dp_profile_args pa;
				dp_profile_args_default( &pa, sc, (double (*)[26])sc->n_dis_consweight_multi );
				pa.headgp = pa.tailgp = o->outgap;
				pa.firstmem = mem0[0];
				pa.calledbyfulltreebase = 1;
				pa.cpmxchild0 = cpmxchild0;
				pa.cpmxchild1 = cpmxchild1;
				pa.cpmxresult = cpmxhist + l;
				pa.orieff1 = orieff1;
				pa.orieff2 = orieff2;
				dp_align_profile( ws, sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, *alloclen );
			}
		}
		nlen[m1] = 0.5 * ( nlen[m1] + nlen[m2] );
	}
	kernel_cleanup();
	dp_workspace_free( ws );

	for( l=0; l<nseq-1; l++ ) if( cpmxhist[l] ) FreeDoubleMtx( cpmxhist[l] );
	free( cpmxhist );
	guide_tree_members_free( nseq, members );
	free( effarr1 );
	free( effarr2 );
	free( mseq1 );
	free( mseq2 );
	free( fftlog );
}

/* ---- driver ------------------------------------------------------------- */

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
				fprintf( stderr, "========================================================================= \n" );
				fprintf( stderr, "=== Alphabet '%c' is unknown.\n", *p );
				fprintf( stderr, "=== Please check site %d in sequence %d.\n", (int)( p - (const unsigned char *)seq[i] ) + 1, i+1 );
				fprintf( stderr, "=== To make an alignment that has unusual characters (U, @, #, etc), try\n" );
				fprintf( stderr, "=== %% mafft --anysymbol input > output\n" );
				fprintf( stderr, "========================================================================= \n" );
				fprintf( stderr, "Illegal character %c\n", *p );
				return -1;
			}
		}
	}
	return 0;
}

int progressive_align( const progressive_opts *o, const scoring *sc, int nseq, char **seq,
                       char ***alnout, int **orderout )
{
	int i, iguidetree, maxlen = 0, alloclen, nunknown;
	int *nlen, *order, *selfscore = NULL;
	char algbackup = alg;   /* legacy global, set by the stage options ('A') */
	double **mtx, *eff;
	char **bseq = NULL;
	guide_step *steps;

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

	if( check_alphabet( sc, nseq, seq ) ) return -1;

	/* the legacy kernels size some buffers from these globals */
	njob = nseq;
	nlenmax = maxlen;

	nlen = xcalloc( nseq, sizeof( int ) );
	for( i=0; i<nseq; i++ ) nlen[i] = (int)strlen( seq[i] );

	fprintf( stderr, "\n\nMaking a distance matrix ..\n" );
	mtx = kmer_distance_matrix( sc, nseq, seq, &nunknown );
	if( nunknown ) fprintf( stderr, "\nThere are %d ambiguous characters.\n", nunknown );

	steps = xcalloc( (size_t)nseq - 1, sizeof( guide_step ) );
	order = xcalloc( nseq, sizeof( int ) );
	eff = xcalloc( nseq, sizeof( double ) );

	for( iguidetree=0; iguidetree<o->nguidetree; iguidetree++ )
	{
		int calcpairdists = ( iguidetree != o->nguidetree - 1 );

		alg = algbackup;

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
		for( i=0; i<nseq; i++ )
		{
			bseq[i] = xcalloc( alloclen + 10, 1 );
			strip_gaps( bseq[i], seq[i] );
		}
		if( calcpairdists )
		{
			selfscore = xcalloc( nseq, sizeof( int ) );
			for( i=0; i<nseq; i++ ) selfscore[i] = (int)pairscore( sc, seq[i], seq[i], sc->penalty_dist );
		}

		fprintf( stderr, "Progressive alignment %d/%d... \n", iguidetree+1, o->nguidetree );
		merge_along_tree( o, sc, nseq, nlen, bseq, &alloclen, steps, eff );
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

	free( steps );
	free( eff );
	free( nlen );
	*alnout = bseq;
	*orderout = order;
	return 0;
}
