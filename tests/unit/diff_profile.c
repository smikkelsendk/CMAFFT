/* Differential test: dp_align_profile() vs. upstream A__align(), driven
 * through whole simulated progressive runs. */
#include "upstream_setup.h"
#include "../../src/dpalign.h"

#define MAXN 70
#define ALLOC 20000

static char *useq[MAXN], *nseq_[MAXN];
static int fails = 0, merges = 0, msmerges = 0;

/* mode: 0 cache (progressive), 1 no cache, 2 terminal-gap patterns,
 *       3 chain with profile reuse */
/* kern: 0 = A__align, 1 = MSalignmm, 2 = random mix per merge */
static void run( int t, int mode, int n, char nuc, int headgp, int tailgp, int legacy, double shift, int kern )
{
	scoring s;
	test_model m;
	dp_workspace *ws = dp_workspace_new();
	const char *alpha = nuc == 'd' ? "acgt" : "ARNDCQEGHILKMFPSTWYV";
	double eff[MAXN], ueff1[MAXN], ueff2[MAXN], neff1[MAXN], neff2[MAXN];
	int member[MAXN][MAXN], nmem[MAXN], node[MAXN], nnode = n, i, j, k, step;
	double **uhist[MAXN], **nhist[MAXN];
	char *um1[MAXN], *um2[MAXN], *nm1[MAXN], *nm2[MAXN];
	static char anc[3000], sg1[MAXN], sg2[MAXN], eg1[MAXN], eg2[MAXN];
	int len = kern ? rndint( 50, 700 ) : rndint( 5, t % 10 == 0 ? 600 : 150 );
	double total = 0.0;

	test_model_default( &m, nuc );
	m.shiftfactor = shift;
	if( t % 5 == 1 ) { m.gop = -2000; m.gep = -100; }
	setup_both( &m, &s, 0, NULL );
	legacygapcost = legacy;

	for( i=0; i<len; i++ ) anc[i] = alpha[rndint( 0, (int)strlen( alpha )-1 )];
	anc[len] = 0;
	for( i=0; i<n; i++ )
	{
		int l = 0;
		useq[i] = calloc( ALLOC, 1 );
		nseq_[i] = calloc( ALLOC, 1 );
		for( j=0; j<len; j++ )
		{
			double r = rnd01();
			if( r < 0.03 ) continue;
			if( r < 0.06 ) useq[i][l++] = alpha[rndint( 0, (int)strlen( alpha )-1 )];
			useq[i][l++] = rnd01() < 0.2 ? alpha[rndint( 0, (int)strlen( alpha )-1 )] : anc[j];
		}
		if( !l ) useq[i][l++] = alpha[0];
		strcpy( nseq_[i], useq[i] );
		eff[i] = 0.1 + rnd01();
		total += eff[i];
		member[i][0] = i; nmem[i] = 1; node[i] = -1;
	}
	for( i=0; i<n; i++ ) eff[i] /= total;
	for( i=0; i<MAXN; i++ ) uhist[i] = nhist[i] = NULL;

	for( step=0; nnode > 1; step++ )
	{
		/* pick two clusters (chain mode: always cluster 0 and the last) */
		int a = 0, b, c1, c2;
		double o1 = 0, o2 = 0, dum = 0.0, us, ns;
		dp_profile_args pa;
		if( mode == 3 ) b = nnode - 1;
		else { a = rndint( 0, nnode-1 ); do b = rndint( 0, nnode-1 ); while( b == a ); }
		c1 = nmem[a]; c2 = nmem[b];
		for( i=0; i<c1; i++ ) { k = member[a][i]; um1[i] = useq[k]; nm1[i] = nseq_[k]; ueff1[i] = neff1[i] = eff[k]; o1 += eff[k]; }
		for( i=0; i<c2; i++ ) { k = member[b][i]; um2[i] = useq[k]; nm2[i] = nseq_[k]; ueff2[i] = neff2[i] = eff[k]; o2 += eff[k]; }
		for( i=0; i<c1; i++ ) { ueff1[i] /= o1; neff1[i] /= o1; }
		for( i=0; i<c2; i++ ) { ueff2[i] /= o2; neff2[i] /= o2; }
		if( mode == 2 )
		{
			for( i=0; i<c1; i++ ) { sg1[i] = rnd01() < 0.3 ? '-' : 'o'; eg1[i] = rnd01() < 0.3 ? '-' : 'o'; }
			for( i=0; i<c2; i++ ) { sg2[i] = rnd01() < 0.3 ? '-' : 'o'; eg2[i] = rnd01() < 0.3 ? '-' : 'o'; }
		}

		dp_profile_args_default( &pa, &s, s.n_dis_consweight_multi );
		pa.headgp = headgp; pa.tailgp = tailgp; pa.legacygapcost = legacy;
		pa.firstmem = member[a][0];
		pa.calledbyfulltreebase = ( mode == 0 || mode == 3 );
		pa.orieff1 = o1; pa.orieff2 = o2;
		if( mode == 2 ) { pa.sgap1 = sg1; pa.sgap2 = sg2; pa.egap1 = eg1; pa.egap2 = eg2; }
		if( mode == 0 )
		{
			pa.cpmxchild0 = node[a] >= 0 ? &nhist[node[a]] : NULL;
			pa.cpmxchild1 = node[b] >= 0 ? &nhist[node[b]] : NULL;
			pa.cpmxresult = &nhist[step];
		}
		{
			int usems = kern == 1 || ( kern == 2 && rnd01() < 0.5 );
			if( usems && mode == 3 ) usems = 0;   /* MSalignmm has no profile reuse */
			if( usems )
			{
				us = MSalignmm( n_dis_consweight_multi, um1, um2, ueff1, ueff2, c1, c2, ALLOC,
				                mode == 2 ? sg1 : NULL, mode == 2 ? sg2 : NULL, mode == 2 ? eg1 : NULL, mode == 2 ? eg2 : NULL,
				                NULL, 0, NULL, headgp, tailgp,
				                mode == 0 && node[a] >= 0 ? &uhist[node[a]] : NULL,
				                mode == 0 && node[b] >= 0 ? &uhist[node[b]] : NULL,
				                mode == 0 ? &uhist[step] : NULL, o1, o2 );
				ns = dp_align_profile_memsave( &s, &pa, nm1, nm2, neff1, neff2, c1, c2, ALLOC );
				msmerges++;
			}
			else
			{
				us = A__align( n_dis_consweight_multi, penalty, penalty_ex, um1, um2, ueff1, ueff2, c1, c2, ALLOC, 0, &dum,
				               mode == 2 ? sg1 : NULL, mode == 2 ? sg2 : NULL, mode == 2 ? eg1 : NULL, mode == 2 ? eg2 : NULL,
				               NULL, 0, NULL, headgp, tailgp, member[a][0], pa.calledbyfulltreebase,
				               mode == 0 && node[a] >= 0 ? &uhist[node[a]] : NULL,
				               mode == 0 && node[b] >= 0 ? &uhist[node[b]] : NULL,
				               mode == 0 ? &uhist[step] : NULL, o1, o2 );
				ns = dp_align_profile( ws, &s, &pa, nm1, nm2, neff1, neff2, c1, c2, ALLOC );
			}
		}
		merges++;
		for( i=0; i<c1; i++ ) if( strcmp( um1[i], nm1[i] ) ) break;
		for( j=0; j<c2; j++ ) if( strcmp( um2[j], nm2[j] ) ) break;
		if( i < c1 || j < c2 || ( us != ns && !tailgp ) )
		{
			if( fails++ < 8 )
				fprintf( stderr, "MISMATCH t=%d mode=%d step=%d c1=%d c2=%d head=%d tail=%d legacy=%d warp=%d score %.17g vs %.17g\n  %s\n  %s\n",
				         t, mode, step, c1, c2, headgp, tailgp, legacy, s.trywarp, us, ns, i < c1 ? um1[i] : um2[j], i < c1 ? nm1[i] : nm2[j] );
			break;
		}
		/* merge b into a */
		for( i=0; i<c2; i++ ) member[a][nmem[a]++] = member[b][i];
		node[a] = step;
		for( i=b; i<nnode-1; i++ )
		{
			memcpy( member[i], member[i+1], sizeof member[i] );
			nmem[i] = nmem[i+1];
			node[i] = node[i+1];
		}
		nnode--;
	}
	A__align( NULL, 0, 0, NULL, NULL, NULL, NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, 0, 0, -1, -1, NULL, NULL, NULL, 0.0, 0.0 );
	for( i=0; i<MAXN; i++ ) { if( uhist[i] ) FreeDoubleMtx( uhist[i] ); dp_profile_cache_free( nhist[i] ); }
	for( i=0; i<n; i++ ) { free( useq[i] ); free( nseq_[i] ); }
	dp_workspace_free( ws );
	upstream_teardown();
}

int main( void )
{
	int t;
	for( t=0; t<600; t++ )
	{
		int mode = t % 4;
		int n = rndint( 2, t % 3 == 0 ? 65 : 30 );
		char nuc = t % 3 == 0 ? 'd' : 'p';
		int head = rndint( 0, 1 ), tail = rndint( 0, 1 );
		double shift = 100.0;
		if( t % 9 == 4 ) { shift = 2.0; head = tail = 1; }
		run( t, mode, n, nuc, head, tail, t % 6 == 5, shift, 0 );
	}
	for( t=0; t<240; t++ )   /* memsave aligner alone and mixed with A__align */
	{
		int mode = t % 3;
		char nuc = t % 3 == 0 ? 'd' : 'p';
		run( 1000+t, mode, rndint( 2, t % 2 ? 50 : 15 ), nuc, rndint( 0, 1 ), rndint( 0, 1 ), t % 7 == 5, 100.0, 1 + t % 2 );
	}
	printf( "diff_profile: %d merges (%d memsave), %d mismatches\n", merges, msmerges, fails );
	return fails != 0;
}
