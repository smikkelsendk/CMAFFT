/* Differential test: dp_falign() vs. upstream Falign(), driven through
 * simulated progressive runs on long related sequences. */
#include "upstream_setup.h"
#include "../../src/dpalign.h"

#define MAXN 40
#define ALLOC 30000

static int fails = 0, merges = 0, anchored = 0;

static void run( int t, int n, char nuc, int og, int legacy, int longmode )
{
	scoring s;
	test_model m;
	dp_workspace *ws = dp_workspace_new();
	const char *alpha = nuc == 'd' ? "acgt" : "ARNDCQEGHILKMFPSTWYV";
	int na = (int)strlen( alpha );
	double eff[MAXN], ueff1[MAXN], ueff2[MAXN], neff1[MAXN], neff2[MAXN], total = 0.0;
	int member[MAXN][MAXN], nmem[MAXN], nnode = n, i, j, k;
	char *useq[MAXN], *nseq[MAXN], *um1[MAXN], *um2[MAXN], *nm1[MAXN], *nm2[MAXN];
	static char anc[6000];
	int len = rndint( 60, t % 4 == 0 ? 4000 : 900 );
	double sub = 0.05 + 0.35 * rnd01(), indel = 0.03 * rnd01();
	dp_fft_args fa;

	test_model_default( &m, nuc );
	if( t % 5 == 1 ) { m.gop = -2000; m.gep = -100; }
	setup_both( &m, &s, 0, NULL );
	outgap = og;
	alg = longmode ? 'M' : 'A';
	kobetsubunkatsu = 0;
	fftkeika = 0;
	legacygapcost = legacy;
	memset( &fa, 0, sizeof fa );
	fa.dyn = s.n_dis_consweight_multi;
	fa.outgap = og;
	fa.fftscore = 1;
	fa.legacygapcost = legacy;

	for( i=0; i<len; i++ ) anc[i] = alpha[rndint( 0, na-1 )];
	anc[len] = 0;
	for( i=0; i<n; i++ )
	{
		int l = 0, skip = rndint( 0, len/10 ), stop = len - rndint( 0, len/10 );
		useq[i] = calloc( ALLOC, 1 );
		nseq[i] = calloc( ALLOC, 1 );
		for( j=skip; j<stop; j++ )
		{
			double r = rnd01();
			if( r < indel/2 ) continue;
			if( r < indel ) useq[i][l++] = alpha[rndint( 0, na-1 )];
			useq[i][l++] = rnd01() < sub ? alpha[rndint( 0, na-1 )] : anc[j];
		}
		if( !l ) useq[i][l++] = alpha[0];
		strcpy( nseq[i], useq[i] );
		eff[i] = 0.1 + rnd01();
		total += eff[i];
		member[i][0] = i; nmem[i] = 1;
	}
	for( i=0; i<n; i++ ) eff[i] /= total;

	while( nnode > 1 )
	{
		int a = rndint( 0, nnode-1 ), b, c1, c2, ufl = 0, nfl = 0;
		double o1 = 0, o2 = 0, us, ns;
		do b = rndint( 0, nnode-1 ); while( b == a );
		c1 = nmem[a]; c2 = nmem[b];
		for( i=0; i<c1; i++ ) { k = member[a][i]; um1[i] = useq[k]; nm1[i] = nseq[k]; ueff1[i] = neff1[i] = eff[k]; o1 += eff[k]; }
		for( i=0; i<c2; i++ ) { k = member[b][i]; um2[i] = useq[k]; nm2[i] = nseq[k]; ueff2[i] = neff2[i] = eff[k]; o2 += eff[k]; }
		for( i=0; i<c1; i++ ) { ueff1[i] /= o1; neff1[i] /= o1; }
		for( i=0; i<c2; i++ ) { ueff2[i] /= o2; neff2[i] /= o2; }

		if( longmode )
		{
			us = Falign_udpari_long( NULL, NULL, n_dis_consweight_multi, um1, um2, ueff1, ueff2, NULL, NULL, c1, c2, ALLOC, &ufl );
			ns = dp_falign_long( ws, &s, &fa, nm1, nm2, neff1, neff2, c1, c2, ALLOC, &nfl );
		}
		else
		{
			us = Falign( NULL, NULL, n_dis_consweight_multi, um1, um2, ueff1, ueff2, NULL, NULL, c1, c2, ALLOC, &ufl, NULL, 0, NULL );
			ns = dp_falign( ws, &s, &fa, nm1, nm2, neff1, neff2, c1, c2, ALLOC, &nfl );
		}
		merges++;
		if( ufl > 0 ) anchored++;
		for( i=0; i<c1; i++ ) if( strcmp( um1[i], nm1[i] ) ) break;
		for( j=0; j<c2; j++ ) if( strcmp( um2[j], nm2[j] ) ) break;
		if( i < c1 || j < c2 || ufl != nfl || ( us != ns && og ) )
		{
			if( fails++ < 8 )
				fprintf( stderr, "MISMATCH t=%d nuc=%c c1=%d c2=%d outgap=%d legacy=%d fftlog %d vs %d score %.17g vs %.17g\n",
				         t, nuc, c1, c2, og, legacy, ufl, nfl, us, ns );
			break;
		}
		for( i=0; i<c2; i++ ) member[a][nmem[a]++] = member[b][i];
		for( i=b; i<nnode-1; i++ ) { memcpy( member[i], member[i+1], sizeof member[i] ); nmem[i] = nmem[i+1]; }
		nnode--;
	}
	Falign( NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, 0, NULL, NULL, 0, NULL );
	Falign_udpari_long( NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0, 0, NULL );
	for( i=0; i<n; i++ ) { free( useq[i] ); free( nseq[i] ); }
	dp_workspace_free( ws );
	upstream_teardown();
}

int main( void )
{
	int t;
	for( t=0; t<300; t++ )
		run( t, rndint( 2, t % 5 == 0 ? 35 : 12 ), t % 3 == 0 ? 'd' : 'p', t % 2, t % 7 == 3, 0 );
	for( t=0; t<120; t++ )
		run( 1000+t, rndint( 2, 10 ), t % 2 == 0 ? 'd' : 'p', t % 2, t % 5 == 3, 1 );
	printf( "diff_falign: %d merges (%d with anchors), %d mismatches\n", merges, anchored, fails );
	return fails != 0;
}
