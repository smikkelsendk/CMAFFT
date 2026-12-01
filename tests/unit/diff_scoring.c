#define _GNU_SOURCE
/* Differential test: new scoring_init() vs. legacy constants().
 * Links against the legacy objects; every table and penalty must match. */
#include "mltaln.h"   /* upstream header (-I mafft-upstream/core) */
#include "../../src/scoring.h"
#include <unistd.h>
#include <stdlib.h>

static char *test_seqs_p[] = { "MKTAYIAKQRQISFVKSHFSRQ", "MKTWYIAKQRQISFVKSHFSRQLEE", "ACDEFGHIKLMNPQRSTVWYX", NULL };
static char *test_seqs_d[] = { "acgtacgtnnacgu", "aaaaccccggggtttt", "acgtrykmswbdhv", NULL };

static int fails = 0, checks = 0;
static const char *cur_aamtx = NULL;   /* --aamatrix text for nblosum -1 (also in ./_aamtx) */

#define CHECK(cond, ...) do { checks++; if( !(cond) ) { fails++; if( fails < 30 ) { fprintf( stderr, "MISMATCH %s: ", label ); fprintf( stderr, __VA_ARGS__ ); fputc( '\n', stderr ); } } } while( 0 )

static void run( const char *label, char seqtype, enum scoring_model model, int nbl, int pam, int kappa,
                 int fm, int nwc, int gop, int gopdist, int gep, int ofs, double shiftf )
{
	scoring s;
	scoring_opts o;
	char **seq = ( seqtype == 'd' ) ? test_seqs_d : test_seqs_p;
	int i, j, nseq = 3;

	/* legacy: globals as disttbfast's arguments() leaves them */
	memset( amino_n, 0, sizeof amino_n );
	memset( amino_grp, 0, sizeof amino_grp );
	memset( amino, 0, sizeof amino );
	dorp = seqtype;
	nblosum = nbl;
	scoremtx = ( model == SCORING_BLOSUM ) ? 1 : 0;
	TMorJTT = ( model == SCORING_TM ) ? TM : JTT;
	pamN = pam;
	kimuraR = kappa;
	fmodel = fm;
	nwildcard = nwc;
	ppenalty = gop; ppenalty_dist = gopdist; ppenalty_ex = gep; poffset = ofs;
	ppenalty_OP = ppenalty_EX = 0;
	RNAppenalty = RNAppenalty_ex = RNApthr = 0;
	penalty_shift_factor = shiftf;
	consweight_multi = 1.0;
	fftscore = 1;
	fftThreshold = fftWinSize = NOTSPECIFIED;
	constants( nseq, seq );

	scoring_opts_default( &o );
	o.seqtype = seqtype;
	o.model = model;
	o.nblosum = nbl;
	o.pamN = pam;
	o.kimuraR = kappa;
	o.fmodel = fm;
	o.nwildcard = nwc;
	o.ppenalty = gop; o.ppenalty_dist = gopdist; o.ppenalty_ex = gep; o.poffset = ofs;
	o.penalty_shift_factor = shiftf;
	o.aamtx = cur_aamtx;
	if( scoring_init( &s, &o, nseq, seq ) ) { CHECK( 0, "scoring_init failed" ); return; }

	CHECK( s.nalphabets == nalphabets && s.nscoredalphabets == nscoredalphabets, "nalphabets" );
	for( i=0; i<26; i++ ) CHECK( s.amino[i] == amino[i], "amino[%d]", i );
	for( i=0; i<256; i++ ) CHECK( s.amino_n[i] == amino_n[i], "amino_n[%d] %d vs %d", i, s.amino_n[i], amino_n[i] );
	for( i=0; i<256; i++ ) CHECK( s.amino_grp[i] == amino_grp[i], "amino_grp[%d]", i );
	for( i=0; i<26; i++ ) for( j=0; j<26; j++ )
	{
		CHECK( s.n_dis[i][j] == n_dis[i][j], "n_dis[%d][%d] %d vs %d", i, j, s.n_dis[i][j], n_dis[i][j] );
		CHECK( s.n_disFFT[i][j] == n_disFFT[i][j], "n_disFFT[%d][%d]", i, j );
		CHECK( s.n_disLN[i][j] == n_disLN[i][j], "n_disLN[%d][%d]", i, j );
		CHECK( s.n_dis_consweight_multi[i][j] == n_dis_consweight_multi[i][j], "n_dis_cw[%d][%d]", i, j );
	}
	for( i=0; i<128; i++ ) for( j=0; j<128; j++ )
	{
		CHECK( s.amino_dis[i][j] == amino_dis[i][j], "amino_dis[%d][%d]", i, j );
		CHECK( s.amino_dis_consweight_multi[i][j] == amino_dis_consweight_multi[i][j], "amino_dis_cw[%d][%d]", i, j );
	}
	for( i=0; i<20; i++ ) CHECK( s.polarity[i] == polarity[i] && s.volume[i] == volume[i], "polarity/volume[%d]", i );
	CHECK( s.penalty == penalty, "penalty %d vs %d", s.penalty, penalty );
	CHECK( s.penalty_dist == penalty_dist, "penalty_dist" );
	CHECK( s.penalty_shift == penalty_shift, "penalty_shift" );
	CHECK( s.penalty_OP == penalty_OP && s.penalty_EX == penalty_EX, "penalty_OP/EX" );
	CHECK( s.penalty_ex == penalty_ex, "penalty_ex %d vs %d", s.penalty_ex, penalty_ex );
	CHECK( s.offset == offset && s.offsetFFT == offsetFFT && s.offsetLN == offsetLN, "offsets" );
	CHECK( s.penaltyLN == penaltyLN && s.penalty_exLN == penalty_exLN, "LN penalties" );
	CHECK( s.ppenalty == ppenalty && s.ppenalty_dist == ppenalty_dist && s.ppenalty_ex == ppenalty_ex && s.poffset == poffset, "ppenalties" );
	CHECK( s.ppenalty_OP == ppenalty_OP && s.ppenalty_EX == ppenalty_EX, "ppenalty_OP/EX" );
	CHECK( s.pamN == pamN && s.kimuraR == kimuraR, "pamN/kimuraR %d/%d vs %d/%d", s.pamN, s.kimuraR, pamN, kimuraR );
	CHECK( s.trywarp == trywarp, "trywarp" );
	CHECK( s.scoremtx == scoremtx, "scoremtx" );
	CHECK( s.fftThreshold == fftThreshold && s.fftWinSize == fftWinSize, "fft params" );
	CHECK( !strcmp( s.modelname, modelname ), "modelname '%s' vs '%s'", s.modelname, modelname );
	if( seqtype == 'd' )
		CHECK( s.RNApenalty == RNApenalty && s.RNApenalty_ex == RNApenalty_ex && s.RNAthr == RNAthr, "RNA" );

	freeconstants();
}

int main( void )
{
	static const int blosums[] = { 30, 45, 50, 62, 80, 90, 100 };
	static const int gops[] = { -1530, -2000, -1000, NOTSPECIFIED };
	static const int geps[] = { NOTSPECIFIED, 0, -100, -123 };
	static const int ofss[] = { -123, 0, -200, NOTSPECIFIED };
	static const double shifts[] = { 100.0, 2.0 };
	char label[200];
	unsigned b, g, e, f, sh;
	int fm, nwc;

	for( b=0; b<7; b++ ) for( fm=0; fm<2; fm++ ) for( g=0; g<4; g++ ) for( e=0; e<4; e++ ) for( f=0; f<4; f++ )
	{
		snprintf( label, sizeof label, "blosum%d fm%d gop%d gep%d ofs%d", blosums[b], fm, gops[g], geps[e], ofss[f] );
		run( label, 'p', SCORING_BLOSUM, blosums[b], NOTSPECIFIED, NOTSPECIFIED, fm, 0, gops[g], NOTSPECIFIED, geps[e], ofss[f], 100.0 );
	}
	{
		static const int pams[] = { 1, 50, 200, 250, -200, NOTSPECIFIED };
		unsigned p;
		for( p=0; p<6; p++ ) for( fm=0; fm<2; fm++ ) for( g=0; g<4; g++ ) for( f=0; f<4; f++ ) for( sh=0; sh<2; sh++ )
		{
			snprintf( label, sizeof label, "jtt%d fm%d gop%d ofs%d sh%g", pams[p], fm, gops[g], ofss[f], shifts[sh] );
			run( label, 'p', SCORING_JTT, 62, pams[p], NOTSPECIFIED, fm, 0, gops[g], -1000, NOTSPECIFIED, ofss[f], shifts[sh] );
			snprintf( label, sizeof label, "tm%d fm%d gop%d ofs%d", pams[p], fm, gops[g], ofss[f] );
			run( label, 'p', SCORING_TM, 62, pams[p], NOTSPECIFIED, fm, 0, gops[g], NOTSPECIFIED, -50, ofss[f], shifts[sh] );
		}
	}
	{
		static const int pams[] = { 1, 100, 200, NOTSPECIFIED };
		static const int kappas[] = { 1, 2, 4, 9999, NOTSPECIFIED };
		unsigned p, k;
		for( p=0; p<4; p++ ) for( k=0; k<5; k++ ) for( fm=0; fm<2; fm++ ) for( nwc=0; nwc<2; nwc++ ) for( g=0; g<4; g++ ) for( f=0; f<4; f++ ) for( sh=0; sh<2; sh++ )
		{
			snprintf( label, sizeof label, "nuc pam%d kappa%d fm%d nwc%d gop%d ofs%d sh%g", pams[p], kappas[k], fm, nwc, gops[g], ofss[f], shifts[sh] );
			run( label, 'd', SCORING_JTT, 62, pams[p], kappas[k], fm, nwc, gops[g], NOTSPECIFIED, geps[g], ofss[f], shifts[sh] );
		}
	}
	{
		/* --aamatrix: the script's tr '\r' '\n' | grep -v '^$' copy as ./_aamtx,
		 * read by upstream's loadaamtx, given as text to the new code */
		static const char *files[] = { "tests/data/aamtx_square.txt", "tests/data/aamtx_freq.txt",
		                               "tests/data/aamtx_norescale.txt" };
		char dir[] = "/tmp/diff_scoring_XXXXXX", home[4096];
		unsigned m;
		if( !mkdtemp( dir ) || !getcwd( home, sizeof home ) ) { perror( "mkdtemp/getcwd" ); return 2; }
		for( m=0; m<3; m++ )
		{
			static char text[1 << 16];
			size_t n = 0, linelen = 0;
			int c;
			FILE *fp = fopen( files[m], "rb" ), *out;
			char path[256];
			if( !fp ) { perror( files[m] ); return 2; }
			while( ( c = getc( fp ) ) != EOF && n < sizeof text - 2 )
			{
				if( c == '\r' ) c = '\n';
				if( c == '\n' && linelen == 0 ) continue;
				text[n++] = (char)c;
				linelen = c == '\n' ? 0 : linelen + 1;
			}
			if( linelen ) text[n++] = '\n';
			text[n] = 0;
			fclose( fp );
			snprintf( path, sizeof path, "%s/_aamtx", dir );
			out = fopen( path, "w" );
			fputs( text, out );
			fclose( out );
			cur_aamtx = text;
			if( chdir( dir ) ) { perror( dir ); return 2; }
			for( fm=-1; fm<2; fm++ ) for( g=0; g<4; g++ ) for( f=0; f<4; f++ )
			{
				snprintf( label, sizeof label, "aamatrix %s fm%d gop%d ofs%d", files[m], fm, gops[g], ofss[f] );
				run( label, 'p', SCORING_BLOSUM, -1, NOTSPECIFIED, NOTSPECIFIED, fm, 0, gops[g], NOTSPECIFIED, geps[g], ofss[f], 100.0 );
			}
			if( chdir( home ) ) { perror( home ); return 2; }
			cur_aamtx = NULL;
			remove( path );
		}
		rmdir( dir );
	}
	printf( "diff_scoring: %d checks, %d mismatches\n", checks, fails );
	return fails != 0;
}
