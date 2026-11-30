/* Differential test: dp_align11() vs. upstream G__align11(). */
#include "upstream_setup.h"
#include "../../src/dpalign.h"

int main( void )
{
	static char a[2000], b[2000], ua[8000], ub[8000], na[8000], nb[8000];
	scoring s;
	test_model m;
	dp_workspace *ws = dp_workspace_new();
	int t, fails = 0, ntests = 0;

	for( t=0; t<4000; t++ )
	{
		int nuc = t % 3 == 0, headgp = rndint( 0, 1 ), tailgp = rndint( 0, 1 );
		int len = rndint( 1, t % 50 == 0 ? 700 : 120 );
		const char *alpha = nuc ? "acgt" : "ARNDCQEGHILKMFPSTWYV";
		double su, ua_score, na_score;
		char *sa[1], *sb[1];

		test_model_default( &m, nuc ? 'd' : 'p' );
		if( t % 7 == 1 ) { m.gop = -2400; m.gep = -200; }
		if( t % 7 == 2 ) { m.ofs = 0; }
		if( t % 11 == 3 && !nuc ) { m.model = SCORING_JTT; m.pam = 100; }
		if( t % 13 == 4 ) { m.shiftfactor = 2.0; headgp = tailgp = 1; }  /* warp mode */
		random_pair( a, b, len, alpha, 0.05 + 0.5 * rnd01(), 0.08 * rnd01() );
		setup_both( &m, &s, 0, NULL );

		strcpy( ua, a ); strcpy( ub, b ); strcpy( na, a ); strcpy( nb, b );
		sa[0] = ua; sb[0] = ub;
		ua_score = G__align11( n_dis_consweight_multi, sa, sb, 8000, headgp, tailgp );
		na_score = dp_align11( ws, &s, s.n_dis_consweight_multi, na, nb, 8000, headgp, tailgp, '-' );
		su = ua_score - na_score;
		ntests++;
		if( strcmp( ua, na ) || strcmp( ub, nb ) || ( su != 0.0 && !( ua_score != ua_score ) ) )
		{
			if( fails++ < 10 )
				fprintf( stderr, "MISMATCH t=%d nuc=%d head=%d tail=%d warp=%d len=%d score %.17g vs %.17g\n  %s\n  %s\nvs\n  %s\n  %s\n",
				         t, nuc, headgp, tailgp, s.trywarp, len, ua_score, na_score, ua, ub, na, nb );
		}
		G__align11( NULL, NULL, NULL, 0, 0, 0 );
		upstream_teardown();
	}
	dp_workspace_free( ws );
	printf( "diff_align11: %d alignments, %d mismatches\n", ntests, fails );
	return fails != 0;
}
