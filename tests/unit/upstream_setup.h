/* Shared setup for differential tests: configure upstream MAFFT's globals
 * (as a stage's option parser would) and the equivalent new scoring struct. */
#ifndef UPSTREAM_SETUP_H
#define UPSTREAM_SETUP_H

#include "mltaln.h"            /* upstream header, -I mafft-upstream/core */
#include "../../src/scoring.h"

#include <stdint.h>

typedef struct {
	char seqtype;
	enum scoring_model model;
	int nblosum, pam, kappa, fmodel, nwildcard;
	int gop, gopdist, gep, ofs;
	double shiftfactor;
} test_model;

static void test_model_default( test_model *m, char seqtype )
{
	m->seqtype = seqtype;
	m->model = SCORING_BLOSUM;
	m->nblosum = 62;
	m->pam = NOTSPECIFIED;
	m->kappa = NOTSPECIFIED;
	m->fmodel = 0;
	m->nwildcard = 0;
	m->gop = -1530;
	m->gopdist = NOTSPECIFIED;
	m->gep = NOTSPECIFIED;
	m->ofs = -123;
	m->shiftfactor = 100.0;
}

/* Fill upstream globals (constants()) and *s from the same model.
 * Call upstream_teardown() before the next setup. */
static void setup_both( const test_model *m, scoring *s, int nseq, char **seq )
{
	scoring_opts o;

	memset( amino_n, 0, sizeof amino_n );
	memset( amino_grp, 0, sizeof amino_grp );
	memset( amino, 0, sizeof amino );
	dorp = m->seqtype;
	nblosum = m->nblosum;
	scoremtx = ( m->model == SCORING_BLOSUM ) ? 1 : 0;
	TMorJTT = ( m->model == SCORING_TM ) ? TM : JTT;
	pamN = m->pam;
	kimuraR = m->kappa;
	fmodel = m->fmodel;
	nwildcard = m->nwildcard;
	ppenalty = m->gop; ppenalty_dist = m->gopdist; ppenalty_ex = m->gep; poffset = m->ofs;
	ppenalty_OP = ppenalty_EX = 0;
	RNAppenalty = RNAppenalty_ex = RNApthr = 0;
	penalty_shift_factor = m->shiftfactor;
	consweight_multi = 1.0;
	fftscore = 1;
	fftThreshold = fftWinSize = NOTSPECIFIED;
	newgapstr = "-";
	nthread = 0;
	constants( nseq, seq );

	scoring_opts_default( &o );
	o.seqtype = m->seqtype;
	o.model = m->model;
	o.nblosum = m->nblosum;
	o.pamN = m->pam;
	o.kimuraR = m->kappa;
	o.fmodel = m->fmodel;
	o.nwildcard = m->nwildcard;
	o.ppenalty = m->gop; o.ppenalty_dist = m->gopdist; o.ppenalty_ex = m->gep; o.poffset = m->ofs;
	o.penalty_shift_factor = m->shiftfactor;
	if( scoring_init( s, &o, nseq, seq ) ) { fprintf( stderr, "scoring_init failed\n" ); exit( 2 ); }
}

static void upstream_teardown( void )
{
	freeconstants();
}

/* small deterministic PRNG (xorshift) */
static uint64_t rng_state = 88172645463325252ULL;
static uint64_t trnd( void )
{
	rng_state ^= rng_state << 13;
	rng_state ^= rng_state >> 7;
	rng_state ^= rng_state << 17;
	return rng_state;
}
static int rndint( int lo, int hi ) { return lo + (int)( trnd() % (uint64_t)( hi - lo + 1 ) ); }
static double rnd01( void ) { return ( trnd() >> 11 ) * ( 1.0 / 9007199254740992.0 ); }

/* random related sequence pair: mutate a common ancestor */
static void random_pair( char *a, char *b, int len, const char *alpha, double sub, double indel )
{
	int n = (int)strlen( alpha ), i, la = 0, lb = 0;
	for( i=0; i<len; i++ )
	{
		char c = alpha[rndint( 0, n-1 )];
		if( rnd01() >= indel ) a[la++] = rnd01() < sub ? alpha[rndint( 0, n-1 )] : c;
		if( rnd01() >= indel ) b[lb++] = rnd01() < sub ? alpha[rndint( 0, n-1 )] : c;
		if( rnd01() < indel ) a[la++] = alpha[rndint( 0, n-1 )];
		if( rnd01() < indel ) b[lb++] = alpha[rndint( 0, n-1 )];
	}
	if( !la ) a[la++] = alpha[0];
	if( !lb ) b[lb++] = alpha[1];
	a[la] = b[lb] = 0;
}

#endif
