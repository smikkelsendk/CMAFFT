/* Transitional glue between new modules and legacy stage code. */
#include "mltaln.h"
#include "legacy_bridge.h"

void scoring_export_legacy( const scoring *s )
{
	int i, j;
	const int charsize = 0x80;

	dorp = s->seqtype;
	nalphabets = s->nalphabets;
	nscoredalphabets = s->nscoredalphabets;
	scoremtx = s->scoremtx;
	for( i=0; i<26; i++ ) amino[i] = s->amino[i];
	for( i=0; i<0x100; i++ ) amino_n[i] = s->amino_n[i];
	for( i=0; i<0x100; i++ ) amino_grp[i] = s->amino_grp[i];

	n_dis = AllocateIntMtx( nalphabets, nalphabets );
	n_disLN = AllocateDoubleMtx( nalphabets, nalphabets );
	n_disFFT = AllocateIntMtx( nalphabets, nalphabets );
	n_dis_consweight_multi = AllocateDoubleMtx( nalphabets, nalphabets );
	for( i=0; i<nalphabets; i++ ) for( j=0; j<nalphabets; j++ )
	{
		n_dis[i][j] = s->n_dis[i][j];
		n_disLN[i][j] = s->n_disLN[i][j];
		n_disFFT[i][j] = s->n_disFFT[i][j];
		n_dis_consweight_multi[i][j] = s->n_dis_consweight_multi[i][j];
	}
	amino_dis = AllocateIntMtx( charsize, charsize );
	amino_dis_consweight_multi = AllocateDoubleMtx( charsize, charsize );
	for( i=0; i<charsize; i++ ) for( j=0; j<charsize; j++ )
	{
		amino_dis[i][j] = s->amino_dis[i][j];
		amino_dis_consweight_multi[i][j] = s->amino_dis_consweight_multi[i][j];
	}
	for( i=0; i<20; i++ ) polarity[i] = s->polarity[i];
	for( i=0; i<20; i++ ) volume[i] = s->volume[i];

	ppenalty = s->ppenalty; ppenalty_dist = s->ppenalty_dist; ppenalty_OP = s->ppenalty_OP;
	ppenalty_ex = s->ppenalty_ex; ppenalty_EX = s->ppenalty_EX; poffset = s->poffset;
	pamN = s->pamN; kimuraR = s->kimuraR;
	penalty = s->penalty; penalty_dist = s->penalty_dist; penalty_shift = s->penalty_shift;
	penalty_OP = s->penalty_OP; penalty_ex = s->penalty_ex; penalty_EX = s->penalty_EX;
	offset = s->offset; offsetFFT = s->offsetFFT; offsetLN = s->offsetLN;
	penaltyLN = s->penaltyLN; penalty_exLN = s->penalty_exLN;
	if( s->seqtype == 'd' )
	{
		RNAppenalty = s->RNAppenalty; RNAppenalty_ex = s->RNAppenalty_ex; RNApthr = s->RNApthr;
		RNApenalty = s->RNApenalty; RNApenalty_ex = s->RNApenalty_ex; RNAthr = s->RNAthr;
	}
	trywarp = s->trywarp;
	fftThreshold = s->fftThreshold;
	fftWinSize = s->fftWinSize;
	ppid = 0;
	strcpy( modelname, s->modelname );
}

void legacy_constants( int nseq, char **seq )
{
	scoring s;
	scoring_opts o;

	if( nblosum < 0 ) ErrorExit( "user-defined and extended matrices are not supported yet" );
	scoring_opts_default( &o );
	o.seqtype = (char)dorp;
	o.model = ( scoremtx == 1 ) ? SCORING_BLOSUM : ( TMorJTT == TM ) ? SCORING_TM : SCORING_JTT;
	o.nblosum = nblosum;
	o.pamN = pamN;
	o.kimuraR = kimuraR;
	o.fmodel = fmodel;
	o.nwildcard = nwildcard;
	o.ppenalty = ppenalty;
	o.ppenalty_dist = ppenalty_dist;
	o.ppenalty_ex = ppenalty_ex;
	o.poffset = poffset;
	o.ppenalty_OP = ppenalty_OP;
	o.ppenalty_EX = ppenalty_EX;
	o.RNAppenalty = RNAppenalty;
	o.RNAppenalty_ex = RNAppenalty_ex;
	o.RNApthr = RNApthr;
	o.penalty_shift_factor = penalty_shift_factor;
	o.consweight_multi = consweight_multi;
	o.fftscore = fftscore;
	o.fftThreshold = fftThreshold;
	o.fftWinSize = fftWinSize;
	if( scoring_init( &s, &o, nseq, seq ) ) exit( 1 );
	scoring_export_legacy( &s );
}

extern void arguments( int argc, char *argv[] );  /* disttbfast.c */

void legacy_kernel_globals( int argc, char **argv, const scoring *s )
{
	/* arguments() advances the pointers inside argv; give it a copy */
	char **copy = calloc( argc + 1, sizeof( char * ) );
	memcpy( copy, argv, argc * sizeof( char * ) );
	arguments( argc, copy );
	free( copy );
	nthreadpair = nthread = 0;  /* single threaded (no enablemultithread) */
	scoring_export_legacy( s );
}
