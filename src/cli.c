/* cmafft command line driver.
 *
 * Replaces MAFFT's `mafft` shell script (core/mafft.tmpl): parses the same
 * options, chooses the strategy, and runs the alignment stages in-process.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "seqio.h"
#include "scoring.h"
#include "progressive.h"
#include "refine.h"

#define CMAFFT_VERSION "v7.526 (cmafft)"

/* ------------------------------------------------------------------------ */
/* small helpers                                                             */

static void die( const char *fmt, ... )
{
	va_list ap;
	va_start( ap, fmt );
	vfprintf( stderr, fmt, ap );
	va_end( ap );
	fputc( '\n', stderr );
	exit( 1 );
}

static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) die( "cmafft: out of memory" );
	return p;
}

static char *xstrdup( const char *s )
{
	char *p = xmalloc( strlen( s ) + 1 );
	strcpy( p, s );
	return p;
}

/* awk's default number output ("%.6g"), which the script relies on when it
 * does arithmetic on option values. */
static char *awknum( double v )
{
	char buf[64];
	if( v == (double)(long long)v && v > -1e15 && v < 1e15 )
		snprintf( buf, sizeof buf, "%lld", (long long)v );
	else
		snprintf( buf, sizeof buf, "%.6g", v );
	return xstrdup( buf );
}

/* `expr "$1" - 0`: integer value of an option argument. */
static int expr_int( const char *opt, const char *s )
{
	char *end;
	long v;
	errno = 0;
	v = strtol( s, &end, 10 );
	if( errno || end == s || *end ) die( "cmafft: %s expects an integer, got '%s'", opt, s );
	return (int)v;
}

static int starts_with_digit( const char *s )
{
	return isdigit( (unsigned char)s[0] );
}

/* Argument vector for a stage, built like the script's command lines:
 * whitespace-separated words, each pushed as one argv entry. */
typedef struct { int n, cap; char **v; } argvec;

static void av_push( argvec *a, const char *s )
{
	if( a->n + 2 > a->cap )
	{
		a->cap = a->cap ? a->cap * 2 : 32;
		a->v = realloc( a->v, a->cap * sizeof( char * ) );
		if( !a->v ) die( "cmafft: out of memory" );
	}
	a->v[a->n++] = xstrdup( s );
	a->v[a->n] = NULL;
}

/* Push every whitespace-separated word of s. */
static void av_words( argvec *a, const char *s )
{
	char *copy = xstrdup( s ), *tok, *save = NULL;
	for( tok = strtok_r( copy, " \t", &save ); tok; tok = strtok_r( NULL, " \t", &save ) )
		av_push( a, tok );
	free( copy );
}

static void av_free( argvec *a )
{
	int i;
	for( i=0; i<a->n; i++ ) free( a->v[i] );
	free( a->v );
	a->n = a->cap = 0;
	a->v = NULL;
}

/* ------------------------------------------------------------------------ */
/* options (variable names follow mafft.tmpl)                                */

typedef struct {
	/* strategy */
	const char *distance;   /* ktuples, local, global, localgenaf, parttree */
	int cycle;
	int iterate;
	int fft, forcefft;
	int tuplesize;
	int auto_;

	/* scoring */
	const char *gop, *gopdist;
	int opdistspecified;
	char *aof, *gexp;
	char *sbstmodel, *kappa, *fmodel, *nmodel;
	const char *seqtype;
	const char *spfactor;
	const char *unalignlevel;
	const char *treealg;
	const char *weightopt;
	const char *legacygapopt;
	const char *termgapopt;
	int terminalmargin;

	/* threads */
	int numthreads, numthreadstb;

	/* output */
	enum out_format outputformat;
	int outorder_aligned;
	int linelength;
	int namelength;
	const char *f2clext;
	const char *outputfile;
	int quiet;

	const char *infile;
} options;

static void usage( void )
{
	fprintf( stderr,
		"cmafft " CMAFFT_VERSION "\n"
		"\n"
		"Usage: cmafft [options] input.fasta > output\n"
		"\n"
		"Strategy:\n"
		"  --retree N        number of guide tree rebuilds (FFT-NS-1: 1, FFT-NS-2: 2)\n"
		"  --nofft / --fft   disable / force FFT anchoring\n"
		"  --6merpair        k-mer distances (default)\n"
		"Scoring:\n"
		"  --op X --ep X --exp X --opdist X\n"
		"  --bl N | --jtt N | --tm N | --kimura N\n"
		"  --amino | --nuc\n"
		"Output:\n"
		"  --clustalout --phylipout --reorder --inputorder\n"
		"  --linelength N --namelength N --out FILE --quiet\n" );
}

static void unsupported( const char *opt )
{
	die( "cmafft: option %s is not supported (yet)", opt );
}

static void parse_options( options *o, int argc, char **argv )
{
	int i;

	memset( o, 0, sizeof *o );
	o->distance = "ktuples";
	o->cycle = 2;
	o->iterate = 0;
	o->fft = 1;
	o->tuplesize = 6;
	o->gop = "1.53";
	o->gopdist = "1.53";
	o->aof = xstrdup( "0.000" );
	o->gexp = xstrdup( "0" );
	o->sbstmodel = xstrdup( " -b 62 " );
	o->kappa = xstrdup( " " );
	o->fmodel = xstrdup( " " );
	o->nmodel = xstrdup( " " );
	o->seqtype = "  ";
	o->spfactor = "100.0";
	o->unalignlevel = "0.0";
	o->treealg = " -X 0.1 ";
	o->weightopt = " ";
	o->legacygapopt = " ";
	o->termgapopt = " -O ";
	o->terminalmargin = 100;
	o->numthreads = 0;
	o->numthreadstb = -1;
	o->outputformat = OUT_FASTA;
	o->linelength = 60;
	o->namelength = -1;
	o->f2clext = "-N";

	if( argc < 2 ) { usage(); exit( 1 ); }
	if( !strcmp( argv[1], "--version" ) ) { fprintf( stderr, "%s\n", CMAFFT_VERSION ); exit( 0 ); }
	if( !strcmp( argv[1], "--help" ) || !strcmp( argv[1], "-h" ) ) { usage(); exit( 0 ); }

#define NEXTARG ( ++i < argc - 1 ? argv[i] : ( die( "cmafft: %s needs an argument", a ), "" ) )
	for( i=1; i<argc-1; i++ )
	{
		const char *a = argv[i];
		if( !strcmp( a, "--clustalout" ) ) o->outputformat = OUT_CLUSTAL;
		else if( !strcmp( a, "--phylipout" ) ) o->outputformat = OUT_PHYLIP;
		else if( !strcmp( a, "--reorder" ) ) o->outorder_aligned = 1;
		else if( !strcmp( a, "--inputorder" ) ) o->outorder_aligned = 0;
		else if( !strcmp( a, "--unweight" ) ) o->weightopt = " -u ";
		else if( !strcmp( a, "--linelength" ) )
		{
			o->linelength = expr_int( a, NEXTARG );
			if( o->linelength == 0 ) die( "Line length = 0 ?" );
		}
		else if( !strcmp( a, "--namelength" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the length of name in clustal format output!" );
			o->namelength = expr_int( a, v );
		}
		else if( !strcmp( a, "--averagelinkage" ) ) o->treealg = " -X 1.0 ";
		else if( !strcmp( a, "--minimumlinkage" ) ) o->treealg = " -X 0.0 ";
		else if( !strcmp( a, "--mixedlinkage" ) )
		{
			char buf[256];
			snprintf( buf, sizeof buf, " -X %s", NEXTARG );
			o->treealg = xstrdup( buf );
		}
		else if( !strcmp( a, "--6merpair" ) ) { o->distance = "ktuples"; o->tuplesize = 6; }
		else if( !strcmp( a, "--10merpair" ) ) { o->distance = "ktuples"; o->tuplesize = 10; }
		else if( !strcmp( a, "--nuc" ) ) o->seqtype = "-D";
		else if( !strcmp( a, "--amino" ) ) o->seqtype = "-P";
		else if( !strcmp( a, "--fft" ) ) { o->fft = 1; o->forcefft = 1; }
		else if( !strcmp( a, "--nofft" ) ) o->fft = 0;
		else if( !strcmp( a, "--quiet" ) ) o->quiet = 1;
		else if( !strcmp( a, "--out" ) ) o->outputfile = NEXTARG;
		else if( !strcmp( a, "--terminalmargin" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "set --terminalmargin (int)." );
			o->terminalmargin = expr_int( a, v );
		}
		else if( !strcmp( a, "--thread" ) )
		{
			const char *v = NEXTARG;
			o->numthreads = expr_int( a, v );
			if( o->numthreads < 0 ) unsupported( "--thread -1" );
		}
		else if( !strcmp( a, "--threadtb" ) ) o->numthreadstb = expr_int( a, NEXTARG );
		else if( !strcmp( a, "--leavegappyregion" ) || !strcmp( a, "--legacygappenalty" ) ) o->legacygapopt = "-L";
		else if( !strcmp( a, "--maxiterate" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the number of iterations!" );
			o->iterate = expr_int( a, v );
		}
		else if( !strcmp( a, "--retree" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the number of tree rebuilding!" );
			o->cycle = expr_int( a, v );
		}
		else if( !strcmp( a, "--kappa" ) )
		{
			char buf[256];
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify kappa value!" );
			snprintf( buf, sizeof buf, " -k %s ", v );
			free( o->kappa ); o->kappa = xstrdup( buf );
		}
		else if( !strcmp( a, "--fmodel" ) ) { free( o->fmodel ); o->fmodel = xstrdup( " -a " ); }
		else if( !strcmp( a, "--nwildcard" ) ) { free( o->nmodel ); o->nmodel = xstrdup( " -: " ); }
		else if( !strcmp( a, "--nzero" ) ) { free( o->nmodel ); o->nmodel = xstrdup( "  " ); }
		else if( !strcmp( a, "--jtt" ) || !strcmp( a, "--kimura" ) || !strcmp( a, "--tm" ) || !strcmp( a, "--bl" ) )
		{
			char buf[256];
			const char *v = NEXTARG;
			if( !strcmp( a, "--bl" ) && !starts_with_digit( v ) ) die( "blosum %s?", v );
			snprintf( buf, sizeof buf, " -%c %s", !strcmp( a, "--tm" ) ? 'm' : !strcmp( a, "--bl" ) ? 'b' : 'j', v );
			free( o->sbstmodel ); o->sbstmodel = xstrdup( buf );
			o->f2clext = "-N";
		}
		else if( !strcmp( a, "--op" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify op!" );
			o->gop = v;
		}
		else if( !strcmp( a, "--opdist" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify opdist!" );
			o->gopdist = v;
			o->opdistspecified = 1;
		}
		else if( !strcmp( a, "--ep" ) )
		{
			free( o->aof ); o->aof = awknum( -1.0 * atof( NEXTARG ) );
		}
		else if( !strcmp( a, "--exp" ) )
		{
			free( o->gexp ); o->gexp = awknum( -1.0 * atof( NEXTARG ) );
		}
		else if( !strcmp( a, "--auto" ) ) unsupported( a );
		else
		{
			/* Options of upstream MAFFT that cmafft does not handle yet. */
			fprintf( stderr, "cmafft: unknown or unsupported option: %s\n", a );
			exit( 1 );
		}
	}
#undef NEXTARG
	if( i != argc - 1 ) { usage(); exit( 1 ); }
	o->infile = argv[argc-1];

	if( !o->opdistspecified ) o->gopdist = o->gop;
	if( o->numthreadstb < 0 ) o->numthreadstb = o->numthreads < 16 ? o->numthreads : 16;
}

/* ------------------------------------------------------------------------ */
/* input                                                                     */

static char *read_input( const char *path, size_t *len )
{
	FILE *fp = strcmp( path, "-" ) ? fopen( path, "rb" ) : stdin;
	size_t cap = 1 << 16, n = 0, r;
	char *buf;

	if( !fp ) die( "cmafft: Cannot open %s.", path );
	buf = xmalloc( cap + 2 );
	while( ( r = fread( buf + n, 1, cap - n, fp ) ) > 0 )
	{
		n += r;
		if( n == cap )
		{
			cap *= 2;
			buf = realloc( buf, cap + 2 );
			if( !buf ) die( "cmafft: out of memory" );
		}
	}
	if( fp != stdin ) fclose( fp );

	/* cat "$1" | tr "\r" "\n" > infile; echo "" >> infile */
	for( r=0; r<n; r++ ) if( buf[r] == '\r' ) buf[r] = '\n';
	buf[n++] = '\n';
	buf[n] = 0;
	*len = n;
	return buf;
}

/* grep -c '^[>|=]' */
static int count_titles( const char *buf, size_t len )
{
	size_t i;
	int n = 0, bol = 1;
	for( i=0; i<len; i++ )
	{
		if( bol && ( buf[i] == '>' || buf[i] == '|' || buf[i] == '=' ) ) n++;
		bol = ( buf[i] == '\n' );
	}
	return n;
}

/* grep -c '^[[:blank:]]\+>' must be 0 */
static void check_format( const char *buf, size_t len )
{
	size_t i = 0;
	while( i < len )
	{
		size_t j = i;
		while( j < len && ( buf[j] == ' ' || buf[j] == '\t' ) ) j++;
		if( j > i && j < len && buf[j] == '>' )
			die( "The first character of a description line must be \n"
			     "the greater-than (>) symbol, not a blank." );
		while( j < len && buf[j] != '\n' ) j++;
		i = j + 1;
	}
}

/* ------------------------------------------------------------------------ */
/* stage arguments -> module options                                         */

/* disttbfast converts penalties with (int)( atof( s ) * 1000 - 0.5 ) */
static int milli( const char *s )
{
	return (int)( atof( s ) * 1000 - 0.5 );
}

/* Interpret the disttbfast-style argument vector the way disttbfast's
 * option parser does, filling the module option structs. */
static void stage_args_to_opts( const argvec *av, scoring_opts *so, progressive_opts *po, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	progressive_opts_default( po );
	po->use_fft = 0;
	po->outgap = 1;
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		switch( a[1] )
		{
			case 'b': so->model = SCORING_BLOSUM; so->nblosum = atoi( v ); i++; break;
			case 'j': so->model = SCORING_JTT; so->pamN = atoi( v ); i++; break;
			case 'm': so->model = SCORING_TM; so->pamN = atoi( v ); i++; break;
			case 'k': so->kimuraR = atoi( v ); i++; break;
			case 'a': so->fmodel = 1; break;
			case ':': so->nwildcard = 1; break;
			case 'D': *seqtype = 'd'; break;
			case 'P': *seqtype = 'p'; break;
			case 'f': so->ppenalty = milli( v ); i++; break;
			case 'V': so->ppenalty_dist = milli( v ); i++; break;
			case 'g': so->ppenalty_ex = milli( v ); i++; break;
			case 'h': so->poffset = milli( v ); i++; break;
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'E': po->nguidetree = atoi( v ); i++; break;
			case 'F': po->use_fft = 1; break;
			case 'G': po->force_fft = 1; break;
			case 'X': po->sueff = atof( v ); i++; break;
			case 'O': po->outgap = 0; break;
			case 'u': po->unweighted = 1; break;
			case 'L': po->legacygapcost = 1; break;
			case 'q': case 's': case 'W': case 'C': case 'x': i++; break;
			default: break;
		}
	}
}

/* Substitution model and gap penalty options shared by the stages. */
static int model_arg( char c, const char *v, scoring_opts *so, char *seqtype )
{
	switch( c )
	{
		case 'b': so->model = SCORING_BLOSUM; so->nblosum = atoi( v ); return 1;
		case 'j': so->model = SCORING_JTT; so->pamN = atoi( v ); return 1;
		case 'm': so->model = SCORING_TM; so->pamN = atoi( v ); return 1;
		case 'k': so->kimuraR = atoi( v ); return 1;
		case 'f': so->ppenalty = milli( v ); return 1;
		case 'g': so->ppenalty_ex = milli( v ); return 1;
		case 'h': so->poffset = milli( v ); return 1;
		case 'a': so->fmodel = 1; return 0;
		case ':': so->nwildcard = 1; return 0;
		case 'D': *seqtype = 'd'; return 0;
		case 'P': *seqtype = 'p'; return 0;
		default: return -1;
	}
}

/* dndpre's option parser (only what affects the distances) */
static void dndpre_args_to_opts( const argvec *av, scoring_opts *so, int *maxdist, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	*maxdist = 1;
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'M': *maxdist = atoi( v ); i++; break;
			case 'y': case 'K': case 'I': case 'i': case 'C': i++; break;
			default: break;
		}
	}
}

/* dvtditr's option parser */
static void dvtditr_args_to_opts( const argvec *av, scoring_opts *so, refine_opts *ro, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	so->RNAppenalty = so->RNAppenalty_ex = so->RNApthr = SCORING_NOTSPECIFIED;
	refine_opts_default( ro );
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'Q':
				so->penalty_shift_factor = atof( v );
				if( so->penalty_shift_factor < 100.0 && so->penalty_shift_factor != 2.0 )
					so->penalty_shift_factor = 2.0;
				i++; break;
			case 'c': so->consweight_multi = atof( v ); i++; break;
			case 'z': so->fftThreshold = atoi( v ); i++; break;
			case 'w': so->fftWinSize = atoi( v ); i++; break;
			case 'I': ro->niter = atoi( v ); i++; break;
			case 'X': ro->sueff = atof( v ); i++; break;
			case 'W': ro->minimumweight = atof( v ); i++; break;
			case 'u': ro->unweighted = 1; break;
			case 't': i++; break;   /* random seed (0) */
			case 'L': ro->legacygapcost = 1; break;
			case 'N': ro->nevermemsave = 1; break;
			case 'E': case 's': case 'C': case 'p': case 'K': i++; break;
			default: break;
		}
	}
}

/* dndpre -y $distformat $seqtype $model -M 2 -C $numthreads
 * dvtditr -W $minimumweight $bunkatsuopt -E $fixthreshold -s $unalignlevel
 *   $legacygapopt $mergearg $outnum -C $numthreadsit -t $randomseed $rnaoptit
 *   $memopt $scorecalcopt $localparam -z 50 $seqtype $model -f "-"$gop
 *   -Q $spfactor -h $aof -I $iterate $weightopt $treeinopt $algoptit $treealg
 *   -p $parallelizationstrategy $scoreoutarg -K $nadd
 * Replaces *aln (and *order) with the refined alignment. */
static void iterative_refinement( const options *o, char seqtype, int nseq, char ***aln, int **order )
{
	argvec av = { 0, 0, NULL };
	scoring_opts so;
	refine_opts ro;
	scoring sc;
	char buf[512], **refined;
	double **dist;
	int maxdist, i, numthreadsit = o->numthreads < 8 ? o->numthreads : 8;

	if( nseq < 2 )
		die( "At least 2 sequences should be input!\nOnly %d sequence found.", nseq );

	av_push( &av, "dndpre" );
	av_words( &av, "-y hat2" );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel );
	av_words( &av, o->kappa );
	av_words( &av, o->fmodel );
	av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-M 2 -C %d", o->numthreads );
	av_words( &av, buf );
	dndpre_args_to_opts( &av, &so, &maxdist, &seqtype );
	so.seqtype = seqtype;
	if( scoring_init( &sc, &so, nseq, *aln ) ) exit( 1 );
	dist = refine_distance_matrix( &sc, nseq, *aln, maxdist );
	av_free( &av );

	av_push( &av, "dvtditr" );
	snprintf( buf, sizeof buf, "-W 0.00001 -E 0.0 -s %s", o->unalignlevel );
	av_words( &av, buf );
	av_words( &av, o->legacygapopt );
	snprintf( buf, sizeof buf, "-C %d -t 0 -F -z 50", numthreadsit );
	av_words( &av, buf );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel );
	av_words( &av, o->kappa );
	av_words( &av, o->fmodel );
	av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-f -%s -Q %s -h %s -I %d", o->gop, o->spfactor, o->aof, o->iterate );
	av_words( &av, buf );
	av_words( &av, o->weightopt );
	av_words( &av, o->treealg );
	av_words( &av, "-p BAATARI2 -K 0" );
	dvtditr_args_to_opts( &av, &so, &ro, &seqtype );
	so.seqtype = seqtype;
	if( scoring_init( &sc, &so, nseq, *aln ) ) exit( 1 );
	free( *order );
	refine_alignment( &ro, &sc, nseq, *aln, dist, &refined, order );
	av_free( &av );

	for( i=0; i<nseq; i++ ) free( (*aln)[i] );
	free( *aln );
	*aln = refined;
}

/* ------------------------------------------------------------------------ */
/* main                                                                      */

int main( int argc, char **argv )
{
	options o;
	char *input, *strategy, **alnseq = NULL;
	size_t inlen;
	scoring sc;
	int nseq, cycledisttbfast, rc, *order = NULL;
	argvec av = { 0, 0, NULL };
	char buf[512];
	FILE *outfp;
	seqset aln;
	out_options oo;

	parse_options( &o, argc, argv );

	if( strcmp( o.distance, "ktuples" ) ) unsupported( o.distance );
	if( o.quiet && !freopen( "/dev/null", "w", stderr ) ) die( "cmafft: cannot silence stderr" );

	input = read_input( o.infile, &inlen );
	check_format( input, inlen );
	nseq = count_titles( input, inlen );

	if( nseq == 2 ) o.cycle = 1;
	if( o.cycle > 3 ) o.cycle = 3;
	if( o.iterate > 16 ) o.iterate = 16;   /* iteratelimit for BAATARI2 */
	if( nseq > 60000 && o.iterate > 1 )
		die( "Too many sequences to perform iterative refinement!\nPlease use a progressive method." );

	cycledisttbfast = o.cycle == 0 ? 1 : o.cycle;

	/* strategy name, as printed in the clustal header */
	if( o.iterate > 0 )
		snprintf( buf, sizeof buf, "%sNS-i", o.fft ? "FFT-" : "NW-" );
	else
		snprintf( buf, sizeof buf, "%sNS-%d", o.fft ? "FFT-" : "NW-", o.cycle );
	strategy = xstrdup( buf );

	/* disttbfast -q $npickup -E $cycledisttbfast -V "-"$gopdist -s $unalignlevel
	 *   $legacygapopt $mergearg -W $tuplesize $termgapopt $outnum $addarg
	 *   $add2ndhalfarg -C $numthreads-$numthreadstb $memopt $weightopt
	 *   $treeinopt $treeoutopt $distoutopt $seqtype $model -g $gexp
	 *   -f "-"$gop -Q $spfactor -h $aof $param_fft $algopt $treealg
	 *   $scoreoutarg $anchoropt -x $terminalmargin $oneiterationopt */
	av_push( &av, "disttbfast" );
	av_words( &av, "-q 0" );
	snprintf( buf, sizeof buf, "-E %d -V -%s -s %s", cycledisttbfast, o.gopdist, o.unalignlevel );
	av_words( &av, buf );
	av_words( &av, o.legacygapopt );
	snprintf( buf, sizeof buf, "-W %d", o.tuplesize );
	av_words( &av, buf );
	av_words( &av, o.termgapopt );
	snprintf( buf, sizeof buf, "-C %d-%d", o.numthreads, o.numthreadstb );
	av_words( &av, buf );
	av_words( &av, o.weightopt );
	av_words( &av, o.seqtype );
	av_words( &av, o.sbstmodel );
	av_words( &av, o.kappa );
	av_words( &av, o.fmodel );
	av_words( &av, o.nmodel );
	snprintf( buf, sizeof buf, "-g %s -f -%s -Q %s -h %s", o.gexp, o.gop, o.spfactor, o.aof );
	av_words( &av, buf );
	av_words( &av, o.forcefft ? " -G " : o.fft ? " -F " : " " );
	av_words( &av, o.treealg );
	snprintf( buf, sizeof buf, "-x %d", o.terminalmargin );
	av_words( &av, buf );

	{
		scoring_opts so;
		progressive_opts po;
		seqset in;
		char seqtype = 0;

		stage_args_to_opts( &av, &so, &po, &seqtype );
		if( so.nblosum < 0 ) unsupported( "--aamatrix" );
		memset( &in, 0, sizeof in );
		if( seqset_parse_input( &in, input, inlen, &seqtype ) ) exit( 1 );
		so.seqtype = seqtype;
		if( scoring_init( &sc, &so, in.n, in.seq ) ) exit( 1 );

		rc = progressive_align( &po, &sc, in.n, in.seq, &alnseq, &order );
		if( rc != 0 ) exit( 1 );

		if( o.iterate > 0 )
			iterative_refinement( &o, seqtype, in.n, &alnseq, &order );
		aln.n = in.n;
		aln.name = in.name;
		aln.seq = alnseq;
		for( int i=0; i<in.n; i++ ) free( in.seq[i] );
		free( in.seq );
	}

	/* output (f2cl) */
	memset( &oo, 0, sizeof oo );
	oo.format = o.outputformat;
	oo.linelength = o.linelength;
	oo.namelength = o.namelength;
	oo.comment = strategy;
	oo.extendedalphabet = !strcmp( o.f2clext, "-E" );
	oo.order = ( o.outorder_aligned && order ) ? order : NULL;

	outfp = stdout;
	if( o.outputfile && !( outfp = fopen( o.outputfile, "w" ) ) ) die( "cmafft: cannot write %s", o.outputfile );
	write_alignment( outfp, &aln, &oo );
	if( outfp != stdout ) fclose( outfp );

	seqset_free( &aln );
	av_free( &av );
	free( input );
	free( order );
	free( strategy );
	return 0;
}
