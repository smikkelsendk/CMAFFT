/* Transitional glue between the new modules and the legacy (upstream-derived)
 * stage code, which still reads global variables.  Each function here goes
 * away once the stage code that needs it has been ported. */
#ifndef CMAFFT_LEGACY_BRIDGE_H
#define CMAFFT_LEGACY_BRIDGE_H

#include "scoring.h"

/* Copy a scoring setup into the globals that constants() used to fill. */
void scoring_export_legacy( const scoring *s );

/* Drop-in replacement for constants( nseq, seq ): builds scoring_opts from
 * the globals set by a stage's option parser, runs scoring_init() and
 * exports the result. */
void legacy_constants( int nseq, char **seq );

/* Set the globals the legacy alignment kernels read: run disttbfast's option
 * parser on the stage arguments (argv[0] is the program name), then export
 * the scoring setup. */
void legacy_kernel_globals( int argc, char **argv, const scoring *s );

#endif
