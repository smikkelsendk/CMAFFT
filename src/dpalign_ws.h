/* Private: layout of dp_workspace, shared by dpalign.c and fftalign.c. */
#ifndef CMAFFT_DPALIGN_WS_H
#define CMAFFT_DPALIGN_WS_H

struct fft_state;
void fft_state_free( struct fft_state *f );

struct dp_workspace {
	/* pairwise (dp_align11) buffers, sized for lengths up to len1 x len2 */
	int len1, len2;
	double *w1, *w2, *match, *initverticalw, *lastverticalw, *m;
	int *mp;
	char *mseq1, *mseq2;
	int **ijp;          /* traceback, (len1+10) x (len2+10) */
	int ijp1, ijp2;
	double (*amino_dyn)[256];   /* letter-indexed copy of the dynamic matrix */

	/* profile (dp_align_profile) buffers; orlgth1/2 follow A__align's
	 * growth rule because profile reuse is disabled on every regrowth */
	struct {
		int orlgth1, orlgth2, nalpha;
		double *w1, *w2, *match, *initverticalw, *lastverticalw, *m;
		int *mp;
		double *ogcp1, *ogcp1o, *ogcp2, *ogcp2o, *fgcp1, *fgcp1o, *fgcp2, *fgcp2o;
		double **cpmx1, **cpmx2;
		double *gapfreq1, *gapfreq2;
		double **doublework;   /* sparse copy of the second profile */
		int **intwork;
		int nwork;
		double *scarr;
		int previousfirstlen, previousicyc, previousfirstmem, previouscall;
	} pf;

	struct fft_state *fft;   /* FFT aligner state (fftalign.c), lazily created */
};

#endif
