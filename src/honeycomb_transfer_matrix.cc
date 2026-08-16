/*
 * ============================================================================
 *  Transfer-matrix Lyapunov exponents and localization length
 *  for a disordered graphene (honeycomb-lattice) nanoribbon
 * ============================================================================
 *
 *  Original honeycomb-lattice transfer-matrix code created by Arash Bellafard
 *  at UCLA, January 2011.  Cleaned and corrected here (see honeycomb.hpp).
 *
 *  Physics
 *  -------
 *  A single electron hops on a honeycomb-lattice strip of width m unit cells
 *  (transfer-matrix dimension M = 2m) with random on-site potentials
 *  V_i in [-W/2, W/2] (Anderson disorder of strength W).  The ribbon is
 *  quasi-one-dimensional, so every state is exponentially localized.
 *
 *  Method
 *  ------
 *  Recast the tight-binding equation as a transfer matrix advancing the
 *  amplitudes slice-by-slice.  Propagate m orthonormal vectors, re-orthonormalize
 *  each slice (Gram-Schmidt), and average the log growth rates to get the
 *  Lyapunov exponents gamma_j.  The smallest positive one sets the localization
 *  length xi = 1/gamma_min (in slice units); larger disorder W -> shorter xi.
 *
 *  Build:  g++ -O2 honeycomb_transfer_matrix.cc -o honeycomb_tm
 *  Run:    ./honeycomb_tm [m] [n] [s] [W]
 *          m=16 (half-width), n=2000 (blocks), s=10 (slices/block), W=1
 *  Output: Lyapunov spectrum + localization length to stdout and
 *          appended to lyapunov_m<mmm>.dat
 * ============================================================================
 */

#include "honeycomb.hpp"

int main(int argc, char **argv)
{
	int  m = (argc > 1) ? atoi(argv[1]) : 16;
	long n = (argc > 2) ? atol(argv[2]) : 2000;
	int  s = (argc > 3) ? atoi(argv[3]) : 10;
	double W = (argc > 4) ? atof(argv[4]) : 1.0;

	srand48(20110114);   // fixed seed -> reproducible

	Honeycomb hc(m, n, s);
	double *spectrum = new double[m];
	double xi;
	hc.run(W, spectrum, &xi);

	char fname[64];
	snprintf(fname, sizeof fname, "lyapunov_m%03i.dat", m);
	FILE *fp = fopen(fname, "a");
	fprintf(fp, "# m=%d n=%ld s=%d W=%g   xi=%.4f\n", m, n, s, W, xi);
	for (int j = 0; j < m; j++) fprintf(fp, "%d\t%g\n", j, spectrum[j]);
	fclose(fp);

	printf("m=%d  W=%g   localization length xi = %.4f slices\n", m, W, xi);
	printf("Lyapunov spectrum (descending):\n");
	for (int j = 0; j < m; j++) printf("  gamma[%2d] = %g\n", j, spectrum[j]);

	delete [] spectrum;
	return 0;
}
