/*
 * honeycomb.hpp
 *
 * Transfer-matrix engine for a disordered graphene (honeycomb-lattice)
 * nanoribbon: propagates m orthonormal vectors across the ribbon, with
 * Gram-Schmidt re-orthonormalization each slice, to extract the Lyapunov
 * exponents (and hence the localization length).
 *
 * See src/honeycomb_transfer_matrix.cc for the physics and method notes.
 * Original honeycomb-lattice code by Arash Bellafard (UCLA, 2011); this is a
 * cleaned and corrected version.
 */

#ifndef HONEYCOMB_HPP
#define HONEYCOMB_HPP

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <functional>

class Honeycomb
{
public:
	Honeycomb(int m_, long n_, int s_) : m(m_), M(2*m_), s(s_), n(n_)
	{
		iniM  = alloc(M, m);
		tnM   = alloc(M, M);
		multM = alloc(M, m);
		gamma = new double[m];
	}

	~Honeycomb()
	{
		freem(iniM, M); freem(tnM, M); freem(multM, M);
		delete [] gamma;
	}

	// Propagate over n blocks of s slices; return the m Lyapunov exponents
	// (descending) and the localization length xi = 1/gamma_min.
	void run(double W, double *spectrum_out, double *xi_out)
	{
		reset();
		for (long b = 0; b < n; b++)
			propagateBlock(W);

		finalize(spectrum_out, (double)(n * s), xi_out);
	}

	// Like run(), but also log the running Lyapunov estimates to `fp` at a
	// geometric sequence of block counts -- useful for showing convergence.
	void runLogged(double W, FILE *fp)
	{
		reset();
		long next = 1;
		for (long b = 1; b <= n; b++)
		{
			propagateBlock(W);
			if (b == next || b == n)
			{
				long slices = b * s;
				fprintf(fp, "%ld", slices);
				double gmin = 1e300;
				for (int j = 0; j < m; j++)
				{
					double g = gamma[j] / (double)slices;
					fprintf(fp, "\t%g", g);
					if (g > 0 && g < gmin) gmin = g;
				}
				fprintf(fp, "\t%g\n", (gmin < 1e299) ? 1.0 / gmin : 0.0);
				next = (long)(next * 1.3) + 1;
			}
		}
	}

	int width() const { return m; }

private:
	int m, M, s;
	long n;
	double **iniM, **tnM, **multM, *gamma;

	void reset()
	{
		for (int i = 0; i < M; i++)
			for (int j = 0; j < m; j++)
				iniM[i][j] = (i < m && i == j) ? 1.0 : 0.0;
		for (int j = 0; j < m; j++)
			gamma[j] = 0.0;
	}

	void propagateBlock(double W)
	{
		for (int step = 0; step < s; step++)
		{
			buildTransfer(W);
			multiply();
			copyBack();
		}
		orthonormalize();
		copyBack();
	}

	void finalize(double *spectrum_out, double total, double *xi_out)
	{
		for (int j = 0; j < m; j++)
			spectrum_out[j] = gamma[j] / total;
		std::sort(spectrum_out, spectrum_out + m, std::greater<double>());

		double gmin = 1e300;
		for (int j = 0; j < m; j++)
			if (spectrum_out[j] > 0 && spectrum_out[j] < gmin)
				gmin = spectrum_out[j];
		*xi_out = (gmin < 1e299) ? 1.0 / gmin : 0.0;
	}

	// One honeycomb-ribbon transfer slice with on-site disorder of strength W.
	void buildTransfer(double W)
	{
		for (int i = 0; i < M; i++)
			for (int j = 0; j < M; j++)
			{
				if ((j < m) && (i < m))            // upper-left: slice Hamiltonian
				{
					if (i == j)                    tnM[i][j] = (drand48() - 0.5) * W;
					else if (i == j-1)             tnM[i][j] = -1.0;
					else if (i-1 == j)             tnM[i][j] = -1.0;
					else if (j == m-1 && i == 0)   tnM[i][j] = -1.0;   // periodic width
					else if (j == 0 && i == m-1)   tnM[i][j] = -1.0;
					else                           tnM[i][j] = 0.0;
				}
				else if ((j >= m) && (i < m))      // upper-right: -I
					tnM[i][j] = (i == j-m) ? -1.0 : 0.0;
				else if ((j < m) && (i >= m))      // lower-left: +I
					tnM[i][j] = ((i-m) == j) ? 1.0 : 0.0;
				else
					tnM[i][j] = 0.0;
			}
	}

	void multiply()   // multM = tnM * iniM
	{
		for (int i = 0; i < M; i++)
			for (int j = 0; j < m; j++)
			{
				double acc = 0.0;
				for (int k = 0; k < M; k++)
					acc += tnM[i][k] * iniM[k][j];
				multM[i][j] = acc;
			}
	}

	void copyBack()   // iniM <- multM
	{
		for (int i = 0; i < M; i++)
			for (int j = 0; j < m; j++)
				iniM[i][j] = multM[i][j];
	}

	// Gram-Schmidt orthonormalization; accumulate ln(norm) into gamma.
	void orthonormalize()
	{
		for (int j = 0; j < m; j++)
		{
			for (int i = 0; i < j; i++)
			{
				double num = 0.0, den = 0.0;
				for (int k = 0; k < M; k++)
				{
					num += multM[k][i] * multM[k][j];
					den += multM[k][i] * multM[k][i];
				}
				double proj = num / den;
				for (int k = 0; k < M; k++)
					multM[k][j] -= proj * multM[k][i];
			}

			double norm2 = 0.0;
			for (int i = 0; i < M; i++)
				norm2 += multM[i][j] * multM[i][j];
			double norm = std::sqrt(norm2);

			gamma[j] += std::log(norm);

			double inv = 1.0 / norm;
			for (int i = 0; i < M; i++)
				multM[i][j] *= inv;
		}
	}

	static double **alloc(int r, int c)
	{
		double **a = new double *[r];
		for (int i = 0; i < r; i++) a[i] = new double[c];
		return a;
	}
	static void freem(double **a, int r)
	{
		for (int i = 0; i < r; i++) delete [] a[i];
		delete [] a;
	}
};

#endif // HONEYCOMB_HPP
