#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/externs.h"
#include "../include/cephes.h"  
#include "../include/tools.h" 
#include "../include/stat_fncs.h"
#include <omp.h>

void RandomExcursions_Multithreaded(int n) {
	int		i, k, J, x;
	int     bit_ind, window;
	int		stateX[8] = { -4, -3, -2, -1, 1, 2, 3, 4 };
	int		counter[9], nu[6][9];
	int		S_k = 0;
	double	p_value, sum, constraint;
	double	pi[5][6] = { { 0.0000000000, 0.00000000000, 0.00000000000, 0.00000000000, 0.00000000000, 0.0000000000 },
	{ 0.5000000000, 0.25000000000, 0.12500000000, 0.06250000000, 0.03125000000, 0.0312500000 },
	{ 0.7500000000, 0.06250000000, 0.04687500000, 0.03515625000, 0.02636718750, 0.0791015625 },
	{ 0.8333333333, 0.02777777778, 0.02314814815, 0.01929012346, 0.01607510288, 0.0803755143 },
	{ 0.8750000000, 0.01562500000, 0.01367187500, 0.01196289063, 0.01046752930, 0.0732727051 } };

	int chunk = n / 8;
#pragma omp parallel for schedule(static) default(none) \
shared(n, chunk, stateX, pi, pvals, array) \
private(i, k, x, J, S_k, bit_ind, window, counter, nu, p_value, sum, constraint)

	for (int sub = 0; sub < 8; sub++) {

		for (k = 0; k < 6; k++)
			for (i = 0; i < 9; i++)
				nu[k][i] = 0;
		for (i = 0; i < 9; i++)
			counter[i] = 0;
		S_k = 0;
		J = 0;

		int start = sub * chunk;
		int end   = (sub == 7) ? n : (sub + 1) * chunk;

		for (bit_ind = start; bit_ind < end; bit_ind++)
		{
			window = get_nth_block4(array, bit_ind);
			S_k += (window & 1) * 2 - 1;
			if (S_k == 0)
			{
				++J;
				for (i = 0; i < 9; i++)
				{
					if (counter[i] > 4)nu[5][i]++;
					else nu[counter[i]][i]++;
					counter[i] = 0;
				}
			}
			else
			{
				if ((S_k >= -4) && (S_k <= 4)) counter[S_k + 4]++;

			}
		}

		if (S_k)
		{
			++J;
			for (i = 0; i < 9; i++)
			{
				if (counter[i] > 4)nu[5][i]++;
				else nu[counter[i]][i]++;
				counter[i] = 0;
			}
		}

		////
		for (i = 5; i < 9; i++)
			for (k = 0; k < 6; k++)
				nu[k][i - 1] = nu[k][i];

		constraint = MAX(0.005*pow(n, 0.5), 500);
		if (J < constraint) {
				pvals.random_excursion_pvals[sub][pvals.seq_counter] = 0.0;
		}
		else {
			x = stateX[sub];
			sum = 0.;
			for (k = 0; k < 6; k++)
				sum += pow(nu[k][sub] - J*pi[(int)fabs(x)][k], 2) / (J*pi[(int)fabs(x)][k]);
			p_value = cephes_igamc(2.5, sum / 2.0);

			pvals.random_excursion_pvals[sub][pvals.seq_counter] = p_value;
		}
	}
}

void RandomExcursions_fast(int n)
{
	int		i, k, J = 0, x;
	int     bit_ind, window;
	int		stateX[8] = { -4, -3, -2, -1, 1, 2, 3, 4 };
	int		counter[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 }, nu[6][9];
	int		S_k = 0;
	double	p_value, sum, constraint;
	double	pi[5][6] = { { 0.0000000000, 0.00000000000, 0.00000000000, 0.00000000000, 0.00000000000, 0.0000000000 },
	{ 0.5000000000, 0.25000000000, 0.12500000000, 0.06250000000, 0.03125000000, 0.0312500000 },
	{ 0.7500000000, 0.06250000000, 0.04687500000, 0.03515625000, 0.02636718750, 0.0791015625 },
	{ 0.8333333333, 0.02777777778, 0.02314814815, 0.01929012346, 0.01607510288, 0.0803755143 },
	{ 0.8750000000, 0.01562500000, 0.01367187500, 0.01196289063, 0.01046752930, 0.0732727051 } };

	//int max_minus[256] = {-8,-6,-6,-4,-6,-4,-4,-2,-6,-4,-4,-2,-4,-2,-2,0,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,-1,0,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0,-5,-3,-3,-1,-3,-1,-1,0,-3,-1,-1,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0,-7,-5,-5,-3,-5,-3,-3,-1,-5,-3,-3,-1,-3,-1,-1,0,-5,-3,-3,-1,-3,-1,-1,0,-3,-1,-1,0,-2,0,-1,0,-5,-3,-3,-1,-3,-1,-1,0,-3,-1,-1,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0,-5,-3,-3,-1,-3,-1,-1,0,-3,-1,-1,0,-2,0,-1,0,-4,-2,-2,0,-2,0,-1,0,-3,-1,-1,0,-2,0,-1,0};
	//int max_plus[256] = {0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,1,1,3,0,1,1,3,1,3,3,5,0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,2,2,4,0,2,2,4,2,4,4,6,0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,1,1,3,0,1,1,3,1,3,3,5,0,1,0,2,0,1,1,3,0,1,1,3,1,3,3,5,0,1,1,3,1,3,3,5,1,3,3,5,3,5,5,7,0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,1,1,3,0,1,1,3,1,3,3,5,0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,2,2,4,0,2,2,4,2,4,4,6,0,1,0,2,0,1,1,3,0,1,0,2,0,2,2,4,0,1,0,2,0,2,2,4,0,2,2,4,2,4,4,6,0,1,0,2,0,2,2,4,0,2,2,4,2,4,4,6,0,2,2,4,2,4,4,6,2,4,4,6,4,6,6,8};
	//int byte_sum[256] = {-8,-6,-6,-4,-6,-4,-4,-2,-6,-4,-4,-2,-4,-2,-2,0,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,0,2,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,0,2,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,0,2,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-2,0,0,2,0,2,2,4,0,2,2,4,2,4,4,6,-6,-4,-4,-2,-4,-2,-2,0,-4,-2,-2,0,-2,0,0,2,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-2,0,0,2,0,2,2,4,0,2,2,4,2,4,4,6,-4,-2,-2,0,-2,0,0,2,-2,0,0,2,0,2,2,4,-2,0,0,2,0,2,2,4,0,2,2,4,2,4,4,6,-2,0,0,2,0,2,2,4,0,2,2,4,2,4,4,6,0,2,2,4,2,4,4,6,2,4,4,6,4,6,6,8};

	//move to
	/*
	#ifdef FILE_OUTPUT
	fprintf(stats[TEST_RND_EXCURSION], "\t\t\t  RANDOM EXCURSIONS TEST\n");
	fprintf(stats[TEST_RND_EXCURSION], "\t\t--------------------------------------------\n");
	fprintf(stats[TEST_RND_EXCURSION], "\t\tCOMPUTATIONAL INFORMATION:\n");
	fprintf(stats[TEST_RND_EXCURSION], "\t\t--------------------------------------------\n");
	fprintf(stats[TEST_RND_EXCURSION], "\t\t(a) Number Of Cycles (J) = %04d\n", J);
	fprintf(stats[TEST_RND_EXCURSION], "\t\t(b) Sequence Length (n)  = %d\n", n);
	#endif
	*/

	for (k = 0; k < 6; k++)
		for (i = 0; i < 9; i++)
			nu[k][i] = 0;

	for (bit_ind = 0; bit_ind < n; bit_ind++)
	{
		window = get_nth_block4(array, bit_ind);
		S_k += (window & 1) * 2 - 1;
		if (S_k == 0)
		{
			++J;
			for (i = 0; i < 9; i++)
			{
				if (counter[i] > 4)nu[5][i]++;
				else nu[counter[i]][i]++;
				counter[i] = 0;
			}
		}
		else
		{
			if ((S_k >= -4) && (S_k <= 4)) counter[S_k + 4]++;

		}
	}
	////Last cycle

	if (S_k)
	{
		++J;
		for (i = 0; i < 9; i++)
		{
			if (counter[i] > 4)nu[5][i]++;
			else nu[counter[i]][i]++;
			counter[i] = 0;
		}
	}

	////
	for (i = 5; i < 9; i++)
		for (k = 0; k < 6; k++)
		{
		nu[k][i - 1] = nu[k][i];
		}

	constraint = MAX(0.005*pow(n, 0.5), 500);
	if (J < constraint) {
		for(i=0;i<8;i++)
			pvals.random_excursion_pvals[i][pvals.seq_counter] = 0.0;
	}
	else {
		for (i = 0; i < 8; i++) {
			x = stateX[i];
			sum = 0.;
			for (k = 0; k < 6; k++)
				sum += pow(nu[k][i] - J*pi[(int)fabs(x)][k], 2) / (J*pi[(int)fabs(x)][k]);
			p_value = cephes_igamc(2.5, sum / 2.0);

			pvals.random_excursion_pvals[i][pvals.seq_counter] = p_value;
		}
	}
}
