#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/BM.h"
#include "../include/BMA.h"
#include "../include/stat_fncs.h"


double LinearComplexity_fast(int M, int n)
{
	int       i, ii, j, N, L, parity, sign, K = 6, nu[7];
	double    p_value, T_, mean, chi2;
	double    pi[7] = { 0.01047, 0.03125, 0.12500, 0.50000, 0.25000, 0.06250, 0.020833 };
	int size;
	//double low, up;
	BMAint *d_b, *d_c, *d_t, *S;

	size = (M + sizeof(BMAint)* 8) / (sizeof(BMAint)* 8) + 4 /* pro jistotu: */ + 100;

	d_b = (BMAint*)malloc(sizeof(BMAint)*size);
	d_c = (BMAint*)malloc(sizeof(BMAint)*size);
	d_t = (BMAint*)malloc(sizeof(BMAint)*size);
	S = (BMAint*)malloc(sizeof(BMAint)*size);

	N = (int)floor(n / M);

	if ((parity = (M + 1) % 2) == 0)
		sign = -1;
	else
		sign = 1;
	mean = M / 2.0 + (9.0 + sign) / 36.0 - 1.0 / pow(2, M) * (M / 3.0 + 2.0 / 9.0);
	if ((parity = M % 2) == 0)
		sign = 1;
	else
		sign = -1;

	//low = (2.5 - 2.0 / 9.0) / sign + mean;
	//up = (-2.5 - 2.0 / 9.0) / sign + mean;


	for (i = 0; i<K + 1; i++)
		nu[i] = 0;

	for (ii = 0; ii<N; ii++) {

		j = 0;
		for (i = M*ii; i < M*(ii + 1); i += 32)
		{
			S[j] = get_nth_block_effect(array, i);
			j++;
		}
		//if((M % 32) != 0) S[j] &= ((M % 32) << 1);

		L = BM_JOURNAL(d_b, d_c, d_t, S, M);
		T_ = sign * (L - mean) + 2.0 / 9.0;


		if (T_ <= -2.5)
			nu[0]++;
		else if (T_ > -2.5 && T_ <= -1.5)
			nu[1]++;
		else if (T_ > -1.5 && T_ <= -0.5)
			nu[2]++;
		else if (T_ > -0.5 && T_ <= 0.5)
			nu[3]++;
		else if (T_ > 0.5 && T_ <= 1.5)
			nu[4]++;
		else if (T_ > 1.5 && T_ <= 2.5)
			nu[5]++;
		else
			nu[6]++;
	}
	chi2 = 0.00;

	for (i = 0; i<K + 1; i++)
	{
		chi2 += pow(nu[i] - N*pi[i], 2) / (N*pi[i]);
		//printf("%d ",nu[i]);
	}

	p_value = cephes_igamc(K / 2.0, chi2 / 2.0);
	free(d_b);
	free(d_c);
	free(d_t);
	free(S);
    return p_value;
}