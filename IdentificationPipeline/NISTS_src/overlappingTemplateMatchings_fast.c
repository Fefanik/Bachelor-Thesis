#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/utilities.h"
#include "../include/cephes.h"  
#include "../include/tools.h"  
#include "../include/stat_fncs.h"

double	Pr(int u, double eta);

double OverlappingTemplateMatchings_fast(int m, int n)
{
	int				i;
	double			W_obs, eta, sum, chi2, p_value, lambda;
	int				M, N, K = 5;
	unsigned int	nu[6] = { 0, 0, 0, 0, 0, 0 }, sequence;
	double			pi[6] = { 0.364091, 0.185659, 0.139381, 0.100571, 0.0704323, 0.139865 };

	unsigned int    window, /* **Wj = NULL, */ mask;
	int				block;
	unsigned char* pbyte;

	M = 1032;
	N = n / M;
	sequence = (1 << m) - 1;
	mask = (1 << m) - 1;

	lambda = (double)(M - m + 1) / pow(2, m);
	eta = lambda / 2.0;
	sum = 0.0;
	for (i = 0; i<K; i++) {			/* Compute Probabilities */
		pi[i] = Pr(i, eta);
		sum += pi[i];
	}
	pi[K] = 1 - sum;

	for (block = 0; block < N; block++)
	{
		W_obs = 0;
		i = block*M;
		while (i % 8 != 0 && i < (block+1)*M - m + 1){
			window = get_nth_block4(array, i);
			if ((window & mask) == sequence) ++W_obs;
			i++;
		}

		pbyte = array + i / 8;
		window = get_nth_block4(array, i);

		for (; i < (block + 1)*M - m + 1 - 8; i += 8) {
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs; window >>= 1;
			if ((window & mask) == sequence) ++W_obs;
			window = *(unsigned int*)(++pbyte);
		}

		for (; i < (block + 1)*M - m + 1; i++) {
			window = get_nth_block4(array, i);
			if ((window & mask) == sequence) ++W_obs;
		}

		if (W_obs <= 4)
			nu[(int)W_obs]++;
		else
			nu[K]++;
	}


	sum = 0;
	chi2 = 0.0;                                   /* Compute Chi Square */
	for (i = 0; i<K + 1; i++) {
		chi2 += pow((double)nu[i] - (double)N*pi[i], 2) / ((double)N*pi[i]);
		sum += nu[i];
	}

	p_value = cephes_igamc(K / 2.0, chi2 / 2.0);
	return p_value;
}

double Pr(int u, double eta)
{
	int		l;
	double	sum, p;
	
	if ( u == 0 )
		p = exp(-eta);
	else {
		sum = 0.0;
		for ( l=1; l<=u; l++ )
			sum += exp(-eta-u*log(2)+l*log(eta)-cephes_lgam(l+1)+cephes_lgam(u)-cephes_lgam(l)-cephes_lgam(u-l+1));
		p = sum;
	}
	return p;
}