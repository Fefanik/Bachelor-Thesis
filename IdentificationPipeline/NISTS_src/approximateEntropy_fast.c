#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/externs.h"
#include "../include/utilities.h"
#include "../include/cephes.h"  
#include "../include/tools.h"  
#include "../include/stat_fncs.h"

double ApproximateEntropy_fast(int m, int n)
{
	int				i, k, len, mi;
	double			sum, numOfBlocks, ApEn[2], apen, chi_squared, p_value;
	unsigned int	mask, help;
	int				*P;

	numOfBlocks = n;
	m++;
	mask = (1 << m) - 1;

	len = (1 << m);

	if ((P = (int*)calloc(len, sizeof(int))) == NULL) {
		return 0;
	}

	for (i = 0; i < len; i++)
		P[i] = 0;
	Histogram(0, P, m, n);

	for (i = 1; i<m; i++) {
		k = get_nth_block4(array, n - m + i)&(mask >> i);
		//printf("%d ",k);
		k ^= (((unsigned int*)array)[0] << (m - i));
		//printf("%d ",k);
		k &= mask;
		//printf("%d ",k);
		P[k]++;
	}

	//DISPLAY FREQUENCY
	sum = 0.0;
	for (i = 0; i < len / 2; i++) {
		mi = Mirrored_int(i, m - 1);
		help = P[mi] + P[mi + len / 2];
		if (help > 0)
			sum += help*log(help / numOfBlocks);
	}


	sum /= numOfBlocks;
	ApEn[0] = sum;

	sum = 0.0;
	for (i = 0; i < len; i++) {
		mi = Mirrored_int(i, m);
		if (P[mi] > 0)
			sum += P[mi] * log(P[mi] / numOfBlocks);
	}

	sum /= numOfBlocks;
	ApEn[1] = sum;

	apen = ApEn[0] - ApEn[1];
	chi_squared = 2.0*n*(log(2) - apen);
	p_value = cephes_igamc(pow(2, m - 2), chi_squared / 2.0);
	
	free(P);
    return p_value;
}