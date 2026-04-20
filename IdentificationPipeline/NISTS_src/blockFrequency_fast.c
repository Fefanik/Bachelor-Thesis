#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"

double BlockFrequency_fast(int M, int n)
{
	int		N, blockSum, block, /* n_, */ i,j, bitend;
	double  p_value, sum, pi, v, chi_squared;

	int LUT_HW_size = 16;
	signed char *LUT_HW = LUT_HW_16;
	const int Tsize = 64;
	uint64_t* pblock;
	uint64_t help;
	const unsigned int mask = (1 << LUT_HW_size) - 1;

	N = n / M; 		/* # OF SUBSTRING BLOCKS      */
	//n_ = N*M;
	sum = 0.0;

	for (block = 0; block < N; block++){
		i = block*M;
		bitend = (block+1)*M;
		blockSum = 0;

		while (i % 8 != 0 && i < bitend){
			help = get_nth_block4(array, i);
			blockSum += help & 1;
			i++;
		}

		pblock = (uint64_t*)(array+i/8);
		help = *pblock;
		for (; i < bitend + 1 - Tsize; i += Tsize) {
			for (j = 0; j < Tsize / LUT_HW_size; j++){
				blockSum += LUT_HW[help & mask];
				help >>= LUT_HW_size;
			}
			help = *(++pblock);
		}

		for (; i < bitend; i++) {
			help = get_nth_block4(array, i);
			blockSum += help & 1;
		}
		pi = (double)blockSum / (double)M;
		v = pi - 0.5;
		sum = sum + v*v;
	}
	chi_squared = 4.0 * M * sum;
	p_value = cephes_igamc(N / 2.0, chi_squared / 2.0);

    return p_value;
}