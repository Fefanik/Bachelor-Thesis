#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/erf.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"

double Runs_fast(int n) {
	int		S=0, i, j;
	double	pi, erfc_arg, p_value;
	double V;

	//unsigned int NumberOfRuns = 0;
	
	int LUT_HW_size = 16;
	signed char *LUT_HW = LUT_HW_16;


	const int Tsize = 64;
	uint64_t *pblock;
	uint64_t help;
	const unsigned int mask = (1 << LUT_HW_size) - 1;

	S = 0;

	pblock = (uint64_t*)array;
	help = *pblock;
	
	for (i = 0; i < n + 1 - Tsize; i += Tsize) {
		for (j = 0; j < Tsize / LUT_HW_size; j++){
			S += LUT_HW[help & mask];
			help >>= LUT_HW_size;
		}
		help = *(++pblock);
	}

	for (; i < n; i++) {
		help = get_nth_block4(array, i);
		S += help & 1;
	}

	pi = (double)S / (double)n;

	if (fabs(pi - 0.5) > (2.0 / sqrt(n))) {
		p_value = 0.0;
	}
	else {

		V = 1;
		pblock = (uint64_t*)array;
		
		for (i = 0; i < n - Tsize - 1; i += Tsize)
		{
			help = *pblock;
			++pblock;

			help = help ^ (help >> 1) ^ (*pblock << (Tsize - 1));

			V += LUT_HW_16[help & 0xFFFF]; help >>= LUT_HW_size;
			V += LUT_HW_16[help & 0xFFFF]; help >>= LUT_HW_size;
			V += LUT_HW_16[help & 0xFFFF]; help >>= LUT_HW_size;
			V += LUT_HW_16[help & 0xFFFF]; 	
		}

		for (; i + 1 < n; i++)
		{
			if ((get_nth_block_effect(array, i ) & 1) != (get_nth_block_effect(array, i + 1) & 1))
				V++;
		}

		erfc_arg = fabs((double)V - 2.0 * n * pi * (1 - pi)) / (2.0 * pi * (1 - pi) * sqrt(2 * n));
		p_value = erfc(erfc_arg);
		//printf("Pval: %lf sum %lf", p_value, V);
    }
	//printf("%f ",p_value);
    return p_value;
}