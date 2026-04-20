#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/erf.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"

double Frequency_fast(int n)
{
	int int_sum, i, j;
	double	f, s_obs, p_value, sum, sqrt2 = 1.41421356237309504880;
	
	int LUT_HW_size = 16;
	signed char *LUT_HW = LUT_HW_16;
	
	
	const int Tsize = 64;
	uint64_t *pblock;
	uint64_t help;
	const unsigned int mask = (1 << LUT_HW_size) - 1;

	sum = 0.0;
	int_sum = 0;

	pblock = (uint64_t*)array;
	help = *pblock;
	i = 0;
	for ( ; i < n + 1 - Tsize; i += Tsize) {
		for (j = 0; j < Tsize / LUT_HW_size; j++){
			int_sum += LUT_HW[help & mask];
			help >>= LUT_HW_size;
		}
		help = *(++pblock);
	}

	for (; i < n; i++) {
		help = get_nth_block4(array, i);
		int_sum += help & 1;
	}

	sum = int_sum - (n - int_sum);
	s_obs = fabs(sum) / sqrt(n);
	f = s_obs / sqrt2;
	p_value = erfc(f);
	//printf("%f\n",p_value);
    return p_value;
}