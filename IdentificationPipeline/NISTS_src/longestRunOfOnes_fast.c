#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/cephes.h"  
#include "../include/tools.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"

double LongestRunOfOnes_fast(int n)
{
	unsigned int    mask, tmp, processed_bits, block;

	double			p_value, chi2, pi[7];
	int				run, v_n_obs, N, i, K, M, V[7];
	unsigned int	nu[7] = { 0, 0, 0, 0, 0, 0, 0 };

	/*
	int LUT_Lrun_size = 8;
	int LUT_Lrun_Bsize = 1;

	signed char *LUT_Lrun_start = LUT_Lrun_start_8;
	signed char *LUT_Lrun_end = LUT_Lrun_end_8;
	signed char *LUT_Lrun_max = LUT_Lrun_max_8;
	*/
	
	int LUT_Lrun_size = 16;
	int LUT_Lrun_Bsize = 2;

	signed char *LUT_Lrun_start = LUT_Lrun_start_16;
	signed char *LUT_Lrun_end = LUT_Lrun_end_16;
	signed char *LUT_Lrun_max = LUT_Lrun_max_16;
	
	unsigned char *p_tmp, *p_end;

	if (n < 128) {
		return 0;
	}
	if (n < 6272) {
		K = 3;
		M = 8;
		V[0] = 1; V[1] = 2; V[2] = 3; V[3] = 4;
		pi[0] = 0.21484375;
		pi[1] = 0.3671875;
		pi[2] = 0.23046875;
		pi[3] = 0.1875;
	}
	else if (n < 750000) {
		K = 5;
		M = 128;
		V[0] = 4; V[1] = 5; V[2] = 6; V[3] = 7; V[4] = 8; V[5] = 9;
		pi[0] = 0.1174035788;
		pi[1] = 0.242955959;
		pi[2] = 0.249363483;
		pi[3] = 0.17517706;
		pi[4] = 0.102701071;
		pi[5] = 0.112398847;
	}
	else {
		K = 6;
		M = 10000;
		V[0] = 10; V[1] = 11; V[2] = 12; V[3] = 13; V[4] = 14; V[5] = 15; V[6] = 16;
		pi[0] = 0.0882;
		pi[1] = 0.2092;
		pi[2] = 0.2483;
		pi[3] = 0.1933;
		pi[4] = 0.1208;
		pi[5] = 0.0675;
		pi[6] = 0.0727;
	}




	if (M == 8)
	{
		LUT_Lrun_size = 8;
		LUT_Lrun_Bsize = 1;

		LUT_Lrun_start = LUT_Lrun_start_8;
		LUT_Lrun_end = LUT_Lrun_end_8;
		LUT_Lrun_max = LUT_Lrun_max_8;
	}

	
	N = n / M;
	run = 0;
	block = 1;
	processed_bits = 0;
	mask = get_mask(LUT_Lrun_size);
	v_n_obs = 0;
	
	p_end = array + M*N/8;
	for (p_tmp = array; p_tmp < p_end; p_tmp += LUT_Lrun_Bsize)
	{
		tmp =  *((unsigned int*)p_tmp) & mask;
		run += LUT_Lrun_start[tmp];

		if (run > v_n_obs){
			v_n_obs = run;
		}
		if (LUT_Lrun_max[tmp] > v_n_obs){
			v_n_obs = LUT_Lrun_max[tmp];
		}

		if (tmp != mask) run = LUT_Lrun_end[tmp];
		processed_bits += LUT_Lrun_size;

		if (processed_bits == M*block){
			if (v_n_obs < V[0])nu[0]++;
			else if (v_n_obs > V[K])nu[K]++;
			else nu[v_n_obs - V[0]]++;
			block++;
			v_n_obs = run = 0;
		}
	}

	
	chi2 = 0.0;
	for (i = 0; i <= K; i++)
		chi2 += ((nu[i] - N * pi[i]) * (nu[i] - N * pi[i])) / (N * pi[i]);

	p_value = cephes_igamc((double)(K / 2.0), chi2 / 2.0);

	if (isNegative(p_value) || isGreaterThanOne(p_value))
		fprintf(stats[TEST_LONGEST_RUN], "WARNING:  P_VALUE IS OUT OF RANGE.\n");

	//printf("%f\n", p_value);
    return p_value;
}
