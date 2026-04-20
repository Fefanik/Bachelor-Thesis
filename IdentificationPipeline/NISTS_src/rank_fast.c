#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/matrix.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"

double Rank_fast(int n){

	unsigned int matrix[32];
	//unsigned int * p_array = (unsigned int*)array;
	unsigned char *p_array = array;
	int N, i, r;
	double p_value, product, chi_squared, arg1, p_32, p_31, p_30, R, F_32, F_31, F_30;

	N = n / 1024;

	if (isZero(N)) {
		p_value = 0.00;
		return p_value;
	}

	// COMPUTE PROBABILITIES
	r = 32;
	product = 1.0;
	for (i = 0; i <= r - 1; ++i)
		product *= ((1.e0 - pow((double)2.0, (double)i - 32))*(1.e0 - pow((double)2, (double)i - 32))) / (1.e0 - pow((double)2, (double)i - r));
	p_32 = pow((double)2, (double)r*(32 + 32 - r) - 32 * 32) * product;

	r = 31;
	product = 1;
	for (i = 0; i <= r - 1; ++i)
		product *= ((1.e0 - pow((double)2, (double)i - 32))*(1.e0 - pow((double)2, (double)i - 32))) / (1.e0 - pow((double)2, (double)i - r));
	p_31 = pow((double)2, (double)r*(32 + 32 - r) - 32 * 32) * product;

	p_30 = 1 - (p_32 + p_31);

	F_32 = 0;
	F_31 = 0;
	// FOR EACH 32x32 MATRIX
	for (i = 0; i < N; i++)
	{
		//if(i % 10000 == 0)cout << i << endl;
		memcpy(matrix, p_array, 128);
		/*for( i = 0; i < 32; i++)
		{
		matrix[i] = *(p_array++);
		}*/
		p_array = p_array + 128;

		R = Mrank(matrix);
		if (R == 32)F_32++;
		if (R == 31)F_31++;
	}

	F_30 = (double)N - (F_32 + F_31);

	chi_squared = (pow((double)F_32 - (double)(N)*p_32, 2.0) / ((double)(N)*p_32) +
		pow((double)F_31 - (double)(N)*p_31, 2.0) / ((double)(N)*p_31) +
		pow((double)F_30 - (double)(N)*p_30, 2.0) / ((double)(N)*p_30));

	arg1 = -chi_squared / 2.e0;

	p_value = exp(arg1);
	//printf("%f\n",p_value);
	return p_value;
}