#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"

/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
		    C U M U L A T I V E  S U M S  T E S T
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
typedef struct {
    double p_value1;
    double p_value2;
} CusumResult;

CusumResult CumulativeSums_Modified(unsigned char *local_array, int n) {
    CusumResult result = {0.0, 0.0};
    int S, sup, inf, z, zrev, k, plus, minus, tmp, i, mask;
    double sum1, sum2, p_value;

    int LUT_Cusum_size = 16;
    int LUT_Cusum_Bsize = 2;
    signed char *LUT_Cusum = LUT_Cusum_16;
    signed char *LUT_Cusum_max_positiv = LUT_Cusum_max_positiv_16;
    signed char *LUT_Cusum_max_negativ = LUT_Cusum_max_negativ_16;
    unsigned char *p_tmp, *p_end;

    if (0) {
        LUT_Cusum_size = 8;
        LUT_Cusum_Bsize = 1;
        LUT_Cusum = LUT_Cusum_8;
        LUT_Cusum_max_positiv = LUT_Cusum_max_positiv_8;
        LUT_Cusum_max_negativ = LUT_Cusum_max_negativ_8;
    }
    S = 0;
    sup = 0;
    inf = 0;

    mask = get_mask(LUT_Cusum_size);


    p_end = local_array + (n - (n % LUT_Cusum_size)) / 8;
    for (p_tmp = local_array; p_tmp < p_end; p_tmp += LUT_Cusum_Bsize) {
        tmp = *((unsigned int *) p_tmp) & mask & mask;

        plus = LUT_Cusum_max_positiv[tmp];
        minus = LUT_Cusum_max_negativ[tmp];
        if (S + plus > sup) sup = S + plus;
        if (S + minus < inf) inf = S + minus;

        S += LUT_Cusum[tmp];
    }


    if (n % LUT_Cusum_size != 0) {
        for (i = n - (n % LUT_Cusum_size); i < n; i++) {
            if (get_nth_block4(local_array, i) & 1) S++;
            else S--;

            if (S > sup)
                sup++;
            if (S < inf)
                inf--;
        }
    }


    z = (sup > -inf) ? sup : -inf;

    zrev = (sup - S > S - inf) ? sup - S : S - inf;

    sum1 = 0.0;
    for (k = (-n / z + 1) / 4; k <= (n / z - 1) / 4; k++) {
        sum1 += cephes_normal(((4 * k + 1) * z) / sqrt(n));
        sum1 -= cephes_normal(((4 * k - 1) * z) / sqrt(n));
    }
    sum2 = 0.0;
    for (k = (-n / z - 3) / 4; k <= (n / z - 1) / 4; k++) {
        sum2 += cephes_normal(((4 * k + 3) * z) / sqrt(n));
        sum2 -= cephes_normal(((4 * k + 1) * z) / sqrt(n));
    }

    p_value = 1.0 - sum1 + sum2;
    result.p_value1 = p_value;

    sum1 = 0.0;
    for (k = (-n / zrev + 1) / 4; k <= (n / zrev - 1) / 4; k++) {
        sum1 += cephes_normal(((4 * k + 1) * zrev) / sqrt(n));
        sum1 -= cephes_normal(((4 * k - 1) * zrev) / sqrt(n));
    }
    sum2 = 0.0;
    for (k = (-n / zrev - 3) / 4; k <= (n / zrev - 1) / 4; k++) {
        sum2 += cephes_normal(((4 * k + 3) * zrev) / sqrt(n));
        sum2 -= cephes_normal(((4 * k + 1) * zrev) / sqrt(n));
    }

    p_value = 1.0 - sum1 + sum2;
    result.p_value2 = p_value;
    return result;
}

void CumulativeSums_Multithreaded(int n) {
    int half_n = n / 2;
    CusumResult half1;
    CusumResult half2;

#pragma omp parallel sections
    {
#pragma omp section
        {
            unsigned char *local_array = array;
            half1 = CumulativeSums_Modified(local_array, half_n);
        }

#pragma omp section
        {
            unsigned char *local_array = &array[half_n / 8];
            half2 = CumulativeSums_Modified(local_array, half_n);
        }
    }
    pvals.cusum_pvals[0][pvals.seq_counter] = half1.p_value1;
    pvals.cusum_pvals[1][pvals.seq_counter] = half2.p_value2;


}

void CumulativeSums_fast(int n)
{
	int		S, sup, inf, z, zrev, k, plus, minus, tmp, i, mask;
	double	sum1, sum2, p_value;

	int LUT_Cusum_size = 16;
	int LUT_Cusum_Bsize = 2;
	signed char *LUT_Cusum = LUT_Cusum_16;
	signed char *LUT_Cusum_max_positiv = LUT_Cusum_max_positiv_16;
	signed char *LUT_Cusum_max_negativ = LUT_Cusum_max_negativ_16;
	unsigned char *p_tmp, *p_end;

	if(0)
	{
		LUT_Cusum_size = 8;
		LUT_Cusum_Bsize = 1;
		LUT_Cusum = LUT_Cusum_8;
		LUT_Cusum_max_positiv = LUT_Cusum_max_positiv_8;
		LUT_Cusum_max_negativ = LUT_Cusum_max_negativ_8;
	}
	S = 0;
	sup = 0;
	inf = 0;

	mask = get_mask(LUT_Cusum_size);


	p_end = array + (n- (n%LUT_Cusum_size))/8;
	for (p_tmp = array; p_tmp < p_end; p_tmp += LUT_Cusum_Bsize){
		tmp = *((unsigned int*)p_tmp) & mask & mask;

		plus = LUT_Cusum_max_positiv[tmp];
		minus = LUT_Cusum_max_negativ[tmp];
		if (S + plus > sup) sup = S + plus;
		if (S + minus < inf) inf = S + minus;

		S += LUT_Cusum[tmp];
	}




	//LAST BLOCK
	if ( n % LUT_Cusum_size != 0)
	{
		for (i = n - (n % LUT_Cusum_size)  ; i < n; i++) {

			if (get_nth_block4(array, i) & 1) S++;
			else  S--;

			if (S > sup)
				sup++;
			if (S < inf)
				inf--;
		}
	}


	z = (sup > -inf) ? sup : -inf;

	zrev = (sup - S > S - inf) ? sup - S : S - inf;

	// forward
	sum1 = 0.0;
	for (k = (-n / z + 1) / 4; k <= (n / z - 1) / 4; k++) {
		sum1 += cephes_normal(((4 * k + 1)*z) / sqrt(n));
		sum1 -= cephes_normal(((4 * k - 1)*z) / sqrt(n));
	}
	sum2 = 0.0;
	for (k = (-n / z - 3) / 4; k <= (n / z - 1) / 4; k++) {
		sum2 += cephes_normal(((4 * k + 3)*z) / sqrt(n));
		sum2 -= cephes_normal(((4 * k + 1)*z) / sqrt(n));
	}

	p_value = 1.0 - sum1 + sum2;
	//printf("%f ",p_value);
	pvals.cusum_pvals[0][pvals.seq_counter] = p_value;

	// backwards
	sum1 = 0.0;
	for (k = (-n / zrev + 1) / 4; k <= (n / zrev - 1) / 4; k++) {
		sum1 += cephes_normal(((4 * k + 1)*zrev) / sqrt(n));
		sum1 -= cephes_normal(((4 * k - 1)*zrev) / sqrt(n));
	}
	sum2 = 0.0;
	for (k = (-n / zrev - 3) / 4; k <= (n / zrev - 1) / 4; k++) {
		sum2 += cephes_normal(((4 * k + 3)*zrev) / sqrt(n));
		sum2 -= cephes_normal(((4 * k + 1)*zrev) / sqrt(n));
	}

	p_value = 1.0 - sum1 + sum2;
	//printf("%f\n",p_value);
	pvals.cusum_pvals[1][pvals.seq_counter] = p_value;
}
