#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"

typedef struct {
	double p_value1;
	double p_value2;
} SerialResult;


SerialResult Serial_Modified(int m, int n, unsigned char *local_array)
{
    SerialResult result = {0.0, 0.0};
    double p_value1, p_value2, psim0, psim1, psim2, del1, del2;
    int i, k, len;
    double sum;
    unsigned int mask, help;
    int *P;

    mask = (1u << m) - 1;
    len  = (1u << m);

    P = (int*)calloc(len, sizeof(int));
    if (!P) {
        printf("Serial Test: insufficient memory.\n");
        return result;
    }

    Histogram_local(0, P, m, n, local_array);

    for (i = 1; i < m; i++) {
        k = get_nth_block4(local_array, n - m + i) & (mask >> i);
        k ^= (((const unsigned int*)local_array)[0] << (m - i));
        k &= mask;
        P[k]++;
    }

    sum = 0.0;
    for (i = 0; i < len; i++) {
        help = P[Mirrored_int(i, m)];
        if (help > 0)
            sum += (double)help * help;
    }
    psim0 = (sum * (1 << m) / (double)n) - (double)n;

    sum = 0.0;
    for (i = 0; i < len / 2; i++) {
        help = P[Mirrored_int(i, m - 1)] +
               P[Mirrored_int(i, m - 1) + len / 2];
        if (help > 0)
            sum += (double)help * help;
    }
    psim1 = (sum * (1 << (m - 1)) / (double)n) - (double)n;

    sum = 0.0;
    for (i = 0; i < len / 4; i++) {
        help = P[Mirrored_int(i, m - 2)] +
               P[Mirrored_int(i, m - 2) + len / 4] +
               P[Mirrored_int(i, m - 2) + 2 * len / 4] +
               P[Mirrored_int(i, m - 2) + 3 * len / 4];
        if (help > 0)
            sum += (double)help * help;
    }
    psim2 = (sum * (1 << (m - 2)) / (double)n) - (double)n;

    del1 = psim0 - psim1;
    del2 = psim0 - 2.0 * psim1 + psim2;

    p_value1 = cephes_igamc(pow(2.0, m - 1) / 2.0, del1 / 2.0);
    p_value2 = cephes_igamc(pow(2.0, m - 2) / 2.0, del2 / 2.0);

    free(P);

    result.p_value1 = p_value1;
    result.p_value2 = p_value2;
    return result;
}


void Serial_Multithreaded(int m, int n)
{
	int half_n = n / 2;

	SerialResult res1 = {0.0, 0.0};
	SerialResult res2 = {0.0, 0.0};

#pragma omp parallel sections
	{
#pragma omp section
	{
		unsigned char *local_array = array;
		res1 = Serial_Modified(m, half_n, local_array);
	}

#pragma omp section
{
	unsigned char *local_array = &array[half_n / 8];
	res2 = Serial_Modified(m, half_n, local_array);
}
	}

	pvals.serial_pvals[0][pvals.seq_counter] = res1.p_value1;
	pvals.serial_pvals[1][pvals.seq_counter] = res2.p_value2;
}

void Serial_fast(int m, int n)
{
	double	p_value1, p_value2, psim0, psim1, psim2, del1, del2;

	int				i, k, len;
	double			sum /*, numOfBlocks */;
	unsigned int	mask, help;
	int             *P;

	//numOfBlocks = n;
	mask = (1 << m) - 1;
	len = (1 << m);

	if ((P = (int*)calloc(len, sizeof(int))) == NULL) {
#if defined(FILE_OUTPUT) ||  defined(KS)
		if (cmdFlags.output == 1 || cmdFlags.output == -1){
			fprintf(stats[TEST_APEN], "ApEn:  Insufficient memory available.\n");
	}
#endif
		printf("Serial Test:  Insufficient memory available.\n");
		return;
	}
	for (i = 0; i < len; i++)
		P[i] = 0;
	/* COMPUTE FREQUENCY */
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

	if (m > 0)
	{
		sum = 0.0;
		for (i = 0; i < len; i++) {
			help = P[Mirrored_int(i, m)];
			if (help > 0)
				sum += (double)help*help;
			//printf("%d %d ",(1 << m)-1+i,help);
		}
		sum = (sum * (1 << m) / (double)n) - (double)n;
		//printf("SUM = %lf   \n",sum);
	}
	else sum = 0.0;
	psim0 = sum;


	if (m - 1 > 0)
	{
		sum = 0.0;
		for (i = 0; i < len / 2; i++) {
			help = P[Mirrored_int(i, m - 1)] + P[Mirrored_int(i, m - 1) + len / 2];
			if (help > 0)
				sum += (double)help*help;
			//printf("%d %d ",(1 << (m-1))-1+Mirrored_int(i,m-1),help);
		}
		sum = (sum * (1 << (m - 1)) / (double)n) - (double)n;
		//printf("SUM = %lf   \n",sum);

	}
	else sum = 0.0;
	psim1 = sum;

	if (m - 2 > 0)
	{
		sum = 0.0;
		for (i = 0; i < len / 4; i++) {
			help = P[Mirrored_int(i, m - 2)] + P[Mirrored_int(i, m - 2) + len / 4] + P[Mirrored_int(i, m - 2) + 2 * len / 4] + P[Mirrored_int(i, m - 2) + 3 * len / 4];
			if (help > 0)
				sum += (double)help*help;
			//printf("%d %d ",(1 << (m-2))-1+Mirrored_int(i,m-2),help);
		}
		sum = (sum * (1 << (m - 2)) / (double)n) - (double)n;
		//printf("SUM = %lf   \n",sum);

	}
	else sum = 0.0;
	psim2 = sum;

	//printf("%lf %lf %lf\n",psim0,psim1,psim2);
	del1 = psim0 - psim1;
	del2 = psim0 - 2.0*psim1 + psim2;
	p_value1 = cephes_igamc(pow(2, m - 1) / 2, del1 / 2.0);
	p_value2 = cephes_igamc(pow(2, m - 2) / 2, del2 / 2.0);

	free(P);

	//printf("(%f, %f) ", p_value1, p_value2);
    pvals.serial_pvals[0][pvals.seq_counter] = p_value1;
    pvals.serial_pvals[1][pvals.seq_counter] = p_value2;
}
