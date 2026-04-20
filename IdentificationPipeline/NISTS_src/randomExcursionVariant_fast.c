#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/cephes.h"
#include "../include/tools.h"
#include "../include/stat_fncs.h"
#include "../include/my_defs.h"
#include <omp.h>




void
RandomExcursionsVariant_Multithreaded(int n)
{
	int		i, p, J, x, constraint, count, S_k, bit_ind, window;
	int		stateX[18] = { -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
	double	p_value;
	int counter[19];
	int sequence_length = n/18;

#ifdef VERIFY_RESULTS
	R_.random_excursion_variant.valid=0;
#endif

#pragma omp parallel for schedule(static) private(i,J,x,constraint,count,S_k,bit_ind,window,counter,p_value)
	for (p = 0; p < 18; p++) {
		memset(counter, 0, sizeof(counter));
		S_k = 0;
		J = 0;
		int start = p * sequence_length;
		int end   = (p == 17) ? n : (p + 1) * sequence_length;

		for (bit_ind = start; bit_ind < end; bit_ind++)
		{
			window = get_nth_block4(array, bit_ind);
			S_k += (window & 1) * 2 - 1;
			if (S_k == 0)
			{
				++J;
			}
			if ((S_k >= -9) && (S_k <= 9)) counter[S_k + 9]++;
		}
		////Last bit
		if (S_k)
		{
			J++;
		}
		x = stateX[p];
		count = counter[x + 9];
#if defined(FILE_OUTPUT) ||  defined(KS)
		if (cmdFlags.output == 1 || cmdFlags.output == -1){
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t\tRANDOM EXCURSIONS VARIANT TEST\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\tCOMPUTATIONAL INFORMATION:\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(a) Number Of Cycles (J) = %d\n", J);
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(b) Sequence Length (n)  = %d\n", n);
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
		}
#endif

		constraint = (int)MAX(0.005*pow(n, 0.5), 500);
		if (J < constraint) {
#if defined(FILE_OUTPUT) ||  defined(KS)
			if (cmdFlags.output == 1 || cmdFlags.output == -1){
				fprintf(stats[TEST_RND_EXCURSION_VAR], "\n\t\tWARNING:  TEST NOT APPLICABLE.  THERE ARE AN\n");
				fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t\t  INSUFFICIENT NUMBER OF CYCLES.\n");
				fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t---------------------------------------------\n");
				for (i = 0; i < 18; i++)
					fprintf(results[TEST_RND_EXCURSION_VAR], "%f\n", 0.0);
			}
#endif
#ifdef KS
			pvals.random_excursion_variant_pvals[p][pvals.seq_counter] = 0.0;
#endif
		}
		else {
				//PRINT
				//printf("%d [%d]",count,J);
				p_value = erfc(fabs(count - J) / (sqrt(2.0*J*(4.0*fabs(x) - 2))));
#ifdef SPEED
				dummy_result += p_value;
#endif
#ifdef VERIFY_RESULTS
				R_.random_excursion_variant.valid=1;
				R_.random_excursion_variant.x[p]=x;
				R_.random_excursion_variant.count[p]=count;
				R_.random_excursion_variant.p_value[p]=p_value;
				if(RandomExcursionsVariant_v1 == RandomExcursionsVariant2) R1 = R_;
				else R2 = R_;
#endif

#if defined(FILE_OUTPUT) ||  defined(KS)
				if (cmdFlags.output == 1 || cmdFlags.output == -1){
					if (isNegative(p_value) || isGreaterThanOne(p_value))
						fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(b) WARNING: P_VALUE IS OUT OF RANGE.\n");
					fprintf(stats[TEST_RND_EXCURSION_VAR], "%s\t\t", p_value < ALPHA ? "FAILURE" : "SUCCESS");
					fprintf(stats[TEST_RND_EXCURSION_VAR], "(x = %2d) Total visits = %4d; p-value = %f\n", x, count, p_value);
					fprintf(results[TEST_RND_EXCURSION_VAR], "%f\n", p_value); fflush(results[TEST_RND_EXCURSION_VAR]);
				}
#endif
#ifdef KS
				pvals.random_excursion_variant_pvals[p][pvals.seq_counter] = p_value;
#endif
			}
		}
#if defined(FILE_OUTPUT) ||  defined(KS)
	if (cmdFlags.output == 1 || cmdFlags.output == -1){
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\n"); fflush(stats[TEST_RND_EXCURSION_VAR]);
}
#endif
}

void
RandomExcursionsVariant_fast(int n)
{
	int		i, p, J = 0, x, constraint, count, S_k = 0, bit_ind, window;
	int		stateX[18] = { -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
	double	p_value;
	int counter[19] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };

#ifdef VERIFY_RESULTS
	R_.random_excursion_variant.valid=0;
#endif

	for (bit_ind = 0; bit_ind < n; bit_ind++)
	{
		window = get_nth_block4(array, bit_ind);
		S_k += (window & 1) * 2 - 1;
		if (S_k == 0)
		{
			++J;
		}
		if ((S_k >= -9) && (S_k <= 9)) counter[S_k + 9]++;
	}
	////Last bit
	if (S_k)
	{
		J++;
	}
	for (i = 9; i < 18; i++)
	{
		counter[i] = counter[i + 1];
	}
#if defined(FILE_OUTPUT) ||  defined(KS)
	if (cmdFlags.output == 1 || cmdFlags.output == -1){
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t\tRANDOM EXCURSIONS VARIANT TEST\n");
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\tCOMPUTATIONAL INFORMATION:\n");
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(a) Number Of Cycles (J) = %d\n", J);
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(b) Sequence Length (n)  = %d\n", n);
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t--------------------------------------------\n");
	}
#endif

	constraint = (int)MAX(0.005*pow(n, 0.5), 500);
	if (J < constraint) {
#if defined(FILE_OUTPUT) ||  defined(KS)
		if (cmdFlags.output == 1 || cmdFlags.output == -1){
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\n\t\tWARNING:  TEST NOT APPLICABLE.  THERE ARE AN\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t\t  INSUFFICIENT NUMBER OF CYCLES.\n");
			fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t---------------------------------------------\n");
			for (i = 0; i < 18; i++)
				fprintf(results[TEST_RND_EXCURSION_VAR], "%f\n", 0.0);
		}
#endif
#ifdef KS
		for (i = 0; i < 18; i++)
			pvals.random_excursion_variant_pvals[i][pvals.seq_counter] = 0.0;
#endif
	}
	else {
		for (p = 0; p <= 17; p++) {
			x = stateX[p];
			count = counter[p];
			//PRINT
			//printf("%d [%d]",count,J);
			p_value = erfc(fabs(count - J) / (sqrt(2.0*J*(4.0*fabs(x) - 2))));
#ifdef SPEED
			dummy_result += p_value;
#endif
#ifdef VERIFY_RESULTS
			R_.random_excursion_variant.valid=1;
			R_.random_excursion_variant.x[p]=x;
			R_.random_excursion_variant.count[p]=count;
			R_.random_excursion_variant.p_value[p]=p_value;
			if(RandomExcursionsVariant_v1 == RandomExcursionsVariant2) R1 = R_;
			else R2 = R_;
#endif

#if defined(FILE_OUTPUT) ||  defined(KS)
			if (cmdFlags.output == 1 || cmdFlags.output == -1){
				if (isNegative(p_value) || isGreaterThanOne(p_value))
					fprintf(stats[TEST_RND_EXCURSION_VAR], "\t\t(b) WARNING: P_VALUE IS OUT OF RANGE.\n");
				fprintf(stats[TEST_RND_EXCURSION_VAR], "%s\t\t", p_value < ALPHA ? "FAILURE" : "SUCCESS");
				fprintf(stats[TEST_RND_EXCURSION_VAR], "(x = %2d) Total visits = %4d; p-value = %f\n", x, count, p_value);
				fprintf(results[TEST_RND_EXCURSION_VAR], "%f\n", p_value); fflush(results[TEST_RND_EXCURSION_VAR]);
			}
#endif
#ifdef KS
			pvals.random_excursion_variant_pvals[p][pvals.seq_counter] = p_value;
#endif
		}
	}
#if defined(FILE_OUTPUT) ||  defined(KS)
	if (cmdFlags.output == 1 || cmdFlags.output == -1){
		fprintf(stats[TEST_RND_EXCURSION_VAR], "\n"); fflush(stats[TEST_RND_EXCURSION_VAR]);
}
#endif
}