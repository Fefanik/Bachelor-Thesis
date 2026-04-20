#include "../include/config.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "../include/externs.h"
#include "../include/utilities.h"
#include "../include/cephes.h"  
#include "../include/tools.h" 
#include "../include/stat_fncs.h"


typedef struct {
    double p_values[MAXNUMOFTEMPLATES];
    int count;
} NonOverlappingResult;

NonOverlappingResult NonOverlappingTemplateMatchings_Modified(int m, int n, unsigned char *local_array)
{
    NonOverlappingResult result = { .count = 0 };
    for (int i = 0; i < MAXNUMOFTEMPLATES; i++)
        result.p_values[i] = 0.0;

    int numOfTemplates[100] = {
        0, 0, 2, 4, 6, 12, 20, 40, 74, 148, 284, 568, 1116,
        2232, 4424, 8848, 17622, 35244, 70340, 140680, 281076, 562152
    };

    FILE *fp = NULL;
    double sum, chi2, p_value, lambda, pi[6], varWj;
    int i, j, k, M, N, K = 5, SKIP;
    char directory[100];

    unsigned int sequence, numoftemplates, one_template, *templates;
    int **Wj = NULL;
    int bit, block;

    N = 8;
    M = n / N;

    numoftemplates = numOfTemplates[m];
    SKIP = (numoftemplates < MAXNUMOFTEMPLATES)
               ? 1
               : (int)(numoftemplates / MAXNUMOFTEMPLATES);

    templates = (unsigned int *)malloc(numoftemplates * sizeof(unsigned int));
    if (!templates) {
        printf("NONOVERLAPPING: Memory allocation failed.\n");
        return result;
    }

    Wj = (int **)malloc(N * sizeof(int *));
    if (!Wj) {
        free(templates);
        printf("NONOVERLAPPING: Memory allocation failed.\n");
        return result;
    }
    for (i = 0; i < N; i++) {
        Wj[i] = (int *)calloc((size_t)1 << m, sizeof(int));
        if (!Wj[i]) {
            for (j = 0; j < i; j++)
                free(Wj[j]);
            free(Wj);
            free(templates);
            return result;
        }
    }

    lambda = (M - m + 1) / pow(2.0, m);
    varWj = M * (1.0 / pow(2.0, m) - (2.0 * m - 1.0) / pow(2.0, 2.0 * m));

    sprintf(directory, "templates/template%d", m);

    fp = fopen(directory, "r");
    if (!fp) {
        printf("NONOVERLAPPING: Cannot open template file %s.\n", directory);
        for (i = 0; i < N; i++) free(Wj[i]);
        free(Wj);
        free(templates);
        return result;
    }

    for (i = 0; i < numoftemplates; i++) {
        sequence = 0;
        for (k = 0; k < m; k++) {
            fscanf(fp, "%d", &bit);
            sequence = (sequence << 1) | bit;
        }
        templates[i] = Mirrored_int(sequence, m);
    }
    fclose(fp);

    for (block = 0; block < N; block++) {
        int start_bit = block * M;
        int end_bit = (block + 1) * M;
        int mask = (1 << m) - 1;
        for (int pos = start_bit; pos <= end_bit - m; pos++) {
            int help = get_nth_block4(local_array, pos);
            ++Wj[block][help & mask];
        }
    }

    sum = 0.0;
    for (i = 0; i < 2; i++) {
        pi[i] = exp(-lambda + i * log(lambda) - cephes_lgam(i + 1));
        sum += pi[i];
    }
    pi[0] = sum;
    for (i = 2; i <= K; i++) {
        pi[i - 1] = exp(-lambda + i * log(lambda) - cephes_lgam(i + 1));
        sum += pi[i - 1];
    }
    pi[K] = 1 - sum;

    int output_index = 0;
    for (j = 0; j / SKIP < (int)MIN(numoftemplates, MAXNUMOFTEMPLATES); j += SKIP, output_index++) {
        one_template = templates[j];
        chi2 = 0.0;
        for (i = 0; i < N; i++) {
            chi2 += pow(((double)Wj[i][one_template] - lambda) / sqrt(varWj), 2);
        }

        p_value = cephes_igamc(N / 2.0, chi2 / 2.0);
        result.p_values[output_index] = p_value;
        result.count++;
    }

    for (i = 0; i < N; i++) free(Wj[i]);
    free(Wj);
    free(templates);

    return result;
}

void NonOverlappingTemplateMatchings_Multithreaded(int m, int n)
{
    const int num_parts = 4;
    const int templates_per_part = 37;
    int part_size = n / num_parts;
    NonOverlappingResult non_overlapping_results[num_parts];

#pragma omp parallel for schedule(static)
    for (int p = 0; p < num_parts; p++) {
        unsigned char *local_array = &array[(p * part_size) / 8];
        non_overlapping_results[p] = NonOverlappingTemplateMatchings_Modified(m, part_size, local_array);
    }

    int offset=0;
    for (int p = 0; p < num_parts; p++) {
        for (int t = 0; t < templates_per_part; t++, offset++) {
            pvals.nonoverlapping_pvals[offset][pvals.seq_counter] = non_overlapping_results[p].p_values[offset];
        }
    }
}

void NonOverlappingTemplateMatchings_fast(int m, int n)
{
	int		numOfTemplates[100] = { 0, 0, 2, 4, 6, 12, 20, 40, 74, 148, 284, 568, 1116,
		2232, 4424, 8848, 17622, 35244, 70340, 140680, 281076, 562152 };
	/*----------------------------------------------------------------------------
	NOTE:  Should additional templates lengths beyond 21 be desired, they must
	first be constructed, saved into files and then the corresponding
	number of nonperiodic templates for that file be stored in the m-th
	position in the numOfTemplates variable.
	----------------------------------------------------------------------------*/
	FILE			*fp = NULL;
	double			sum, chi2, p_value, lambda, pi[6], varWj;
	int	i, j, k, M, N, K = 5, SKIP;
	char			directory[100];

	unsigned int sequence, numoftemplates, one_template, *templates /*, mask */;
	int **Wj = NULL;
	int bit;
	int block;

	N = 8;
	M = n / N;

	if (numOfTemplates[m] < MAXNUMOFTEMPLATES)
		SKIP = 1;
	else
		SKIP = (int)(numOfTemplates[m] / MAXNUMOFTEMPLATES);


	numoftemplates = numOfTemplates[m];


	templates = (unsigned int*)malloc(numoftemplates*sizeof(unsigned int));
	if (templates == NULL)
	{
		printf("NONOVERLAPPING TEMPLATES TESTS: Cannot allocate memory.\n");
		return;
	}
	//Wj = (unsigned int**)malloc((1 << m)*sizeof(unsigned int*));
	Wj = (int**)malloc(N*sizeof(int*));
	if (Wj == NULL)
	{
		printf("NONOVERLAPPING TEMPLATES TESTS: Cannot allocate memory.\n");
		return;
	}
	for (i = 0; i < N; i++)
	{
		Wj[i] = (int*)malloc(((size_t)1 << m)*sizeof(int));
		if (Wj[i] == NULL)
		{
			printf("NONOVERLAPPING TEMPLATES TESTS: Cannot allocate memory.\n");

			for (j = 0; j < i; j++)
			{
				free(Wj[j]);
			}
			free(Wj);
			return;
		}
		for (j = 0; j < (1 << m); j++)
		{
			Wj[i][j] = 0;
		}
	}

	// mask = (1 << m) - 1;
	lambda = (M - m + 1) / pow(2, m);
	varWj = M*(1.0 / pow(2.0, m) - (2.0*m - 1.0) / pow(2.0, 2.0*m));

	sprintf(directory, "templates/template%d", m);


	if (((isNegative(lambda)) || (isZero(lambda))) ||
		((fp = fopen(directory, "r")) == NULL)
		)
	{
		if(fp==NULL)
		    printf("NONOVERLAPPING TEMPLATES TESTS: Cannot open templates file.\n");
	}
	else
	{
		for (i = 0; i < (int)numoftemplates; i++)
		{
			sequence = 0;
			for (k = 0; k < m; k++) {
				fscanf(fp, "%d", &bit);
				sequence <<= 1;
				sequence ^= bit;
			}
			templates[i] = Mirrored_int(sequence, m); //sequence;
		}

		//timings();
		for (block = 0; block < N; block++)
		{
			Histogram(block*M, Wj[block], m, (block + 1)*M);
		}

		sum = 0.0;
		for (i = 0; i < 2; i++) {                      /* Compute Probabilities */
			pi[i] = exp(-lambda + i*log(lambda) - cephes_lgam(i + 1));
			sum += pi[i];
		}

		pi[0] = sum;
		for (i = 2; i <= K; i++) {                      /* Compute Probabilities */
			pi[i - 1] = exp(-lambda + i*log(lambda) - cephes_lgam(i + 1));
			sum += pi[i - 1];
		}
		pi[K] = 1 - sum;

		for (j = 0; j / SKIP < (int)MIN(numoftemplates, MAXNUMOFTEMPLATES); j += SKIP)
		{
			one_template = templates[j];
			chi2 = 0.0;                                   /* Compute Chi Square */
			for (i = 0; i < N; i++) {
				chi2 += pow(((double)Wj[i][one_template] - lambda) / pow(varWj, 0.5), 2);
			}

			p_value = cephes_igamc(N / 2.0, chi2 / 2.0);
			//printf("(2) chi2:%lf value: %lf\n",chi2,p_value);

			pvals.nonoverlapping_pvals[j / SKIP][pvals.seq_counter] = p_value;
		}
	}

	for (i = 0; i < N; i++)
	{
		if (Wj[i])free(Wj[i]);
	}
	free(Wj);
	free(templates);
	if (fp)fclose(fp); //PADA PRI M == 16
}