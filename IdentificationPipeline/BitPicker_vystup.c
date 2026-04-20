#define _GNU_SOURCE // NOLINT(*-reserved-identifier)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <arpa/inet.h>
#include <cjson/cJSON.h>
#include "include/config.h"
#include "include/decls.h"
#include <malloc.h>
#include "include/cephes.h"
#include "Generators_vystup.h"


double Frequency_fast(int n);

double ApproximateEntropy_fast(int m, int n);

double BlockFrequency_fast(int M, int n);

double LongestRunOfOnes_fast(int n);

double OverlappingTemplateMatchings_fast(int m, int n);

double Rank_fast(int n);

double Runs_fast(int n);

double Universal_fast(int n);

double LinearComplexity_fast(int M, int n);

double DiscreteFourierTransform_fast(int n);

void CumulativeSums_Multithreaded(int n);

void NonOverlappingTemplateMatchings_Multithreaded(int m, int n);

void RandomExcursions_Multithreaded(int n);

void Serial_Multithreaded(int m, int n);

void RandomExcursionsVariant_Multithreaded(int n);

void RandomExcursionsVariant_fast(int n);

void RandomExcursions_fast(int n);

void Serial_fast(int m, int n);

void NonOverlappingTemplateMatchings_fast(int m, int n);

void CumulativeSums_fast(int n);

int PRNG_TYPE = 0;
int SUBTEST_FLAG = 0;

static inline uint64_t selected_prng(void) {
    switch (PRNG_TYPE) {
        case 0: return MaC();
        case 1: return Xorshift32();
        case 2: return Fib();
        case 3: return MiddleSquare();
        case 4: return LagFib();
        case 5: return LCG32();
        case 6: return LCG64();
        case 10: return JavaRandom();
        case 12: return LagFibX();
        case 13: return LagFib4();
    }
}

typedef struct Test_p_values {
    double frequency_pval;
    double blockfrequency_pval;
    double *cusum_pval;
    double runs_pval;
    double rank_pvals;
    double longestrunofones_pval;
    double dft_pval;
    double lin_complexity_pval;
    double *nonoverlapping_pval;
    double overlapping_pval;
    double universal_pval;
    double approximate_entropy_pval;
    double *random_excursion_pval;
    double *random_excursion_variant_pval;
    double *serial_pval;
} Test_p_values;

typedef struct Bitstream {
    unsigned char *bits;
    long long length_in_bytes;
} Bitstream;

typedef struct Bitstreams {
    Bitstream *bitstream;
    int number_of_bitstreams;
    int bitstream_length;
    int bitstream_length_in_bytes;
} Bitstreams;

typedef struct GeneratorBitstreams {
    Bitstream *bitstream;
    long long number_of_bitstreams;
} GeneratorBitstreams;

typedef struct BitPickedBitstream {
    char *bits;
    int offset;
    int start;
    int index;
    int size;
    int current_pos;
} BitPickedBitstream;

typedef struct BitPickedBitstreams {
    BitPickedBitstream *BitPickedBitstream;
    int size;
    int bitstream_index;
} BitPickedBitstreams;

typedef struct BitstreamsData_BitPickedBitstreams {
    BitPickedBitstreams *BitPickedBitstreams;
    int bitstream_count;
} BitstreamsData_BitPickedBitstreams;

typedef struct Picked_Indexes {
    int *indexes;
    int length;
    int block;
} Picked_Indexes;

typedef struct Picked_Indexes_List {
    Picked_Indexes *indexes;
    int length;
} Picked_Indexes_List;

typedef struct Parameters {
    int block_size;
    int bitstreams;
    long long bitstream_size;
} Parameters;

typedef struct Tests {
    char Frequency;
    char BlockFrequency;
    char Runs;
    char Rank;
    char LongestRun;
    char Overlapping;
    char Universal;
    char ApproximateEntropy;
    char Cumsum;
    char NonOverlapping;
    char RandomExcursion;
    char RandomExcursionVariant;
    char Serial;
    char Spectral;
    char Linear_complexity;
} Tests;

Tests Tests_switch;

int cmp(const double *a, const double *b) {
    if (*a < *b)
        return -1;
    if (*a == *b)
        return 0;
    return 1;
}


double computeMetrics(double ps[], int bit_streams, int test) { // NOLINT(*-non-const-parameter)
    int j;
    int freqPerBin[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    double *A, uniformity;
    double c;

    if ((A = (double *) calloc(tp.numOfBitStreams, sizeof(double))) == NULL) {
        printf("Final Analysis Report aborted due to insufficient workspace\n");
        exit(1);
    }

    /* Compute Metric 1: Proportion of Passing Sequences */

    int count = 0;

    if ((test == TEST_RND_EXCURSION) || (test == TEST_RND_EXCURSION_VAR)) {
        double *T;
        /* Special Case: Random Excursion Tests */
        if ((T = (double *) calloc(tp.numOfBitStreams, sizeof(double))) == NULL) {
            printf("Final Analysis Report aborted due to insufficient workspace\n");
            exit(1);
        }
        for (j = 0; j < bit_streams; j++) {
            c = ps[j];
            if (c > 0.000000)
                T[count++] = c;
        }
        free(A);
        if ((A = (double *) calloc(count, sizeof(double))) == NULL) {
            printf("Final Analysis Report aborted due to insufficient workspace\n");
            exit(0);
        }

        for (j = 0; j < count; j++)
            A[j] = T[j];

        bit_streams = count;
        count = 0;
        for (j = 0; j < bit_streams; j++)
            if (A[j] < ALPHA)
                count++;
        free(T);
    } else {
        free(A);
        if ((A = (double *) calloc(bit_streams, sizeof(double))) == NULL) {
            printf("Final Analysis Report aborted due to insufficient workspace\n");
            exit(0);
        }
        for (j = 0; j < bit_streams; j++) {
            c = ps[j];
            if (c < ALPHA)
                count++;
            A[j] = c;
        }
    }
    /* Compute Metric 2: Histogram */

    qsort((void *) A, bit_streams, sizeof(double), (void *) cmp);
    for (j = 0; j < bit_streams; j++) {
        int pos = (int) floor(A[j] * 10);
        if (pos == 10)
            pos--;
        freqPerBin[pos]++;
    }
    int expCount = bit_streams / 10;
    if (expCount == 0)
        uniformity = 0.0;
    else {
        double chi2 = 0.0;
        for (j = 0; j < 10; j++)
            chi2 += pow(freqPerBin[j] - expCount, 2) / expCount;
        uniformity = cephes_igamc(9.0 / 2.0, chi2 / 2.0);
    }
    free(A);
    return uniformity;
}


void alloc_p_values(int bit_streams) {
    pvals.frequency_pvals = calloc(bit_streams, sizeof(double));
    pvals.blockfrequency_pvals = calloc(bit_streams, sizeof(double));
    pvals.runs_pvals = calloc(bit_streams, sizeof(double));
    pvals.longestrunofones_pvals = calloc(bit_streams, sizeof(double));
    pvals.rank_pvals = calloc(bit_streams, sizeof(double));
    pvals.overlapping_pvals = calloc(bit_streams, sizeof(double));
    pvals.universal_pvals = calloc(bit_streams, sizeof(double));
    pvals.approximate_entropy_pvals = calloc(bit_streams, sizeof(double));
    pvals.linear_complexity_pvals = calloc(bit_streams, sizeof(double));
    pvals.dft_pvals = calloc(bit_streams, sizeof(double));

    pvals.serial_pvals[0] = calloc(bit_streams, sizeof(double));
    pvals.serial_pvals[1] = calloc(bit_streams, sizeof(double));

    for (int i = 0; i < MAXNUMOFTEMPLATES; i++) {
        pvals.nonoverlapping_pvals[i] = calloc(bit_streams, sizeof(double));
    }

    pvals.cusum_pvals[0] = calloc(bit_streams, sizeof(double));
    pvals.cusum_pvals[1] = calloc(bit_streams, sizeof(double));

    for (int i = 0; i < 8; i++) {
        pvals.random_excursion_pvals[i] = calloc(bit_streams, sizeof(double));
    }
    for (int i = 0; i < 18; i++) {
        pvals.random_excursion_variant_pvals[i] = calloc(bit_streams, sizeof(double));
    }
    pvals.seq_counter = 0;
}

void free_p_values() {
    free(pvals.frequency_pvals);
    free(pvals.blockfrequency_pvals);
    free(pvals.runs_pvals);
    free(pvals.longestrunofones_pvals);
    free(pvals.rank_pvals);
    free(pvals.overlapping_pvals);
    free(pvals.universal_pvals);
    free(pvals.approximate_entropy_pvals);
    free(pvals.linear_complexity_pvals);
    free(pvals.dft_pvals);

    free(pvals.serial_pvals[0]);
    free(pvals.serial_pvals[1]);

    for (int i = 0; i < MAXNUMOFTEMPLATES; i++) {
        free(pvals.nonoverlapping_pvals[i]);
    }

    free(pvals.cusum_pvals[0]);
    free(pvals.cusum_pvals[1]);

    for (int i = 0; i < 8; i++) {
        free(pvals.random_excursion_pvals[i]);
    }
    for (int i = 0; i < 18; i++) {
        free(pvals.random_excursion_variant_pvals[i]);
    }
    pvals.seq_counter = 0;
}

void free_final_p_values(const Test_p_values *final_pvalues) {
    if (Tests_switch.NonOverlapping == 1) {
        free(final_pvalues->nonoverlapping_pval);
    }

    if (Tests_switch.RandomExcursionVariant == 1) {
        free(final_pvalues->random_excursion_variant_pval);
    }

    if (Tests_switch.Cumsum == 1) {
        free(final_pvalues->cusum_pval);
    }

    if (Tests_switch.Serial == 1) {
        free(final_pvalues->serial_pval);
    }
}

double *morePvalsComputeMetrics(double *ps[], int test_pvals_count, int bit_streams, int test) {
    double *p_values = (double *) malloc(test_pvals_count * sizeof(double));
    for (int i = 0; i < test_pvals_count; i++) {
        p_values[i] = computeMetrics(ps[i], bit_streams, test);
    }
    return p_values;
}

void RunTestsOnBitstream() {
    int bitsream_index = pvals.seq_counter;
    if (Tests_switch.Frequency == 1) {
        pvals.frequency_pvals[bitsream_index] = Frequency_fast(tp.n);
    }
    if (Tests_switch.ApproximateEntropy == 1) {
        pvals.approximate_entropy_pvals[bitsream_index] = ApproximateEntropy_fast(
            tp.approximateEntropyBlockLength, tp.n);
    }
    if (Tests_switch.BlockFrequency == 1) {
        pvals.blockfrequency_pvals[bitsream_index] = BlockFrequency_fast(tp.blockFrequencyBlockLength, tp.n);
    }
    if (Tests_switch.LongestRun == 1) {
        pvals.longestrunofones_pvals[bitsream_index] = LongestRunOfOnes_fast(tp.n);
    }
    if (Tests_switch.Overlapping == 1) {
        pvals.overlapping_pvals[bitsream_index] = OverlappingTemplateMatchings_fast(
            tp.overlappingTemplateBlockLength, tp.n);
    }
    if (Tests_switch.Rank == 1) {
        pvals.rank_pvals[bitsream_index] = Rank_fast(tp.n);
    }
    if (Tests_switch.Runs == 1) {
        pvals.runs_pvals[bitsream_index] = Runs_fast(tp.n);
    }
    if (Tests_switch.Universal == 1) {
        pvals.universal_pvals[bitsream_index] = Universal_fast(tp.n);
    }
    if (Tests_switch.RandomExcursionVariant == 1) {
        if (SUBTEST_FLAG == 1) {
            RandomExcursionsVariant_Multithreaded(tp.n);
        } else {
            RandomExcursionsVariant_fast(tp.n);
        }
    }
    if (Tests_switch.Cumsum == 1) {
        if (SUBTEST_FLAG == 1) {
            CumulativeSums_Multithreaded(tp.n);
        } else {
            CumulativeSums_fast(tp.n);
        }
    }
    if (Tests_switch.NonOverlapping == 1) {
        if (SUBTEST_FLAG == 1) {
            NonOverlappingTemplateMatchings_Multithreaded(tp.nonOverlappingTemplateBlockLength, tp.n);
        } else {
            NonOverlappingTemplateMatchings_fast(tp.nonOverlappingTemplateBlockLength, tp.n);
        }
    }
    if (Tests_switch.RandomExcursion == 1) {
        if (SUBTEST_FLAG == 1) {
            RandomExcursions_Multithreaded(tp.n);
        } else { RandomExcursions_fast(tp.n); }
    }
    if (Tests_switch.Serial == 1) {
        if (SUBTEST_FLAG == 1) {
            Serial_Multithreaded(tp.serialBlockLength, tp.n);
        }
        else {
            Serial_fast(tp.serialBlockLength,tp.n);
        }
    }
    if (Tests_switch.Linear_complexity == 1) {
        pvals.linear_complexity_pvals[bitsream_index] = LinearComplexity_fast(tp.linearComplexitySequenceLength, tp.n);
    }
    if (Tests_switch.Spectral == 1) {
        pvals.dft_pvals[bitsream_index] = DiscreteFourierTransform_fast(tp.n);
    }
}

cJSON *create_test_array(double *values, int values_length) {
    cJSON *array = cJSON_CreateArray();
    for (int i = 0; i < values_length; i++) {
        cJSON_AddItemToArray(array, cJSON_CreateNumber(values[i]));
    }
    return array;
}

cJSON *create_pval_histogram(const double *pvals, int count) {
    int bins[10] = {0};

    for (int i = 0; i < count; i++) {
        double p = pvals[i];

        int bin = (int) (p * 10.0); // 0..9
        if (bin == 10) bin = 9; // edge case p=1
        bins[bin]++;
    }

    cJSON *hist_array = cJSON_CreateArray();
    for (int b = 0; b < 10; b++) {
        cJSON_AddItemToArray(hist_array, cJSON_CreateNumber(bins[b]));
    }
    return hist_array;
}

cJSON *create_test_arrays(double **values_list, int values_list_length, int values_length) {
    cJSON *arrays = cJSON_CreateArray();
    for (int i = 0; i < values_list_length; i++) {
        cJSON *array = create_pval_histogram(values_list[i], values_length);
        cJSON_AddItemToArray(arrays, array);
    }
    return arrays;
}


void write_individual_pvals_into_json(cJSON *root_tests_bitstream_pvals, const int *bit_indexs, int bit_indexes_length,
                                      int bitstreams, char *generator_name) {
    cJSON *bitsequence_pvals = cJSON_CreateObject();
    if (Tests_switch.Frequency == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Frequency",
                              create_pval_histogram(pvals.frequency_pvals, bitstreams));
    }
    if (Tests_switch.BlockFrequency == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "BlockFrequency",
                              create_pval_histogram(pvals.blockfrequency_pvals, bitstreams));
    }
    if (Tests_switch.Runs == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Runs", create_pval_histogram(pvals.runs_pvals, bitstreams));
    }
    if (Tests_switch.Rank == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Rank", create_pval_histogram(pvals.rank_pvals, bitstreams));
    }
    if (Tests_switch.LongestRun == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "LongestRun",
                              create_pval_histogram(pvals.longestrunofones_pvals, bitstreams));
    }
    if (Tests_switch.Overlapping == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Overlapping",
                              create_pval_histogram(pvals.overlapping_pvals, bitstreams));
    }
    if (Tests_switch.Universal == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Universal", create_pval_histogram(pvals.universal_pvals, bitstreams));
    }
    if (Tests_switch.ApproximateEntropy == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "ApproximateEntropy",
                              create_pval_histogram(pvals.approximate_entropy_pvals, bitstreams));
    }
    if (Tests_switch.Cumsum == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Cumsum", create_test_arrays(pvals.cusum_pvals, 2, bitstreams));
    }
    if (Tests_switch.NonOverlapping == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "NonOverlapping",
                              create_test_arrays(pvals.nonoverlapping_pvals,MAXNUMOFTEMPLATES, bitstreams));
    }
    if (Tests_switch.RandomExcursion == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "RandomExcursion",
                              create_test_arrays(pvals.random_excursion_pvals, 8, bitstreams));
    }
    if (Tests_switch.RandomExcursionVariant == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "RandomExcursionVariant",
                              create_test_arrays(pvals.random_excursion_variant_pvals, 18, bitstreams));
    }
    if (Tests_switch.Serial == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "Serial", create_test_arrays(pvals.serial_pvals, 2, bitstreams));
    }

    if (Tests_switch.Spectral == 1) {
        printf("spectralWrite");
        cJSON_AddItemToObject(bitsequence_pvals, "Spectral", create_pval_histogram(pvals.dft_pvals, bitstreams));
    }

    if (Tests_switch.Linear_complexity == 1) {
        cJSON_AddItemToObject(bitsequence_pvals, "LinearComplexity",
                              create_pval_histogram(pvals.linear_complexity_pvals, bitstreams));
    }


    char name[256] = "";
    strcat(name, generator_name);
    for (int i = 0; i < bit_indexes_length; i++) {
        char indexes_str[8];
        sprintf(indexes_str, "_%02d", bit_indexs[i]);
        strcat(name, indexes_str);
    }
    cJSON *generator_entry = cJSON_CreateArray();
    cJSON_AddItemToArray(generator_entry, cJSON_CreateString(name));
    cJSON_AddItemToArray(generator_entry, bitsequence_pvals);
    cJSON_AddItemToArray(root_tests_bitstream_pvals, generator_entry);
}



void RunTests(cJSON *root_tests_bitstream_pvals, Test_p_values *final_pvalues, Bitstreams bitstreams, int *bit_indexs,
              int bit_indexes_length, char *generator_name) {
    pvals.seq_counter = 0;
    tp.n = bitstreams.bitstream_length;
    tp.numOfBitStreams = bitstreams.number_of_bitstreams;
    tp.approximateEntropyBlockLength = 10;
    tp.blockFrequencyBlockLength = 128;
    tp.overlappingTemplateBlockLength = 9;
    tp.nonOverlappingTemplateBlockLength = 9;
    tp.linearComplexitySequenceLength = 500;
    tp.serialBlockLength = 16;

    for (int i = 0; i < tp.numOfBitStreams; i++) {
        array = bitstreams.bitstream[i].bits;
        RunTestsOnBitstream();
        pvals.seq_counter++;
    }

    write_individual_pvals_into_json(root_tests_bitstream_pvals, bit_indexs, bit_indexes_length, tp.numOfBitStreams,
                                     generator_name);

    if (Tests_switch.Frequency == 1) {
        // final_pvalues->frequency_pval = pvals.frequency_pvals[0];
        final_pvalues->frequency_pval = computeMetrics(pvals.frequency_pvals, bitstreams.number_of_bitstreams,
                                                       TEST_FREQUENCY);
    }
    if (Tests_switch.ApproximateEntropy == 1) {
        // final_pvalues->approximate_entropy_pval = pvals.approximate_entropy_pvals[0];
        final_pvalues->approximate_entropy_pval = computeMetrics(pvals.approximate_entropy_pvals,
                                                                 bitstreams.number_of_bitstreams, TEST_APEN);
    }
    if (Tests_switch.BlockFrequency == 1) {
        // final_pvalues->blockfrequency_pval = pvals.blockfrequency_pvals[0];
        final_pvalues->blockfrequency_pval = computeMetrics(pvals.blockfrequency_pvals, bitstreams.number_of_bitstreams,
                                                            TEST_BLOCK_FREQUENCY);
    }
    if (Tests_switch.LongestRun == 1) {
        // final_pvalues->longestrunofones_pval = pvals.longestrunofones_pvals[0];
        final_pvalues->longestrunofones_pval = computeMetrics(pvals.longestrunofones_pvals,
                                                              bitstreams.number_of_bitstreams, TEST_LONGEST_RUN);
    }
    if (Tests_switch.Overlapping == 1) {
        // final_pvalues->overlapping_pval = pvals.overlapping_pvals[0];
        final_pvalues->overlapping_pval = computeMetrics(pvals.overlapping_pvals, bitstreams.number_of_bitstreams,
                                                         TEST_OVERLAPPING);
    }
    if (Tests_switch.Rank == 1) {
        // final_pvalues->rank_pvals = pvals.rank_pvals[0];
        final_pvalues->rank_pvals = computeMetrics(pvals.rank_pvals, bitstreams.number_of_bitstreams, TEST_RANK);
    }
    if (Tests_switch.Runs == 1) {
        // final_pvalues->runs_pval = pvals.runs_pvals[0];
        final_pvalues->runs_pval = computeMetrics(pvals.runs_pvals, bitstreams.number_of_bitstreams, TEST_RUNS);
    }
    if (Tests_switch.Universal == 1) {
        // final_pvalues->universal_pval = pvals.universal_pvals[0];
        final_pvalues->universal_pval = computeMetrics(pvals.universal_pvals, bitstreams.number_of_bitstreams,
                                                       TEST_UNIVERSAL);
    }
    if (Tests_switch.Cumsum == 1) {
        int pvals_cusum_length = 2;
        // final_pvalues->cusum_pval = malloc(2 * sizeof(double));
        // final_pvalues->cusum_pval[0] = pvals.cusum_pvals[0][0];
        // final_pvalues->cusum_pval[1] = pvals.cusum_pvals[1][0];
        final_pvalues->cusum_pval = morePvalsComputeMetrics(pvals.cusum_pvals, pvals_cusum_length,
                                                            bitstreams.number_of_bitstreams, TEST_CUSUM);
    }
    if (Tests_switch.NonOverlapping == 1) {
        // final_pvalues->nonoverlapping_pval = malloc(MAXNUMOFTEMPLATES * sizeof(double));
        // for (int i = 0; i < MAXNUMOFTEMPLATES; i++) {
        //     final_pvalues->nonoverlapping_pval[i] = pvals.nonoverlapping_pvals[i][0];
        // }
        final_pvalues->nonoverlapping_pval = morePvalsComputeMetrics(pvals.nonoverlapping_pvals, MAXNUMOFTEMPLATES,
                                                                     bitstreams.number_of_bitstreams, TEST_NONPERIODIC);
    }
    if (Tests_switch.RandomExcursion == 1) {
        int pvals_random_excursion_length = 8;
        // final_pvalues->random_excursion_pval = malloc(pvals_random_excursion_length * sizeof(double));
        // for (int i = 0; i < 8; i++) {
        //     final_pvalues->random_excursion_pval[i] = pvals.random_excursion_pvals[i][0];
        // }
        final_pvalues->random_excursion_pval = morePvalsComputeMetrics(pvals.random_excursion_pvals,
                                                                       pvals_random_excursion_length,
                                                                       bitstreams.number_of_bitstreams,
                                                                       TEST_RND_EXCURSION);
    }
    if (Tests_switch.RandomExcursionVariant == 1) {
        int pvals_random_excursion_variant_length = 18;
        // final_pvalues->random_excursion_variant_pval = malloc(pvals_random_excursion_variant_length * sizeof(double));
        // for (int i = 0; i < 18; i++) {
        //     final_pvalues->random_excursion_variant_pval[i] = pvals.random_excursion_variant_pvals[i][0];
        // }
        final_pvalues->random_excursion_variant_pval = morePvalsComputeMetrics(
            pvals.random_excursion_variant_pvals, pvals_random_excursion_variant_length,
            bitstreams.number_of_bitstreams, TEST_RND_EXCURSION_VAR);
    }
    if (Tests_switch.Serial == 1) {
        int pvals_serial_length = 2;
        // final_pvalues->serial_pval = malloc(2 * sizeof(double));
        // final_pvalues->serial_pval[0] = pvals.serial_pvals[0][0];
        // final_pvalues->serial_pval[1] = pvals.serial_pvals[1][0];
        final_pvalues->serial_pval = morePvalsComputeMetrics(pvals.serial_pvals, pvals_serial_length,
                                                             bitstreams.number_of_bitstreams, TEST_SERIAL);
    }
    if (Tests_switch.Spectral == 1) {
        // final_pvalues->dft_pval = pvals.dft_pvals[0];
        final_pvalues->dft_pval = computeMetrics(pvals.dft_pvals, bitstreams.number_of_bitstreams, TEST_FFT);
    }
    if (Tests_switch.Linear_complexity == 1) {
        // final_pvalues->lin_complexity_pval = pvals.linear_complexity_pvals[0];
        final_pvalues->lin_complexity_pval = computeMetrics(pvals.linear_complexity_pvals,
                                                            bitstreams.number_of_bitstreams, TEST_LINEARCOMPLEXITY);
    }
}

void intialize_Bitstreams(Parameters Parameters, Bitstreams *Bitstreams) {
    Bitstreams->number_of_bitstreams = Parameters.bitstreams;
    Bitstreams->bitstream_length = Parameters.bitstream_size;
    Bitstreams->bitstream_length_in_bytes = Parameters.bitstream_size / 8;

    Bitstreams->bitstream = calloc(Bitstreams->number_of_bitstreams, sizeof(Bitstream));
    if (Bitstreams->bitstream == NULL) {
        printf("cannot allocate memory for bitstream array\n");
        exit(1);
    }

    for (int i = 0; i < Bitstreams->number_of_bitstreams; i++) {
        Bitstreams->bitstream[i].bits = calloc((Bitstreams->bitstream_length_in_bytes + 4), sizeof(unsigned char));
        if (Bitstreams->bitstream[i].bits == NULL) {
            printf("cannot allocate memory for bitstream[%d] bits\n", i);
            exit(1);
        }
    }
}

void free_Bitstreams(const Bitstreams *Bitstreams) {
    for (int i = 0; i < Bitstreams->number_of_bitstreams; i++) {
        free(Bitstreams->bitstream[i].bits);
    }
    free(Bitstreams->bitstream);
}

void free_load_data(const GeneratorBitstreams *GeneratorBitstreams) {
    for (int i = 0; i < GeneratorBitstreams->number_of_bitstreams; i++) {
        free(GeneratorBitstreams->bitstream[i].bits);
    }
    free(GeneratorBitstreams->bitstream);
}

void free_BitPickedBitstreams(const BitstreamsData_BitPickedBitstreams *BitstreamsData_BitPickedBitstreams) {
    for (int i = 0; i < BitstreamsData_BitPickedBitstreams->bitstream_count; i++) {
        BitPickedBitstreams *bpbs = &BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[i];
        for (int j = 0; j < bpbs->size; j++) {
            free(bpbs->BitPickedBitstream[j].bits);
        }
        free(bpbs->BitPickedBitstream);
        malloc_trim(0);
    }
    free(BitstreamsData_BitPickedBitstreams->BitPickedBitstreams);
    malloc_trim(0);
}

void generate_prng(Parameters Parameters, GeneratorBitstreams *GeneratorBitstreams, const char *generator_name,
                   long long number_of_bits_to_generate) {
    GeneratorBitstreams->number_of_bitstreams = Parameters.bitstreams;
    GeneratorBitstreams->bitstream = calloc(Parameters.bitstreams, sizeof(Bitstream));
    if (GeneratorBitstreams->bitstream == NULL) {
        perror("Memory allocation failed");
        exit(1);
    }
    long long bytes_to_generate = number_of_bits_to_generate / 8;
    for (int i = 0; i < Parameters.bitstreams; i++) {
        GeneratorBitstreams->bitstream[i].length_in_bytes = bytes_to_generate;
        GeneratorBitstreams->bitstream[i].bits = calloc(GeneratorBitstreams->bitstream[i].length_in_bytes,
                                                        sizeof(unsigned char));
        if (GeneratorBitstreams->bitstream[i].bits == NULL) {
            perror("Memory allocation failed");
            exit(1);
        }

        long long j = 0;
        while (j < bytes_to_generate) {
            if (PRNG_TYPE == 6) {
                uint64_t rnd = selected_prng(); // returns 64 bits
                for (int k = 7; k >= 0 && j < bytes_to_generate; k--) {
                    GeneratorBitstreams->bitstream[i].bits[j++] =
                            (unsigned char) ((rnd >> (8 * k)) & 0xFF);
                }
            } else {
                uint32_t rnd = selected_prng(); // returns 32 bits
                for (int k = 3; k >= 0 && j < bytes_to_generate; k--) {
                    GeneratorBitstreams->bitstream[i].bits[j++] =
                            (unsigned char) ((rnd >> (8 * k)) & 0xFF);
                }
            }
        }
    }
}

void output_values_json(cJSON *root, const int *bit_indexs, int bit_indexes_length, char *generator_name,
                        Test_p_values final_pvalues) {
    if (bit_indexs == NULL) {
        printf("Invalid Pointer");
        exit(1);
    }

    cJSON *test_result = cJSON_CreateObject();
    if (Tests_switch.Frequency == 1) {
        cJSON_AddItemToObject(test_result, "Frequency", create_test_array(&final_pvalues.frequency_pval, 1));
    }
    if (Tests_switch.BlockFrequency == 1) {
        cJSON_AddItemToObject(test_result, "BlockFrequency", create_test_array(&final_pvalues.blockfrequency_pval, 1));
    }
    if (Tests_switch.Runs == 1) {
        cJSON_AddItemToObject(test_result, "Runs", create_test_array(&final_pvalues.runs_pval, 1));
    }
    if (Tests_switch.Rank == 1) {
        cJSON_AddItemToObject(test_result, "Rank", create_test_array(&final_pvalues.rank_pvals, 1));
    }
    if (Tests_switch.LongestRun == 1) {
        cJSON_AddItemToObject(test_result, "LongestRun", create_test_array(&final_pvalues.longestrunofones_pval, 1));
    }
    if (Tests_switch.Overlapping == 1) {
        cJSON_AddItemToObject(test_result, "Overlapping", create_test_array(&final_pvalues.overlapping_pval, 1));
    }
    if (Tests_switch.Universal == 1) {
        cJSON_AddItemToObject(test_result, "Universal", create_test_array(&final_pvalues.universal_pval, 1));
    }
    if (Tests_switch.ApproximateEntropy == 1) {
        cJSON_AddItemToObject(test_result, "ApproximateEntropy",
                              create_test_array(&final_pvalues.approximate_entropy_pval, 1));
    }

    if (Tests_switch.Cumsum == 1) {
        cJSON_AddItemToObject(test_result, "Cumsum", create_test_array(final_pvalues.cusum_pval, 2));
    }

    if (Tests_switch.NonOverlapping == 1) {
        cJSON_AddItemToObject(test_result, "NonOverlapping",
                              create_test_array(final_pvalues.nonoverlapping_pval, MAXNUMOFTEMPLATES));
    }

    if (Tests_switch.RandomExcursion == 1) {
        cJSON_AddItemToObject(test_result, "RandomExcursion",
                              create_test_array(final_pvalues.random_excursion_pval, 8));
    }

    if (Tests_switch.RandomExcursionVariant == 1) {
        cJSON_AddItemToObject(test_result, "RandomExcursionVariant",
                              create_test_array(final_pvalues.random_excursion_variant_pval, 18));
    }

    if (Tests_switch.Serial == 1) {
        cJSON_AddItemToObject(test_result, "Serial", create_test_array(final_pvalues.serial_pval, 2));
    }

    if (Tests_switch.Spectral == 1) {
        cJSON_AddItemToObject(test_result, "Spectral", create_test_array(&final_pvalues.dft_pval, 1));
    }
    if (Tests_switch.Linear_complexity == 1) {
        cJSON_AddItemToObject(test_result, "LinearComplexity",
                              create_test_array(&final_pvalues.lin_complexity_pval, 1));
    }

    char name[256] = "";
    strcat(name, generator_name);
    for (int i = 0; i < bit_indexes_length; i++) {
        char indexes_str[8];
        sprintf(indexes_str, "_%02d", bit_indexs[i]);
        strcat(name, indexes_str);
    }
    cJSON *generator_entry = cJSON_CreateArray();
    cJSON_AddItemToArray(generator_entry, cJSON_CreateString(name));
    cJSON_AddItemToArray(generator_entry, test_result);
    cJSON_AddItemToArray(root, generator_entry);
}

int *load_valid_indices_from_csv(char *filename, int *count) {
    FILE *fp = fopen(filename, "r");
    if (!fp) {
        printf("%s",filename);
        fprintf(stderr, "Error: cannot open %s\n", filename);
        *count = 0;
        return NULL;
    }

    int capacity = 1024;
    int *indices = malloc(capacity * sizeof(int));
    if (!indices) {
        fclose(fp);
        fprintf(stderr, "Error: memory allocation failed\n");
        *count = 0;
        return NULL;
    }

    int value;
    *count = 0;
    while (fscanf(fp, "%d", &value) == 1) {
        if (*count >= capacity) {
            capacity *= 2;
            int *tmp = realloc(indices, capacity * sizeof(int));
            if (!tmp) {
                fprintf(stderr, "Error: realloc failed\n");
                free(indices);
                fclose(fp);
                *count = 0;
                return NULL;
            }
            indices = tmp;
        }
        indices[*count] = value;
        (*count)++;
    }

    fclose(fp);
    return indices;
}

int is_valid_index(int idx, const int *valid_idx, int valid_count) {
    for (int i = 0; i < valid_count; i++) {
        if (valid_idx[i] == idx)
            return 1;
    }
    return 0;
}

void init_BitPickedStreams(BitPickedBitstreams *BitPickedBitstreams, Parameters Parameters, int bitstream_index,
                           const int offset) {
    BitPickedBitstreams->bitstream_index = bitstream_index;
    BitPickedBitstreams->size = Parameters.block_size * offset;
    BitPickedBitstreams->BitPickedBitstream = calloc(BitPickedBitstreams->size, sizeof(BitPickedBitstream));
    int valid_count;
    int *valid_idx = load_valid_indices_from_csv("communication_directory/valid_indices.csv", &valid_count);
    for (int index = 0; index < BitPickedBitstreams->size; index++) {
        BitPickedBitstream *bps = &BitPickedBitstreams->BitPickedBitstream[index];
        bps->size = Parameters.bitstream_size / 8;
        bps->start = index % offset;
        bps->offset = offset;
        bps->index = index / offset;
        bps->current_pos = 0;
        if (is_valid_index(bps->index,valid_idx,valid_count) == 1) {
            // printf("%d\n",index);
            // fflush(stdout);
            bps->bits = calloc(
                BitPickedBitstreams->BitPickedBitstream[index].size, sizeof(char));;
        }
        else {
            bps->bits = NULL;
        }
    }

}

int compareBitPickedBitstreams(const void *a, const void *b) {
    const BitPickedBitstream *bp1 = (const BitPickedBitstream *) a;
    const BitPickedBitstream *bp2 = (const BitPickedBitstream *) b;

    if (bp1->index != bp2->index)
        return (bp1->index < bp2->index) ? -1 : 1;

    if (bp1->start != bp2->start)
        return (bp1->start < bp2->start) ? -1 : 1;

    return 0; // equal
}


void apply_start_offset(BitPickedBitstream *bps, int bitstream_size) {
    int num_bytes = (bitstream_size + 7) >> 3;

    // allocate new output buffer (all zeros)
    uint8_t *out = calloc(num_bytes, 1);
    if (!out) {
        perror("calloc failed");
        exit(1);
    }

    uint8_t *src = (uint8_t *) bps->bits;

    int raw_index = 0; // contiguous bit index in src
    int raw_byte = 0;
    int mask = 0x80; // start at MSB of first byte

    int pos = bps->start; // where in final bitstream the next bit goes

    while (pos < bitstream_size) {
        // read next raw bit (sequential from src)
        int bit_val = (src[raw_byte] & mask) ? 1 : 0;

        // if bit is 1, place it at "pos" in output
        if (bit_val) {
            int out_byte = pos >> 3; // target byte
            int out_bit = 7 - (pos & 7); // target bit inside byte (MSB-first)
            out[out_byte] |= (1 << out_bit);
        }

        // advance raw bit pointer
        raw_index++;
        mask >>= 1;
        if (mask == 0) {
            mask = 0x80;
            raw_byte++;
        }

        // advance output position by stride
        pos += bps->offset;
    }

    // replace old compacted data with expanded stream
    free(bps->bits);
    bps->bits = (char *) out;
}

void FillBitPickedStreams_Direct(BitstreamsData_BitPickedBitstreams *data,
                                 Parameters params, int offset) {
    int valid_count;
    int *valid_idx = load_valid_indices_from_csv("communication_directory/valid_indices.csv", &valid_count);

    for (int i = 0; i < data->bitstream_count; i++) {
        BitPickedBitstreams *bps_group = &data->BitPickedBitstreams[i];
        long long generator_bit_index = 0;

        int generator_size = (PRNG_TYPE == 6) ? 64 : 32;
        int block_unit = 32; // always process in 32-bit chunks
        int PRNG_BUFFER_SIZE = 8;

        int PRNG_BATCH_SIZE = params.block_size / 32;

        uint32_t prng_buffer[PRNG_BUFFER_SIZE][PRNG_BATCH_SIZE];
        int total_chunks = PRNG_BUFFER_SIZE * PRNG_BATCH_SIZE;
        int chunk_count = generator_size / 32;


        while (generator_bit_index < params.bitstream_size) {
            int filled = 0;
            while (filled < total_chunks) {
                uint64_t val = selected_prng();   // Works for 32- or 64-bit PRNGs

                // reinterpret the PRNG output as an array of 32-bit words
                uint32_t upper = (uint32_t)(val >> 32);        // high 32 bits
                uint32_t lower = (uint32_t)(val & 0xFFFFFFFF); // low 32 bits
                // store each 32-bit chunk (little-endian safe)
                for (int c = 0; c < chunk_count; c++) {
                    int row = filled / PRNG_BATCH_SIZE;
                    int col = filled % PRNG_BATCH_SIZE;

                    uint32_t chunk;
                    if (chunk_count == 1) {
                        // 32-bit PRNG
                        chunk = lower;
                    } else {
                        // 64-bit PRNG
                        if (c == 0)
                            chunk = upper;   // first 32 bits (bit indices 32–63)
                        else
                            chunk = lower;   // second 32 bits (bit indices 0–31)
                    }

                    prng_buffer[row][col] = chunk;
                    filled++;
                    if (filled == total_chunks)
                        break;
                }
            }

            for (int vi = 0; vi < valid_count; vi++) {
                int idx = valid_idx[vi];
                if (generator_bit_index >= params.bitstream_size)
                    break;

                int base = idx * offset;
                int word_index = idx / block_unit;
                int bit_index = idx % block_unit;

                uint8_t out_byte = 0;
                for (int j = 0; j < PRNG_BUFFER_SIZE; j++) {
                    int bit = (prng_buffer[j][word_index] >> (31 - bit_index)) & 1;
                    out_byte |= (bit << (7 - j));
                }

                for (int s = 0; s < offset; s++) {
                    BitPickedBitstream *bps = &bps_group->BitPickedBitstream[base + s];
                    long long byte_pos = generator_bit_index / 8;
                    if (byte_pos < (params.bitstream_size >> 3)) {
                        if (bps->bits == NULL) {
                            printf("%d,Invalid write at index %lld (base=%d, s=%d)\n",idx ,(long long)(base + s), base, s);
                            continue;
                        }
                        bps->bits[byte_pos] = out_byte;
                    }
                }
            }

            generator_bit_index += 8;
        }

#pragma omp parallel for schedule(dynamic)
        for (int k = 0; k < bps_group->size; k++) {
            BitPickedBitstream *bps = &bps_group->BitPickedBitstream[k];
            if (bps->bits == NULL)
                continue;
            if (offset != 1)
                apply_start_offset(bps, params.bitstream_size);
        }

    }
}


void CreateBitPickedStreams(BitstreamsData_BitPickedBitstreams *BitstreamsData_BitPickedBitstreams,
                            Parameters Parameters, int length) {
    BitstreamsData_BitPickedBitstreams->bitstream_count = Parameters.bitstreams;
    BitstreamsData_BitPickedBitstreams->BitPickedBitstreams =
            calloc(Parameters.bitstreams, sizeof(BitPickedBitstreams));
    if (BitstreamsData_BitPickedBitstreams->BitPickedBitstreams == NULL) {
        printf("cannot allocate array");
    }
    for (int i = 0; i < BitstreamsData_BitPickedBitstreams->bitstream_count; i++) {
        BitPickedBitstreams *BitPickedBitstreams = &BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[i];
        init_BitPickedStreams(BitPickedBitstreams, Parameters, i, length);
        qsort(BitPickedBitstreams->BitPickedBitstream, BitPickedBitstreams->size, sizeof(BitPickedBitstream),
              compareBitPickedBitstreams);
    }
    clock_t start, end;
    double cpu_time_used;
    start = clock();
    FillBitPickedStreams_Direct(BitstreamsData_BitPickedBitstreams, Parameters, length);
    end = clock();

    cpu_time_used = ((double) (end - start)) / CLOCKS_PER_SEC;
    printf("CPU time: %f seconds\n", cpu_time_used);
}

void CreateBitstream(const BitPickedBitstream *BitPickedBitstream, const Bitstream *BitstreamSource,
                     const Bitstream *BitstreamDestination) {
    int blocks = BitPickedBitstream->size / 16;
    __uint128_t *destination = (__uint128_t *) BitstreamDestination->bits;
    const __uint128_t *source = (const __uint128_t *) BitstreamSource->bits;
    const __uint128_t *BitPickedBitstreamSource = (const __uint128_t *) BitPickedBitstream->bits;

    for (int i = 0; i < blocks; i++) {
        destination[i] = source[i] ^ BitPickedBitstreamSource[i];
    }

    int remaining = BitPickedBitstream->size % 16;
    int offset = blocks * 16;
    for (int i = 0; i < remaining; i++) {
        BitstreamDestination->bits[offset + i] =
                BitstreamSource->bits[offset + i] ^ BitPickedBitstream->bits[offset + i];
    }
}

int is_in_same_subblock_as_previous(int index, int *indexes, int used_count) {
    int GBS = (PRNG_TYPE == 6) ? 64 : 32;
    int current_subblock = index / GBS;

    for (int k = 0; k < used_count; k++) {
        int prev_subblock = indexes[k] / GBS;
        if (prev_subblock == current_subblock)
            return 1; // same subblock already used
    }
    return 0;
}


#define MAX_BITS 64
#define LINE_LEN 512

int read_bitcomb_line(FILE *f, int *indexes) {
    char line[LINE_LEN];
    if (!fgets(line, sizeof(line), f)) return 0;
    int count = 0;
    char *token = strtok(line, " \t\n_");
    while (token && count < MAX_BITS) {
        indexes[count++] = atoi(token);
        token = strtok(NULL, " \t\n_");
    }
    return count;
}

// --- helper: enable all tests listed on one line (multiple supported) ---
void set_tests_from_line(char *line) {
    memset(&Tests_switch, 0, sizeof(Tests)); // reset all test flags
    char *token = strtok(line, " ,\t\n"); // tokenize by space, comma, or tab
    while (token) {
        if (strcmp(token, "Frequency") == 0) Tests_switch.Frequency = 1;
        else if (strcmp(token, "BlockFrequency") == 0) Tests_switch.BlockFrequency = 1;
        else if (strcmp(token, "Runs") == 0) Tests_switch.Runs = 1;
        else if (strcmp(token, "Rank") == 0) Tests_switch.Rank = 1;
        else if (strcmp(token, "LongestRun") == 0) Tests_switch.LongestRun = 1;
        else if (strcmp(token, "Overlapping") == 0) Tests_switch.Overlapping = 1;
        else if (strcmp(token, "Universal") == 0) Tests_switch.Universal = 1;
        else if (strcmp(token, "ApproximateEntropy") == 0) Tests_switch.ApproximateEntropy = 1;
        else if (strcmp(token, "Cumsum") == 0) Tests_switch.Cumsum = 1;
        else if (strcmp(token, "NonOverlapping") == 0) Tests_switch.NonOverlapping = 1;
        else if (strcmp(token, "RandomExcursion") == 0) Tests_switch.RandomExcursion = 1;
        else if (strcmp(token, "RandomExcursionVariant") == 0) Tests_switch.RandomExcursionVariant = 1;
        else if (strcmp(token, "Serial") == 0) Tests_switch.Serial = 1;
        else if (strcmp(token, "Spectral") == 0) Tests_switch.Spectral = 1; // fix spectral test
        else if (strcmp(token, "LinearComplexity") == 0) Tests_switch.Linear_complexity = 1;
        token = strtok(NULL, " ,\t\n"); // continue parsing the same line
    }
}


void zero_bitstreams(Bitstreams *bitstreams) {
    for (int i = 0; i < bitstreams->number_of_bitstreams; i++) {
        memset(bitstreams->bitstream[i].bits, 0, bitstreams->bitstream_length_in_bytes);
    }
}

void printBitsInByte(unsigned char byte) {
    for (int i = 7; i >= 0; i--) {
        printf("%d", (byte >> i) & 1);
    }
}

// --- main CSV-driven test runner ---
void step_From_CSV(cJSON *root, cJSON *root_tests_bitstream_pvals,
                   char *generator_name, Parameters Parameters,
                   BitstreamsData_BitPickedBitstreams *BitstreamsData_BitPickedBitstreams, int length) {
    char bits_filename[64];
    char tests_filename[64];

    sprintf(bits_filename, "communication_directory/bit_combs_%d_%d.csv", Parameters.block_size, length);
    sprintf(tests_filename, "communication_directory/tests_%d_%d.csv", Parameters.block_size, length);

    FILE *f_bits = fopen(bits_filename, "r");
    FILE *f_tests = fopen(tests_filename, "r");
    if (!f_bits || !f_tests) {
        printf("Error: cannot open bit_combs.csv or tests.csv\n");
        exit(1);
    }

    Bitstreams OldBitstreams;
    intialize_Bitstreams(Parameters, &OldBitstreams);

    int indexes[MAX_BITS];
    char tests_line[LINE_LEN];

    while (fgets(tests_line, sizeof(tests_line), f_tests)) {
        int len = read_bitcomb_line(f_bits, indexes);
        if (len == 0) break; // end of file

        set_tests_from_line(tests_line);

        zero_bitstreams(&OldBitstreams);

        Bitstreams NewBitstreams;

        // Build combined bitstreams for current combination

        for (int k = 0; k < len; k++) {
            intialize_Bitstreams(Parameters, &NewBitstreams);
            for (int j = 0; j < BitstreamsData_BitPickedBitstreams->bitstream_count; j++) {
                BitPickedBitstream key = {.index = indexes[k], .start = k};
                BitPickedBitstream *found = (BitPickedBitstream *) bsearch(
                    &key,
                    BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[j].BitPickedBitstream,
                    BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[j].size,
                    sizeof(BitPickedBitstream),
                    compareBitPickedBitstreams
                );
                if (found == NULL) {
                    printf("bitstream not found %d\n", key.index);
                    continue;
                }
                CreateBitstream(found, &OldBitstreams.bitstream[j], &NewBitstreams.bitstream[j]);
                // free(OldBitstreams.bitstream[j].bits);
                OldBitstreams.bitstream[j] = NewBitstreams.bitstream[j];
            }
        }


        printf("Testing combination: ");
        for (int i = 0; i < len; i++) printf("%d ", indexes[i]);
        printf("\n");

        Test_p_values final_pvalues;
        RunTests(root_tests_bitstream_pvals, &final_pvalues, NewBitstreams, indexes, len, generator_name);
        printf("lol");
        fflush(stdout);
        output_values_json(root, indexes, len, generator_name, final_pvalues);
        free_final_p_values(&final_pvalues);
        // free_Bitstreams(&NewBitstreams);
        malloc_trim(0);
    }
    // free_Bitstreams(&OldBitstreams);
    fclose(f_bits);
    fclose(f_tests);
}

void printBits(unsigned char byte) {
    for (int i = 7; i >= 0; i--) {
        printf("%d", (byte >> i) & 1);
    }
}

void printByteArrayBits(const unsigned char *array, size_t size, int space) {
    for (size_t i = 0; i < size; i++) {
        if (i % space == 0) {
            printf("\n");
        }
        printBits(array[i]);
    }
    printf("\n");
}

void json_creation(char *generator_name, int length, int block_size) {
    char command[256];
    snprintf(command, sizeof(command), "python3 createJson.py %d_%s_%d", block_size, generator_name, length);
    int result = system(command);
    if (result != 0) {
        printf("Json coundt be created");
        exit(1);
    }
}

char *tests_to_mask(void) {
    static char buf[32]; // enough for 15 tests + null
    char *base = (char *) &Tests_switch;

    for (int i = 0; i < sizeof(Tests); i++) {
        buf[i] = base[i] ? '1' : '0';
    }
    buf[sizeof(Tests)] = '\0';
    return buf;
}

void output_json_brute_force(cJSON *root, int block_size, char *prefix, char *generator_name, int length) {
    char json_name[256] = "Unknown/";

    strcat(json_name, prefix);
    char block_size_str[8];
    sprintf(block_size_str, "%d_", block_size);
    strcat(json_name, block_size_str);

    strcat(json_name, generator_name);

    char length_str[8];
    sprintf(length_str, "_%d", length);
    strcat(json_name, length_str);
    strcat(json_name, ".json");

    char *json_string = cJSON_Print(root);
    FILE *file = fopen(json_name, "w");
    if (file == NULL) {
        printf("Failed to create %s file.\n", json_name);
        exit(1);
    }
    fprintf(file, "%s\n", json_string);
    fclose(file);
    printf("JSON file %s created successfully.\n", json_name);
    cJSON_Delete(root);
    free(json_string);
}

void brute_force(char *generator, Parameters Parameters, int length) {
    alloc_p_values(Parameters.bitstreams);
    cJSON *root = cJSON_CreateArray();
    cJSON *root_tests_bitstream_pvals = cJSON_CreateArray();

    BitstreamsData_BitPickedBitstreams BitstreamsData_BitPickedBitstreams;
    CreateBitPickedStreams(&BitstreamsData_BitPickedBitstreams, Parameters, length);

    Bitstreams Bitstreams;
    intialize_Bitstreams(Parameters, &Bitstreams);
    int *indexes = calloc(length, sizeof(int));
    if (indexes == NULL) {
        printf("Cannot allocate memory");
        exit(1);
    }
    step_From_CSV(root, root_tests_bitstream_pvals, generator, Parameters, &BitstreamsData_BitPickedBitstreams, length);

    free(indexes);
    malloc_trim(0);
    free_Bitstreams(&Bitstreams);
    free_BitPickedBitstreams(&BitstreamsData_BitPickedBitstreams);

    output_json_brute_force(root, Parameters.block_size, "", generator, length);
    // output_json_brute_force(root_tests_bitstream_pvals, Parameters.block_size, "histogram_", generator, length);
    free_p_values();
}

int find_matching_indices(const int *arr1, const int *arr2, int length) {
    int i = 0;
    for (; i < length; i++) {
        if (arr1[i] != arr2[i]) {
            break;
        }
    }
    return i;
}

void CreateBitstreams(Parameters Parameters,
                      const BitstreamsData_BitPickedBitstreams *BitstreamsData_BitPickedBitstreams,
                      const Bitstreams *last_bitstreams, const int *indexes, const int *last_indexes, const int *blocks,
                      int length) {
    if (last_indexes == NULL || last_bitstreams == NULL) {
        exit(1);
    }

    int start = find_matching_indices(indexes, last_indexes, length);
    for (int i = start; i < length; i++) {
        BitPickedBitstream key;
        key.index = indexes[i];
        key.start = i;
        for (int j = 0; j < BitstreamsData_BitPickedBitstreams->bitstream_count; j++) {
            BitPickedBitstream *found = (BitPickedBitstream *) bsearch(
                &key,
                BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[j].BitPickedBitstream,
                BitstreamsData_BitPickedBitstreams->BitPickedBitstreams[j].size,
                sizeof(BitPickedBitstream),
                compareBitPickedBitstreams
            );
            if (found == NULL) {
                printf("element could not be found %d %d\n", key.index, key.start);
                return;
            }
            if (i == 0) {
                Bitstream all_zeroes;
                all_zeroes.length_in_bytes = Parameters.bitstream_size / 8;
                all_zeroes.bits = calloc(all_zeroes.length_in_bytes + 4, sizeof(char));
                CreateBitstream(found, &all_zeroes, &last_bitstreams[i].bitstream[j]);
                free(all_zeroes.bits);
            } else {
                CreateBitstream(found, &last_bitstreams[i - 1].bitstream[j], &last_bitstreams[i].bitstream[j]);
            }
        }
    }
}

void PRNG_generator(char *generator_name) {
    init_seed_file();
    if (strcmp(generator_name, "MaC") == 0) {
        PRNG_TYPE = 0;
    } else if (strcmp(generator_name, "Xorshift32") == 0) {
        PRNG_TYPE = 1;
    } else if (strcmp(generator_name, "Fib") == 0) {
        PRNG_TYPE = 2;
    } else if (strcmp(generator_name, "MidSqr") == 0) {
        PRNG_TYPE = 3;
    } else if (strcmp(generator_name, "LagFib") == 0) {
        PRNG_TYPE = 4;
    } else if (strcmp(generator_name, "Lcg32") == 0) {
        PRNG_TYPE = 5;
    } else if (strcmp(generator_name, "Lcg64") == 0) {
        PRNG_TYPE = 6;
    } else if (strcmp(generator_name, "JavaRandom") == 0) {
        PRNG_TYPE = 10;
    } else if (strcmp(generator_name, "DevRandom") == 0) {
        PRNG_TYPE = 11;
    } else if (strcmp(generator_name, "LagFibGood") == 0) {
        PRNG_TYPE = 12;
    } else if (strcmp(generator_name, "LagFib4") == 0) {
        PRNG_TYPE = 13;
    } else {
        fprintf(stderr, "Unknown generator: %s\n", generator_name);
    }
}

int main(int argc, char *argv[]) {
    if (argc < 7) {
        fprintf(
            stderr,
            "Usage: %s <generator_name> <number_of_bits_to_pick> <bitstreams> <bitstream_size> <tests> <SubtestFlag>\n",
            argv[0]);
        return EXIT_FAILURE;
    }

    // 1. Number of bits to pick
    PRNG_generator(argv[1]);
    int number_of_bits_to_pick = atoi(argv[2]);
    // 2, block size
    int BS = atoi(argv[3]);
    // 3. Number of bitstreams
    int bitstreams = atoi(argv[4]);

    // 4. Bitstream size
    int bitstream_size = atoi(argv[5]);

    SUBTEST_FLAG = atoi(argv[6]);

    // Debug print
    printf("PRNG name: %s %d\n", argv[1], PRNG_TYPE);
    printf("Bits to pick: %d\n", number_of_bits_to_pick);
    printf("BS: %d\n", BS);
    printf("Bitstreams: %d\n", bitstreams);
    printf("Bitstream size: %d\n", bitstream_size);


    Parameters Parameters_i = {
        .block_size = BS,
        .bitstreams = bitstreams,
        .bitstream_size = bitstream_size,
    };

    brute_force("Unknown", Parameters_i, number_of_bits_to_pick);
}
