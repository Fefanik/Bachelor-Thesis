#!/bin/bash

set -e

SRC_NIST="NISTS_src"

gcc -O3 -w \
    BitPickerC.c \
    Generators.c \
    ${SRC_NIST}/randomExcursionVariant_fast.c \
    ${SRC_NIST}/randomExcursion_fast.c \
    ${SRC_NIST}/frequency_fast.c \
    ${SRC_NIST}/blockFrequency_fast.c \
    ${SRC_NIST}/runs_fast.c \
    ${SRC_NIST}/longestRunOfOnes_fast.c \
    ${SRC_NIST}/rank_fast.c \
    ${SRC_NIST}/nonOverlappingTemplateMatchings_fast.c \
    ${SRC_NIST}/overlappingTemplateMatchings_fast.c \
    ${SRC_NIST}/universal_fast.c \
    ${SRC_NIST}/serial_fast.c \
    ${SRC_NIST}/approximateEntropy_fast.c \
    ${SRC_NIST}/cusum_fast.c \
    ${SRC_NIST}/linearComplexity_fast.c \
    ${SRC_NIST}/dft_fast.c \
    ${SRC_NIST}/matrix.c \
    ${SRC_NIST}/genutils.c \
    ${SRC_NIST}/BMA.c \
    ${SRC_NIST}/BM.c \
    ${SRC_NIST}/LUTs.c \
    ${SRC_NIST}/tools.c \
    ${SRC_NIST}/cephes.c \
    ${SRC_NIST}/ogg_fft_compat.c \
    -lfftw3 -lcjson -lm \
    -o BitPickerC

echo "Build successful: ./BitPickerC"
