gcc -O3 -w\
    BitPicker_vystup.c \
    NISTS_src/randomExcursionVariant_fast.c \
    NISTS_src/frequency_fast.c \
    NISTS_src/blockFrequency_fast.c \
    NISTS_src/runs_fast.c \
    NISTS_src/longestRunOfOnes_fast.c \
    NISTS_src/rank_fast.c \
    NISTS_src/nonOverlappingTemplateMatchings_fast.c \
    NISTS_src/overlappingTemplateMatchings_fast.c \
    NISTS_src/universal_fast.c \
    NISTS_src/serial_fast.c \
    NISTS_src/approximateEntropy_fast.c \
    NISTS_src/cusum_fast.c \
    NISTS_src/randomExcursion_fast.c \
    NISTS_src/linearComplexity_fast.c \
    NISTS_src/dft_fast.c \
    NISTS_src/ogg_fft_compat.c \
    NISTS_src/matrix.c \
    NISTS_src/genutils.c \
    NISTS_src/BMA.c \
    NISTS_src/BM.c \
    NISTS_src/LUTs.c \
    NISTS_src/tools.c \
    NISTS_src/cephes.c \
    Generators_vystup.c \
    -lfftw3 -lcjson -lm \
    -o BitPicker_vystup
