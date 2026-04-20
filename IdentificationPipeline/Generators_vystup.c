#include <stdio.h>
#include <stdlib.h>
#include <stdio.h>
#include <arpa/inet.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdint.h>

#include <stdio.h>
#include <stdint.h>

static FILE *seed_file = NULL;

void init_seed_file() {
    seed_file = fopen("communication_directory/seeds", "rb");
}

uint64_t next_seed(size_t bytes_per_seed) {
    uint8_t buffer[8];
    fread(buffer, 1, bytes_per_seed, seed_file);

    uint64_t value = 0;
    for (size_t i = 0; i < bytes_per_seed; i++) {
        value |= ((uint64_t)buffer[i]) << (8 * i);
    }
    printf("%lu",value);
    return value;
}

static uint32_t xor_state = 0;

uint32_t Xorshift32(void) {
    if (xor_state == 0) {
        xor_state = next_seed(4);
    }
    uint32_t x = xor_state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    xor_state = x;
    return x;
}



static uint32_t mac_state = 0;

uint32_t MaC() {
    if (mac_state == 0) {
        mac_state = next_seed(4);;
    }
    mac_state = 69069u * mac_state + 12345u;
    return mac_state;
}


static uint32_t lcg32_state = 0;

uint32_t LCG32(void) {
    if (lcg32_state == 0) {
        lcg32_state = next_seed(4);
    }
    const uint64_t m = (1ULL << 32);
    const uint64_t a = 1664525ULL;
    const uint64_t c = 1013904223ULL;

    lcg32_state = (uint32_t)((a * (uint64_t)lcg32_state + c) % m);
    return lcg32_state;
}

static uint64_t lcg64_state = 0;

uint64_t LCG64(void) {
    if (lcg64_state == 0) {
        lcg64_state = next_seed(8);;
    }
    const unsigned __int128 m = ((unsigned __int128)1 << 64);
    const uint64_t a = 6364136223846793005ULL;
    const uint64_t c = 1ULL;

    lcg64_state = (uint64_t)((a * (unsigned __int128)lcg64_state + c) % m);
    return lcg64_state;
}

static uint32_t fib_a = 0;
static uint32_t fib_b = 0;

uint32_t Fib(void) {
    if (fib_a == 0 && fib_b == 0) {
        fib_a = next_seed(4);;
        fib_b = next_seed(4);;
    }
    uint32_t next = fib_a + fib_b;
    fib_a = fib_b;
    fib_b = next;

    return next;
}

static uint64_t ms_seed = 0;
static uint64_t ms_w    = 0;

uint32_t MiddleSquare(void) {
    if (ms_seed == 0) {
        ms_seed = next_seed(4);
        ms_w    = 0xB5AD4ECEDA1CE2A9ULL;
    }

    ms_seed *= ms_seed;
    ms_w += 0xB5AD4ECEDA1CE2A9ULL;
    ms_seed += ms_w;
    ms_seed = (ms_seed >> 32) | (ms_seed << 32);

    return (uint32_t)((ms_seed >> 16) & 0xFFFFFFFF);
}

#define LFG_J 7
#define LFG_K 49

static uint32_t lfg_state[LFG_K] = {0};
static int lfg_pos = 0;

uint32_t LagFib(void) {
    if (lfg_state[0] == 0) {
        for (int i = 0; i < LFG_K; i++) {
            lfg_state[i] = next_seed(4);
        }
        lfg_pos = 0;
    }

    int idx_j = (lfg_pos + LFG_K - LFG_J) % LFG_K;
    int idx_k = (lfg_pos + LFG_K - LFG_K) % LFG_K;

    uint64_t new_val = (uint64_t)lfg_state[idx_j] + (uint64_t)lfg_state[idx_k];
    new_val &= 0xFFFFFFFFULL;

    lfg_state[lfg_pos] = (uint32_t)new_val;

    uint32_t result = lfg_state[lfg_pos];
    lfg_pos = (lfg_pos + 1) % LFG_K;
    return result;
}

static uint64_t java_seed = 0;

uint32_t JavaRandom(void) {
    if (java_seed == 0) {
        java_seed = next_seed(6);
    }
    java_seed = (java_seed * 25214903917ULL + 11ULL) & ((1ULL << 48) - 1);
    return (uint32_t)(java_seed >> 16);
}

#define LFG_GOOD_J 24
#define LFG_GOOD_K 55

static uint32_t lfg_good_state[LFG_GOOD_K] = {0};
static int lfg_good_pos = 0;

uint32_t LagFibX(void) {
    if (lfg_good_state[0] == 0) {
        for (int i = 0; i < LFG_GOOD_K; i++) {
            lfg_good_state[i] = next_seed(4);
        }
        lfg_good_pos = 0;
    }

    int idx_j = (lfg_good_pos + LFG_GOOD_K - LFG_GOOD_J) % LFG_GOOD_K;
    int idx_k = (lfg_good_pos + LFG_GOOD_K - LFG_GOOD_K) % LFG_GOOD_K;
    uint64_t new_val = (uint64_t)lfg_good_state[idx_j] + (uint64_t)lfg_good_state[idx_k];
    new_val &= 0xFFFFFFFFULL;

    lfg_good_state[lfg_good_pos] = (uint32_t)new_val;

    uint32_t result = lfg_good_state[lfg_good_pos];
    lfg_good_pos = (lfg_good_pos + 1) % LFG_GOOD_K;
    return result;
}


static uint32_t t[256];
static uint8_t c = 0;

uint32_t LagFib4(void) {
    if (!t[0]) {
        for (int i = 0; i < 256; i++) {
            t[i] = next_seed(4);
        }
    }

    c++;
    t[c] = t[c] + t[(uint8_t)(c + 58)] + t[(uint8_t)(c + 119)] + t[(uint8_t)(c + 178)];
    return t[c];
}


