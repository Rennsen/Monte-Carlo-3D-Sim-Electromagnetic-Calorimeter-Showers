#include "rng.h"

#include <stdint.h>

#include "test_util.h"

/* Reference vectors produced by an independent Python implementation of
 * SplitMix64 seeding and xoshiro256**. */
static int test_seed_state_reference(void)
{
    rng_t rng;

    rng_seed(&rng, 12345);
    TEST_ASSERT_U64_EQ(rng.state[0], 0x22118258a9d111a0ULL);
    TEST_ASSERT_U64_EQ(rng.state[1], 0x346edce5f713f8edULL);
    TEST_ASSERT_U64_EQ(rng.state[2], 0x1e9a57bc80e6721dULL);
    TEST_ASSERT_U64_EQ(rng.state[3], 0x2d160e7e5c3f42caULL);
    return 0;
}

static int test_known_sequence_reference(void)
{
    static const uint64_t expected[5] = {
        0xbe6a36374160d49bULL,
        0x214aaa0637a688c6ULL,
        0xf69d16de9954d388ULL,
        0x0c60048c4e96e033ULL,
        0x8e2076aeed51c648ULL,
    };
    rng_t rng;
    int i;

    rng_seed(&rng, 12345);
    for (i = 0; i < 5; ++i) {
        TEST_ASSERT_U64_EQ(rng_next_u64(&rng), expected[i]);
    }

    rng_seed(&rng, 0);
    TEST_ASSERT_U64_EQ(rng_next_u64(&rng), 0x99ec5f36cb75f2b4ULL);
    TEST_ASSERT_U64_EQ(rng_next_u64(&rng), 0xbf6e1f784956452aULL);
    TEST_ASSERT_U64_EQ(rng_next_u64(&rng), 0x1a5f849d4933e6e0ULL);
    return 0;
}

static int test_uniform_reference(void)
{
    rng_t rng;

    rng_seed(&rng, 12345);
    TEST_ASSERT_NEAR(rng_uniform(&rng), 0.7438081631565894, 1e-15);
    TEST_ASSERT_NEAR(rng_uniform(&rng), 0.13004553462783452, 1e-15);
    TEST_ASSERT_NEAR(rng_uniform(&rng), 0.9633344930128545, 1e-15);
    return 0;
}

static int test_reproducibility(void)
{
    rng_t a;
    rng_t b;
    int i;

    rng_seed(&a, 0x123456789abcdef0ULL);
    rng_seed(&b, 0x123456789abcdef0ULL);

    for (i = 0; i < 1000; ++i) {
        TEST_ASSERT_U64_EQ(rng_next_u64(&a), rng_next_u64(&b));
    }
    return 0;
}

static int test_seed_separation(void)
{
    rng_t a;
    rng_t b;
    int i;
    int different = 0;

    rng_seed(&a, 1);
    rng_seed(&b, 2);
    for (i = 0; i < 64; ++i) {
        if (rng_next_u64(&a) != rng_next_u64(&b)) {
            different = 1;
            break;
        }
    }
    TEST_ASSERT(different);
    return 0;
}

static int test_event_stream_separation(void)
{
    rng_t a;
    rng_t b;
    rng_t c;
    int i;
    int different = 0;

    rng_seed_event(&a, 42, 7);
    rng_seed_event(&b, 42, 7);
    rng_seed_event(&c, 42, 8);

    for (i = 0; i < 64; ++i) {
        TEST_ASSERT_U64_EQ(rng_next_u64(&a), rng_next_u64(&b));
    }

    rng_seed_event(&a, 42, 7);
    for (i = 0; i < 64; ++i) {
        if (rng_next_u64(&a) != rng_next_u64(&c)) {
            different = 1;
            break;
        }
    }
    TEST_ASSERT(different);
    return 0;
}

static int test_particle_stream_separation(void)
{
    rng_t a;
    rng_t b;
    rng_t c;
    int i;
    int different = 0;

    rng_seed_particle(&a, 42, 100);
    rng_seed_particle(&b, 42, 100);
    rng_seed_particle(&c, 42, 101);

    for (i = 0; i < 64; ++i) {
        TEST_ASSERT_U64_EQ(rng_next_u64(&a), rng_next_u64(&b));
    }

    rng_seed_particle(&a, 42, 100);
    for (i = 0; i < 64; ++i) {
        if (rng_next_u64(&a) != rng_next_u64(&c)) {
            different = 1;
            break;
        }
    }
    TEST_ASSERT(different);
    return 0;
}

static int test_derive_id(void)
{
    uint64_t base = rng_derive_id(1234, 3, 0);

    TEST_ASSERT_U64_EQ(rng_derive_id(1234, 3, 0), base);
    TEST_ASSERT(rng_derive_id(1234, 3, 1) != base);
    TEST_ASSERT(rng_derive_id(1234, 4, 0) != base);
    TEST_ASSERT(rng_derive_id(1235, 3, 0) != base);
    return 0;
}

static int test_uniform_bounds_and_moments(void)
{
    rng_t rng;
    const int n = 200000;
    double sum = 0.0;
    double sum_sq = 0.0;
    int i;

    rng_seed(&rng, 0xabcdef0123456789ULL);
    for (i = 0; i < n; ++i) {
        double x = rng_uniform(&rng);
        TEST_ASSERT(x >= 0.0 && x < 1.0);
        sum += x;
        sum_sq += x * x;
    }

    {
        double mean = sum / (double)n;
        double variance = sum_sq / (double)n - mean * mean;
        TEST_ASSERT_NEAR(mean, 0.5, 0.005);
        TEST_ASSERT_NEAR(variance, 1.0 / 12.0, 0.005);
    }
    return 0;
}

static int test_normal_moments(void)
{
    rng_t rng;
    const int n = 200000;
    double sum = 0.0;
    double sum_sq = 0.0;
    int i;

    rng_seed(&rng, 0x0f1e2d3c4b5a6978ULL);
    for (i = 0; i < n; ++i) {
        double x = rng_normal(&rng);
        sum += x;
        sum_sq += x * x;
    }

    {
        double mean = sum / (double)n;
        double variance = sum_sq / (double)n - mean * mean;
        TEST_ASSERT_NEAR(mean, 0.0, 0.02);
        TEST_ASSERT_NEAR(variance, 1.0, 0.05);
    }
    return 0;
}

static int test_exponential_moments(void)
{
    rng_t rng;
    const int n = 200000;
    const double mean_expected = 2.5;
    double sum = 0.0;
    int i;

    rng_seed(&rng, 0x1122334455667788ULL);
    for (i = 0; i < n; ++i) {
        double x = rng_exponential(&rng, mean_expected);
        TEST_ASSERT(x > 0.0);
        sum += x;
    }
    TEST_ASSERT_NEAR(sum / (double)n, mean_expected, 0.05);
    return 0;
}

static int test_uniform_range(void)
{
    rng_t rng;
    const int n = 100000;
    const double lo = -3.0;
    const double hi = 7.0;
    double sum = 0.0;
    int i;

    rng_seed(&rng, 0x9988776655443322ULL);
    for (i = 0; i < n; ++i) {
        double x = rng_uniform_range(&rng, lo, hi);
        TEST_ASSERT(x >= lo && x < hi);
        sum += x;
    }
    TEST_ASSERT_NEAR(sum / (double)n, 0.5 * (lo + hi), 0.05);
    return 0;
}

int main(void)
{
    TEST_RUN(test_seed_state_reference);
    TEST_RUN(test_known_sequence_reference);
    TEST_RUN(test_uniform_reference);
    TEST_RUN(test_reproducibility);
    TEST_RUN(test_seed_separation);
    TEST_RUN(test_event_stream_separation);
    TEST_RUN(test_particle_stream_separation);
    TEST_RUN(test_derive_id);
    TEST_RUN(test_uniform_bounds_and_moments);
    TEST_RUN(test_normal_moments);
    TEST_RUN(test_exponential_moments);
    TEST_RUN(test_uniform_range);

    printf("all rng tests passed\n");
    return 0;
}
