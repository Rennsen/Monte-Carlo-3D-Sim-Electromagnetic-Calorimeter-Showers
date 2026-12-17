#include "rng.h"

#include <math.h>

#define MINICALO_SPLITMIX_GOLDEN 0x9E3779B97F4A7C15ULL
#define MINICALO_SPLITMIX_MIX1 0xBF58476D1CE4E5B9ULL
#define MINICALO_SPLITMIX_MIX2 0x94D049BB133111EBULL

static uint64_t rotl64(uint64_t x, unsigned int k)
{
    return (x << k) | (x >> (64U - k));
}

/* Advance a SplitMix64 state and return one output word. */
static uint64_t splitmix64_next(uint64_t *state)
{
    uint64_t z = (*state += MINICALO_SPLITMIX_GOLDEN);

    z = (z ^ (z >> 30)) * MINICALO_SPLITMIX_MIX1;
    z = (z ^ (z >> 27)) * MINICALO_SPLITMIX_MIX2;
    return z ^ (z >> 31);
}

uint64_t rng_mix64(uint64_t x)
{
    x = (x ^ (x >> 30)) * MINICALO_SPLITMIX_MIX1;
    x = (x ^ (x >> 27)) * MINICALO_SPLITMIX_MIX2;
    return x ^ (x >> 31);
}

void rng_seed(rng_t *rng, uint64_t seed)
{
    uint64_t state = seed;
    uint64_t combined = 0;
    int i;

    for (i = 0; i < 4; ++i) {
        rng->state[i] = splitmix64_next(&state);
        combined |= rng->state[i];
    }

    /* xoshiro256** must not be seeded with the all-zero state. */
    if (combined == 0) {
        rng->state[0] = MINICALO_SPLITMIX_GOLDEN;
    }
}

void rng_seed_event(rng_t *rng, uint64_t global_seed, uint64_t event_id)
{
    const uint64_t domain = 0xE17E5EED5EED1234ULL;
    rng_seed(rng, rng_mix64(global_seed ^ rng_mix64(event_id ^ domain)));
}

void rng_seed_particle(rng_t *rng, uint64_t global_seed, uint64_t particle_id)
{
    const uint64_t domain = 0xA5A5C0DEC0FFEE11ULL;
    rng_seed(rng, rng_mix64(global_seed ^ rng_mix64(particle_id ^ domain)));
}

uint64_t rng_derive_id(uint64_t parent_id, uint32_t interaction, uint32_t slot)
{
    const uint64_t interaction_domain = 0xD1B54A32D192ED03ULL;
    const uint64_t slot_domain = 0x94D049BB133111EBULL;
    uint64_t h = rng_mix64(parent_id ^ 0x9E3779B97F4A7C15ULL);

    h = rng_mix64(h ^ ((uint64_t)interaction * interaction_domain));
    h = rng_mix64(h ^ ((uint64_t)slot * slot_domain));
    return h;
}

uint64_t rng_next_u64(rng_t *rng)
{
    uint64_t *s = rng->state;
    const uint64_t result = rotl64(s[1] * 5U, 7U) * 9U;
    const uint64_t t = s[1] << 17;

    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45U);

    return result;
}

double rng_uniform(rng_t *rng)
{
    /* Use the high 53 bits so the result lies in [0, 1). */
    return (double)(rng_next_u64(rng) >> 11) * 0x1.0p-53;
}

double rng_uniform_range(rng_t *rng, double lo, double hi)
{
    return lo + (hi - lo) * rng_uniform(rng);
}

double rng_normal(rng_t *rng)
{
    const double two_pi = 6.283185307179586476925286766559;
    double u1 = 1.0 - rng_uniform(rng); /* (0, 1] */
    double u2 = rng_uniform(rng);       /* [0, 1) */
    double radius = sqrt(-2.0 * log(u1));

    return radius * cos(two_pi * u2);
}

double rng_exponential(rng_t *rng, double mean)
{
    double u = rng_uniform(rng);

    if (!(mean > 0.0)) {
        return 0.0;
    }
    if (u <= 0.0) {
        u = 0x1.0p-53; /* smallest positive 53-bit value */
    }
    return -mean * log(u);
}
