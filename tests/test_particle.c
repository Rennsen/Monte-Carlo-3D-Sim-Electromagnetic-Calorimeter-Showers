#include "particle.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static int test_type_names(void)
{
    TEST_ASSERT(strcmp(particle_type_name(PARTICLE_ELECTRON), "electron") == 0);
    TEST_ASSERT(strcmp(particle_type_name(PARTICLE_POSITRON), "positron") == 0);
    TEST_ASSERT(strcmp(particle_type_name(PARTICLE_PHOTON), "photon") == 0);
    TEST_ASSERT(strcmp(particle_type_name((particle_type_t)99), "unknown") == 0);
    return 0;
}

static int test_type_predicates(void)
{
    TEST_ASSERT(particle_is_charged(PARTICLE_ELECTRON));
    TEST_ASSERT(particle_is_charged(PARTICLE_POSITRON));
    TEST_ASSERT(!particle_is_charged(PARTICLE_PHOTON));

    TEST_ASSERT(!particle_is_photon(PARTICLE_ELECTRON));
    TEST_ASSERT(!particle_is_photon(PARTICLE_POSITRON));
    TEST_ASSERT(particle_is_photon(PARTICLE_PHOTON));
    return 0;
}

static int test_type_parsing(void)
{
    particle_type_t type;

    TEST_ASSERT(particle_type_from_string("electron", &type) == 0);
    TEST_ASSERT(type == PARTICLE_ELECTRON);
    TEST_ASSERT(particle_type_from_string("e-", &type) == 0);
    TEST_ASSERT(type == PARTICLE_ELECTRON);
    TEST_ASSERT(particle_type_from_string("positron", &type) == 0);
    TEST_ASSERT(type == PARTICLE_POSITRON);
    TEST_ASSERT(particle_type_from_string("e+", &type) == 0);
    TEST_ASSERT(type == PARTICLE_POSITRON);
    TEST_ASSERT(particle_type_from_string("photon", &type) == 0);
    TEST_ASSERT(type == PARTICLE_PHOTON);
    TEST_ASSERT(particle_type_from_string("gamma", &type) == 0);
    TEST_ASSERT(type == PARTICLE_PHOTON);

    TEST_ASSERT(particle_type_from_string("muon", &type) == -1);
    TEST_ASSERT(particle_type_from_string("", &type) == -1);
    TEST_ASSERT(particle_type_from_string(NULL, &type) == -1);
    TEST_ASSERT(particle_type_from_string("photon", NULL) == -1);
    return 0;
}

static int test_normalize_direction(void)
{
    particle_t p = {0};

    p.ux = 3.0;
    p.uy = 4.0;
    p.uz = 0.0;
    TEST_ASSERT(particle_normalize_direction(&p) == 0);
    TEST_ASSERT_NEAR(p.ux, 0.6, 1e-15);
    TEST_ASSERT_NEAR(p.uy, 0.8, 1e-15);
    TEST_ASSERT_NEAR(p.uz, 0.0, 0.0);

    p.ux = 0.0;
    p.uy = 0.0;
    p.uz = 0.0;
    TEST_ASSERT(particle_normalize_direction(&p) == -1);
    TEST_ASSERT_NEAR(p.ux, 0.0, 0.0);

    p.ux = NAN;
    p.uy = 0.0;
    p.uz = 1.0;
    TEST_ASSERT(particle_normalize_direction(&p) == -1);

    TEST_ASSERT(particle_normalize_direction(NULL) == -1);
    return 0;
}

int main(void)
{
    TEST_RUN(test_type_names);
    TEST_RUN(test_type_predicates);
    TEST_RUN(test_type_parsing);
    TEST_RUN(test_normalize_direction);

    printf("all particle tests passed\n");
    return 0;
}
