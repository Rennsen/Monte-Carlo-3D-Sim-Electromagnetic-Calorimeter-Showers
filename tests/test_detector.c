#include "detector.h"

#include <math.h>
#include <stdint.h>

#include "test_util.h"

static int test_geometry(void)
{
    detector_t det = {0};

    TEST_ASSERT(detector_init(&det, 3, 4, 5, 1.0, 2.0, 3.0) == 0);
    TEST_ASSERT(det.nx == 3);
    TEST_ASSERT(det.ny == 4);
    TEST_ASSERT(det.nz == 5);
    TEST_ASSERT_NEAR(det.lx, 3.0, 0.0);
    TEST_ASSERT_NEAR(det.ly, 8.0, 0.0);
    TEST_ASSERT_NEAR(det.lz, 15.0, 0.0);
    TEST_ASSERT(det.energy != NULL);
    TEST_ASSERT(detector_voxel_count(&det) == 60);
    TEST_ASSERT_NEAR(detector_total(&det), 0.0, 0.0);
    detector_free(&det);
    TEST_ASSERT(det.energy == NULL);
    TEST_ASSERT(det.nx == 0);
    return 0;
}

static int test_invalid_geometry(void)
{
    detector_t det = {0};

    TEST_ASSERT(detector_init(&det, 0, 4, 5, 1.0, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, 3, 0, 5, 1.0, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, 3, 4, 0, 1.0, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, 3, 4, 5, 0.0, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, 3, 4, 5, -1.0, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, 3, 4, 5, NAN, 1.0, 1.0) == -1);
    TEST_ASSERT(detector_init(&det, SIZE_MAX, 2, 1, 1.0, 1.0, 1.0) == -1);
    detector_free(&det);
    return 0;
}

static int test_index_layout(void)
{
    detector_t det = {0};

    TEST_ASSERT(detector_init_geometry(&det, 3, 4, 5, 1.0, 1.0, 1.0) == 0);
    TEST_ASSERT(det.energy == NULL);
    TEST_ASSERT(detector_index(&det, 0, 0, 0) == 0);
    TEST_ASSERT(detector_index(&det, 0, 0, 1) == 1);
    TEST_ASSERT(detector_index(&det, 0, 1, 0) == 5);
    TEST_ASSERT(detector_index(&det, 1, 0, 0) == 20);
    TEST_ASSERT(detector_index(&det, 2, 3, 4) == 59);
    detector_free(&det);
    return 0;
}

static int test_voxel_lookup(void)
{
    detector_t det = {0};
    size_t i;
    size_t j;
    size_t k;

    TEST_ASSERT(detector_init_geometry(&det, 3, 4, 5, 1.0, 2.0, 3.0) == 0);

    TEST_ASSERT(detector_voxel_at(&det, 0.5, 1.0, 1.5, &i, &j, &k) == 0);
    TEST_ASSERT(i == 0 && j == 0 && k == 0);

    TEST_ASSERT(detector_voxel_at(&det, 2.5, 7.0, 13.5, &i, &j, &k) == 0);
    TEST_ASSERT(i == 2 && j == 3 && k == 4);

    /* Upper faces belong to the last voxel. */
    TEST_ASSERT(detector_voxel_at(&det, 3.0, 8.0, 15.0, &i, &j, &k) == 0);
    TEST_ASSERT(i == 2 && j == 3 && k == 4);

    /* Tiny round-off excursions are clamped. */
    TEST_ASSERT(detector_voxel_at(&det, -1e-12, -1e-12, -1e-12, &i, &j, &k) ==
                0);
    TEST_ASSERT(i == 0 && j == 0 && k == 0);

    TEST_ASSERT(detector_voxel_at(&det, -0.1, 0.0, 0.0, &i, &j, &k) == -1);
    TEST_ASSERT(detector_voxel_at(&det, 3.1, 0.0, 0.0, &i, &j, &k) == -1);
    TEST_ASSERT(detector_voxel_at(&det, 0.0, 8.1, 0.0, &i, &j, &k) == -1);
    TEST_ASSERT(detector_voxel_at(&det, 0.0, 0.0, 15.1, &i, &j, &k) == -1);
    TEST_ASSERT(detector_voxel_at(&det, NAN, 0.0, 0.0, &i, &j, &k) == -1);

    detector_free(&det);
    return 0;
}

static int test_deposit(void)
{
    detector_t det = {0};

    TEST_ASSERT(detector_init(&det, 3, 4, 5, 1.0, 2.0, 3.0) == 0);

    TEST_ASSERT(detector_deposit(&det, 0.5, 1.0, 1.5, 2.5) == 0);
    TEST_ASSERT_NEAR(det.energy[0], 2.5, 0.0);
    TEST_ASSERT_NEAR(detector_total(&det), 2.5, 0.0);

    TEST_ASSERT(detector_deposit(&det, 0.5, 1.0, 1.5, 1.5) == 0);
    TEST_ASSERT_NEAR(det.energy[0], 4.0, 0.0);

    TEST_ASSERT(detector_deposit(&det, 2.5, 7.0, 13.5, 1.0) == 0);
    TEST_ASSERT_NEAR(det.energy[59], 1.0, 0.0);
    TEST_ASSERT_NEAR(detector_total(&det), 5.0, 0.0);

    TEST_ASSERT(detector_deposit(&det, 0.5, 1.0, 1.5, -1.0) == -1);
    TEST_ASSERT(detector_deposit(&det, 0.5, 1.0, 1.5, NAN) == -1);
    TEST_ASSERT(detector_deposit(&det, -1.0, 1.0, 1.5, 1.0) == -1);
    TEST_ASSERT_NEAR(detector_total(&det), 5.0, 0.0);

    detector_reset(&det);
    TEST_ASSERT_NEAR(detector_total(&det), 0.0, 0.0);

    detector_free(&det);

    {
        detector_t geom = {0};
        TEST_ASSERT(detector_init_geometry(&geom, 2, 2, 2, 1.0, 1.0, 1.0) ==
                    0);
        TEST_ASSERT(detector_deposit(&geom, 0.5, 0.5, 0.5, 1.0) == -1);
        TEST_ASSERT(detector_alloc_map(&geom) == 0);
        TEST_ASSERT(detector_deposit(&geom, 0.5, 0.5, 0.5, 1.0) == 0);
        TEST_ASSERT_NEAR(detector_total(&geom), 1.0, 0.0);
        TEST_ASSERT(detector_alloc_map(&geom) == 0);
        TEST_ASSERT_NEAR(detector_total(&geom), 0.0, 0.0);
        detector_free(&geom);
    }
    return 0;
}

static int test_reduce(void)
{
    detector_t a = {0};
    detector_t b = {0};
    detector_t c = {0};

    TEST_ASSERT(detector_init(&a, 2, 2, 2, 1.0, 1.0, 1.0) == 0);
    TEST_ASSERT(detector_init(&b, 2, 2, 2, 1.0, 1.0, 1.0) == 0);
    TEST_ASSERT(detector_init(&c, 3, 2, 2, 1.0, 1.0, 1.0) == 0);

    TEST_ASSERT(detector_deposit(&a, 0.5, 0.5, 0.5, 1.0) == 0);
    TEST_ASSERT(detector_deposit(&b, 1.5, 1.5, 1.5, 2.0) == 0);
    TEST_ASSERT(detector_deposit(&b, 0.5, 0.5, 0.5, 3.0) == 0);

    TEST_ASSERT(detector_reduce(&a, &b) == 0);
    TEST_ASSERT_NEAR(detector_total(&a), 6.0, 1e-15);
    TEST_ASSERT_NEAR(a.energy[0], 4.0, 0.0);
    TEST_ASSERT_NEAR(a.energy[7], 2.0, 0.0);

    TEST_ASSERT(detector_reduce(&a, &c) == -1);
    TEST_ASSERT(detector_same_geometry(&a, &b));
    TEST_ASSERT(!detector_same_geometry(&a, &c));

    detector_free(&a);
    detector_free(&b);
    detector_free(&c);
    return 0;
}

static int test_boundary_distance(void)
{
    detector_t det = {0};
    const double inv_sqrt3 = 1.0 / sqrt(3.0);

    TEST_ASSERT(detector_init_geometry(&det, 10, 10, 10, 1.0, 1.0, 1.0) == 0);

    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, 1, 0, 0), 5.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, -1, 0, 0), 5.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, 0, 1, 0), 5.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, 0, 0, 1), 5.0,
                     1e-15);

    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 1, 2, 3, 1, 0, 0), 9.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 1, 2, 3, 0, 1, 0), 8.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 1, 2, 3, 0, 0, 1), 7.0,
                     1e-15);

    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, inv_sqrt3,
                                                inv_sqrt3, inv_sqrt3),
                     5.0 * sqrt(3.0), 1e-12);

    /* On the exit face moving outward: zero distance. */
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 10, 5, 5, 1, 0, 0), 0.0,
                     0.0);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 0, 5, 5, -1, 0, 0), 0.0,
                     0.0);
    /* On the face moving inward: traverse the box. */
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 10, 5, 5, -1, 0, 0), 10.0,
                     1e-15);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 0, 5, 5, 1, 0, 0), 10.0,
                     1e-15);

    /* Degenerate direction and outside positions are treated as escapes. */
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, 0, 0, 0), 0.0,
                     0.0);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 11, 5, 5, 1, 0, 0), 0.0,
                     0.0);
    TEST_ASSERT_NEAR(detector_boundary_distance(&det, 5, 5, 5, NAN, 0, 0), 0.0,
                     0.0);

    detector_free(&det);
    return 0;
}

static int test_large_grid(void)
{
    detector_t det = {0};

    TEST_ASSERT(detector_init(&det, 64, 64, 128, 0.5, 0.5, 0.5) == 0);
    TEST_ASSERT(detector_voxel_count(&det) == 524288);
    TEST_ASSERT_NEAR(detector_total(&det), 0.0, 0.0);
    TEST_ASSERT(detector_deposit(&det, 15.75, 15.75, 31.75, 1.0) == 0);
    TEST_ASSERT_NEAR(detector_total(&det), 1.0, 0.0);
    detector_free(&det);
    return 0;
}

int main(void)
{
    TEST_RUN(test_geometry);
    TEST_RUN(test_invalid_geometry);
    TEST_RUN(test_index_layout);
    TEST_RUN(test_voxel_lookup);
    TEST_RUN(test_deposit);
    TEST_RUN(test_reduce);
    TEST_RUN(test_boundary_distance);
    TEST_RUN(test_large_grid);

    printf("all detector tests passed\n");
    return 0;
}
