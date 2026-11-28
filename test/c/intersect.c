#include <testutils.h>

/**
 * Asserts that the result of ts_bspline_intersect is valid: intervals are
 * sorted in ascending order, begin <= end, and every reported parameter
 * value maps back to a point on the spline whose distance to the
 * hyperplane (at component idx) is less than or equal to eps.
 */
void
assert_intersect_result_valid(CuTest *tc,
                              tsBSpline *spline,
                              size_t idx,
                              tsReal value,
                              tsReal eps,
                              tsReal *knots,
                              size_t num)
{
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *result = NULL;
	tsReal last, dist;
	size_t i;
	tsStatus status;

	TS_TRY(try, status.code, &status)
		last = 0;
		for (i = 0; i < num; i++) {
			/* begin <= end */
			CuAssertTrue(tc, knots[2*i] <= knots[2*i+1]);
			/* ascending order */
			if (i > 0)
				CuAssertTrue(tc, last <= knots[2*i]);
			last = knots[2*i+1];

			/* The user-specified epsilon must correspond back
			 * to positions on the curve. */
			TS_CALL(try, status.code, ts_bspline_eval(
				spline, knots[2*i], &net, &status))
			TS_CALL(try, status.code, ts_deboornet_result(
				&net, &result, &status))
			dist = ts_distance(&result[idx], &value, 1);
			CuAssertTrue(tc, dist <= eps);
			ts_deboornet_free(&net);
			free(result);
			result = NULL;

			TS_CALL(try, status.code, ts_bspline_eval(
				spline, knots[2*i+1], &net, &status))
			TS_CALL(try, status.code, ts_deboornet_result(
				&net, &result, &status))
			dist = ts_distance(&result[idx], &value, 1);
			CuAssertTrue(tc, dist <= eps);
			ts_deboornet_free(&net);
			free(result);
			result = NULL;
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		ts_deboornet_free(&net);
		if (result)
			free(result);
	TS_END_TRY
}

void intersect_multiple_crossings_sorted(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0, i;
	tsReal expected[3] = {
		(tsReal) (1.0 / 6.0),
		(tsReal) 0.5,
		(tsReal) (5.0 / 6.0) };

	___GIVEN___
	/* Polyline (0,0) -> (1,2) -> (3,0) -> (4,2); crosses y = 1
	 * three times. */
	C(ts_bspline_new_with_control_points(
		4, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, 0.0,  /* P1 */
		1.0, 2.0,  /* P2 */
		3.0, 0.0,  /* P3 */
		4.0, 2.0)) /* P4 */

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 1.0, (tsReal) 0.0,
		&knots, &num, &status))

	___THEN___
	CuAssertIntEquals(tc, 3, (int) num);
	for (i = 0; i < num; i++) {
		/* Isolated contacts yield a single parameter value. */
		CuAssertDblEquals(tc, knots[2*i], knots[2*i+1],
			TS_KNOT_EPSILON);
		CuAssertDblEquals(tc, expected[i], knots[2*i], 1e-6);
	}
	assert_intersect_result_valid(tc, &spline, 1, (tsReal) 1.0,
		(tsReal) 1e-6, knots, num);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_crossing_at_shared_knot(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0;

	___GIVEN___
	/* Polyline (0,-1) -> (1,0) -> (2,1); crosses y = 0 exactly at
	 * the interior knot (both adjacent bezier segments pass through
	 * the same knot). */
	C(ts_bspline_new_with_control_points(
		3, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, -1.0,  /* P1 */
		1.0,  0.0,  /* P2 */
		2.0,  1.0)) /* P3 */

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 0.0, (tsReal) 0.0,
		&knots, &num, &status))

	___THEN___
	/* The actual number of intersections must be preserved. */
	CuAssertIntEquals(tc, 1, (int) num);
	CuAssertDblEquals(tc, 0.5, knots[0], 1e-6);
	CuAssertDblEquals(tc, knots[0], knots[1], TS_KNOT_EPSILON);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_touch_at_shared_knot(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0;

	___GIVEN___
	/* Polyline (0,0) -> (1,1) -> (2,0); touches y = 1 at the
	 * interior knot. */
	C(ts_bspline_new_with_control_points(
		3, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, 0.0,  /* P1 */
		1.0, 1.0,  /* P2 */
		2.0, 0.0)) /* P3 */

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 1.0, (tsReal) 0.0,
		&knots, &num, &status))

	___THEN___
	CuAssertIntEquals(tc, 1, (int) num);
	CuAssertDblEquals(tc, 0.5, knots[0], 1e-6);
	CuAssertDblEquals(tc, knots[0], knots[1], TS_KNOT_EPSILON);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_flat_segment_yields_range(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *knots = NULL, *result = NULL;
	size_t num = 0;
	tsReal mid;

	___GIVEN___
	/* Polyline (0,0) -> (1,2) -> (2,2) -> (3,0); walks along
	 * y = 2 between u = 1/3 and u = 2/3. */
	C(ts_bspline_new_with_control_points(
		4, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, 0.0,  /* P1 */
		1.0, 2.0,  /* P2 */
		2.0, 2.0,  /* P3 */
		3.0, 0.0)) /* P4 */

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 2.0, (tsReal) 0.0,
		&knots, &num, &status))

	___THEN___
	CuAssertIntEquals(tc, 1, (int) num);
	/* A section along the hyperplane yields its parameter range. */
	CuAssertTrue(tc, knots[0] < knots[1]);
	CuAssertDblEquals(tc, 1.0 / 3.0, knots[0], 1e-6);
	CuAssertDblEquals(tc, 2.0 / 3.0, knots[1], 1e-6);

	mid = (knots[0] + knots[1]) / (tsReal) 2.0;
	C(ts_bspline_eval(&spline, mid, &net, &status))
	C(ts_deboornet_result(&net, &result, &status))
	CuAssertDblEquals(tc, 2.0, result[1], POINT_EPSILON);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_deboornet_free(&net);
	free(knots);
	if (result)
		free(result);
}

void intersect_entire_spline_on_plane(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0;
	tsReal min, max;

	___GIVEN___
	/* Polyline (0,1) -> (1,1) -> (2,1); lies entirely on y = 1. */
	C(ts_bspline_new_with_control_points(
		3, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, 1.0,  /* P1 */
		1.0, 1.0,  /* P2 */
		2.0, 1.0)) /* P3 */
	ts_bspline_domain(&spline, &min, &max);

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 1.0, (tsReal) 0.0,
		&knots, &num, &status))

	___THEN___
	CuAssertIntEquals(tc, 1, (int) num);
	CuAssertDblEquals(tc, min, knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, max, knots[1], TS_KNOT_EPSILON);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_cubic_non_monotonic(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0, i;
	tsReal eps = (tsReal) 1e-3;

	___GIVEN___
	/* Cubic curve whose y component is non-monotonic
	 * (0 -> 3 -> -3 -> 3 -> 0); crosses y = 1 four times. */
	C(ts_bspline_new_with_control_points(
		5, 2, 3, TS_CLAMPED, &spline, &status,
		0.0,  0.0,  /* P1 */
		1.0,  3.0,  /* P2 */
		2.0, -3.0,  /* P3 */
		3.0,  3.0,  /* P4 */
		4.0,  0.0)) /* P5 */

	___WHEN___
	C(ts_bspline_intersect(&spline, 1, (tsReal) 1.0, eps,
		&knots, &num, &status))

	___THEN___
	CuAssertIntEquals(tc, 4, (int) num);
	for (i = 0; i < num; i++) {
		/* Isolated contacts yield a single parameter value. */
		CuAssertDblEquals(tc, knots[2*i], knots[2*i+1],
			TS_KNOT_EPSILON);
	}
	/* The user-specified epsilon maps back to positions on the
	 * curve; results are sorted by the parameter of the spline. */
	assert_intersect_result_valid(tc, &spline, 1, (tsReal) 1.0,
		eps, knots, num);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_no_result(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0;
	tsError err;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		3, 2, 1, TS_CLAMPED, &spline, &status,
		0.0, 0.0,  /* P1 */
		1.0, 1.0,  /* P2 */
		2.0, 0.0)) /* P3 */

	___WHEN___
	err = ts_bspline_intersect(&spline, 1, (tsReal) 100.0,
		(tsReal) 0.0, &knots, &num, &status);

	___THEN___
	CuAssertIntEquals(tc, TS_SUCCESS, err);
	CuAssertIntEquals(tc, 0, (int) num);
	CuAssertPtrEquals(tc, NULL, knots);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

void intersect_invalid_index(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsReal *knots = NULL;
	size_t num = 0;
	tsError err;
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(16, 3, 3, TS_OPENED, &spline, &status))

	___WHEN___ /* 1 */
	/* Check invalid index without status. */
	err = ts_bspline_intersect(&spline, 3 /**< index */,
		(tsReal) 0.0, (tsReal) 0.0, &knots, &num, NULL);

	___THEN___ /* 1 */
	CuAssertIntEquals(tc, TS_INDEX_ERROR, err);
	CuAssertPtrEquals(tc, NULL, knots);
	CuAssertIntEquals(tc, 0, (int) num);

	___WHEN___ /* 2 */
	/* Check invalid index with status. */
	stat.code = TS_SUCCESS;
	err = ts_bspline_intersect(&spline, 3 /**< index */,
		(tsReal) 0.0, (tsReal) 0.0, &knots, &num, &stat);

	___THEN___ /* 2 */
	CuAssertIntEquals(tc, TS_INDEX_ERROR, err);
	CuAssertPtrEquals(tc, NULL, knots);
	CuAssertIntEquals(tc, 0, (int) num);
	CuAssertIntEquals(tc, TS_INDEX_ERROR, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
	free(knots);
}

CuSuite* get_intersect_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, intersect_multiple_crossings_sorted);
	SUITE_ADD_TEST(suite, intersect_crossing_at_shared_knot);
	SUITE_ADD_TEST(suite, intersect_touch_at_shared_knot);
	SUITE_ADD_TEST(suite, intersect_flat_segment_yields_range);
	SUITE_ADD_TEST(suite, intersect_entire_spline_on_plane);
	SUITE_ADD_TEST(suite, intersect_cubic_non_monotonic);
	SUITE_ADD_TEST(suite, intersect_no_result);
	SUITE_ADD_TEST(suite, intersect_invalid_index);
	return suite;
}
