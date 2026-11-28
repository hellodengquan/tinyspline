#include <testutils.h>

void insert_knot_once(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	size_t k;
	tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */

	/* Check initial knots. */
	CuAssertIntEquals(tc, 11, (int) ts_bspline_num_knots(&spline));
	C(ts_bspline_knots(&spline, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10], TS_KNOT_EPSILON);
	free(knots);
	knots = NULL;

	___WHEN___
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.3, 1, &result, &k, &status))

	___THEN___
	CuAssertIntEquals(tc, 12, (int)ts_bspline_num_knots(&result));
	C(ts_bspline_knots(&result, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.3,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[11], TS_KNOT_EPSILON);
	CuAssertIntEquals(tc, 5, (int) k);

	assert_equal_shape(tc, &spline, &result);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
	free(knots);
}

void insert_knot_twice(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	size_t k;
	tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */

	/* Check initial knots. */
	CuAssertIntEquals(tc, 11, (int) ts_bspline_num_knots(&spline));
	C(ts_bspline_knots(&spline, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10], TS_KNOT_EPSILON);
	free(knots);
	knots = NULL;

	___WHEN___
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.6, 2, &result, &k, &status))

	___THEN___
	CuAssertIntEquals(tc, 13, (int)ts_bspline_num_knots(&result));
	C(ts_bspline_knots(&result, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[11], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[12], TS_KNOT_EPSILON);
	CuAssertIntEquals(tc, 7, (int) k);

	assert_equal_shape(tc, &spline, &result);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
	free(knots);
}

void insert_knot_three_times(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	size_t k;
	tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */

	/* Check initial knots. */
	CuAssertIntEquals(tc, 11, (int) ts_bspline_num_knots(&spline));
	C(ts_bspline_knots(&spline, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10], TS_KNOT_EPSILON);
	free(knots);
	knots = NULL;

	___WHEN___
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.8, 3, &result, &k, &status))

	___THEN___
	CuAssertIntEquals(tc, 14, (int)ts_bspline_num_knots(&result));
	C(ts_bspline_knots(&result, &knots, &status))
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.8,  knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.8,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.8,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[10],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[11],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[12], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[13], TS_KNOT_EPSILON);
	CuAssertIntEquals(tc, 9, (int) k);

	assert_equal_shape(tc, &spline, &result);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
	free(knots);
}

void insert_knot_too_many(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	tsError err;
	size_t k;

	___GIVEN___
	C(ts_bspline_new(7, 2, 3, TS_CLAMPED, &spline, &status))

	___WHEN___
	err = ts_bspline_insert_knot(&spline,
		(tsReal) 0.25, ts_bspline_degree(&spline) + 1,
		&result, &k, NULL);

	___THEN___
	CuAssertIntEquals(tc, TS_MULTIPLICITY, err);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
}

void insert_knot_way_too_many(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	tsError err;
	size_t k;

	___GIVEN___
	C(ts_bspline_new(7, 2, 3, TS_CLAMPED, &spline, &status))

	___WHEN___
	err = ts_bspline_insert_knot(&spline,
		(tsReal) 0.75, ts_bspline_degree(&spline) + 1 + 5,
		&result, &k, NULL);

	___THEN___
	CuAssertIntEquals(tc, TS_MULTIPLICITY, err);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
}

/**
 * Evaluates \p spline at \p u and returns the resulting point (a newly
 * allocated array that must be freed by the caller). Registers a failure in
 * \p tc if evaluation fails.
 */
static tsReal *
insert_knot_eval_at(CuTest *tc, tsBSpline *spline, tsReal u)
{
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *point = NULL;
	tsError err;

	err = ts_bspline_eval(spline, u, &net, NULL);
	CuAssertIntEquals(tc, TS_SUCCESS, err);
	err = ts_deboornet_result(&net, &point, NULL);
	CuAssertIntEquals(tc, TS_SUCCESS, err);
	ts_deboornet_free(&net);
	return point;
}

void insert_knot_preserves_positions_and_tangents(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline spline_deriv = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	tsBSpline result_deriv = ts_bspline_init();
	size_t k, i;
	tsReal min, max, u, dist;
	tsReal *p_spline = NULL, *p_result = NULL;
	tsReal *t_spline = NULL, *t_result = NULL;
	/* Sample parameters (with respect to the parameterization of the
	 * original spline) located within smooth regions, i.e., not exactly
	 * at knots. */
	tsReal us[] = { 0.05f, 0.13f, 0.37f, 0.55f, 0.66f, 0.9f };

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */
	C(ts_bspline_derive(&spline, 1, POINT_EPSILON,
		&spline_deriv, &status))

	___WHEN___
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.3, 1, &result, &k, &status))
	C(ts_bspline_derive(&result, 1, POINT_EPSILON,
		&result_deriv, &status))

	___THEN___
	/* Refinement must preserve the position and the tangent of the
	 * curve when evaluated at the parameters of the original spline. */
	ts_bspline_domain(&spline, &min, &max);
	for (i = 0; i < sizeof(us) / sizeof(us[0]); i++) {
		u = ((max - min) * us[i]) + min;

		p_spline = insert_knot_eval_at(tc, &spline, u);
		p_result = insert_knot_eval_at(tc, &result, u);
		dist = ts_distance(p_spline, p_result,
			ts_bspline_dimension(&spline));
		CuAssertDblEquals(tc, 0, dist, POINT_EPSILON);
		free(p_spline);
		free(p_result);
		p_spline = p_result = NULL;

		t_spline = insert_knot_eval_at(tc, &spline_deriv, u);
		t_result = insert_knot_eval_at(tc, &result_deriv, u);
		dist = ts_distance(t_spline, t_result,
			ts_bspline_dimension(&spline));
		CuAssertDblEquals(tc, 0, dist, POINT_EPSILON);
		free(t_spline);
		free(t_result);
		t_spline = t_result = NULL;
	}

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&spline_deriv);
	ts_bspline_free(&result);
	ts_bspline_free(&result_deriv);
	free(p_spline);
	free(p_result);
	free(t_spline);
	free(t_result);
}

void insert_knot_new_control_point_has_local_support(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	size_t k, i, deg, num_ctrlp;
	tsReal min, max, u_in, u_out, dist;
	tsReal *knots = NULL;
	const tsReal *ctrlp = NULL;
	tsReal old[2], moved[2];
	tsReal *p_orig = NULL, *p_moved = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */

	___WHEN___
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.3, 1, &result, &k, &status))

	___THEN___
	/* The parameter interval that is affected by a control point
	 * (handle) is bounded by its local support in the new knot vector:
	 * control point i influences [knots[i], knots[i + deg + 1]). */
	deg = ts_bspline_degree(&result);
	num_ctrlp = ts_bspline_num_control_points(&result);
	ts_bspline_domain(&result, &min, &max);
	C(ts_bspline_knots(&result, &knots, &status))
	for (i = 0; i < num_ctrlp; i++) {
		/* The basis function of control point i is strictly positive
		 * within (knots[i], knots[i + deg + 1]). */
		u_in = (knots[i] + knots[i + deg + 1]) / (tsReal) 2.0;
		CuAssertTrue(tc, u_in > knots[i]);
		CuAssertTrue(tc, u_in < knots[i + deg + 1]);
		/* Pick a parameter outside the support of control point i. */
		if (knots[i] > min)
			u_out = (min + knots[i]) / (tsReal) 2.0;
		else
			u_out = (knots[i + deg + 1] + max) / (tsReal) 2.0;

		/* Move control point i (the new handle). */
		C(ts_bspline_control_point_at_ptr(&result, i, &ctrlp, &status))
		old[0] = ctrlp[0];
		old[1] = ctrlp[1];
		moved[0] = old[0] + (tsReal) 0.5;
		moved[1] = old[1] - (tsReal) 0.25;
		C(ts_bspline_set_control_point_at(&result, i, moved, &status))

		/* Within the local support, the curve (evaluated at the
		 * parameters of the original spline) must change. */
		p_orig = insert_knot_eval_at(tc, &spline, u_in);
		p_moved = insert_knot_eval_at(tc, &result, u_in);
		dist = ts_distance(p_orig, p_moved,
			ts_bspline_dimension(&spline));
		CuAssertTrue(tc, dist > (tsReal) 0.01);
		free(p_orig);
		free(p_moved);
		p_orig = p_moved = NULL;

		/* Outside the local support, the curve must coincide with
		 * the original spline. */
		p_orig = insert_knot_eval_at(tc, &spline, u_out);
		p_moved = insert_knot_eval_at(tc, &result, u_out);
		dist = ts_distance(p_orig, p_moved,
			ts_bspline_dimension(&spline));
		CuAssertDblEquals(tc, 0, dist, POINT_EPSILON);
		free(p_orig);
		free(p_moved);
		p_orig = p_moved = NULL;

		/* Restore control point i for the next iteration. */
		C(ts_bspline_set_control_point_at(&result, i, old, &status))
	}

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
	free(knots);
	free(p_orig);
	free(p_moved);
}

void insert_knot_too_many_original_stays_editable(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline result = ts_bspline_init();
	tsError err;
	size_t k, i, num_ctrlp, num_knots;
	tsReal *ctrlp_before = NULL, *ctrlp_after = NULL;
	tsReal *knots_before = NULL, *knots_after = NULL;
	const tsReal *ptr = NULL;
	tsReal new_point[2];

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-1.75, -1.0,  /* P1 */
		-1.5,  -0.5,  /* P2 */
		-1.5,   0.0,  /* P3 */
		-1.25,  0.5,  /* P4 */
		-0.75,  0.75, /* P5 */
		 0.0,   0.5,  /* P6 */
		 0.5,   0.0)) /* P7 */
	num_ctrlp = ts_bspline_num_control_points(&spline);
	num_knots = ts_bspline_num_knots(&spline);
	C(ts_bspline_control_points(&spline, &ctrlp_before, &status))
	C(ts_bspline_knots(&spline, &knots_before, &status))

	___WHEN___
	/* The number of insertions exceeds the allowed multiplicity. */
	err = ts_bspline_insert_knot(&spline,
		(tsReal) 0.25, ts_bspline_degree(&spline) + 1,
		&result, &k, NULL);

	___THEN___
	CuAssertIntEquals(tc, TS_MULTIPLICITY, err);

	/* The failed operation must not corrupt the original spline. */
	CuAssertIntEquals(tc, (int) num_ctrlp,
		(int) ts_bspline_num_control_points(&spline));
	CuAssertIntEquals(tc, (int) num_knots,
		(int) ts_bspline_num_knots(&spline));
	C(ts_bspline_control_points(&spline, &ctrlp_after, &status))
	C(ts_bspline_knots(&spline, &knots_after, &status))
	for (i = 0; i < num_ctrlp * ts_bspline_dimension(&spline); i++)
		CuAssertDblEquals(tc, ctrlp_before[i], ctrlp_after[i],
			POINT_EPSILON);
	for (i = 0; i < num_knots; i++)
		CuAssertDblEquals(tc, knots_before[i], knots_after[i],
			TS_KNOT_EPSILON);

	/* The original spline can still be edited ... */
	new_point[0] = (tsReal) 10.0;
	new_point[1] = (tsReal) -10.0;
	C(ts_bspline_set_control_point_at(&spline, 0, new_point, &status))
	C(ts_bspline_control_point_at_ptr(&spline, 0, &ptr, &status))
	CuAssertDblEquals(tc, new_point[0], ptr[0], POINT_EPSILON);
	CuAssertDblEquals(tc, new_point[1], ptr[1], POINT_EPSILON);

	/* ... and a valid refinement still succeeds. */
	C(ts_bspline_insert_knot(&spline,
		(tsReal) 0.25, 1, &result, &k, &status))
	CuAssertIntEquals(tc, (int) (num_knots + 1),
		(int) ts_bspline_num_knots(&result));

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&result);
	free(ctrlp_before);
	free(ctrlp_after);
	free(knots_before);
	free(knots_after);
}

CuSuite* get_insert_knot_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, insert_knot_once);
	SUITE_ADD_TEST(suite, insert_knot_twice);
	SUITE_ADD_TEST(suite, insert_knot_three_times);
	SUITE_ADD_TEST(suite, insert_knot_too_many);
	SUITE_ADD_TEST(suite, insert_knot_way_too_many);
	SUITE_ADD_TEST(suite, insert_knot_preserves_positions_and_tangents);
	SUITE_ADD_TEST(suite, insert_knot_new_control_point_has_local_support);
	SUITE_ADD_TEST(suite, insert_knot_too_many_original_stays_editable);
	return suite;
}
