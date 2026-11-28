#include <testutils.h>

void
sub_spline_assert_sub_spline(CuTest *tc,
                             tsBSpline *spline,
                             tsBSpline *sub)
{
	size_t dim, i, n;
	tsStatus status;
	tsReal *pts = NULL, dist, eps;
	tsDeBoorNet net = ts_deboornet_init();

	/* POINT_EPSILON is slightly too small to compare the sub-spline with
	 * its reference spline. We therefore use an adjusted epsilon
	 * environment in this test to assert the distances of corresponding
	 * points. */
	eps = (tsReal) 0.00002; /* from 1e-5f (0.00001) */
#ifdef TINYSPLINE_FLOAT_PRECISION
	eps = (tsReal) 0.002; /* from 1e-3f (0.001) */
#endif

	CuAssertIntEquals(tc,
	                  (int) ts_bspline_dimension(spline),
	                  (int) ts_bspline_dimension(sub));
	dim = ts_bspline_dimension(spline);

	TS_TRY(try, status.code, &status)
		C(ts_bspline_sample(sub, 10000, &pts, &n, &status))
		for (i = 0; i < n; i++) {
			/* Find corresponding point. */
			C(ts_bspline_bisect(spline,
			                    pts[i * dim],
			                    TS_POINT_EPSILON, /* epsilon */
			                    1,   /* persnickety */
			                    0,   /* index */
			                    1,   /* ascending */
			                    50,  /* max_iter */
			                    &net,
			                    &status))
			dist = ts_distance(ts_deboornet_result_ptr(&net),
			                   pts + i * dim, dim);
			CuAssertDblEquals(tc, 0.0, dist, eps);
			ts_deboornet_free(&net);
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		if (pts) free(pts);
		ts_deboornet_free(&net);
	TS_END_TRY
}

void
sub_spline_equal_knots(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_CLAMPED, &spline, &status))

	___WHEN___
	ts_bspline_sub_spline(&spline,
	                      (tsReal) 0.5,
	                      (tsReal) 0.5,
	                      &spline,
	                      &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_NO_RESULT, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
}

void
sub_spline_undefined_knot_lower(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_OPENED, &spline, &status))

	___WHEN___
	ts_bspline_sub_spline(&spline,
	                      (tsReal) -1.0,
	                      (tsReal) 0.5,
	                      &spline,
	                      &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_U_UNDEFINED, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
}

void
sub_spline_undefined_knot_upper(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_OPENED, &spline, &status))

	___WHEN___
	ts_bspline_sub_spline(&spline,
	                      (tsReal) 0.5,
	                      (tsReal) 2.0,
	                      &spline,
	                      &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_U_UNDEFINED, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
}

void
sub_spline_clamped(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-150.0, -100.0,  /* P1 */
		-100.0,  -50.0,  /* P2 */
		 -80.0,    0.0,  /* P3 */
		   0.0,   50.0,  /* P4 */
		 100.0,  275.0,  /* P5 */
		 160.0,   30.0,  /* P6 */
		 235.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.2,
	                        (tsReal) 0.4,
	                        &sub,
	                        &status))

	___THEN___
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 9, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.2,  knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.2,  knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.2,  knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.2,  knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[7], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[8], TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 5, (int) ts_bspline_num_control_points(&sub));
	sub_spline_assert_sub_spline(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_clamped_domain_min(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-150.0, -100.0,  /* P1 */
		-100.0,  -50.0,  /* P2 */
		 -80.0,    0.0,  /* P3 */
		   0.0,   50.0,  /* P4 */
		 100.0,  275.0,  /* P5 */
		 160.0,   30.0,  /* P6 */
		 235.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.0,
	                        (tsReal) 0.7,
	                        &sub,
	                        &status))

	___THEN___
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 10, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.0,  knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5, knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7,  knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7,  knots[7], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7,  knots[8], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7,  knots[9], TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 6, (int) ts_bspline_num_control_points(&sub));
	sub_spline_assert_sub_spline(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_clamped_domain_max(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-150.0, -100.0,  /* P1 */
		-100.0,  -50.0,  /* P2 */
		 -80.0,    0.0,  /* P3 */
		   0.0,   50.0,  /* P4 */
		 100.0,  275.0,  /* P5 */
		 160.0,   30.0,  /* P6 */
		 235.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.6,
	                        (tsReal) 1.0,
	                        &sub,
	                        &status))

	___THEN___
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 9, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.6,  knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[7], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[8], TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 5, (int) ts_bspline_num_control_points(&sub));
	sub_spline_assert_sub_spline(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_clamped_domain_min_max(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		 50.0,  100.0,  /* P1 */
		100.0,   50.0,  /* P2 */
		128.0,    0.0,  /* P3 */
		256.0,  -50.0,  /* P4 */
		512.0,  275.0,  /* P5 */
		600.0,   30.0,  /* P6 */
		700.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.0,
	                        (tsReal) 1.0,
	                        &sub,
	                        &status))

	___THEN___
	assert_equal_shape(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_opened(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_OPENED, &spline, &status,
		 20.0, -100.0,  /* P1 */
		 40.0,  -50.0,  /* P2 */
		 80.0,    0.0,  /* P3 */
		160.0,   50.0,  /* P4 */
		320.0,  275.0,  /* P5 */
		640.0,   30.0,  /* P6 */
		700.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.4,
	                        (tsReal) 0.6,
	                        &sub,
	                        &status))

	___THEN___
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 9, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.4,  knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4,  knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[7], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6,  knots[8], TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 5, (int) ts_bspline_num_control_points(&sub));
	sub_spline_assert_sub_spline(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_opened_domain_min_max(CuTest *tc)
{
	___SETUP___
	tsReal min, max;
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_OPENED, &spline, &status,
		 20.0, -100.0,  /* P1 */
		 40.0,  -50.0,  /* P2 */
		 80.0,    0.0,  /* P3 */
		160.0,   50.0,  /* P4 */
		320.0,  275.0,  /* P5 */
		640.0,   30.0,  /* P6 */
		700.0,   85.0)) /* P7 */
	ts_bspline_domain(&spline, &min, &max);

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        min,
	                        max,
	                        &sub,
	                        &status))

	___THEN___
	assert_equal_shape(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_bezier(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		-150.0, -100.0,  /* P1 */
		-100.0,  -50.0,  /* P2 */
		 -80.0,    0.0,  /* P3 */
		   0.0,   50.0,  /* P4 */
		 100.0,  275.0,  /* P5 */
		 160.0,   30.0,  /* P6 */
		 235.0,   85.0)) /* P7 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 0.25,
	                        (tsReal) 0.5,
	                        &sub,
	                        &status))

	___THEN___
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 8, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.25, knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[7], TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 4, (int) ts_bspline_num_control_points(&sub));
	sub_spline_assert_sub_spline(tc, &spline, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
sub_spline_reverse_entire_spline(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline expected = ts_bspline_init();
	tsBSpline reversed = ts_bspline_init();

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		5, 3, 3, TS_CLAMPED, &spline, &status,
		100.0, 200.0, 0.0,   /* P1 */
		150.0, 220.0, 10.0,  /* P2 */
		190.0, 120.0, 50.0,  /* P3 */
		260.0, 70.0,  30.0,  /* P4 */
		300.0, 200.0, 20.0)) /* P5 */
	C(ts_bspline_new_with_control_points(
		5, 3, 3, TS_CLAMPED, &expected, &status,
		300.0, 200.0, 20.0, /* P1 */
		260.0, 70.0,  30.0, /* P2 */
		190.0, 120.0, 50.0, /* P3 */
		150.0, 220.0, 10.0, /* P4 */
		100.0, 200.0, 0.0)) /* P5 */

	___WHEN___
	C(ts_bspline_sub_spline(&spline,
	                        (tsReal) 1.0,
	                        (tsReal) 0.0,
	                        &reversed,
	                        &status))

	___THEN___
	assert_equal_shape(tc, &expected, &reversed);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&expected);
	ts_bspline_free(&reversed);
}

/**
 * Asserts that the normalized sub-spline \p sub with direction
 * <tt>knot0 -> knot1</tt> has domain <tt>[0, 1]</tt> and reproduces the trace
 * of \p spline, that is, <tt>sub(t) == spline(knot0 + t * (knot1 - knot0))</tt>
 * for all <tt>t</tt> in <tt>[0, 1]</tt>.
 */
static void
normalized_sub_spline_assert_trace(CuTest *tc,
                                   tsBSpline *spline,
                                   tsReal knot0,
                                   tsReal knot1,
                                   tsBSpline *sub)
{
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *sval = NULL, *cval = NULL;
	tsReal min, max, t, u, dist, eps;
	size_t i, dim;
	tsStatus status;

	eps = (tsReal) 0.00002;
#ifdef TINYSPLINE_FLOAT_PRECISION
	eps = (tsReal) 0.002;
#endif

	CuAssertIntEquals(tc,
	                  (int) ts_bspline_dimension(spline),
	                  (int) ts_bspline_dimension(sub));
	dim = ts_bspline_dimension(spline);

	ts_bspline_domain(sub, &min, &max);
	CuAssertDblEquals(tc, 0.0, min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0, max, TS_KNOT_EPSILON);

	TS_TRY(try, status.code, &status)
		for (i = 0; i <= 64; i++) {
			t = (tsReal) i / (tsReal) 64;
			u = knot0 + t * (knot1 - knot0);

			C(ts_bspline_eval(sub, t, &net, &status))
			C(ts_deboornet_result(&net, &cval, &status))
			ts_deboornet_free(&net);

			C(ts_bspline_eval(spline, u, &net, &status))
			C(ts_deboornet_result(&net, &sval, &status))
			ts_deboornet_free(&net);

			dist = ts_distance(sval, cval, dim);
			CuAssertDblEquals(tc, 0.0, dist, eps);

			free(sval);
			free(cval);
			sval = cval = NULL;
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		free(sval);
		free(cval);
		ts_deboornet_free(&net);
	TS_END_TRY
}

/**
 * Asserts that the \p n-th derivative of the normalized sub-spline \p sub
 * relates to the \p n-th derivative of \p spline as
 *
 *     sub^(n)(t) = d^n * spline^(n)(knot0 + t * d),  d = knot1 - knot0.
 */
static void
normalized_sub_spline_assert_derivative(CuTest *tc,
                                        tsBSpline *spline,
                                        tsReal knot0,
                                        tsReal knot1,
                                        tsBSpline *sub,
                                        size_t n)
{
	tsBSpline dsub = ts_bspline_init();
	tsBSpline dspline = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *sval = NULL, *cval = NULL;
	tsReal t, u, scale, dist, tol;
	size_t i, k, dim;
	tsStatus status;

	tol = (tsReal) 0.001;
#ifdef TINYSPLINE_FLOAT_PRECISION
	tol = (tsReal) 0.05;
#endif

	dim = ts_bspline_dimension(spline);

	TS_TRY(try, status.code, &status)
		C(ts_bspline_derive(spline, n, (tsReal) -1.0,
		                    &dspline, &status))
		C(ts_bspline_derive(sub, n, (tsReal) -1.0,
		                    &dsub, &status))

		scale = (tsReal) 1.0;
		for (k = 0; k < n; k++)
			scale *= (knot1 - knot0);

		/* Sample strictly inside the domain so as to stay clear of
		 * the boundary knots of the derived splines. */
		for (i = 1; i < 64; i++) {
			t = (tsReal) i / (tsReal) 64;
			u = knot0 + t * (knot1 - knot0);

			C(ts_bspline_eval(&dsub, t, &net, &status))
			C(ts_deboornet_result(&net, &cval, &status))
			ts_deboornet_free(&net);

			C(ts_bspline_eval(&dspline, u, &net, &status))
			C(ts_deboornet_result(&net, &sval, &status))
			ts_deboornet_free(&net);

			for (k = 0; k < dim; k++)
				sval[k] *= scale;
			dist = ts_distance(sval, cval, dim);
			CuAssertDblEquals(tc, 0.0, dist, tol);

			free(sval);
			free(cval);
			sval = cval = NULL;
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		free(sval);
		free(cval);
		ts_deboornet_free(&net);
		ts_bspline_free(&dsub);
		ts_bspline_free(&dspline);
	TS_END_TRY
}

/**
 * Creates a degree-2 spline with 6 control points and a non-uniform knot
 * vector that contains an interior knot of full multiplicity (a C0 seam) plus
 * a simple interior knot:
 *
 *     knots = [0, 0, 0, 0.3, 0.3, 0.55, 1, 1, 1].
 */
static void
normalized_sub_spline_seam_spline(CuTest *tc, tsBSpline *spline)
{
	tsStatus status;
	tsReal knots[9];

	if (ts_bspline_new_with_control_points(
	            6, 2, 2, TS_OPENED, spline, &status,
	             0.0, 0.0,
	             1.0, 2.5,
	             3.0, -1.0,
	             4.0, 5.0,
	             7.0, 3.0,
	             9.0, 1.0))
		CuFail(tc, status.message);

	knots[0] = 0.0;
	knots[1] = 0.0;
	knots[2] = 0.0;
	knots[3] = 0.3; /* multiplicity 2 => C0 seam */
	knots[4] = 0.3;
	knots[5] = 0.55;
	knots[6] = 1.0;
	knots[7] = 1.0;
	knots[8] = 1.0;
	if (ts_bspline_set_knots(spline, knots, &status))
		CuFail(tc, status.message);
}

/**
 * Creates the same degree-2 spline as ::normalized_sub_spline_seam_spline but
 * with a smooth (C1), non-uniform knot vector:
 *
 *     knots = [0, 0, 0, 0.3, 0.4, 0.55, 1, 1, 1].
 */
static void
normalized_sub_spline_smooth_spline(CuTest *tc, tsBSpline *spline)
{
	tsStatus status;
	tsReal knots[9];

	if (ts_bspline_new_with_control_points(
	            6, 2, 2, TS_OPENED, spline, &status,
	             0.0, 0.0,
	             1.0, 2.5,
	             3.0, -1.0,
	             4.0, 5.0,
	             7.0, 3.0,
	             9.0, 1.0))
		CuFail(tc, status.message);

	knots[0] = 0.0;
	knots[1] = 0.0;
	knots[2] = 0.0;
	knots[3] = 0.3;
	knots[4] = 0.4;
	knots[5] = 0.55;
	knots[6] = 1.0;
	knots[7] = 1.0;
	knots[8] = 1.0;
	if (ts_bspline_set_knots(spline, knots, &status))
		CuFail(tc, status.message);
}

void
normalized_sub_spline_forward_mapping(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.2,
	                                   (tsReal) 0.8,
	                                   &sub,
	                                   &status))

	___THEN___
	normalized_sub_spline_assert_trace(tc, &spline,
	                                   (tsReal) 0.2,
	                                   (tsReal) 0.8, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_reverse_mapping(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);

	___WHEN___
	/* Selected start (0.8) is greater than selected end (0.1): the tool
	 * travels backwards along the mother curve. */
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.1,
	                                   &sub,
	                                   &status))

	___THEN___
	normalized_sub_spline_assert_trace(tc, &spline,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.1, &sub);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_interior_knots(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	const tsReal *knots = NULL;

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.2,
	                                   (tsReal) 0.8,
	                                   &sub,
	                                   &status))

	___THEN___
	/* The interior knots of the mother curve (0.3 with multiplicity 2
	 * and 0.55) must be mapped to the same relative positions:
	 *     (0.3  - 0.2) / (0.8 - 0.2) = 1/6
	 *     (0.55 - 0.2) / (0.8 - 0.2) = 7/12
	 * The seam (multiplicity 2) must be preserved, and the boundary
	 * knots have multiplicity equal to the order (3). */
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 9, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.0,       knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,       knots[1], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,       knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0 / 6.0, knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0 / 6.0, knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 7.0 / 12.0, knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,       knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,       knots[7], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,       knots[8], TS_KNOT_EPSILON);

	/* Reversing the direction mirrors the knot vector about t = 0.5:
	 * 1/6 -> 5/6 and 7/12 -> 5/12, with the seam's multiplicity kept. */
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.2,
	                                   &sub,
	                                   &status))
	knots = ts_bspline_knots_ptr(&sub);
	CuAssertIntEquals(tc, 9, (int) ts_bspline_num_knots(&sub));
	CuAssertDblEquals(tc, 0.0,        knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,        knots[2], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 5.0 / 12.0, knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 5.0 / 6.0,  knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 5.0 / 6.0,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,        knots[6], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,        knots[8], TS_KNOT_EPSILON);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_forward_derivatives(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	normalized_sub_spline_smooth_spline(tc, &spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.15,
	                                   (tsReal) 0.85,
	                                   &sub,
	                                   &status))

	___THEN___
	/* d = 0.7 => C'(t) = 0.7 * S'(u), C''(t) = 0.49 * S''(u). */
	normalized_sub_spline_assert_derivative(tc, &spline,
	                                        (tsReal) 0.15,
	                                        (tsReal) 0.85,
	                                        &sub, 1);
	normalized_sub_spline_assert_derivative(tc, &spline,
	                                        (tsReal) 0.15,
	                                        (tsReal) 0.85,
	                                        &sub, 2);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_reverse_derivatives(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();

	___GIVEN___
	normalized_sub_spline_smooth_spline(tc, &spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.85,
	                                   (tsReal) 0.15,
	                                   &sub,
	                                   &status))

	___THEN___
	/* d = -0.7 => C'(t) = -0.7 * S'(u) (tangent flips to follow the
	 * tool), C''(t) = 0.49 * S''(u) (positive squared length). */
	normalized_sub_spline_assert_derivative(tc, &spline,
	                                        (tsReal) 0.85,
	                                        (tsReal) 0.15,
	                                        &sub, 1);
	normalized_sub_spline_assert_derivative(tc, &spline,
	                                        (tsReal) 0.85,
	                                        (tsReal) 0.15,
	                                        &sub, 2);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_corner(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *sval = NULL, *cval = NULL;
	tsReal delta, dist;
	int side;

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.2,
	                                   (tsReal) 0.8,
	                                   &sub,
	                                   &status))

	___THEN___
	/* The C0 seam at 0.3 must appear at t = (0.3 - 0.2)/0.6 = 1/6. The
	 * sub-spline must hit the seam exactly, and on both sides of the
	 * seam the trace must still match the mother curve, so the sharp
	 * corner is reproduced rather than smoothed. */
	C(ts_bspline_eval(&sub, (tsReal) 1.0/6.0, &net, &status))
	C(ts_deboornet_result(&net, &cval, &status))
	ts_deboornet_free(&net);
	C(ts_bspline_eval(&spline, (tsReal) 0.3, &net, &status))
	C(ts_deboornet_result(&net, &sval, &status))
	ts_deboornet_free(&net);
	dist = ts_distance(sval, cval, 2);
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	free(sval);
	free(cval);
	sval = cval = NULL;

	/* Probe both sides of the seam. The offset is chosen well above
	 * ::TS_KNOT_EPSILON so that neither curve snaps the sample back onto
	 * the seam (the value is continuous there, only the derivative is
	 * not). */
	delta = (tsReal) 0.01;
	for (side = -1; side <= 1; side += 2) {
		tsReal t = (tsReal) 1.0/6.0 + side * delta / (tsReal) 0.6;
		tsReal u = (tsReal) 0.3 + side * delta;

		C(ts_bspline_eval(&sub, t, &net, &status))
		C(ts_deboornet_result(&net, &cval, &status))
		ts_deboornet_free(&net);
		C(ts_bspline_eval(&spline, u, &net, &status))
		C(ts_deboornet_result(&net, &sval, &status))
		ts_deboornet_free(&net);
		dist = ts_distance(sval, cval, 2);
		CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
		free(sval);
		free(cval);
		sval = cval = NULL;
	}

	___TEARDOWN___
	free(sval);
	free(cval);
	ts_deboornet_free(&net);
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_in_place(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline expected = ts_bspline_init();

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);
	C(ts_bspline_copy(&spline, &expected, &status))

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.2,
	                                   &spline,
	                                   &status))

	___THEN___
	/* The in-place result must be identical to applying the operation
	 * on a copy of the source. */
	C(ts_bspline_normalized_sub_spline(&expected,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.2,
	                                   &expected,
	                                   &status))
	assert_equal_shape(tc, &expected, &spline);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&expected);
}

void
normalized_sub_spline_keeps_source(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline snapshot = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	tsReal *ctrlp_before = NULL, *ctrlp_after = NULL;
	tsReal *knots_before = NULL, *knots_after = NULL;
	size_t num_ctrlp, num_knots;

	___GIVEN___
	normalized_sub_spline_seam_spline(tc, &spline);
	C(ts_bspline_copy(&spline, &snapshot, &status))
	C(ts_bspline_control_points(&spline, &ctrlp_before, &status))
	C(ts_bspline_knots(&spline, &knots_before, &status))
	num_ctrlp = ts_bspline_len_control_points(&spline);
	num_knots = ts_bspline_num_knots(&spline);

	___WHEN___
	C(ts_bspline_normalized_sub_spline(&spline,
	                                   (tsReal) 0.8,
	                                   (tsReal) 0.2,
	                                   &sub,
	                                   &status))

	___THEN___
	/* Extracting into a distinct output must not modify the mother
	 * curve (in particular, its data buffer must survive). */
	C(ts_bspline_control_points(&spline, &ctrlp_after, &status))
	C(ts_bspline_knots(&spline, &knots_after, &status))
	CuAssertIntEquals(tc, 0, memcmp(ctrlp_before, ctrlp_after,
	                                num_ctrlp * sizeof(tsReal)));
	CuAssertIntEquals(tc, 0, memcmp(knots_before, knots_after,
	                                num_knots * sizeof(tsReal)));
	assert_equal_shape(tc, &snapshot, &spline);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&snapshot);
	ts_bspline_free(&sub);
	free(ctrlp_before);
	free(ctrlp_after);
	free(knots_before);
	free(knots_after);
}

void
normalized_sub_spline_equal_knots(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_CLAMPED, &spline, &status))

	___WHEN___
	ts_bspline_normalized_sub_spline(&spline,
	                                 (tsReal) 0.5,
	                                 (tsReal) 0.5,
	                                 &sub,
	                                 &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_NO_RESULT, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_undefined_knot_lower(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_OPENED, &spline, &status))

	___WHEN___
	ts_bspline_normalized_sub_spline(&spline,
	                                 (tsReal) -1.0,
	                                 (tsReal) 0.5,
	                                 &sub,
	                                 &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_U_UNDEFINED, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

void
normalized_sub_spline_undefined_knot_upper(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline sub = ts_bspline_init();
	tsStatus stat;

	___GIVEN___
	C(ts_bspline_new(1, 1, 0, TS_OPENED, &spline, &status))

	___WHEN___
	ts_bspline_normalized_sub_spline(&spline,
	                                 (tsReal) 0.5,
	                                 (tsReal) 2.0,
	                                 &sub,
	                                 &stat);

	___THEN___
	CuAssertIntEquals(tc, TS_U_UNDEFINED, stat.code);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&sub);
}

CuSuite *
get_sub_spline_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, sub_spline_equal_knots);
	SUITE_ADD_TEST(suite, sub_spline_undefined_knot_lower);
	SUITE_ADD_TEST(suite, sub_spline_undefined_knot_upper);
	SUITE_ADD_TEST(suite, sub_spline_clamped);
	SUITE_ADD_TEST(suite, sub_spline_clamped_domain_min);
	SUITE_ADD_TEST(suite, sub_spline_clamped_domain_max);
	SUITE_ADD_TEST(suite, sub_spline_clamped_domain_min_max);
	SUITE_ADD_TEST(suite, sub_spline_opened);
	/* `opened_domain_min` and `opened_domain_max` not strictly needed. */
	SUITE_ADD_TEST(suite, sub_spline_opened_domain_min_max);
	SUITE_ADD_TEST(suite, sub_spline_bezier);
	SUITE_ADD_TEST(suite, sub_spline_reverse_entire_spline);
	SUITE_ADD_TEST(suite, normalized_sub_spline_forward_mapping);
	SUITE_ADD_TEST(suite, normalized_sub_spline_reverse_mapping);
	SUITE_ADD_TEST(suite, normalized_sub_spline_interior_knots);
	SUITE_ADD_TEST(suite, normalized_sub_spline_forward_derivatives);
	SUITE_ADD_TEST(suite, normalized_sub_spline_reverse_derivatives);
	SUITE_ADD_TEST(suite, normalized_sub_spline_corner);
	SUITE_ADD_TEST(suite, normalized_sub_spline_in_place);
	SUITE_ADD_TEST(suite, normalized_sub_spline_keeps_source);
	SUITE_ADD_TEST(suite, normalized_sub_spline_equal_knots);
	SUITE_ADD_TEST(suite, normalized_sub_spline_undefined_knot_lower);
	SUITE_ADD_TEST(suite, normalized_sub_spline_undefined_knot_upper);
	return suite;
}
