#include <testutils.h>

/*
 * Asserts that `expected` and `actual` have the same domain and that both
 * evaluate to the same points at the same parameter values. In contrast to
 * ::assert_equal_shape, this helper does not map each spline's domain onto
 * the unit interval. Hence, it also verifies that the parametrization (i.e.,
 * the domain) of both splines is identical.
 *
 * The degree of both splines does not need to be equal because, for example,
 * a line and its degree elevation are identical with respect to their
 * parametrized shape.
 */
static void
morph_assert_same_parameter_shape(CuTest *tc,
                                  tsBSpline *expected,
                                  tsBSpline *actual)
{
	tsDeBoorNet net_e = ts_deboornet_init();
	tsDeBoorNet net_a = ts_deboornet_init();
	tsReal *res_e = NULL, *res_a = NULL;
	tsReal e_min, e_max, a_min, a_max, knot, dist;
	size_t i, dim, num = 200;
	tsStatus status;

	ts_bspline_domain(expected, &e_min, &e_max);
	ts_bspline_domain(actual, &a_min, &a_max);
	CuAssertDblEquals(tc, e_min, a_min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, e_max, a_max, TS_KNOT_EPSILON);

	dim = ts_bspline_dimension(expected);
	if (ts_bspline_dimension(actual) < dim)
		dim = ts_bspline_dimension(actual);

	TS_TRY(try, status.code, &status)
		for (i = 0; i <= num; i++) {
			knot = e_min + (e_max - e_min) *
			       ( (tsReal) i / (tsReal) num );

			TS_CALL(try, status.code, ts_bspline_eval(
			        expected, knot, &net_e, &status))
			TS_CALL(try, status.code, ts_deboornet_result(
			        &net_e, &res_e, &status))
			TS_CALL(try, status.code, ts_bspline_eval(
			        actual, knot, &net_a, &status))
			TS_CALL(try, status.code, ts_deboornet_result(
			        &net_a, &res_a, &status))

			dist = ts_distance(res_e, res_a, dim);
			CuAssertDblEquals(tc, 0, dist, POINT_EPSILON);

			free(res_e);
			free(res_a);
			res_e = res_a = NULL;
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		ts_deboornet_free(&net_e);
		ts_deboornet_free(&net_a);
		free(res_e);
		free(res_a);
	TS_END_TRY
}

/*
 * Asserts that `morph` has the same structure as the aligned versions of
 * `origin` and `target` and that its control points and knots are the
 * element-wise interpolation of the aligned arrays with respect to `t`.
 *
 * This verifies that the control points of the two aligned splines are
 * paired with each other (that is, they keep their index) and that the
 * interpolation is applied to the aligned data rather than to the original
 * data.
 */
static void
morph_assert_paired_with_aligned(CuTest *tc,
                                 tsBSpline *origin,
                                 tsBSpline *target,
                                 tsReal t,
                                 tsBSpline *morph)
{
	tsBSpline origin_al = ts_bspline_init();
	tsBSpline target_al = ts_bspline_init();
	tsReal *o_ctrlp = NULL, *t_ctrlp = NULL, *m_ctrlp = NULL;
	tsReal *o_knots = NULL, *t_knots = NULL, *m_knots = NULL;
	tsReal t_hat, expected;
	size_t i, n_ctrlp, n_knots, dim;
	tsStatus status;

	if (t < (tsReal) 0.0) t = (tsReal) 0.0;
	if (t > (tsReal) 1.0) t = (tsReal) 1.0;
	t_hat = (tsReal) 1.0 - t;

	TS_TRY(try, status.code, &status)
		TS_CALL(try, status.code, ts_bspline_align(
		        origin, target, POINT_EPSILON,
		        &origin_al, &target_al, &status))

		/* Both aligned splines and the morph have the same
		 * structure. */
		CuAssertIntEquals(tc, (int) ts_bspline_degree(&origin_al),
		                  (int) ts_bspline_degree(&target_al));
		CuAssertIntEquals(tc, (int) ts_bspline_degree(&origin_al),
		                  (int) ts_bspline_degree(morph));
		n_ctrlp = ts_bspline_num_control_points(&origin_al);
		CuAssertIntEquals(tc, (int) n_ctrlp,
		        (int) ts_bspline_num_control_points(&target_al));
		CuAssertIntEquals(tc, (int) n_ctrlp,
		        (int) ts_bspline_num_control_points(morph));
		n_knots = ts_bspline_num_knots(&origin_al);
		CuAssertIntEquals(tc, (int) n_knots,
		        (int) ts_bspline_num_knots(&target_al));
		CuAssertIntEquals(tc, (int) n_knots,
		        (int) ts_bspline_num_knots(morph));

		/* The dimension of the morph is the minimum dimension of
		 * both aligned splines. */
		dim = ts_bspline_dimension(&origin_al);
		if (ts_bspline_dimension(&target_al) < dim)
			dim = ts_bspline_dimension(&target_al);
		CuAssertIntEquals(tc, (int) dim,
		                  (int) ts_bspline_dimension(morph));

		TS_CALL(try, status.code, ts_bspline_control_points(
		        &origin_al, &o_ctrlp, &status))
		TS_CALL(try, status.code, ts_bspline_control_points(
		        &target_al, &t_ctrlp, &status))
		TS_CALL(try, status.code, ts_bspline_control_points(
		        morph, &m_ctrlp, &status))
		TS_CALL(try, status.code, ts_bspline_knots(
		        &origin_al, &o_knots, &status))
		TS_CALL(try, status.code, ts_bspline_knots(
		        &target_al, &t_knots, &status))
		TS_CALL(try, status.code, ts_bspline_knots(
		        morph, &m_knots, &status))

		for (i = 0; i < n_ctrlp * dim; i++) {
			expected = t * t_ctrlp[i] + t_hat * o_ctrlp[i];
			CuAssertDblEquals(tc, expected, m_ctrlp[i],
			                  POINT_EPSILON);
		}
		for (i = 0; i < n_knots; i++) {
			expected = t * t_knots[i] + t_hat * o_knots[i];
			CuAssertDblEquals(tc, expected, m_knots[i],
			                  TS_KNOT_EPSILON);
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		ts_bspline_free(&origin_al);
		ts_bspline_free(&target_al);
		free(o_ctrlp);
		free(t_ctrlp);
		free(m_ctrlp);
		free(o_knots);
		free(t_knots);
		free(m_knots);
	TS_END_TRY
}

void
morph_line_to_line(CuTest *tc)
{
	___SETUP___
	tsBSpline source = ts_bspline_init();
	tsBSpline target = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();
	tsBSpline expected = ts_bspline_init();
	tsReal t, *ctrlp = NULL, tmp[4], vec[2];
	size_t i;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		2, 2, 1, TS_CLAMPED, &source, &status,
		1.0, 2.0,  /* P1 */
		3.0, 4.0)) /* P2 */
	C(ts_bspline_control_points(&source, &ctrlp, &status))
	memcpy(tmp, ctrlp, 4 * sizeof(tsReal));
	ts_vec_sub(ctrlp + 2, ctrlp, 2, vec);
	ts_vec_add(ctrlp + 2, vec, 2, tmp + 2);
	/* Creates a cubic spline. */
	C(ts_bspline_interpolate_cubic_natural(
		tmp, 2, 2, &target, &status))

	for (i = 0; i < 10; i++)
	{
		___WHEN___
		t = (tsReal)i / (tsReal)10;
		C(ts_bspline_morph(&source,
		                   &target,
		                   t,
		                   POINT_EPSILON,
		                   &morph,
		                   &status))

		___THEN___
		ts_vec_mul(vec, 2, t, tmp);
		ts_vec_add(ctrlp + 2, tmp, 2, tmp + 2);
		memcpy(tmp, ctrlp, 2 * sizeof(tsReal));
		C(ts_bspline_new(2, 2, 1, TS_CLAMPED, &expected, &status))
		C(ts_bspline_set_control_points(&expected, tmp, &status))
		assert_equal_shape(tc, &expected, &morph);
		ts_bspline_free(&expected);

		/* This forces the next morph to re-allocate `morph'. */
		C(ts_bspline_elevate_degree(&morph,
		                            3,
		                            POINT_EPSILON,
		                            &morph,
		                            &status))
	}

	___TEARDOWN___
	ts_bspline_free(&source);
	ts_bspline_free(&target);
	ts_bspline_free(&morph);
	free(ctrlp);
}

/*
 * A line (degree 1) and a cubic (degree 3) that are defined on different
 * domains. Alignment elevates the line's degree and inserts knots until both
 * splines have the same number of control points.
 */
void
morph_different_degree_pairs_control_points(CuTest *tc)
{
	___SETUP___
	tsBSpline line = ts_bspline_init();
	tsBSpline cubic = ts_bspline_init();
	tsBSpline line_aligned = ts_bspline_init();
	tsBSpline cubic_aligned = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();
	tsReal weights[] = { 0.0, 0.125, 0.25, 0.5, 0.75, 0.875, 1.0 };
	size_t i;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		2, 2, 1, TS_CLAMPED, &line, &status,
		1.0, 2.0,  /* P1 */
		3.0, 4.0)) /* P2 */
	C(ts_bspline_new_with_control_points(
		5, 2, 3, TS_CLAMPED, &cubic, &status,
		10.0, 20.0,   /* P1 */
		13.0, 40.0,   /* P2 */
		30.0, 10.0,   /* P3 */
		-5.0, 45.0,   /* P4 */
		25.0, -10.0)) /* P5 */
	/* The cubic is defined on [-2, 1] whereas the line is defined on
	 * [0, 1]. */
	C(ts_bspline_set_knots_varargs(&cubic, &status,
		-2.0, -2.0, -2.0, -2.0, -0.5,
		1.0, 1.0, 1.0, 1.0))

	/* Alignment must not change the shape of the line. It only changes
	 * the representation (degree and number of control points). */
	C(ts_bspline_align(&line, &cubic, POINT_EPSILON,
	                   &line_aligned, &cubic_aligned, &status))
	CuAssertIntEquals(tc, (int) ts_bspline_degree(&cubic),
	                  (int) ts_bspline_degree(&line_aligned));
	CuAssertIntEquals(tc,
		(int) ts_bspline_num_control_points(&cubic_aligned),
		(int) ts_bspline_num_control_points(&line_aligned));
	CuAssertTrue(tc,
		ts_bspline_num_control_points(&line_aligned) >
		ts_bspline_num_control_points(&line));
	morph_assert_same_parameter_shape(tc, &line, &line_aligned);

	for (i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		___WHEN___
		C(ts_bspline_morph(&line, &cubic, weights[i],
		                   POINT_EPSILON, &morph, &status))

		___THEN___
		/* Pairing: the morphed control points and knots are the
		 * interpolation of the *aligned* origin and target. */
		morph_assert_paired_with_aligned(tc, &line, &cubic,
		                                 weights[i], &morph);
	}

	___TEARDOWN___
	ts_bspline_free(&line);
	ts_bspline_free(&cubic);
	ts_bspline_free(&line_aligned);
	ts_bspline_free(&cubic_aligned);
	ts_bspline_free(&morph);
}

/*
 * A quadratic (degree 2) and a quartic (degree 4) that are defined on
 * different domains ([0, 1] and [2, 3]).
 */
void
morph_different_degrees_pairs_control_points(CuTest *tc)
{
	___SETUP___
	tsBSpline quadratic = ts_bspline_init();
	tsBSpline quartic = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();
	tsReal weights[] = { 0.25, 0.5, 0.75 };
	size_t i;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		4, 2, 2, TS_CLAMPED, &quadratic, &status,
		0.0, 0.0,    /* P1 */
		10.0, 20.0,  /* P2 */
		30.0, -10.0, /* P3 */
		40.0, 5.0))  /* P4 */
	C(ts_bspline_new_with_control_points(
		7, 2, 4, TS_CLAMPED, &quartic, &status,
		-2.0, 3.0,   /* P1 */
		5.0, -4.0,   /* P2 */
		12.0, 8.0,   /* P3 */
		20.0, -6.0,  /* P4 */
		27.0, 9.0,   /* P5 */
		33.0, -3.0,  /* P6 */
		40.0, 4.0))  /* P7 */
	/* The quartic is defined on [2, 3] whereas the quadratic is
	 * defined on [0, 1]. */
	C(ts_bspline_set_knots_varargs(&quartic, &status,
		2.0, 2.0, 2.0, 2.0, 2.0, 2.5, 2.75,
		3.0, 3.0, 3.0, 3.0, 3.0))

	for (i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		___WHEN___
		C(ts_bspline_morph(&quadratic, &quartic, weights[i],
		                   POINT_EPSILON, &morph, &status))

		___THEN___
		morph_assert_paired_with_aligned(tc, &quadratic, &quartic,
		                                 weights[i], &morph);
	}

	___TEARDOWN___
	ts_bspline_free(&quadratic);
	ts_bspline_free(&quartic);
	ts_bspline_free(&morph);
}

/*
 * The weights 0 and 1 must restore the parametrized shape of the origin and
 * the target respectively, regardless of which spline is the origin.
 */
void
morph_endpoints_restore_parametric_shape(CuTest *tc)
{
	___SETUP___
	tsBSpline line = ts_bspline_init();
	tsBSpline cubic = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		2, 2, 1, TS_CLAMPED, &line, &status,
		1.0, 2.0,  /* P1 */
		3.0, 4.0)) /* P2 */
	C(ts_bspline_new_with_control_points(
		5, 2, 3, TS_CLAMPED, &cubic, &status,
		10.0, 20.0,   /* P1 */
		13.0, 40.0,   /* P2 */
		30.0, 10.0,   /* P3 */
		-5.0, 45.0,   /* P4 */
		25.0, -10.0)) /* P5 */
	C(ts_bspline_set_knots_varargs(&cubic, &status,
		-2.0, -2.0, -2.0, -2.0, -0.5,
		1.0, 1.0, 1.0, 1.0))

	___WHEN___
	C(ts_bspline_morph(&line, &cubic, (tsReal) 0.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	/* Weight 0 restores the line, including its domain [0, 1]. */
	morph_assert_same_parameter_shape(tc, &line, &morph);

	___WHEN___
	C(ts_bspline_morph(&line, &cubic, (tsReal) 1.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	/* Weight 1 restores the cubic, including its domain [-2, 1]. */
	morph_assert_same_parameter_shape(tc, &cubic, &morph);

	/* The same must hold if the origin and target are swapped. */
	___WHEN___
	C(ts_bspline_morph(&cubic, &line, (tsReal) 0.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &cubic, &morph);

	___WHEN___
	C(ts_bspline_morph(&cubic, &line, (tsReal) 1.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &line, &morph);

	___TEARDOWN___
	ts_bspline_free(&line);
	ts_bspline_free(&cubic);
	ts_bspline_free(&morph);
}

/*
 * Weights outside of [0, 1] are clamped to the domain. That is, negative
 * weights restore the origin and weights greater than 1 restore the target.
 */
void
morph_weights_are_clamped(CuTest *tc)
{
	___SETUP___
	tsBSpline line = ts_bspline_init();
	tsBSpline cubic = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		2, 2, 1, TS_CLAMPED, &line, &status,
		1.0, 2.0,  /* P1 */
		3.0, 4.0)) /* P2 */
	C(ts_bspline_new_with_control_points(
		5, 2, 3, TS_CLAMPED, &cubic, &status,
		10.0, 20.0,   /* P1 */
		13.0, 40.0,   /* P2 */
		30.0, 10.0,   /* P3 */
		-5.0, 45.0,   /* P4 */
		25.0, -10.0)) /* P5 */
	C(ts_bspline_set_knots_varargs(&cubic, &status,
		-2.0, -2.0, -2.0, -2.0, -0.5,
		1.0, 1.0, 1.0, 1.0))

	___WHEN___
	C(ts_bspline_morph(&line, &cubic, (tsReal) -2.5,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &line, &morph);

	___WHEN___
	C(ts_bspline_morph(&line, &cubic, (tsReal) 3.75,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &cubic, &morph);

	___WHEN___
	C(ts_bspline_morph(&cubic, &line, (tsReal) -0.001,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &cubic, &morph);

	___WHEN___
	C(ts_bspline_morph(&cubic, &line, (tsReal) 1.001,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &line, &morph);

	___TEARDOWN___
	ts_bspline_free(&line);
	ts_bspline_free(&cubic);
	ts_bspline_free(&morph);
}

/*
 * Two splines that have the same degree but a different number of control
 * points. Alignment inserts knots into the spline with fewer control points.
 */
void
morph_same_degree_pairs_control_points(CuTest *tc)
{
	___SETUP___
	tsBSpline fewer = ts_bspline_init();
	tsBSpline more = ts_bspline_init();
	tsBSpline morph = ts_bspline_init();
	tsReal weights[] = { 0.25, 0.5, 0.75 };
	size_t i;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		4, 2, 3, TS_CLAMPED, &fewer, &status,
		-5.0, 0.0,    /* P1 */
		0.0, 15.0,    /* P2 */
		15.0, -15.0,  /* P3 */
		20.0, 0.0))   /* P4 */
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &more, &status,
		0.0, -5.0,   /* P1 */
		6.0, 10.0,   /* P2 */
		12.0, -12.0, /* P3 */
		18.0, 12.0,  /* P4 */
		24.0, -12.0, /* P5 */
		30.0, 10.0,  /* P6 */
		36.0, -5.0)) /* P7 */

	for (i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		___WHEN___
		C(ts_bspline_morph(&fewer, &more, weights[i],
		                   POINT_EPSILON, &morph, &status))

		___THEN___
		morph_assert_paired_with_aligned(tc, &fewer, &more,
		                                 weights[i], &morph);
	}

	___WHEN___
	C(ts_bspline_morph(&fewer, &more, (tsReal) 0.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &fewer, &morph);

	___WHEN___
	C(ts_bspline_morph(&fewer, &more, (tsReal) 1.0,
	                   POINT_EPSILON, &morph, &status))

	___THEN___
	morph_assert_same_parameter_shape(tc, &more, &morph);

	___TEARDOWN___
	ts_bspline_free(&fewer);
	ts_bspline_free(&more);
	ts_bspline_free(&morph);
}

/*
 * The documentation promises that morphing pre-aligned splines is equivalent
 * to morphing the original splines (alignment is simply skipped). In
 * addition, morphing must not modify the origin and the target.
 */
void
morph_preserves_inputs_and_matches_pre_aligned(CuTest *tc)
{
	___SETUP___
	tsBSpline line = ts_bspline_init();
	tsBSpline cubic = ts_bspline_init();
	tsBSpline line_aligned = ts_bspline_init();
	tsBSpline cubic_aligned = ts_bspline_init();
	tsBSpline line_copy = ts_bspline_init();
	tsBSpline cubic_copy = ts_bspline_init();
	tsBSpline from_originals = ts_bspline_init();
	tsBSpline from_aligned = ts_bspline_init();
	tsReal weights[] = { 0.25, 0.5, 0.75 };
	size_t i;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		2, 2, 1, TS_CLAMPED, &line, &status,
		1.0, 2.0,  /* P1 */
		3.0, 4.0)) /* P2 */
	C(ts_bspline_new_with_control_points(
		5, 2, 3, TS_CLAMPED, &cubic, &status,
		10.0, 20.0,   /* P1 */
		13.0, 40.0,   /* P2 */
		30.0, 10.0,   /* P3 */
		-5.0, 45.0,   /* P4 */
		25.0, -10.0)) /* P5 */
	C(ts_bspline_set_knots_varargs(&cubic, &status,
		-2.0, -2.0, -2.0, -2.0, -0.5,
		1.0, 1.0, 1.0, 1.0))
	C(ts_bspline_copy(&line, &line_copy, &status))
	C(ts_bspline_copy(&cubic, &cubic_copy, &status))
	C(ts_bspline_align(&line, &cubic, POINT_EPSILON,
	                   &line_aligned, &cubic_aligned, &status))

	for (i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		___WHEN___
		C(ts_bspline_morph(&line, &cubic, weights[i],
		                   POINT_EPSILON, &from_originals,
		                   &status))
		C(ts_bspline_morph(&line_aligned, &cubic_aligned, weights[i],
		                   POINT_EPSILON, &from_aligned,
		                   &status))

		___THEN___
		/* Pre-aligned and original inputs must yield the same
		 * morph (both with respect to control points and knots). */
		CuAssertIntEquals(tc,
			(int) ts_bspline_degree(&from_originals),
			(int) ts_bspline_degree(&from_aligned));
		CuAssertIntEquals(tc,
			(int) ts_bspline_num_control_points(&from_originals),
			(int) ts_bspline_num_control_points(&from_aligned));
		CuAssertDblEquals(tc, 0,
			ts_distance(
				ts_bspline_control_points_ptr(&from_originals),
				ts_bspline_control_points_ptr(&from_aligned),
				ts_bspline_dimension(&from_originals) *
				ts_bspline_num_control_points(&from_originals)),
			POINT_EPSILON);
		CuAssertDblEquals(tc, 0,
			ts_distance(ts_bspline_knots_ptr(&from_originals),
			            ts_bspline_knots_ptr(&from_aligned),
			            ts_bspline_num_knots(&from_originals)),
			TS_KNOT_EPSILON);
	}

	___THEN___
	/* Neither the origin nor the target were modified. */
	morph_assert_same_parameter_shape(tc, &line_copy, &line);
	morph_assert_same_parameter_shape(tc, &cubic_copy, &cubic);

	___TEARDOWN___
	ts_bspline_free(&line);
	ts_bspline_free(&cubic);
	ts_bspline_free(&line_aligned);
	ts_bspline_free(&cubic_aligned);
	ts_bspline_free(&line_copy);
	ts_bspline_free(&cubic_copy);
	ts_bspline_free(&from_originals);
	ts_bspline_free(&from_aligned);
}

CuSuite *
get_morph_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, morph_line_to_line);
	SUITE_ADD_TEST(suite, morph_different_degree_pairs_control_points);
	SUITE_ADD_TEST(suite, morph_different_degrees_pairs_control_points);
	SUITE_ADD_TEST(suite, morph_endpoints_restore_parametric_shape);
	SUITE_ADD_TEST(suite, morph_weights_are_clamped);
	SUITE_ADD_TEST(suite, morph_same_degree_pairs_control_points);
	SUITE_ADD_TEST(suite, morph_preserves_inputs_and_matches_pre_aligned);
	return suite;
}
