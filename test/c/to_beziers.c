#include <testutils.h>

/** Number of samples (inclusive of both endpoints) checked per segment. */
#define TO_BEZIERS_SEGMENT_SAMPLES 16

/**
 * Asserts that the Bezier decomposition \p beziers of \p spline consists of
 * Bezier segments (each having an order-multiplicity knot at both ends) and
 * that every segment reproduces the trace of \p spline within the original
 * parameter domain. To this end, the segment is compared, sample by sample,
 * with the sub-spline of \p spline on the very same knot interval. This
 * helper is discontinuity-aware: \p spline may have gaps (knots with
 * multiplicity equal to the order) which are handled correctly by both
 * ::ts_bspline_sub_spline and ::ts_bspline_eval.
 */
static void
to_beziers_assert_segments(CuTest *tc,
                           tsBSpline *spline,
                           tsBSpline *beziers)
{
	tsStatus status;
	const size_t order = ts_bspline_order(beziers);
	const size_t dim = ts_bspline_dimension(beziers);
	const size_t num_segments =
		ts_bspline_num_control_points(beziers) / order;
	tsReal *bez_knots = NULL;
	tsBSpline reference = ts_bspline_init();
	tsBSpline segment = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *ref_val = NULL;
	tsReal *seg_val = NULL;
	size_t seg, sample, k;

	CuAssertTrue(tc, order >= 1);
	CuAssertIntEquals(tc,
		(int) ts_bspline_degree(spline),
		(int) ts_bspline_degree(beziers));
	CuAssertIntEquals(tc,
		(int) ts_bspline_dimension(spline),
		(int) dim);
	CuAssertTrue(tc,
		ts_bspline_num_control_points(beziers) % order == 0);

	TS_TRY(try, status.code, &status)
		C(ts_bspline_knots(beziers, &bez_knots, &status))

		for (seg = 0; seg < num_segments; seg++) {
			const tsReal u_min = bez_knots[seg * order];
			const tsReal u_max = bez_knots[(seg + 1) * order];

			/* The segment must be a Bezier curve: its boundary
			 * knots both have multiplicity equal to the order. */
			for (k = 0; k < order; k++) {
				CuAssertDblEquals(tc, u_min,
					bez_knots[seg * order + k],
					TS_KNOT_EPSILON);
				CuAssertDblEquals(tc, u_max,
					bez_knots[(seg + 1) * order + k],
					TS_KNOT_EPSILON);
			}

			/* Trace of the original spline on [u_min, u_max]. */
			C(ts_bspline_sub_spline(spline, u_min, u_max,
			                        &reference, &status))
			/* The corresponding segment of the decomposition. */
			C(ts_bspline_sub_spline(beziers, u_min, u_max,
			                        &segment, &status))

			for (sample = 0;
			     sample <= TO_BEZIERS_SEGMENT_SAMPLES;
			     sample++) {
				tsReal t, knot, dist;
				tsReal ref_min, ref_max;

				t = (tsReal) sample /
				    (tsReal) TO_BEZIERS_SEGMENT_SAMPLES;
				ts_bspline_domain(&reference,
				                  &ref_min, &ref_max);
				knot = ref_min + t * (ref_max - ref_min);

				C(ts_bspline_eval(&reference, knot,
				                  &net, &status))
				C(ts_deboornet_result(&net, &ref_val,
				                      &status))
				ts_deboornet_free(&net);

				C(ts_bspline_eval(&segment, knot,
				                  &net, &status))
				C(ts_deboornet_result(&net, &seg_val,
				                      &status))
				ts_deboornet_free(&net);

				dist = ts_distance(ref_val, seg_val, dim);
				CuAssertDblEquals(tc, 0.0, dist,
				                  POINT_EPSILON);

				free(ref_val);
				free(seg_val);
				ref_val = seg_val = NULL;
			}

			ts_bspline_free(&reference);
			ts_bspline_free(&segment);
			reference = ts_bspline_init();
			segment = ts_bspline_init();
		}
	TS_CATCH(status.code)
		CuFail(tc, status.message);
	TS_FINALLY
		free(bez_knots);
		free(ref_val);
		free(seg_val);
		ts_bspline_free(&reference);
		ts_bspline_free(&segment);
		ts_deboornet_free(&net);
	TS_END_TRY
}

void to_beziers_issue143(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();

	tsReal ctrlp[32] = {
		(tsReal) -8837.0980824304952,
		(tsReal)  5410.0643332926420,
		(tsReal) -8837.0980824304952,
		(tsReal)  5410.1222121646779,
		(tsReal) -8837.1450025330378,
		(tsReal)  5410.1691322672204,
		(tsReal) -8837.2028814355908,
		(tsReal)  5410.1691322672204,
		(tsReal) -8837.2607603381439,
		(tsReal)  5410.1691322672204,
		(tsReal) -8837.3076804101693,
		(tsReal)  5410.1222121646779,
		(tsReal) -8837.3076804101693,
		(tsReal)  5410.0643332926420,
		(tsReal) -8837.3076804101693,
		(tsReal)  5410.0064544206061,
		(tsReal) -8837.2607603381439,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.2028814355908,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.1634778588214,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.0980824304952,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.0980824304952,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.0980824304952,
		(tsReal)  5409.9595343485826,
		(tsReal) -8837.0980824304952,
		(tsReal)  5410.0206728110606,
		(tsReal) -8837.0980824304952,
		(tsReal)  5410.0643332926420
	};

	tsReal knots[20] = {
		(tsReal) -0.19999998770654204,
		(tsReal) -0.19999998770654204,
		(tsReal) -0.19999998770654204,
		(tsReal)  0.00000000000000000,
		(tsReal)  0.20000000307336449,
		(tsReal)  0.20000000307336449,
		(tsReal)  0.20000000307336449,
		(tsReal)  0.40000000614672898,
		(tsReal)  0.40000000614672898,
		(tsReal)  0.40000000614672898,
		(tsReal)  0.60000002412125475,
		(tsReal)  0.60000002412125475,
		(tsReal)  0.60000002412125475,
		(tsReal)  0.80000001229345796,
		(tsReal)  0.80000001229345796,
		(tsReal)  0.80000001229345796,
		(tsReal)  1.0000000000000000,
		(tsReal)  1.2000000030733644,
		(tsReal)  1.2000000030733644,
		(tsReal)  1.2000000030733644
	};

	___GIVEN___
	C(ts_bspline_new(16, 2, 3, TS_CLAMPED, &spline, &status))
	C(ts_bspline_set_control_points(&spline, ctrlp, &status))
	C(ts_bspline_set_knots(&spline, knots, &status))

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	/* No error. */

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
}

void to_beziers_clamped(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		 100.0,    0.0,  /* 1 */
		 200.0, - 10.0,  /* 2 */
		 500.0,   40.0,  /* 3 */
		 300.0,  260.0,  /* 4 */
		- 50.0,  200.0,  /* 5 */
		- 80.0,  130.0,  /* 6 */
		-100.0,    0.0)) /* 7 */

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	/* Check knot vector of beziers. */
	C(ts_bspline_knots(&beziers, &knots, &status))
	CuAssertIntEquals(tc, 20, (int) ts_bspline_num_knots(&beziers));
	CuAssertDblEquals(tc, 0.0,  knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.0,  knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.25, knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[10], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5,  knots[11], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[12], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[13], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[14], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.75, knots[15], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[16], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[17], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[18], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,  knots[19], TS_KNOT_EPSILON);

	assert_equal_shape(tc, &spline, &beziers);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
	ts_deboornet_free(&net);
	free(knots);
}

void to_beziers_opened(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal min, max, *knots = NULL;

	___GIVEN___
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_OPENED, &spline, &status,
		 100.0,    0.0,  /* 1 */
		 200.0, - 10.0,  /* 2 */
		 500.0,   40.0,  /* 3 */
		 300.0,  260.0,  /* 4 */
		- 50.0,  200.0,  /* 5 */
		- 80.0,  130.0,  /* 6 */
		-100.0,    0.0)) /* 7 */

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	/* Check if spline and beziers have same domain. */
	ts_bspline_domain(&spline, &min, &max);
	CuAssertDblEquals(tc, 0.3, min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, max, TS_KNOT_EPSILON);
	ts_bspline_domain(&beziers, &min, &max);
	CuAssertDblEquals(tc, 0.3, min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, max, TS_KNOT_EPSILON);

	/* Check knot vector of beziers. */
	C(ts_bspline_knots(&beziers, &knots, &status))
	CuAssertIntEquals(tc, 20, (int) ts_bspline_num_knots(&beziers));
	CuAssertDblEquals(tc, 0.3, knots[0],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.3, knots[1],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.3, knots[2],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.3, knots[3],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4, knots[4],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4, knots[5],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4, knots[6],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.4, knots[7],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5, knots[8],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5, knots[9],  TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5, knots[10], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.5, knots[11], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6, knots[12], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6, knots[13], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6, knots[14], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.6, knots[15], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, knots[16], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, knots[17], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, knots[18], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, knots[19], TS_KNOT_EPSILON);

	assert_equal_shape(tc, &spline, &beziers);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
	ts_deboornet_free(&net);
	free(knots);
}

void
to_beziers_preserves_segment_shapes(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();

	___GIVEN___
	/* A segmented (non-Bezier) clamped spline: degree 3 with three
	 * internal knots of multiplicity one, resulting in four segments. */
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_CLAMPED, &spline, &status,
		 100.0,    0.0,  /* 1 */
		 200.0, - 10.0,  /* 2 */
		 500.0,   40.0,  /* 3 */
		 300.0,  260.0,  /* 4 */
		- 50.0,  200.0,  /* 5 */
		- 80.0,  130.0,  /* 6 */
		-100.0,    0.0)) /* 7 */

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	CuAssertIntEquals(tc, 4,
		(int) (ts_bspline_num_control_points(&beziers) /
		       ts_bspline_order(&beziers)));
	/* Each Bezier segment must reproduce the trace of the original
	 * spline on its knot interval. */
	to_beziers_assert_segments(tc, &spline, &beziers);
	/* The decomposition must preserve the overall shape as well. */
	assert_equal_shape(tc, &spline, &beziers);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
}

void
to_beziers_keeps_jump_at_discontinuous_knot(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();
	tsBSpline left = ts_bspline_init();
	tsBSpline right = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *orig_points = NULL;
	tsReal *bez_points = NULL;
	tsReal dist;

	___GIVEN___
	/* A spline with a jump (gap) at u = 0.5: the internal knot has
	 * multiplicity equal to the order. The pen "lifts off" and
	 * continues at a completely different position. */
	C(ts_bspline_new_with_control_points(
		10, 2, 3, TS_CLAMPED, &spline, &status,
		0.0,  0.0,  /*  1 */
		1.0,  2.0,  /*  2 */
		2.0,  2.0,  /*  3 */
		3.0,  0.0,  /*  4 -- endpoint of the left outline  */
		4.0,  1.0,  /*  5 -- (lies on the left side, too)   */
		8.0,  8.0,  /*  6 -- start point of the right outline */
		9.0,  6.0,  /*  7 */
		10.0, 6.0,  /*  8 */
		11.0, 8.0,  /*  9 */
		12.0, 7.0)) /* 10 */
	C(ts_bspline_set_knots_varargs(&spline, &status,
		(tsReal) 0.0,  0.0,  0.0,  0.0,
		(tsReal) 0.25,
		(tsReal) 0.5,  0.5,  0.5,  0.5,  /* jump */
		(tsReal) 0.75,
		(tsReal) 1.0,  1.0,  1.0,  1.0))

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	/* The decomposition yields four Bezier segments. */
	CuAssertIntEquals(tc, 4,
		(int) (ts_bspline_num_control_points(&beziers) /
		       ts_bspline_order(&beziers)));

	/* The jump must be preserved: evaluating the discontinuous knot
	 * returns two distinct points, both for the original spline and
	 * for the Bezier decomposition. */
	C(ts_bspline_eval(&spline, (tsReal) 0.5, &net, &status))
	CuAssertIntEquals(tc, 2,
		(int) ts_deboornet_num_result(&net));
	C(ts_deboornet_result(&net, &orig_points, &status))
	ts_deboornet_free(&net);

	C(ts_bspline_eval(&beziers, (tsReal) 0.5, &net, &status))
	CuAssertIntEquals(tc, 2,
		(int) ts_deboornet_num_result(&net));
	C(ts_deboornet_result(&net, &bez_points, &status))
	ts_deboornet_free(&net);

	/* The decomposition keeps the end point of the left outline and
	 * the start point of the right outline. */
	dist = ts_distance(orig_points, bez_points,
	                   ts_bspline_dimension(&spline));
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	dist = ts_distance(orig_points + ts_bspline_dimension(&spline),
	                   bez_points + ts_bspline_dimension(&beziers),
	                   ts_bspline_dimension(&spline));
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);

	/* Explicitly check the two sides of the gap. */
	dist = ts_distance_varargs(tc, 2, bez_points, 4.0, 1.0);
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	dist = ts_distance_varargs(tc, 2, bez_points + 2, 8.0, 8.0);
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	/* The two sides of the gap must not be collapsed. */
	CuAssertTrue(tc,
		ts_distance(bez_points, bez_points + 2, 2) >
		POINT_EPSILON);

	/* Every segment, including the ones adjacent to the gap, must
	 * still reproduce the original shape on its knot interval. */
	to_beziers_assert_segments(tc, &spline, &beziers);

	/* Cross-check the outlines adjacent to the seam via sub-splines:
	 * the left outline ends at (4, 1) and the right outline starts at
	 * (8, 8). */
	C(ts_bspline_sub_spline(&beziers, (tsReal) 0.25,
	                        (tsReal) 0.5, &left, &status))
	C(ts_bspline_eval(&left, (tsReal) 0.5, &net, &status))
	CuAssertIntEquals(tc, 1,
		(int) ts_deboornet_num_result(&net));
	{
		tsReal *end_point = NULL;
		C(ts_deboornet_result(&net, &end_point, &status))
		dist = ts_distance_varargs(tc, 2, end_point, 4.0, 1.0);
		CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
		free(end_point);
	}
	ts_deboornet_free(&net);

	C(ts_bspline_sub_spline(&beziers, (tsReal) 0.5,
	                        (tsReal) 0.75, &right, &status))
	C(ts_bspline_eval(&right, (tsReal) 0.5, &net, &status))
	CuAssertIntEquals(tc, 1,
		(int) ts_deboornet_num_result(&net));
	{
		tsReal *start_point = NULL;
		C(ts_deboornet_result(&net, &start_point, &status))
		dist = ts_distance_varargs(tc, 2, start_point, 8.0, 8.0);
		CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
		free(start_point);
	}
	ts_deboornet_free(&net);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
	ts_bspline_free(&left);
	ts_bspline_free(&right);
	ts_deboornet_free(&net);
	free(orig_points);
	free(bez_points);
}

void
to_beziers_preserves_shapes_within_opened_domain(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();
	tsReal min, max;

	___GIVEN___
	/* An opened spline whose domain is a proper sub-interval of
	 * [0, 1] (degree 3 => domain [0.3, 0.7]). */
	C(ts_bspline_new_with_control_points(
		7, 2, 3, TS_OPENED, &spline, &status,
		 100.0,    0.0,  /* 1 */
		 200.0, - 10.0,  /* 2 */
		 500.0,   40.0,  /* 3 */
		 300.0,  260.0,  /* 4 */
		- 50.0,  200.0,  /* 5 */
		- 80.0,  130.0,  /* 6 */
		-100.0,    0.0)) /* 7 */

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	/* The original parameter domain must be retained. */
	ts_bspline_domain(&spline, &min, &max);
	CuAssertDblEquals(tc, 0.3, min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, max, TS_KNOT_EPSILON);
	ts_bspline_domain(&beziers, &min, &max);
	CuAssertDblEquals(tc, 0.3, min, TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 0.7, max, TS_KNOT_EPSILON);

	CuAssertIntEquals(tc, 4,
		(int) (ts_bspline_num_control_points(&beziers) /
		       ts_bspline_order(&beziers)));
	to_beziers_assert_segments(tc, &spline, &beziers);
	assert_equal_shape(tc, &spline, &beziers);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
}

void
to_beziers_of_bezier_sequence_with_gap(CuTest *tc)
{
	___SETUP___
	tsBSpline spline = ts_bspline_init();
	tsBSpline beziers = ts_bspline_init();
	tsDeBoorNet net = ts_deboornet_init();
	tsReal *points = NULL;
	tsReal dist;

	___GIVEN___
	/* A spline that is already a sequence of two Bezier curves with a
	 * gap between them. Decomposing it must not merge or move the
	 * gap. */
	C(ts_bspline_new_with_control_points(
		8, 2, 3, TS_BEZIERS, &spline, &status,
		0.0, 0.0,  /* 1 */
		1.0, 2.0,  /* 2 */
		2.0, 2.0,  /* 3 */
		3.0, 0.0,  /* 4 -- end of the first Bezier curve  */
		6.0, 6.0,  /* 5 -- start of the second Bezier curve */
		7.0, 4.0,  /* 6 */
		8.0, 4.0,  /* 7 */
		9.0, 6.0)) /* 8 */

	___WHEN___
	C(ts_bspline_to_beziers(&spline, &beziers, &status))

	___THEN___
	CuAssertIntEquals(tc, 2,
		(int) (ts_bspline_num_control_points(&beziers) /
		       ts_bspline_order(&beziers)));

	/* The seam at u = 0.5 still exposes both endpoints of the gap. */
	C(ts_bspline_eval(&beziers, (tsReal) 0.5, &net, &status))
	CuAssertIntEquals(tc, 2,
		(int) ts_deboornet_num_result(&net));
	C(ts_deboornet_result(&net, &points, &status))
	dist = ts_distance_varargs(tc, 2, points, 3.0, 0.0);
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	dist = ts_distance_varargs(tc, 2, points + 2, 6.0, 6.0);
	CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	CuAssertTrue(tc,
		ts_distance(points, points + 2, 2) > POINT_EPSILON);

	/* Both Bezier curves must keep their original shapes. */
	to_beziers_assert_segments(tc, &spline, &beziers);

	___TEARDOWN___
	ts_bspline_free(&spline);
	ts_bspline_free(&beziers);
	ts_deboornet_free(&net);
	free(points);
}

CuSuite* get_to_beziers_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, to_beziers_issue143);
	SUITE_ADD_TEST(suite, to_beziers_clamped);
	SUITE_ADD_TEST(suite, to_beziers_opened);
	SUITE_ADD_TEST(suite, to_beziers_preserves_segment_shapes);
	SUITE_ADD_TEST(suite, to_beziers_keeps_jump_at_discontinuous_knot);
	SUITE_ADD_TEST(suite,
		to_beziers_preserves_shapes_within_opened_domain);
	SUITE_ADD_TEST(suite, to_beziers_of_bezier_sequence_with_gap);
	return suite;
}
