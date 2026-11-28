#include <testutilscxx.h>

/**
 * Creates a degree-2 spline with 6 control points and a non-uniform knot
 * vector containing an interior knot of full multiplicity (a C0 seam):
 *
 *     knots = [0, 0, 0, 0.3, 0.3, 0.55, 1, 1, 1].
 */
static BSpline
seam_spline()
{
	BSpline spline(6, 2, 2, BSpline::Type::Opened);
	spline.setControlPoints({
		0.0, 0.0,
		1.0, 2.5,
		3.0, -1.0,
		4.0, 5.0,
		7.0, 3.0,
		9.0, 1.0
	});
	spline.setKnots({
		0.0, 0.0, 0.0, 0.3, 0.3, 0.55, 1.0, 1.0, 1.0
	});
	return spline;
}

/**
 * Asserts that \p sub has domain [0, 1] and traces the mother curve \p spline
 * as <tt>sub(t) == spline(knot0 + t * (knot1 - knot0))</tt>.
 */
static void
assert_trace(CuTest *tc,
             const BSpline &spline,
             real knot0,
             real knot1,
             const BSpline &sub)
{
	Domain domain = sub.domain();
	CuAssertDblEquals(tc, 0.0, domain.min(), TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0, domain.max(), TS_KNOT_EPSILON);
	CuAssertIntEquals(tc,
	                  (int) spline.dimension(),
	                  (int) sub.dimension());
	for (int i = 0; i <= 32; i++) {
		real t = (real) i / (real) 32;
		real u = knot0 + t * (knot1 - knot0);
		real dist = ts_distance(sub.eval(t).result().data(),
		                        spline.eval(u).result().data(),
		                        spline.dimension());
		CuAssertDblEquals(tc, 0.0, dist, POINT_EPSILON);
	}
}

void
normalized_subspline_forward(CuTest *tc)
{
	// Given
	BSpline spline = seam_spline();

	// When
	BSpline sub = spline.normalizedSubSpline(0.2, 0.8);

	// Then
	assert_trace(tc, spline, (real) 0.2, (real) 0.8, sub);
	vector<real> knots = sub.knots();
	CuAssertIntEquals(tc, 9, (int) knots.size());
	CuAssertDblEquals(tc, 0.0,       knots[0], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0/6.0,   knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0/6.0,   knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 7.0/12.0,  knots[5], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 1.0,       knots[6], TS_KNOT_EPSILON);
}

void
normalized_subspline_reverse(CuTest *tc)
{
	// Given
	BSpline spline = seam_spline();

	// When
	BSpline sub = spline.normalizedSubSpline(0.8, 0.2);

	// Then
	assert_trace(tc, spline, (real) 0.8, (real) 0.2, sub);
	// Reversing maps 0.3 to 1 - 1/6 = 5/6 and 0.55 to 1 - 7/12 = 5/12.
	vector<real> knots = sub.knots();
	CuAssertDblEquals(tc, 5.0/12.0, knots[3], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 5.0/6.0,  knots[4], TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, 5.0/6.0,  knots[5], TS_KNOT_EPSILON);
}

void
normalized_subspline_derivative_direction(CuTest *tc)
{
	// Given
	BSpline spline(4, 2, 2, BSpline::Type::Clamped);
	spline.setControlPoints({
		0.0, 0.0,
		1.0, 3.0,
		3.0, -1.0,
		6.0, 2.0
	});
	real knot0 = (real) 0.15, knot1 = (real) 0.75;
	real d = knot1 - knot0;

	// When
	BSpline forward = spline.normalizedSubSpline(knot0, knot1);
	BSpline backward = spline.normalizedSubSpline(knot1, knot0);
	BSpline derivSpline = spline.derive(1);
	BSpline derivForward = forward.derive(1);
	BSpline derivBackward = backward.derive(1);

	// Then
	real eps = (real) 0.01;
#ifdef TINYSPLINE_FLOAT_PRECISION
	eps = (real) 0.1;
#endif
	for (int i = 1; i < 16; i++) {
		real t = (real) i / (real) 16;
		real uf = knot0 + t * d; /* forward: S(knot0 + t*d) */
		real ub = knot1 - t * d; /* backward: S(knot1 - t*d) */
		vector<real> dsF = derivSpline.eval(uf).result();
		vector<real> dsB = derivSpline.eval(ub).result();
		vector<real> df = derivForward.eval(t).result();
		vector<real> db = derivBackward.eval(t).result();
		for (size_t k = 0; k < dsF.size(); k++) {
			CuAssertDblEquals(tc, d * dsF[k], df[k], eps);
			CuAssertDblEquals(tc, -d * dsB[k], db[k], eps);
		}
	}
}

CuSuite *
get_normalized_subspline_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, normalized_subspline_forward);
	SUITE_ADD_TEST(suite, normalized_subspline_reverse);
	SUITE_ADD_TEST(suite, normalized_subspline_derivative_direction);
	return suite;
}
