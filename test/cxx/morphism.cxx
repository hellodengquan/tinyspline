#include <testutilscxx.h>

/*
 * Asserts that `expected` and `actual` have the same domain and evaluate to
 * the same points at the same parameter values. In contrast to
 * ::assert_equal_shape, the domains are compared as well, that is, this
 * helper also verifies the parametrized shape.
 */
static void
assert_same_parameter_shape(CuTest *tc,
                            const BSpline &expected,
                            const BSpline &actual)
{
	const size_t num = 200;
	size_t dim = expected.dimension();
	if (actual.dimension() < dim)
		dim = actual.dimension();

	CuAssertDblEquals(tc, expected.domain().min(),
	                  actual.domain().min(), TS_KNOT_EPSILON);
	CuAssertDblEquals(tc, expected.domain().max(),
	                  actual.domain().max(), TS_KNOT_EPSILON);

	for (size_t i = 0; i <= num; i++) {
		real knot = expected.domain().min() +
		            (expected.domain().max() -
		             expected.domain().min()) *
		            ( (real) i / (real) num );
		vector<real> p1 = expected.eval(knot).result();
		vector<real> p2 = actual.eval(knot).result();
		real dist = ts_distance(p1.data(), p2.data(), dim);
		CuAssertDblEquals(tc, 0, dist, POINT_EPSILON);
	}
}

/*
 * Asserts that `morph` is the element-wise interpolation of the aligned
 * origin and target with respect to `t`. Because the aligned splines have
 * the same structure, the control points (and knots) are paired by index.
 */
static void
assert_paired_with_aligned(CuTest *tc,
                           const BSpline &origin,
                           const BSpline &target,
                           real t,
                           const BSpline &morph)
{
	BSpline target_aligned;
	BSpline origin_aligned =
		origin.alignWith(target, target_aligned, POINT_EPSILON);

	if (t < (real) 0.0) t = (real) 0.0;
	if (t > (real) 1.0) t = (real) 1.0;
	real t_hat = (real) 1.0 - t;

	CuAssertIntEquals(tc, (int) origin_aligned.degree(),
	                  (int) target_aligned.degree());
	CuAssertIntEquals(tc, (int) origin_aligned.degree(),
	                  (int) morph.degree());
	CuAssertIntEquals(tc, (int) origin_aligned.numControlPoints(),
	                  (int) target_aligned.numControlPoints());
	CuAssertIntEquals(tc, (int) origin_aligned.numControlPoints(),
	                  (int) morph.numControlPoints());
	CuAssertIntEquals(tc, (int) origin_aligned.knots().size(),
	                  (int) target_aligned.knots().size());
	CuAssertIntEquals(tc, (int) origin_aligned.knots().size(),
	                  (int) morph.knots().size());

	size_t dim = origin_aligned.dimension();
	if (target_aligned.dimension() < dim)
		dim = target_aligned.dimension();
	CuAssertIntEquals(tc, (int) dim, (int) morph.dimension());

	vector<real> o_ctrlp = origin_aligned.controlPoints();
	vector<real> t_ctrlp = target_aligned.controlPoints();
	vector<real> m_ctrlp = morph.controlPoints();
	for (size_t i = 0; i < m_ctrlp.size(); i++) {
		real expected = t * t_ctrlp[i] + t_hat * o_ctrlp[i];
		CuAssertDblEquals(tc, expected, m_ctrlp[i], POINT_EPSILON);
	}

	vector<real> o_knots = origin_aligned.knots();
	vector<real> t_knots = target_aligned.knots();
	vector<real> m_knots = morph.knots();
	for (size_t i = 0; i < m_knots.size(); i++) {
		real expected = t * t_knots[i] + t_hat * o_knots[i];
		CuAssertDblEquals(tc, expected, m_knots[i],
		                  TS_KNOT_EPSILON);
	}
}

void
morphism_pairs_control_points_of_different_degrees(CuTest *tc)
{
	// Given
	BSpline line(2, 2, 1);
	line.setControlPoints({
			1.0, 2.0,  // P1
			3.0, 4.0   // P2
		});
	BSpline cubic(5, 2, 3);
	cubic.setControlPoints({
			10.0, 20.0,  // P1
			13.0, 40.0,  // P2
			30.0, 10.0,  // P3
			-5.0, 45.0,  // P4
			25.0, -10.0  // P5
		});
	// The cubic is defined on [-2, 1].
	cubic.setKnots({
			-2.0, -2.0, -2.0, -2.0, -0.5,
			1.0, 1.0, 1.0, 1.0
		});
	Morphism morphism = line.morphTo(cubic, POINT_EPSILON);
	real weights[] = { 0.125, 0.25, 0.5, 0.75, 0.875 };

	// When/Then
	for (size_t i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		BSpline morph = morphism(weights[i]);
		assert_paired_with_aligned(tc, line, cubic,
		                           weights[i], morph);
	}
}

void
morphism_pairs_control_points_of_same_degree(CuTest *tc)
{
	// Given
	BSpline fewer(4, 2, 3);
	fewer.setControlPoints({
			-5.0, 0.0,
			0.0, 15.0,
			15.0, -15.0,
			20.0, 0.0
		});
	BSpline more(7, 2, 3);
	more.setControlPoints({
			0.0, -5.0,
			6.0, 10.0,
			12.0, -12.0,
			18.0, 12.0,
			24.0, -12.0,
			30.0, 10.0,
			36.0, -5.0
		});
	Morphism morphism = fewer.morphTo(more, POINT_EPSILON);
	real weights[] = { 0.25, 0.5, 0.75 };

	// When/Then
	for (size_t i = 0; i < sizeof(weights) / sizeof(weights[0]); i++) {
		BSpline morph = morphism(weights[i]);
		assert_paired_with_aligned(tc, fewer, more,
		                           weights[i], morph);
	}
}

void
morphism_endpoints_return_origin_and_target(CuTest *tc)
{
	// Given
	BSpline line(2, 2, 1);
	line.setControlPoints({
			1.0, 2.0,
			3.0, 4.0
		});
	BSpline cubic(5, 2, 3);
	cubic.setControlPoints({
			10.0, 20.0,
			13.0, 40.0,
			30.0, 10.0,
			-5.0, 45.0,
			25.0, -10.0
		});
	// The cubic is defined on [-2, 1] whereas the line is defined on
	// [0, 1].
	cubic.setKnots({
			-2.0, -2.0, -2.0, -2.0, -0.5,
			1.0, 1.0, 1.0, 1.0
		});
	Morphism morphism = line.morphTo(cubic, POINT_EPSILON);

	// When
	BSpline at_zero = morphism((real) 0.0);
	BSpline at_one = morphism((real) 1.0);

	// Then
	// A weight of 0 restores the exact origin and a weight of 1 restores
	// the exact target, including their original parametrization.
	assert_same_parameter_shape(tc, morphism.origin(), at_zero);
	assert_same_parameter_shape(tc, line, at_zero);
	assert_same_parameter_shape(tc, morphism.target(), at_one);
	assert_same_parameter_shape(tc, cubic, at_one);

	// When
	BSpline swapped_at_zero = cubic.morphTo(line)((real) 0.0);
	BSpline swapped_at_one = cubic.morphTo(line)((real) 1.0);

	// Then
	assert_same_parameter_shape(tc, cubic, swapped_at_zero);
	assert_same_parameter_shape(tc, line, swapped_at_one);
}

void
morphism_clamps_weights(CuTest *tc)
{
	// Given
	BSpline line(2, 2, 1);
	line.setControlPoints({
			1.0, 2.0,
			3.0, 4.0
		});
	BSpline cubic(5, 2, 3);
	cubic.setControlPoints({
			10.0, 20.0,
			13.0, 40.0,
			30.0, 10.0,
			-5.0, 45.0,
			25.0, -10.0
		});
	cubic.setKnots({
			-2.0, -2.0, -2.0, -2.0, -0.5,
			1.0, 1.0, 1.0, 1.0
		});
	Morphism morphism = line.morphTo(cubic, POINT_EPSILON);

	// When/Then: weights below 0 restore the origin.
	real below[] = { -2.5, -1.0, -0.001 };
	for (size_t i = 0; i < sizeof(below) / sizeof(below[0]); i++) {
		assert_same_parameter_shape(tc, line, morphism(below[i]));
	}

	// When/Then: weights above 1 restore the target.
	real above[] = { 1.001, 2.0, 3.75 };
	for (size_t i = 0; i < sizeof(above) / sizeof(above[0]); i++) {
		assert_same_parameter_shape(tc, cubic, morphism(above[i]));
	}
}

CuSuite *
get_morphism_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite,
		morphism_pairs_control_points_of_different_degrees);
	SUITE_ADD_TEST(suite, morphism_pairs_control_points_of_same_degree);
	SUITE_ADD_TEST(suite, morphism_endpoints_return_origin_and_target);
	SUITE_ADD_TEST(suite, morphism_clamps_weights);
	return suite;
}
