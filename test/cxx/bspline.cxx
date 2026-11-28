#include <testutilscxx.h>

void
assert_equals(CuTest *tc,
              const BSpline &s1,
              const BSpline &s2)
{
	CuAssertIntEquals(tc,
	                  (int) s1.degree(),
	                  (int) s2.degree());
	CuAssertIntEquals(tc,
	                  (int) s1.numControlPoints(),
	                  (int) s2.numControlPoints());
	CuAssertIntEquals(tc,
	                  (int) s1.knots().size(),
	                  (int) s2.knots().size());
	CuAssertIntEquals(tc,
	                  (int) s1.dimension(),
	                  (int) s2.dimension());
	assert_equal_shape(tc, s1, s2);
}

void
bspline_copy_ctor(CuTest *tc)
{
	// Given
	BSpline spline(2, 2, 1);
	spline.setControlPoints({
			100, 100,
			200, 200
		});

	// When
	BSpline copy(spline);

	// Then
	assert_equals(tc, spline, copy);
}

void
bspline_move_ctor(CuTest *tc)
{
	// Given
	BSpline spline(2, 2, 1);
	spline.setControlPoints({
			100, 100,
			200, 200
		});
	BSpline toBeMoved(spline);

	// When
	BSpline move(std::move(toBeMoved));

	// Then
	assert_equals(tc, spline, move);
}

void
bspline_copy_assign(CuTest *tc)
{
	// Given
	BSpline spline(2, 2, 1);
	spline.setControlPoints({
			100, 100,
			200, 200
		});
	BSpline copy;

	// When
	copy = spline;

	// Then
	assert_equals(tc, spline, copy);
}

void
bspline_move_assign(CuTest *tc)
{
	// Given
	BSpline spline(2, 2, 1);
	spline.setControlPoints({
			100, 100,
			200, 200
		});
	BSpline toBeMoved(spline);
	BSpline move;

	// When
	move = std::move(toBeMoved);

	// Then
	assert_equals(tc, spline, move);
}

void
bspline_intersect(CuTest *tc)
{
	// Given
	BSpline spline(4, 2, 1);
	spline.setControlPoints({
			0, 0,
			1, 2,
			3, 0,
			4, 2
		});

	// When
	std::vector<real> knots = spline.intersect(1, 1.0, 0.0);

	// Then
	CuAssertIntEquals(tc, 3, (int) (knots.size() / 2));
	for (size_t i = 0; i < knots.size() / 2; i++) {
		// Isolated contacts yield a single parameter value.
		CuAssertDblEquals(tc,
		                  knots[2*i],
		                  knots[2*i+1],
		                  TS_KNOT_EPSILON);
	}
	CuAssertDblEquals(tc, 1.0 / 6.0, knots[0], 1e-6);
	CuAssertDblEquals(tc, 0.5,       knots[2], 1e-6);
	CuAssertDblEquals(tc, 5.0 / 6.0, knots[4], 1e-6);
}

CuSuite *
get_bspline_suite()
{
	CuSuite* suite = CuSuiteNew();
	SUITE_ADD_TEST(suite, bspline_copy_ctor);
	SUITE_ADD_TEST(suite, bspline_move_ctor);
	SUITE_ADD_TEST(suite, bspline_copy_assign);
	SUITE_ADD_TEST(suite, bspline_move_assign);
	SUITE_ADD_TEST(suite, bspline_intersect);
	return suite;
}
