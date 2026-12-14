
#include "fe_test.h"

// The fields projected by the FETest classes are at most quartic, so
// they never exercise the derivatives of higher degree basis
// functions.  On an element spanning [-1,1]^d both the MONOMIAL and
// the XYZ basis functions are exactly x^a*y^b, so we can check those
// derivatives directly.
class FEHighDegreeDerivativeTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE( FEHighDegreeDerivativeTest );
  CPPUNIT_TEST( testEdgeMonomial );
  CPPUNIT_TEST( testEdgeXYZ );
  CPPUNIT_TEST_SUITE_END();

private:
  void testEdge(const FEFamily family)
  {
    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_line(mesh, 1, -1., 1., EDGE2);

    std::unique_ptr<FEBase> fe = FEBase::build(1, FEType(SEVENTH, family));
    const auto & dphi = fe->get_dphi();
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
    const auto & d2phi = fe->get_d2phi();
#endif

    const std::vector<Point> points {Point(-0.7), Point(0.2), Point(0.9)};

    for (const Elem * elem : mesh.active_local_element_ptr_range())
      {
        fe->reinit(elem, &points);

        for (auto qp : index_range(points))
          for (const auto i : index_range(dphi))
            {
              const Real x = points[qp](0);

              LIBMESH_ASSERT_FP_EQUAL(i ? i*std::pow(x, int(i)-1) : 0.,
                                      dphi[i][qp](0), TOLERANCE);
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
              LIBMESH_ASSERT_FP_EQUAL(i > 1 ? i*(i-1.)*std::pow(x, int(i)-2) : 0.,
                                      d2phi[i][qp](0,0), TOLERANCE);
#endif
            }
      }
  }

public:
  void testEdgeMonomial() { LOG_UNIT_TEST; testEdge(MONOMIAL); }

  void testEdgeXYZ() { LOG_UNIT_TEST; testEdge(XYZ); }
};

CPPUNIT_TEST_SUITE_REGISTRATION( FEHighDegreeDerivativeTest );

INSTANTIATE_FETEST(FIRST, XYZ, EDGE2);
INSTANTIATE_FETEST(SECOND, XYZ, EDGE3);
INSTANTIATE_FETEST(THIRD, XYZ, EDGE3);
INSTANTIATE_FETEST(FOURTH, XYZ, EDGE3);

#if LIBMESH_DIM > 1
INSTANTIATE_FETEST(FIRST, XYZ, TRI3);
INSTANTIATE_FETEST(SECOND, XYZ, TRI6);
INSTANTIATE_FETEST(THIRD, XYZ, TRI6);
INSTANTIATE_FETEST(FOURTH, XYZ, TRI6);

INSTANTIATE_FETEST(SECOND, XYZ, TRI7);
INSTANTIATE_FETEST(THIRD, XYZ, TRI7);
INSTANTIATE_FETEST(FOURTH, XYZ, TRI7);

INSTANTIATE_FETEST(FIRST, XYZ, QUAD4);
INSTANTIATE_FETEST(SECOND, XYZ, QUAD8);
INSTANTIATE_FETEST(SECOND, XYZ, QUAD9);
INSTANTIATE_FETEST(THIRD, XYZ, QUAD8);
INSTANTIATE_FETEST(THIRD, XYZ, QUAD9);
INSTANTIATE_FETEST(FOURTH, XYZ, QUAD8);
INSTANTIATE_FETEST(FOURTH, XYZ, QUAD9);

INSTANTIATE_FETEST(FIRST, XYZ, C0POLYGON);
INSTANTIATE_FETEST(SECOND, XYZ, C0POLYGON);
#endif

#if LIBMESH_DIM > 2
INSTANTIATE_FETEST(FIRST, XYZ, TET4);
INSTANTIATE_FETEST(SECOND, XYZ, TET10);
INSTANTIATE_FETEST(THIRD, XYZ, TET10);
INSTANTIATE_FETEST(THIRD, XYZ, TET14);
INSTANTIATE_FETEST(FOURTH, XYZ, TET14);

INSTANTIATE_FETEST(FIRST, XYZ, HEX8);
INSTANTIATE_FETEST(SECOND, XYZ, HEX20);
INSTANTIATE_FETEST(SECOND, XYZ, HEX27);
INSTANTIATE_FETEST(THIRD, XYZ, HEX20);
INSTANTIATE_FETEST(THIRD, XYZ, HEX27);
INSTANTIATE_FETEST(FOURTH, XYZ, HEX20);
INSTANTIATE_FETEST(FOURTH, XYZ, HEX27);

INSTANTIATE_FETEST(FIRST, XYZ, PRISM6);
INSTANTIATE_FETEST(SECOND, XYZ, PRISM15);
INSTANTIATE_FETEST(SECOND, XYZ, PRISM18);
INSTANTIATE_FETEST(THIRD, XYZ, PRISM15);
INSTANTIATE_FETEST(THIRD, XYZ, PRISM18);
INSTANTIATE_FETEST(THIRD, XYZ, PRISM21);
INSTANTIATE_FETEST(FOURTH, XYZ, PRISM15);
INSTANTIATE_FETEST(FOURTH, XYZ, PRISM18);
INSTANTIATE_FETEST(FOURTH, XYZ, PRISM21);

INSTANTIATE_FETEST(FIRST, XYZ, C0POLYHEDRON);
INSTANTIATE_FETEST(SECOND, XYZ, C0POLYHEDRON);
struct MidNode {};
INSTANTIATE_FETEST_CASE(FIRST, XYZ, C0POLYHEDRON, MidNode);
INSTANTIATE_FETEST_CASE(SECOND, XYZ, C0POLYHEDRON, MidNode);
#endif
