// Copyright (C) 2021-2026 The Simons Foundation, Inc. and the CSBQ authors (see NOTICE)
// Author: Dhairya Malhotra
// SPDX-License-Identifier: Apache-2.0

/**
 * Unit test for targets on the centerline of a straight element: the Laplace
 * double-layer potential of density 1 on a straight open tube, at points on
 * its centerline and at up to 1e-8 radii from it, against the exact value on
 * the centerline (the solid angle of the tube seen from the point).
 *
 * For a target on the centerline, the vector from a point of the centerline to
 * the target has no part normal to the tangent, or one that is only rounding
 * error. This is a regression test for the two places that normalize that
 * part: the frame of the ring integral (toroidal_greens_fn_batched) and the
 * panel refinement of the near interaction (NearInteracHelper). Both took it
 * for the direction of the target unless it was exactly zero. Rounding error
 * parallel to the tangent then gave a wrong value or NaN (tubes along (1,1,1)
 * or (1,2,4), and many other directions), and the direction that replaced an
 * exact zero was itself along the tangent for a tube along the z-axis.
 *
 * The program returns a non-zero exit status if a check fails. To compile and
 * run all the unit tests, start in the project root directory and run:
 * make check
 */

#include "common.hpp"

#include <sstream>

using namespace sctl;
using namespace sctl::unit_test;

constexpr Integer COORD_DIM = 3;
constexpr Long ElemOrder = 10;
constexpr Long FourierOrder = 16;
constexpr double ErrFactor = 20; // error threshold relative to the accuracy tolerance

/**
 * Max error of the Laplace double-layer potential of density 1 on the open
 * tube of length 2 and radius 1 centered at the origin, along the direction
 * axis and discretized with Nelem elements, at targets on its centerline and
 * at distances up to 1e-8 from it.
 */
double CenterlineError(const Vector<double>& axis, const Long Nelem, const double tol) {
  constexpr double L = 2, R = 1;
  StaticArray<double,COORD_DIM> a, p; // unit vectors along the tube and normal to it
  { // Set a, p
    const double axis_norm = sqrt(axis[0]*axis[0] + axis[1]*axis[1] + axis[2]*axis[2]);
    for (Integer k = 0; k < COORD_DIM; k++) a[k] = axis[k] / axis_norm;

    Integer k0 = 0; // the coordinate axis at the largest angle from a
    for (Integer k = 1; k < COORD_DIM; k++) {
      if (fabs(a[k]) < fabs(a[k0])) k0 = k;
    }
    double p_norm = 0;
    for (Integer k = 0; k < COORD_DIM; k++) {
      p[k] = (k == k0 ? 1 : 0) - a[k] * a[k0];
      p_norm += p[k]*p[k];
    }
    for (Integer k = 0; k < COORD_DIM; k++) p[k] /= sqrt(p_norm);
  }

  SlenderElemList<double> elem_lst;
  const auto tube = [&a](double& x, double& y, double& z, double& r, const double s) {
    x = a[0] * L * (s - 0.5);
    y = a[1] * L * (s - 0.5);
    z = a[2] * L * (s - 0.5);
    r = R;
  };
  BuildElemList(elem_lst, tube, UniformPanels<double>(Nelem), ElemOrder, FourierOrder);

  Vector<double> Xt, Uref;
  for (const double t : {-0.38, 0.0, 0.25, 0.9}) { // position along the tube, from -1 to 1
    const double d0 = L/2 * (1 + t), d1 = L/2 * (1 - t); // distances from the two ends
    const double u = -(d0/sqrt(R*R + d0*d0) + d1/sqrt(R*R + d1*d1)) / 2; // on the centerline; changes by O(dist^2) at distance dist from it
    for (const double dist : {0.0, 1e-16, 1e-14, 1e-11, 1e-8}) {
      for (Integer k = 0; k < COORD_DIM; k++) Xt.PushBack(a[k] * t * L/2 + p[k] * dist);
      Uref.PushBack(u);
    }
  }

  const Laplace3D_DxU ker;
  BoundaryIntegralOp<double,Laplace3D_DxU> op(ker, false, Comm::Self());
  op.AddElemList(elem_lst);
  op.SetAccuracy(tol);
  op.SetTargetCoord(Xt);

  Vector<double> F(elem_lst.Size() * ElemOrder * FourierOrder), U;
  F = 1;
  op.ComputePotential(U, F);
  return MaxErr(U, Uref, 1.0);
}

int main(int argc, char** argv) {
  Comm::MPI_Init(&argc, &argv);
  int status;

  {
    RequireQuadTables<Laplace3D_DxU>(FourierOrder, ElemOrder);

    const double tol = 1e-10;
    const Vector<double> axis_lst{0,0,1, 1,0,0, 0,1,0, 1,1,0, 1,1,1, 1,2,4, 1,2,3, 3,4,5, 0.3,-0.5,0.81}; // directions of the tube (AoS order)
    for (Long i = 0; i < axis_lst.Dim()/COORD_DIM; i++) {
      const Vector<double> axis(COORD_DIM, (Iterator<double>)axis_lst.begin()+i*COORD_DIM, false);
      for (const Long Nelem : {1, 2}) { // with 2 elements, the target at the middle of the tube is at the end of both
        std::stringstream ss;
        ss<<"tube along ("<<axis[0]<<","<<axis[1]<<","<<axis[2]<<"), "<<Nelem<<(Nelem == 1 ? " element" : " elements");
        Check(ss.str(), CenterlineError(axis, Nelem, tol), ErrFactor*tol);
      }
    }

    status = Summary("centerline-targets");
  }

  Comm::MPI_Finalize();
  return status;
}
