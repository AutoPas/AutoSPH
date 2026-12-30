#include <gtest/gtest.h>

#include <array>
#include <cmath>

#include "SPHKernels.h"

namespace {

constexpr double kPi = M_PI;

TEST(SPHKernelsTest, KernelSupportRadiusIsTwoPointFive) { EXPECT_DOUBLE_EQ(SPHKernels::getKernelSupportRadius(), 2.5); }

TEST(SPHKernelsTest, WMatchesAnalyticalValuesAtKeyPoints) {
  const double h = 0.2;
  const double H = SPHKernels::getKernelSupportRadius() * h;
  const double norm = 16.0 / (kPi * H * H * H);

  // At r = 0: (1 - 0)^3 - 4 * (0.5)^3 = 1 - 0.5 = 0.5
  EXPECT_NEAR(SPHKernels::W(0.0, h), 0.5 * norm, 1e-12);
  EXPECT_NEAR(SPHKernels::W({0.0, 0.0, 0.0}, h), 0.5 * norm, 1e-12);

  // At r = 0.5 * H (s = 0.5): (0.5)^3 - 0 = 0.125
  const double rHalf = 0.5 * H;
  EXPECT_NEAR(SPHKernels::W(rHalf * rHalf, h), 0.125 * norm, 1e-12);
  EXPECT_NEAR(SPHKernels::W({rHalf, 0.0, 0.0}, h), 0.125 * norm, 1e-12);

  // At and outside compact support radius H: W = 0
  EXPECT_DOUBLE_EQ(SPHKernels::W(H * H, h), 0.0);
  EXPECT_DOUBLE_EQ(SPHKernels::W({H, 0.0, 0.0}, h), 0.0);
  EXPECT_DOUBLE_EQ(SPHKernels::W({1.5 * H, 0.0, 0.0}, h), 0.0);
}

TEST(SPHKernelsTest, WIsRadiallySymmetricAndMatchesSquaredOverload) {
  const double h = 0.15;
  const std::array<double, 3> dr{0.05, -0.07, 0.09};
  const std::array<double, 3> negDr{-dr[0], -dr[1], -dr[2]};
  const double dr2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];

  EXPECT_DOUBLE_EQ(SPHKernels::W(dr, h), SPHKernels::W(negDr, h));
  EXPECT_DOUBLE_EQ(SPHKernels::W(dr, h), SPHKernels::W(dr2, h));
}

TEST(SPHKernelsTest, WIsStrictlyDecreasingInsideSupport) {
  const double h = 0.1;
  const double H = SPHKernels::getKernelSupportRadius() * h;

  double prev = SPHKernels::W(0.0, h);
  EXPECT_GT(prev, 0.0);
  for (int i = 1; i < 20; ++i) {
    const double r = (static_cast<double>(i) / 20.0) * H;
    const double curr = SPHKernels::W(r * r, h);
    EXPECT_GT(curr, 0.0);
    EXPECT_LT(curr, prev);
    prev = curr;
  }
}

TEST(SPHKernelsTest, WIntegratesToOneIn3D) {
  const double h = 0.12;
  const double H = SPHKernels::getKernelSupportRadius() * h;
  const int steps = 10000;
  const double dr = H / static_cast<double>(steps);

  double integral = 0.0;
  for (int i = 0; i < steps; ++i) {
    const double r = (static_cast<double>(i) + 0.5) * dr;
    integral += 4.0 * kPi * r * r * SPHKernels::W(r * r, h) * dr;
  }

  EXPECT_NEAR(integral, 1.0, 1e-5);
}

TEST(SPHKernelsTest, GradWAtOriginAndOutsideSupportIsZero) {
  const double h = 0.2;
  const double H = SPHKernels::getKernelSupportRadius() * h;

  const auto originGrad = SPHKernels::gradW({0.0, 0.0, 0.0}, h);
  for (double c : originGrad) {
    EXPECT_TRUE(std::isfinite(c));
    EXPECT_DOUBLE_EQ(c, 0.0);
  }

  const auto boundaryGrad = SPHKernels::gradW({H, 0.0, 0.0}, h);
  for (double c : boundaryGrad) {
    EXPECT_DOUBLE_EQ(c, 0.0);
  }

  const auto outsideGrad = SPHKernels::gradW({1.5 * H, 0.0, 0.0}, h);
  for (double c : outsideGrad) {
    EXPECT_DOUBLE_EQ(c, 0.0);
  }
}

TEST(SPHKernelsTest, GradWIsAntisymmetricAndPointsInward) {
  const double h = 0.2;
  const std::array<double, 3> dr{0.08, -0.05, 0.12};
  const std::array<double, 3> negDr{-dr[0], -dr[1], -dr[2]};

  const auto gPos = SPHKernels::gradW(dr, h);
  const auto gNeg = SPHKernels::gradW(negDr, h);

  for (size_t d = 0; d < 3; ++d) {
    EXPECT_NEAR(gPos[d], -gNeg[d], 1e-12);
  }

  const double dot = gPos[0] * dr[0] + gPos[1] * dr[1] + gPos[2] * dr[2];
  EXPECT_LT(dot, 0.0);
}

TEST(SPHKernelsTest, GradWMatchesFiniteDifferenceInBothSplineRegions) {
  const double h = 0.2;
  const double H = SPHKernels::getKernelSupportRadius() * h;
  const double eps = 1e-6;

  // One point with s < 0.5 and one point with 0.5 < s < 1.0
  const std::array<std::array<double, 3>, 2> testPoints = {{
      {0.2 * H, -0.1 * H, 0.15 * H},
      {0.5 * H, 0.4 * H, -0.25 * H},
  }};

  for (const auto &dr : testPoints) {
    const auto grad = SPHKernels::gradW(dr, h);
    for (size_t d = 0; d < 3; ++d) {
      auto plus = dr;
      auto minus = dr;
      plus[d] += eps;
      minus[d] -= eps;
      const double fd = (SPHKernels::W(plus, h) - SPHKernels::W(minus, h)) / (2.0 * eps);
      EXPECT_NEAR(grad[d], fd, 1e-4 * (1.0 + std::abs(fd)));
    }
  }
}

}  // namespace
